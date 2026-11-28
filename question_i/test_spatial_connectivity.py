import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

from . import spatial_connectivity
from .spatial_connectivity import distance_bins, maximum_distance, network_positions, neuron_positions, probability_by_distance


class SpatialConnectivityTests(unittest.TestCase):
    def test_repeat_marks_id_precision_missing_and_threshold_node_set(self):
        first = 720575940625363947
        with tempfile.TemporaryDirectory() as folder:
            coords = Path(folder) / "coords.csv.gz"
            pd.DataFrame({"root_id": [first, first, first, first + 1, first + 2, first + 3],
                          "position": ["[0 0 0]", "[0 0 0]", "[0 0 2000]", "[0 0 0]",
                                       "[1000 0 0]", "[9999 0 0]"]}).to_csv(coords, index=False)
            edge_file = Path(folder) / "edges.txt"
            edge_file.write_text(f"{first} {first+1}\n{first+1} {first+2}\n{first+2} {first+4}\n")
            points, edges = network_positions(edge_file, neuron_positions(coords))
        np.testing.assert_array_equal(points, [[0, 0, 1], [0, 0, 0], [1, 0, 0]])
        np.testing.assert_array_equal(edges, [[0, 1], [1, 2]])

    def test_against_all_unordered_pairs_including_zero_and_boundary(self):
        p = np.array([[0, 0, 0], [0, 0, 0], [1, 0, 0], [3, 0, 0], [5, 0, 0]], dtype=float)
        edges = np.array([[0, 1], [0, 2], [1, 4]])
        upper = np.array([1, 2, 3, 5.0])
        frame = probability_by_distance(p, edges, upper)
        self.assertEqual(maximum_distance(p), 5)
        self.assertGreaterEqual(distance_bins(5)[-1], 5)
        np.testing.assert_array_equal(frame.possible_pairs, np.bincount(np.searchsorted(upper, pdist(p))))
        np.testing.assert_array_equal(frame.connected_pairs, [2, 0, 0, 1])
        self.assertEqual(frame.possible_pairs.sum(), 10)

    def test_plot_matches_csv_percentages_and_skips_zero_bins(self):
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            coords = directory / "coordinates.csv"
            pd.DataFrame({"root_id": [1, 2, 3, 4],
                          "position": ["[0 0 0]", "[500 0 0]", "[1000 0 0]", "[4000 0 0]"]
                          }).to_csv(coords, index=False)
            for threshold in (5, 10, 20):
                edges = "1 2\n3 4\n"
                if threshold < 20:
                    edges += "1 4\n2 3\n"
                (directory / f"edges_th{threshold}.txt").write_text(edges, encoding="ascii")
            argv = ["spatial_connectivity.py", "--coordinates", str(coords),
                    "--edge-dir", folder, "--output-dir", folder]
            with patch.object(sys, "argv", argv), patch.object(
                    spatial_connectivity, "plot_threshold", wraps=spatial_connectivity.plot_threshold) as plotted:
                spatial_connectivity.main()
            result = pd.read_csv(directory / "connection_probability_by_distance.csv")

        np.testing.assert_allclose(result.percent_connected, 100 * result.probability, equal_nan=True)
        first_bin = result[result.lower_um == 0]
        np.testing.assert_array_equal(first_bin.threshold, [5, 10, 20])
        np.testing.assert_allclose(first_bin.percent_connected, [200 / 3, 200 / 3, 100 / 3])
        self.assertTrue((result.percent_connected == 0).any())
        self.assertEqual(plotted.call_count, 3)
        for call in plotted.call_args_list:
            _, _, displayed, threshold = call.args
            percentages = result.loc[result.threshold == threshold, "percent_connected"]
            np.testing.assert_allclose(displayed, percentages.where(percentages > 0), equal_nan=True)
