import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist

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
