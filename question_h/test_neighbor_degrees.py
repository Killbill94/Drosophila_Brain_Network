import csv
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy import sparse

from .neighbor_degrees import degree_classification, main, neighbor_statistics


class NeighborDegreeTests(unittest.TestCase):
    def test_star_and_missing_degree_class(self):
        graph = sparse.csr_matrix([[0, 1, 1, 1], [1, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]])
        curve, r = neighbor_statistics(graph)
        self.assertEqual(curve.degree.tolist(), [1, 3])
        self.assertEqual(curve.mean_neighbor_degree.tolist(), [3, 1])
        self.assertAlmostEqual(r, -1)

    def test_degree_class_mean_and_both_edge_orientations(self):
        graph = sparse.csr_matrix([[0, 1, 1, 0, 0], [1, 0, 1, 0, 0], [1, 1, 0, 1, 0],
                                   [0, 0, 1, 0, 1], [0, 0, 0, 1, 0]])
        curve, r = neighbor_statistics(graph)
        self.assertAlmostEqual(curve.set_index("degree").loc[2, "mean_neighbor_degree"], 7 / 3)
        left, right = graph.nonzero()
        degrees = np.diff(graph.indptr)
        self.assertAlmostEqual(r, np.corrcoef(degrees[left], degrees[right])[0, 1])

    def test_summary_classifies_rising_falling_and_horizontal_curves(self):
        # A star, two cliques of different sizes, and a graph whose two degree classes
        # both have mean neighbor degree 1.5.
        edges = {
            5: "1 2\n1 3\n1 4\n",
            10: "1 2\n3 4\n4 5\n3 5\n",
            20: "1 2\n3 5\n4 6\n5 6\n",
        }
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            for threshold, content in edges.items():
                (directory / f"edges_th{threshold}.txt").write_text(content, encoding="ascii")
            argv = ["neighbor_degrees.py", "--edge-dir", temp, "--output-dir", temp]
            with patch.object(sys, "argv", argv):
                main()
            with (directory / "degree_assortativity.csv").open(newline="") as stream:
                reader = csv.DictReader(stream)
                self.assertEqual(reader.fieldnames, ["threshold", "classification"])
                self.assertEqual([(r["threshold"], r["classification"]) for r in reader], [
                    ("5", "Disassortative"), ("10", "Assortative"), ("20", "Uncorrelated"),
                ])

    def test_single_degree_has_no_trend_to_classify(self):
        graph = sparse.csr_matrix(np.ones((3, 3)) - np.eye(3))
        curve, coefficient = neighbor_statistics(graph)
        self.assertEqual(degree_classification(curve, coefficient), "Undetermined")
