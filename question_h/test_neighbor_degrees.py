import unittest

import numpy as np
from scipy import sparse

from .neighbor_degrees import neighbor_statistics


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
