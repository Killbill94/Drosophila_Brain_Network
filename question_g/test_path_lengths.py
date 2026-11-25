import unittest

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path

from .path_lengths import path_statistics


class PathLengthTests(unittest.TestCase):
    def test_packed_bfs_and_disconnected_pair_weighting(self):
        # A 131-node path needs two full source batches and one partial batch.
        path = sparse.diags([np.ones(130), np.ones(130)], [-1, 1], shape=(131, 131))
        triangle = np.ones((3, 3)) - np.eye(3)
        graph = sparse.block_diag([path, triangle], format="csr")
        # Interleave components so the block extraction must reindex vertices.
        p = np.random.default_rng(3).permutation(graph.shape[0])
        graph = graph[p][:, p]
        result = path_statistics(graph)
        reference = shortest_path(graph, directed=False, unweighted=True)
        finite = reference[np.isfinite(reference) & (reference > 0)]
        self.assertEqual(result["components"], 2)
        self.assertEqual(result["giant_nodes"], 131)
        self.assertEqual(result["giant_diameter_hops"], 130)
        self.assertEqual(result["max_finite_hops"], 130)
        self.assertAlmostEqual(result["giant_mean_hops"], (131 + 1) / 3)
        self.assertAlmostEqual(result["reachable_mean_hops"], finite.mean())

    def test_diameter_can_be_in_a_smaller_component(self):
        complete = np.ones((9, 9)) - np.eye(9)
        path = sparse.diags([np.ones(4), np.ones(4)], [-1, 1], shape=(5, 5))
        result = path_statistics(sparse.block_diag([complete, path], format="csr"))
        self.assertEqual(result["giant_diameter_hops"], 1)
        self.assertEqual(result["max_finite_hops"], 4)
