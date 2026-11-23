import tempfile
import unittest
from pathlib import Path

if __package__:
    from .calculate_network_statistics import network_statistics
else:
    from calculate_network_statistics import network_statistics


class NetworkStatisticsTests(unittest.TestCase):
    def measure(self, edges):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "edges.txt"
            path.write_text("".join(f"{left} {right}\n" for left, right in edges), encoding="ascii")
            return network_statistics(path)

    def test_clustering_keeps_zero_coefficients_at_degree_two(self):
        # A triangle, a two-edge tail and a separate isolated pair.
        first = 720575940625363947
        edges = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (5, 6)]
        result = self.measure([(first + a, first + b) for a, b in edges])
        self.assertEqual(result["nodes"], 7)
        self.assertEqual(result["undirected_edges"], 6)
        self.assertEqual(result["triangles"], 1)
        self.assertEqual(result["degree_one_nodes"], 3)
        self.assertEqual(result["clustering_nodes"], 4)
        self.assertAlmostEqual(result["mean_degree"], 12 / 7)
        self.assertAlmostEqual(result["mean_local_clustering"], (1 + 1 + 1 / 3 + 0) / 4)

    def test_undefined_average_for_empty_population(self):
        pair = self.measure([(10, 20)])
        self.assertEqual(pair["mean_degree"], 1)
        self.assertIsNone(pair["mean_local_clustering"])
        empty = self.measure([])
        self.assertEqual(empty["nodes"], 0)
        self.assertIsNone(empty["mean_degree"])
        self.assertIsNone(empty["mean_local_clustering"])

    def test_self_loops_and_repeated_undirected_edges_are_rejected(self):
        for invalid in ([(1, 1)], [(2, 3), (3, 2)]):
            with self.subTest(edges=invalid), self.assertRaises(ValueError):
                self.measure(invalid)


if __name__ == "__main__":
    unittest.main()
