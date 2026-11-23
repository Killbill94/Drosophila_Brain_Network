import tempfile
import unittest
from pathlib import Path

import pandas as pd

if __package__:
    from . import build_reciprocal_edge_lists as builder
else:
    import build_reciprocal_edge_lists as builder


def build_pairs(records):
    rows = pd.DataFrame(records, columns=["pre_root_id", "post_root_id", "neuropil", "syn_count"])
    return builder.reciprocal_pairs(builder.aggregate_directions(rows))


class NetworkConstructionTests(unittest.TestCase):
    def test_example_from_assignment_and_one_way_pair(self):
        # Adjacent neuron IDs above 2**53 would collapse if converted to floating point.
        a = 720575940625363947
        b = a + 1
        c = a + 2
        pairs = build_pairs([
            (b, a, "Region 2", 1),
            (a, b, "Region 1", 3),
            (a, b, "Region 2", 4),
            (a, c, "Region 1", 100),
            (c, c, "Region 1", 99),
        ])
        self.assertEqual(list(pairs.itertuples(index=False, name=None)), [(a, b, 8)])
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            builder.export_edge_lists(pairs, out)
            self.assertEqual((out / "edges_th5.txt").read_bytes(), f"{a} {b}\n".encode("ascii"))
            for threshold in (10, 20):
                self.assertEqual((out / f"edges_th{threshold}.txt").read_bytes(), b"")

    def test_inclusive_thresholds_and_sorted_unique_output(self):
        # Input order is deliberately different from the canonical output order.
        records = []
        weights = [(7, 12, 8), (5, 7, 3), (4, 5, 4), (2, 2, 2), (6, 15, 4), (3, 2, 3)]
        for neighbor, forward, backward in weights:
            records.extend([(neighbor, 1, "R", backward), (1, neighbor, "S", forward)])
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            builder.export_edge_lists(build_pairs(records), out)
            expected = {5: [3, 4, 5, 6, 7], 10: [5, 6, 7], 20: [7]}
            for threshold, neighbors in expected.items():
                lines = (out / f"edges_th{threshold}.txt").read_text(encoding="ascii").splitlines()
                self.assertEqual(lines, [f"1 {neighbor}" for neighbor in neighbors])


if __name__ == "__main__":
    unittest.main()
