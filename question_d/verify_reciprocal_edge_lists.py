"""Independently verify all three text files against a sparse directed synapse matrix."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

if __package__:
    from . import build_reciprocal_edge_lists as builder
else:
    import build_reciprocal_edge_lists as builder


def verify(data_dir: Path, output_dir: Path) -> None:
    input_path = builder.check_original(data_dir, builder.CONNECTIONS)
    fields = ["pre_root_id", "post_root_id", "syn_count"]
    data = pd.read_csv(input_path, usecols=fields, dtype="int64")
    ids = np.union1d(data["pre_root_id"], data["post_root_id"])
    origin = np.searchsorted(ids, data["pre_root_id"])
    target = np.searchsorted(ids, data["post_root_id"])
    weights = sparse.coo_matrix(
        (data["syn_count"].to_numpy(), (origin, target)), shape=(len(ids), len(ids)),
    ).tocsr()
    del data, origin, target

    # CSR sums the neuropil rows at each (i, j). A positive minimum requires both directions.
    mutual = sparse.triu(weights.minimum(weights.T), k=1, format="coo")
    order = np.lexsort((mutual.col, mutual.row))
    low = mutual.row[order]
    high = mutual.col[order]
    strength = np.asarray(weights[low, high]).ravel() + np.asarray(weights[high, low]).ravel()

    for threshold in builder.THRESHOLDS:
        keep = strength >= threshold
        expected = hashlib.sha256()
        for left, right in zip(ids[low[keep]], ids[high[keep]], strict=True):
            expected.update(f"{left} {right}\n".encode("ascii"))
        path = output_dir / f"edges_th{threshold}.txt"
        if builder.sha256(path) != expected.hexdigest():
            raise ValueError(f"{path} differs from the independently computed edge list.")
        print(f"Verified {path.name}: {np.count_nonzero(keep):,} edges, exact file match.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=builder.RAW_DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=builder.EDGE_LIST_DIR)
    args = parser.parse_args()
    verify(args.data_dir, args.output_dir)


if __name__ == "__main__":
    main()
