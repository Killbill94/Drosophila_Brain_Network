"""Calculate the node count, mean degree and average local clustering for part (e)."""

import argparse
import csv
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

QUESTION_DIR = Path(__file__).resolve().parent


def read_adjacency(edge_file: Path) -> sparse.csr_matrix:
    """Index the distinct integer endpoints and build a simple undirected adjacency matrix."""
    pairs = pd.read_csv(
        edge_file, sep=r"\s+", names=["left", "right"], dtype="int64", header=None
    )
    nodes = np.union1d(pairs["left"], pairs["right"])
    left = np.searchsorted(nodes, pairs["left"])
    right = np.searchsorted(nodes, pairs["right"])
    if np.any(left == right):
        raise ValueError(f"Self-loop in {edge_file.name}.")
    origins = np.concatenate((left, right))
    targets = np.concatenate((right, left))
    adjacency = sparse.csr_matrix(
        (np.ones(len(origins), dtype=np.int32), (origins, targets)),
        shape=(len(nodes), len(nodes)),
    )
    if adjacency.nnz != len(origins):
        raise ValueError(f"Repeated undirected edge in {edge_file.name}.")
    return adjacency


def network_statistics(edge_file: Path) -> dict:
    adjacency = read_adjacency(edge_file)
    degrees = np.diff(adjacency.indptr).astype(np.int64)
    n = len(degrees)
    edges = adjacency.nnz // 2

    # Each common neighbor along an incident edge closes a triangle at the node.
    # Summing over its incident edges counts each such triangle twice.
    twice_triangles = np.zeros(n, dtype=np.int64)
    block_size = 1024
    for start in range(0, n, block_size):
        stop = min(start + block_size, n)
        block = adjacency[start:stop]
        closed = (block @ adjacency).multiply(block)
        twice_triangles[start:stop] = np.asarray(closed.sum(axis=1, dtype=np.int64)).ravel()

    eligible = degrees >= 2
    k = degrees[eligible]
    mean_clustering = None
    if k.size:
        mean_clustering = float(np.mean(twice_triangles[eligible] / (k * (k - 1))))
    return {
        "nodes": n,
        "undirected_edges": edges,
        "degree_one_nodes": int(np.count_nonzero(degrees == 1)),
        "clustering_nodes": k.size,
        "triangles": int(twice_triangles.sum()) // 6,
        "mean_degree": 2 * edges / n if n else None,
        "mean_local_clustering": mean_clustering,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=QUESTION_DIR.parent / "question_d" / "edge_lists")
    parser.add_argument("--output", type=Path, default=QUESTION_DIR / "network_statistics_by_threshold.csv")
    args = parser.parse_args()
    results = [
        {"threshold": t, **network_statistics(args.edge_dir / f"edges_th{t}.txt")}
        for t in (5, 10, 20)
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as temp:
        staged = Path(temp) / args.output.name
        with staged.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=("threshold", "nodes", "mean_degree", "mean_local_clustering"),
                extrasaction="ignore",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(results)
        staged.replace(args.output)
    print(f"Part (e) results saved to {args.output}")


if __name__ == "__main__":
    main()
