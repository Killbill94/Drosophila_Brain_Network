"""Compute exact unweighted path lengths for the three undirected part (d) networks."""

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components, shortest_path

if not __package__:
    # VS Code's Run Python File starts with the question folder on the import path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from network_analysis import EDGE_DIR, edge_groups
from question_e.calculate_network_statistics import read_adjacency
from render_result_tables import save_table


def batch_distances(graph, first):
    """Expand BFS from up to 64 sources in parallel, one bit per source at each node."""
    n = graph.shape[0]
    width = min(64, n - first)
    reached = np.zeros(n, dtype=np.uint64)
    reached[first:first + width] = np.left_shift(np.uint64(1), np.arange(width, dtype=np.uint64))
    pairs = 0
    total = 0
    distance = 0
    while pairs < width * (n - 1):
        # Each node receives the union of the source sets of its neighbors.
        after = reached | np.bitwise_or.reduceat(reached[graph.indices], graph.indptr[:-1])
        new_pairs = int(np.bitwise_count(after ^ reached).sum())
        if not new_pairs:
            raise ValueError("BFS stalled before reaching every node in the component.")
        distance += 1
        pairs += new_pairs
        total += distance * new_pairs
        reached = after
    return total, distance


def component_paths(graph, workers):
    n = graph.shape[0]
    if n <= 96:
        distances = shortest_path(graph, directed=False, unweighted=True)
        return int(distances.sum()), int(distances.max())
    with ThreadPoolExecutor(max_workers=workers) as pool:
        batches = pool.map(lambda start: batch_distances(graph, start), range(0, n, 64))
        total = diameter = 0
        for batch_total, maximum in batches:
            total += batch_total
            diameter = max(diameter, maximum)
    return total, diameter


def path_statistics(graph, workers=2):
    n = graph.shape[0]
    if not n:
        raise ValueError("The edge list contains no neurons.")
    count, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels)
    giant = int(sizes.argmax())
    order = np.argsort(labels, kind="stable")
    ordered = graph[order][:, order].tocsr()
    start = all_total = all_pairs = max_finite = 0
    for label, size in enumerate(sizes.tolist()):
        end = start + size
        component = ordered[start:end, start:end]
        pairs = size * (size - 1)
        total, diameter = component_paths(component, workers)
        if label == giant:
            giant_mean = total / pairs if pairs else np.nan
            giant_diameter = diameter
            giant_degree = component.nnz / size
        all_total += total
        all_pairs += pairs
        max_finite = max(max_finite, diameter)
        start = end
    return dict(components=count, giant_nodes=int(sizes[giant]),
                giant_mean_hops=giant_mean, giant_diameter_hops=giant_diameter,
                reachable_mean_hops=all_total / all_pairs if all_pairs else np.nan,
                max_finite_hops=max_finite, giant_mean_degree=giant_degree)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=EDGE_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--workers", type=int, default=2, help="Concurrent 64-source BFS batches.")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    results = {}
    for path, thresholds in edge_groups(args.edge_dir):
        print(f"Computing exact distances for {thresholds} ...", flush=True)
        stats = path_statistics(read_adjacency(path), args.workers)
        results.update((t, stats) for t in thresholds)
    frame = pd.DataFrame.from_dict(results, orient="index").sort_index().rename_axis("threshold")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    target = args.output_dir / "shortest_path_statistics.csv"
    frame.to_csv(target, lineterminator="\n")
    measures = [("components", "Connected components", ",.0f"),
                ("giant_nodes", "Neurons in largest component", ",.0f"),
                ("giant_mean_hops", "Mean hops in largest component", ".6f"),
                ("giant_diameter_hops", "Diameter of largest component", ".0f"),
                ("reachable_mean_hops", "Mean hops across reachable pairs", ".6f"),
                ("max_finite_hops", "Maximum finite distance", ".0f")]
    rows = [[label, *[format(x, fmt) for x in frame[key]]] for key, label, fmt in measures]
    save_table(target, "Shortest paths by synapse threshold", list(map(str, frame.index)), rows,
               "A pair in different components has infinite distance. Finite distances are in hops.")


if __name__ == "__main__":
    main()
