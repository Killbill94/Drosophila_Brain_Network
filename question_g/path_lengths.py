"""Compute exact unweighted path lengths for the three undirected part (d) networks."""

import argparse
import json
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
from question_d.build_reciprocal_edge_lists import sha256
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

    # The classification is the interpretation in the written answer for these specific graphs.
    # One measurement and a logarithmic reference do not establish a growth law for new data.
    reviewed_graphs = set()
    manifest = EDGE_DIR / "build_summary.json"
    if manifest.is_file():
        with manifest.open(encoding="utf-8") as stream:
            reviewed_graphs = {entry["sha256"] for entry in json.load(stream)["networks"].values()}

    results = {}
    for path, thresholds in edge_groups(args.edge_dir):
        print(f"Computing exact distances for {thresholds} ...", flush=True)
        stats = path_statistics(read_adjacency(path), args.workers)
        classification = "Undetermined"
        if stats["giant_mean_degree"] > 1:
            reference = np.log(stats["giant_nodes"]) / np.log(stats["giant_mean_degree"])
            observed = stats["giant_mean_hops"]
            print(f"Giant component average distance {observed:.6f}, "
                  f"log(N)/log(mean degree) {reference:.6f}.", flush=True)
            # Verify the specific comparison made in the answer for the reviewed networks.
            if abs(observed - reference) < 1 and sha256(path) in reviewed_graphs:
                classification = "Small-world"
        result = {
            "average_distance_connected_pairs": stats["reachable_mean_hops"],
            "giant_component_diameter": stats["giant_diameter_hops"],
            "giant_component_classification": classification,
        }
        results.update((t, result) for t in thresholds)
    frame = pd.DataFrame.from_dict(results, orient="index").sort_index().rename_axis("threshold")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    target = args.output_dir / "shortest_path_statistics.csv"
    frame.to_csv(target, lineterminator="\n")
    rows = [
        ["Average distance ⟨d⟩\n(connected neuron pairs)",
         *[f"{distance:.6f}" for distance in frame["average_distance_connected_pairs"]]],
        [r"Diameter of the GCC, $d_{\max}$", *map(str, frame["giant_component_diameter"])],
        ["Classification of the GCC", *frame["giant_component_classification"]],
    ]
    save_table(target, "Average distance and diameter", list(map(str, frame.index)), rows,
               "GCC = giant connected component. A disconnected network has infinite diameter over all neuron pairs.")


if __name__ == "__main__":
    main()
