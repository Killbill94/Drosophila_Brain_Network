"""Measure mean neighbor degree by degree class and edge-end degree assortativity."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if not __package__:
    # VS Code's Run Python File starts with the question folder on the import path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from network_analysis import EDGE_DIR, edge_groups, log_plot, plot_threshold
from question_e.calculate_network_statistics import read_adjacency
from render_result_tables import save_table


def neighbor_statistics(graph):
    k = np.diff(graph.indptr).astype(np.int64)
    if not len(k) or np.any(k == 0):
        raise ValueError("Part (d) edge lists should contain only nodes incident on an edge.")
    neighbor_sum = graph @ k
    population = np.bincount(k)
    observed = np.flatnonzero(population)
    sums = np.bincount(k, weights=neighbor_sum / k)
    curve = pd.DataFrame(dict(degree=observed, neurons=population[observed],
                              mean_neighbor_degree=sums[observed] / population[observed]))
    # Choosing an edge end uniformly makes a node's weight proportional to its degree.
    mean_end = np.average(k, weights=k)
    centered = k - mean_end
    variance = np.dot(k, centered ** 2)
    r = np.dot(centered, graph @ centered) / variance if variance else np.nan
    return curve, float(r)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=EDGE_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    curves, rows = [], []
    fig, ax = log_plot("Neighbor degree by neuron degree", "Neuron degree, k",
                       r"Mean degree of neighbors, $k_{\rm nn}(k)$")
    for path, thresholds in edge_groups(args.edge_dir):
        values, coefficient = neighbor_statistics(read_adjacency(path))
        for t in thresholds:
            curves.append(values.assign(threshold=t))
            rows.append(dict(threshold=t, degree_assortativity=coefficient))
            plot_threshold(ax, values.degree, values.mean_neighbor_degree, t)
    ax.legend(frameon=False)
    fig.savefig(args.output_dir / "neighbor_degree_by_degree.png")
    pd.concat(curves).sort_values(["threshold", "degree"]).to_csv(
        args.output_dir / "neighbor_degree_by_degree.csv", index=False, lineterminator="\n")
    frame = pd.DataFrame(rows).sort_values("threshold")
    target = args.output_dir / "degree_assortativity.csv"
    frame.to_csv(target, index=False, lineterminator="\n")
    save_table(target, "Degree assortativity by synapse threshold", list(map(str, frame.threshold)),
               [["Edge-end Pearson r", *[f"{x:.4f}" for x in frame.degree_assortativity]]],
               "A negative coefficient indicates an overall tendency for unlike degrees to connect.")


if __name__ == "__main__":
    main()
