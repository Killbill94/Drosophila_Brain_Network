"""Plot average neighbor degree by neuron degree and classify each network."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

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


def degree_classification(curve, coefficient):
    """Read the overall direction of k_nn(k) and check it against edge-end assortativity."""
    if len(curve) < 2:
        return "Undetermined"
    neighbors = curve["mean_neighbor_degree"].to_numpy()
    if np.allclose(neighbors, neighbors[0], rtol=1e-12, atol=0):
        return "Uncorrelated"
    # Kendall's sign compares rising and falling pairs of plotted points across all observed degrees.
    direction = kendalltau(curve["degree"], neighbors).statistic
    if direction < 0 and coefficient < 0:
        return "Disassortative"
    if direction > 0 and coefficient > 0:
        return "Assortative"
    return "Undetermined"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=EDGE_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    curves, rows, captions = [], [], []
    fig, ax = log_plot("Neighbor degree by neuron degree", "Neuron degree, k",
                       r"Average degree of neighbors, $k_{\rm nn}(k)$")
    for path, thresholds in edge_groups(args.edge_dir):
        values, coefficient = neighbor_statistics(read_adjacency(path))
        classification = degree_classification(values, coefficient)
        for t in thresholds:
            curves.append(values.assign(threshold=t))
            rows.append(dict(threshold=t, classification=classification))
            plot_threshold(ax, values.degree, values.mean_neighbor_degree, t)
        if len(thresholds) > 1:
            limits = [f"≥{t}" for t in thresholds]
            names = ", ".join(limits[:-1]) + " and " + limits[-1]
            captions.append(f"The {names} synapse curves overlap exactly because their edge lists are identical.")
    ax.legend(frameon=False)
    if captions:
        fig.supxlabel("\n".join(captions), x=0.015, ha="left", fontsize=9, color="#283d46")
    fig.savefig(args.output_dir / "neighbor_degree_by_degree.png")
    pd.concat(curves).sort_values(["threshold", "degree"]).to_csv(
        args.output_dir / "neighbor_degree_by_degree.csv", index=False, lineterminator="\n")
    frame = pd.DataFrame(rows).sort_values("threshold")
    target = args.output_dir / "degree_assortativity.csv"
    frame.to_csv(target, index=False, lineterminator="\n")
    save_table(target, "Degree correlations by synapse threshold", list(map(str, frame.threshold)),
               [["Classification", *frame.classification]],
               "The classification describes how the average degree of neighbors changes with neuron degree.")


if __name__ == "__main__":
    main()
