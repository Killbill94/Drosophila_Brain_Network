"""Bin exact pairwise distances and measure connection probability in each part (d) network."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, QhullError, cKDTree
from scipy.spatial.distance import cdist, pdist

if not __package__:
    # VS Code's Run Python File starts with the question folder on the import path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from network_analysis import EDGE_DIR, ROOT, edge_groups, log_plot, plot_threshold


def neuron_positions(path):
    marks = pd.read_csv(path, usecols=["root_id", "position"], dtype={"root_id": "int64"})
    xyz = marks["position"].str.extract(
        r"^\s*\[\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s*\]\s*$"
    )
    if xyz.isna().any().any():
        raise ValueError("A mark does not contain exactly three integer coordinates.")
    xyz = xyz.astype("int64").set_axis(["x", "y", "z"], axis=1)
    xyz["root_id"] = marks["root_id"]
    return xyz.drop_duplicates().groupby("root_id")[["x", "y", "z"]].mean() / 1000


def network_positions(edge_file, positions):
    edges = pd.read_csv(edge_file, sep=r"\s+", header=None, dtype="int64").to_numpy()
    ids = np.intersect1d(np.unique(edges), positions.index.to_numpy())
    points = positions.loc[ids].to_numpy(dtype="float64")
    valid = np.isin(edges, ids).all(axis=1)
    indexed_edges = np.searchsorted(ids, edges[valid])
    if len(points) < 2:
        raise ValueError("At least two network neurons need a marked position.")
    return points, indexed_edges


def maximum_distance(points):
    # A farthest pair lies on the convex hull. For flat or very small inputs,
    # the block calculation also works without a three-dimensional hull.
    if len(points) >= 4:
        try:
            hull = points[ConvexHull(points).vertices]
            return float(pdist(hull).max())
        except QhullError:
            pass
    return max(float(cdist(points[i:i + 256], points).max())
               for i in range(0, len(points), 256))


def distance_bins(maximum, bins_per_decade=12):
    if maximum <= 0 or bins_per_decade < 1:
        raise ValueError("A log-distance plot needs positive extent and positive bin density.")
    if maximum <= 1:
        return np.array([np.nextafter(maximum, np.inf)])
    interior = 10.0 ** (np.arange(int(np.ceil(np.log10(maximum) * bins_per_decade)))
                        / bins_per_decade)
    return np.r_[interior[interior < maximum], np.nextafter(maximum, np.inf)]


def probability_by_distance(points, edges, upper):
    lower = np.r_[0.0, upper[:-1]]
    tree = cKDTree(points)
    # count_neighbors counts ordered pairs, including the diagonal in the first shell.
    ordered = tree.count_neighbors(tree, upper, cumulative=False)
    ordered[0] -= len(points)
    if (ordered % 2).any():
        raise ArithmeticError("The ordered distance counts are asymmetric.")
    possible = ordered // 2
    difference = points[edges[:, 0]] - points[edges[:, 1]]
    distances = np.sqrt(np.einsum("ij,ij->i", difference, difference))
    connected = np.bincount(np.searchsorted(upper, distances, side="left"), minlength=len(upper))
    if len(connected) != len(upper) or possible.sum() != len(points) * (len(points) - 1) // 2:
        raise ArithmeticError("The bins did not cover every pair.")
    if connected.sum() != len(edges) or (connected > possible).any():
        raise ArithmeticError("Inconsistent connected-pair count.")
    probability = np.divide(connected, possible, out=np.full(len(upper), np.nan), where=possible > 0)
    centers = np.sqrt(lower * upper)
    centers[0] = upper[0] / 2
    return pd.DataFrame(dict(lower_um=lower, upper_um=upper, center_um=centers,
                             possible_pairs=possible, connected_pairs=connected,
                             probability=probability))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=EDGE_DIR)
    parser.add_argument("--coordinates", type=Path, default=ROOT / "data/raw/coordinates.csv.gz")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--bins-per-decade", type=int, default=12)
    args = parser.parse_args()
    positions = neuron_positions(args.coordinates)
    networks = [(thresholds, *network_positions(path, positions))
                for path, thresholds in edge_groups(args.edge_dir)]
    upper = distance_bins(max(maximum_distance(points) for _, points, _ in networks),
                          args.bins_per_decade)
    frames = []
    labels = {}
    for thresholds, points, edges in networks:
        print(f"Measuring {thresholds}: {len(points):,} positioned neurons, {len(edges):,} edges",
              flush=True)
        values = probability_by_distance(points, edges, upper)
        for threshold in thresholds:
            frames.append(values.assign(threshold=threshold))
            label = f"≥{threshold} synapses"
            if threshold != thresholds[0]:
                label += f" (overlaps ≥{thresholds[0]})"
            labels[threshold] = label
    args.output_dir.mkdir(parents=True, exist_ok=True)
    target = args.output_dir / "connection_probability_by_distance.csv"
    results = pd.concat(frames, ignore_index=True).sort_values(["threshold", "lower_um"])
    results["percent_connected"] = 100 * results["probability"]
    results.to_csv(target, index=False, lineterminator="\n")

    fig, ax = log_plot("Connection probability by physical distance",
                       "Physical distance between neurons (µm)", "Connection probability")
    for threshold, values in results.groupby("threshold", sort=True):
        percent = values["percent_connected"]
        # Leave a gap for zero or empty bins on the log axis. The CSV retains both.
        plot_threshold(ax, values.center_um, percent.where(percent > 0), threshold, connect=True)
    ax.yaxis.set_major_formatter(lambda value, _: np.format_float_positional(
        value, precision=1, fractional=False, trim="-") + "%")
    ax.set_xlim(right=upper[-1] * 1.03)
    ax.legend(labels=[labels[t] for t in sorted(labels)], frameon=False)
    fig.supxlabel("Each point represents a distance bin with at least one connected pair.",
                  x=0.015, ha="left", fontsize=9, color="#283d46")
    fig.savefig(target.with_suffix(".png"))


if __name__ == "__main__":
    main()
