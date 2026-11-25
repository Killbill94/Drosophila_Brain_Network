"""Inputs and plotting conventions shared by the analyses of the part (d) networks."""

import hashlib
from pathlib import Path

from matplotlib.figure import Figure


ROOT = Path(__file__).resolve().parent
EDGE_DIR = ROOT / "question_d" / "edge_lists"
THRESHOLDS = (5, 10, 20)


def edge_groups(directory):
    """Group byte-identical lists so an exact, expensive calculation can be reused."""
    groups = {}
    for threshold in THRESHOLDS:
        path = directory / f"edges_th{threshold}.txt"
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").digest()
        groups.setdefault(digest, (path, []))[1].append(threshold)
    return list(groups.values())


def log_plot(title, xlabel, ylabel):
    figure = Figure(figsize=(8, 4.8), dpi=190, layout="constrained", facecolor="white")
    axis = figure.subplots()
    axis.set(xscale="log", yscale="log", xlabel=xlabel, ylabel=ylabel)
    axis.set_title(title, loc="left", weight="bold", fontsize=15, pad=12, color="#162d39")
    axis.set_axisbelow(True)
    axis.grid(which="major", color="#d7dfe1", linewidth=0.7)
    axis.spines[["top", "right"]].set_visible(False)
    return figure, axis


def plot_threshold(axis, x, y, threshold, *, connect=False):
    """The open ring and small cross remain distinguishable at identical coordinates."""
    style = {
        5: dict(marker="o", color="#156069", markersize=6, markerfacecolor="none"),
        10: dict(marker="+", color="#173448", markersize=4),
        20: dict(marker="^", color="#be5b28", markersize=4, markerfacecolor="none"),
    }[threshold]
    axis.plot(x, y, linestyle="-" if connect else "none", linewidth=0.85,
              markeredgewidth=0.85, label=f"Threshold {threshold}", **style)
