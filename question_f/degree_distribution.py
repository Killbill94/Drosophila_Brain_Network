"""Plot the three degree distributions and check for a power law."""

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from scipy.optimize import minimize_scalar
from scipy.special import zeta

if not __package__:
    # VS Code's Run Python File starts with the question folder on the import path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from network_analysis import EDGE_DIR, edge_groups, log_plot, plot_threshold
from question_d.build_reciprocal_edge_lists import sha256
from question_e.calculate_network_statistics import read_adjacency
from render_result_tables import save_table


@dataclass(frozen=True)
class Tail:
    xmin: int
    size: int
    gamma: float
    ks: float


def fit_tail(degrees, min_tail):
    """Discrete maximum likelihood at each observed cutoff; choose the smallest KS distance."""
    k, counts = np.unique(degrees, return_counts=True)
    tail_n = np.cumsum(counts[::-1])[::-1]
    log_sums = np.cumsum((counts * np.log(k))[::-1])[::-1]
    best = None
    for i in np.flatnonzero(tail_n[:-1] >= min_tail):
        xmin, n = int(k[i]), int(tail_n[i])
        mean_log = log_sums[i] / n
        approx = 1 + 1 / (mean_log - np.log(xmin - 0.5))
        fit = minimize_scalar(lambda a: np.log(zeta(a, xmin)) + a * mean_log,
                              bounds=(1.00001, max(6, 2 * approx)), method="bounded")
        gamma = float(fit.x)
        norm = zeta(gamma, xmin)
        # Compare both sides of each empirical CDF jump, including gaps in the degree support.
        before = zeta(gamma, k[i:]) / norm - tail_n[i:] / n
        after = before + counts[i:] / n - k[i:].astype(float) ** (-gamma) / norm
        ks = float(max(abs(before).max(), abs(after).max()))
        if best is None or ks < best.ks:
            best = Tail(xmin, n, gamma, ks)
    if best is None:
        raise ValueError("A tail needs at least two distinct degrees and the minimum sample size.")
    return best


def draw_tail(rng, n, fit):
    """Exact discrete inverse survival sampling by integer bisection."""
    u = (1.0 - rng.random(n)) * zeta(fit.gamma, fit.xmin)
    low = np.full(n, fit.xmin - 1, dtype=np.int64)
    # The integral from k to infinity bounds zeta(gamma, k+1) above.
    high = np.maximum(fit.xmin, np.ceil(((fit.gamma - 1) * u) **
                                        (-1 / (fit.gamma - 1))).astype(np.int64))
    while np.any(high - low > 1):
        mid = low + (high - low) // 2
        above = zeta(fit.gamma, mid + 1) > u
        low = np.where(above, mid, low)
        high = np.where(above, high, mid)
    return high


def bootstrap_p(degrees, fit, min_tail, replicates, seed):
    rng = np.random.default_rng(seed)
    body = degrees[degrees < fit.xmin]
    at_least_as_far = 0
    for _ in range(replicates):
        tail_size = rng.binomial(len(degrees), fit.size / len(degrees))
        synthetic = np.concatenate((rng.choice(body, len(degrees) - tail_size),
                                    draw_tail(rng, tail_size, fit)))
        simulated = fit_tail(synthetic, min_tail)
        at_least_as_far += simulated.ks >= fit.ks
    return (1 + at_least_as_far) / (1 + replicates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-dir", type=Path, default=EDGE_DIR)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--min-tail", type=int, default=100)
    parser.add_argument("--replicates", type=int, default=249)
    parser.add_argument("--seed", type=int, default=524)
    args = parser.parse_args()
    if args.replicates < 1 or args.min_tail < 2:
        parser.error("Use positive replicates and a minimum tail size of at least two.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pmfs, rows = [], []
    fitted_tails = []
    # The visual assessment applies to the reviewed assignment graphs.
    manifest = EDGE_DIR / "build_summary.json"
    reviewed_graphs = set()
    if manifest.is_file():
        with manifest.open(encoding="utf-8") as stream:
            reviewed_graphs = {entry["sha256"] for entry in json.load(stream)["networks"].values()}
    partial_thresholds = set()
    plot_labels = ("Degree distributions of neurons", "Degree, k", "Degree distribution, P(k)")
    observed_fig, observed_ax = log_plot(*plot_labels)
    fit_fig, fit_ax = log_plot(*plot_labels)
    for path, thresholds in edge_groups(args.edge_dir):
        if sha256(path) in reviewed_graphs:
            partial_thresholds.update(thresholds)
        degrees = np.diff(read_adjacency(path).indptr)
        k, counts = np.unique(degrees, return_counts=True)
        k_max = int(degrees.max())
        fit = fit_tail(degrees, args.min_tail)
        fitted_tails.append((thresholds, fit, len(degrees), k[k >= fit.xmin]))
        print(f"Checking the degree distribution for thresholds {thresholds}.", flush=True)
        p = bootstrap_p(degrees, fit, args.min_tail, args.replicates, args.seed)
        # Network Science, chapter 4, section 4.13, uses p > 1% for a plausible fit.
        plausible = p > 0.01
        status = "Plausible" if plausible else "No"
        # A short simulation can hit its minimum p-value without resolving 1%.
        if plausible and p == 1 / (args.replicates + 1):
            status = "Inconclusive"
        probabilities = counts / len(degrees)
        for t in thresholds:
            pmfs.append(pd.DataFrame(dict(threshold=t, degree=k, neurons=counts,
                                          probability=probabilities)))
            rows.append(dict(threshold=t, xmin=fit.xmin, gamma=fit.gamma, power_law=status,
                             k_max=k_max))
            plot_threshold(observed_ax, k, probabilities, t)
            plot_threshold(fit_ax, k, probabilities, t)
    observed_ax.legend(frameon=False)
    observed_fig.savefig(args.output_dir / "degree_distribution.png")
    fit_ax.legend(frameon=False)
    # Resolve the original layout and limits using only the measured points.
    FigureCanvasAgg(fit_fig).draw()
    fit_fig.set_layout_engine("none")
    fit_ax.set(xlim=fit_ax.get_xlim(), ylim=fit_ax.get_ylim())
    fit_styles = {5: "--", 10: "-.", 20: ":"}
    for thresholds, fit, total_neurons, tail_degrees in fitted_tails:
        # Weight the fitted probabilities by the fraction of all neurons in the tail to match P(k).
        tail_fraction = fit.size / total_neurons
        model_p = tail_fraction * tail_degrees.astype(float) ** (-fit.gamma) / zeta(fit.gamma, fit.xmin)
        limits = " / ".join(f"≥{t}" for t in thresholds)
        fit_ax.plot(tail_degrees, model_p, color="#509BC8", linestyle=fit_styles[thresholds[0]],
                    linewidth=1.9, dash_capstyle="round", zorder=2.5, label=f"Power-law fit ({limits})")
    fit_ax.legend(loc="upper right", frameon=False)
    fit_fig.savefig(args.output_dir / "degree_distribution_with_power_law_fits.png")
    pd.concat(pmfs).sort_values(["threshold", "degree"]).to_csv(
        args.output_dir / "degree_distribution.csv", index=False, lineterminator="\n")
    result = pd.DataFrame(rows).sort_values("threshold")
    note = ""
    if partial_thresholds:
        note = "Partially means the log–log plot is roughly straight over part of the degree range."
    elif result.power_law.eq("No").all():
        note = "No clear power law is observed over the fitted degree range in any of the three networks."
    target = args.output_dir / "power_law_tail_fits.csv"
    result.to_csv(target, index=False, lineterminator="\n")
    rows = [
        ["First degree in fitted tail", *map(str, result.xmin)],
        [r"Maximum degree ($k_{\max}$)", *[f"{degree:,}" for degree in result.k_max]],
        ["Fitted power-law exponent γ", *[f"{exponent:.3f}" for exponent in result.gamma]],
        ["Power law observed?", *[
            "Partially" if row.threshold in partial_thresholds else row.power_law
            for row in result.itertuples()
        ]],
    ]
    save_table(target, "Power-law fits to the degree tails", list(map(str, result.threshold)),
               rows, note=note, note_weight="bold")


if __name__ == "__main__":
    main()
