"""Calculate the empirical degree PMF and assess a discrete power-law tail."""

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import zeta

if not __package__:
    # VS Code's Run Python File starts with the question folder on the import path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from network_analysis import EDGE_DIR, edge_groups, log_plot, plot_threshold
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
    pmfs, rows, fits = [], [], []
    fig, ax = log_plot("Degree distributions of the reciprocal networks", "Neuron degree, k",
                       "Fraction of neurons, P(k)")
    for path, thresholds in edge_groups(args.edge_dir):
        degrees = np.diff(read_adjacency(path).indptr)
        k, counts = np.unique(degrees, return_counts=True)
        fit = fit_tail(degrees, args.min_tail)
        print(f"Thresholds {thresholds}: {fit}. Running {args.replicates} bootstrap fits.", flush=True)
        p = bootstrap_p(degrees, fit, args.min_tail, args.replicates, args.seed)
        for t in thresholds:
            pmfs.append(pd.DataFrame(dict(threshold=t, degree=k, neurons=counts,
                                          probability=counts / len(degrees))))
            rows.append(dict(threshold=t, xmin=fit.xmin, tail_neurons=fit.size, gamma=fit.gamma,
                             ks=fit.ks, bootstrap_p=p))
            plot_threshold(ax, k, counts / len(degrees), t)
        tail_k = np.geomspace(fit.xmin, k[-1], 150)
        tail_p = (fit.size / len(degrees)) * tail_k ** (-fit.gamma) / zeta(fit.gamma, fit.xmin)
        visible = tail_p >= 0.5 / len(degrees)
        fits.append((tail_k[visible], tail_p[visible]))
    for i, (x, y) in enumerate(fits):
        ax.plot(x, y, "--", linewidth=1.35, color="#31343a",
                label="Fitted tails" if i == 0 else "_nolegend_")
    ax.legend(frameon=False)
    fig.savefig(args.output_dir / "degree_distribution.png")
    pd.concat(pmfs).sort_values(["threshold", "degree"]).to_csv(
        args.output_dir / "degree_distribution.csv", index=False, lineterminator="\n")
    result = pd.DataFrame(rows).sort_values("threshold")
    target = args.output_dir / "power_law_tail_fits.csv"
    result.to_csv(target, index=False, lineterminator="\n")
    rows = [[label, *[format(x, fmt) for x in result[key]]] for key, label, fmt in [
        ("xmin", "First degree in fitted tail", ".0f"), ("tail_neurons", "Neurons in fitted tail", ",.0f"),
        ("gamma", "Power-law exponent γ", ".3f"), ("ks", "KS distance", ".4f"),
        ("bootstrap_p", "Bootstrap p-value", ".3f")]]
    save_table(target, "Power-law fits to the degree tails", list(map(str, result.threshold)), rows,
               f"Discrete maximum likelihood. Goodness of fit uses {args.replicates} bootstrap samples.")


if __name__ == "__main__":
    main()
