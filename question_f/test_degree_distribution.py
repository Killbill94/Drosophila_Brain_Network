import csv
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import numpy as np
from matplotlib.figure import Figure
from scipy.special import zeta

from . import degree_distribution
from .degree_distribution import Tail, bootstrap_p, draw_tail, fit_tail


def write_example_edge_lists(directory):
    for threshold in (5, 10, 20):
        edges = "1 2\n1 3\n" if threshold == 20 else "1 2\n1 3\n1 4\n2 3\n"
        (directory / f"edges_th{threshold}.txt").write_text(edges, encoding="ascii")


class DegreeTailTests(unittest.TestCase):
    def test_exact_discrete_sampler_and_likelihood(self):
        rng = np.random.default_rng(42)
        reference = Tail(4, 3000, 2.7, 0)
        sample = draw_tail(rng, reference.size, reference)
        self.assertGreaterEqual(sample.min(), 4)
        expected = 4 ** -2.7 / zeta(2.7, 4)
        self.assertAlmostEqual(np.mean(sample == 4), expected, delta=0.025)
        fit = fit_tail(sample, 100)
        self.assertAlmostEqual(fit.gamma, reference.gamma, delta=0.4)
        self.assertEqual(fit.size, np.sum(sample >= fit.xmin))
        # Compare the optimized KS calculation to a CDF at every integer.
        support = np.arange(fit.xmin, sample.max() + 1)
        model = 1 - zeta(fit.gamma, support + 1) / zeta(fit.gamma, fit.xmin)
        empirical = np.searchsorted(np.sort(sample[sample >= fit.xmin]), support, side="right") / fit.size
        self.assertAlmostEqual(fit.ks, np.max(abs(empirical - model)))

    def test_bootstrap_refits_synthetic_samples_reproducibly(self):
        sample = np.random.default_rng(29).zipf(2.6, 700)
        fit = fit_tail(sample, 50)
        self.assertEqual(bootstrap_p(sample, fit, 50, 3, 524), bootstrap_p(sample, fit, 50, 3, 524))

    def test_original_plot_and_additional_plot_with_fitted_tails(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            write_example_edge_lists(directory)
            argv = ["degree_distribution.py", "--edge-dir", temp, "--output-dir", temp,
                    "--min-tail", "2"]
            with (patch.object(sys, "argv", argv),
                  patch.object(degree_distribution, "bootstrap_p", side_effect=[0.004, 0.64]),
                  patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as saved,
                  redirect_stdout(StringIO())):
                degree_distribution.main()
            figures = {Path(call.args[1]).name: call.args[0] for call in saved.call_args_list}
            baseline = figures["degree_distribution.png"]
            baseline_axis, = baseline.axes
            graph = figures["degree_distribution_with_power_law_fits.png"]
            axis, = graph.axes
            measured = baseline_axis.lines
            self.assertEqual([line.get_label() for line in measured],
                             ["Threshold 5", "Threshold 10", "Threshold 20"])
            self.assertTrue(all(line.get_linestyle() == "None" for line in measured))
            np.testing.assert_array_equal(graph.get_size_inches(), baseline.get_size_inches())
            self.assertEqual(graph.dpi, baseline.dpi)
            self.assertEqual(axis.get_position().bounds, baseline_axis.get_position().bounds)
            self.assertEqual(axis.get_xlim(), baseline_axis.get_xlim())
            self.assertEqual(axis.get_ylim(), baseline_axis.get_ylim())
            for actual, expected in ((axis.xaxis, baseline_axis.xaxis),
                                     (axis.yaxis, baseline_axis.yaxis)):
                np.testing.assert_array_equal(actual.get_majorticklocs(), expected.get_majorticklocs())
                np.testing.assert_array_equal(actual.get_minorticklocs(), expected.get_minorticklocs())
            markers = [line for line in axis.lines if line.get_linestyle() == "None"]
            for observed, overlay in zip(measured, markers, strict=True):
                self.assertEqual(observed.get_label(), overlay.get_label())
                np.testing.assert_array_equal(observed.get_xdata(), overlay.get_xdata())
                np.testing.assert_array_equal(observed.get_ydata(), overlay.get_ydata())
            models = [line for line in axis.lines if line.get_linestyle() != "None"]
            self.assertEqual([line.get_linestyle() for line in models], ["--", ":"])
            self.assertEqual([line.get_label() for line in models],
                             ["Power-law fit (≥5 / ≥10)", "Power-law fit (≥20)"])
            with (directory / "power_law_tail_fits.csv").open(newline="", encoding="utf-8") as stream:
                reader = csv.DictReader(stream)
                self.assertEqual(reader.fieldnames, ["threshold", "xmin", "gamma", "power_law", "k_max", "note"])
                low, identical, high = reader
            self.assertEqual((low["threshold"], identical["threshold"], high["threshold"]), ("5", "10", "20"))
            self.assertEqual(identical, {**low, "threshold": "10"})
            for row, degrees, decision, line in [(low, [3, 2, 2, 1], "No", models[0]),
                                                 (high, [2, 1, 1], "Plausible", models[1])]:
                with self.subTest(threshold=row["threshold"]):
                    fit = fit_tail(np.array(degrees), min_tail=2)
                    self.assertEqual(int(row["xmin"]), fit.xmin)
                    self.assertEqual(int(row["k_max"]), max(degrees))
                    self.assertEqual(row["gamma"], f"{fit.gamma:.3f}")
                    self.assertEqual(row["power_law"], decision)
                    self.assertEqual(row["note"], "")
                    x = line.get_xdata()
                    self.assertEqual((x[0], x[-1]), (fit.xmin, max(degrees)))
                    model_mass = (zeta(fit.gamma, x) - zeta(fit.gamma, x + 1)) / zeta(fit.gamma, fit.xmin)
                    np.testing.assert_allclose(line.get_ydata(), (fit.size / len(degrees)) * model_mass)

    def test_csv_matches_png_cells_and_note_for_reviewed_and_unreviewed_networks(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            write_example_edge_lists(directory)
            # Thresholds 5 and 10 have the same reviewed edge list. Threshold 20 is unreviewed.
            digest = degree_distribution.sha256(directory / "edges_th5.txt")
            (directory / "build_summary.json").write_text(
                json.dumps({"networks": {"5": {"sha256": digest}}}), encoding="utf-8")
            argv = ["degree_distribution.py", "--output-dir", temp, "--min-tail", "2"]
            with (patch.object(sys, "argv", argv), patch.object(degree_distribution, "EDGE_DIR", directory),
                  patch.object(degree_distribution, "bootstrap_p", return_value=0.004),
                  patch.object(Figure, "savefig", autospec=True, side_effect=Figure.savefig) as saved,
                  redirect_stdout(StringIO())):
                degree_distribution.main()
            with (directory / "power_law_tail_fits.csv").open(newline="", encoding="utf-8") as stream:
                records = list(csv.DictReader(stream))
            self.assertEqual([r["power_law"] for r in records], ["Partially", "Partially", "No"])
            figure = next(call.args[0] for call in saved.call_args_list
                          if Path(call.args[1]).name == "power_law_tail_fits.png")
            cells = figure.axes[0].tables[0]
            note = figure.texts[-1].get_text()
            self.assertEqual(note, "Partially means the log–log plot is roughly straight over part of the degree range.")
            for col, row in enumerate(records, start=1):
                expected = [f"≥ {row['threshold']} synapses", row["xmin"], f"{int(row['k_max']):,}",
                            row["gamma"], row["power_law"]]
                self.assertEqual([cells[i, col].get_text().get_text() for i in range(len(expected))], expected)
                self.assertEqual(row["note"], note)
