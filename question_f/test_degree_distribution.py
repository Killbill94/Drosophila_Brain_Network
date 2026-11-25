import unittest

import numpy as np
from scipy.special import zeta

from .degree_distribution import Tail, bootstrap_p, draw_tail, fit_tail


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
