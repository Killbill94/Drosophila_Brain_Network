# Question (f) · Degree distribution and power laws

The degree of a neuron, $k$, is the number of its neighbors. For each network from part (d), the degree distribution $P(k)$ is the number of neurons of degree $k$ divided by the total number of neurons in that network. The plot shows all three distributions on the same log–log scale.

![Degree distribution on a log–log scale. Circles and crosses overlap for thresholds 5 and 10. Triangles show threshold 20.](degree_distribution.png)

**Do we observe a power law?** Part of each degree distribution looks approximately straight on the log–log plot. Each fit uses all neurons with degree at or above the first degree shown in the table. None of the three networks supports a single power law over its fitted range.

![Power-law fits for synapse thresholds 5, 10, and 20. The first fitted degrees are 16, 16, and 7. The maximum degrees are 4,448, 4,448, and 3,479. The fitted exponents are 2.441, 2.441, and 2.480. No clear power law is observed over the fitted degree range in any of the three networks.](power_law_tail_fits.png)

**Comparison.** Thresholds 5 and 10 have identical edge lists, so their degree distributions overlap exactly and their fitted exponents are equal. Threshold 20 gives a slightly higher fitted exponent over a range that starts at a lower degree. The fraction of neurons with just one neighbor increases from 25.68% to 38.25%, and the maximum degree decreases from 4,448 to 3,479.

[Degree distribution values](degree_distribution.csv) · [Power-law results](power_law_tail_fits.csv)
