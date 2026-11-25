# Question (f) · Degree distributions and power laws

Most neurons have few neighbors, and a few have thousands. All three degree distributions have a region that looks approximately straight on log–log axes. A goodness-of-fit test rejects a single discrete power law for the fitted tail of each network.

![Degree probabilities at all three thresholds. Open circles and crosses coincide for thresholds 5 and 10.](degree_distribution.png)

| Minimum synapses | Degree-one neurons | Maximum degree | Fitted range starts at | Tail neurons | Fitted γ | Bootstrap p |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 25.68% | 4,448 | 16 | 5,862 | 2.441 | 0.004 |
| 10 | 25.68% | 4,448 | 16 | 5,862 | 2.441 | 0.004 |
| 20 | 38.25% | 3,479 | 7 | 13,228 | 2.480 | 0.004 |

**Calculation.** For each observed integer degree $k$, divide the number of neurons with that degree by the number of endpoints in that threshold's edge list. These probabilities sum to one. The open circles (5) and crosses (10) coincide because their edge lists are identical. At threshold 20, a larger share of surviving neurons has only one neighbor and the largest hub has 969 fewer neighbors.

**Power-law check.** Fit $P(k\mid k\geq k_{\min})=k^{-\gamma}/\zeta(\gamma,k_{\min})$ by discrete maximum likelihood. Among observed cutoffs leaving at least 100 neurons and two distinct degrees, select the cutoff minimizing the Kolmogorov–Smirnov distance. The distances are 0.02097 at thresholds 5 and 10 and 0.02280 at threshold 20. Generate 249 semiparametric bootstrap samples with seed 524, resampling the empirical body and drawing a discrete power-law tail. Refit the cutoff and exponent in each sample. None gives a KS distance as large as observed, so the plus-one p-value is $1/250=0.004$ for each fit. The exponents describe the slopes of the fitted models. The data do not support classifying these degree tails as pure power laws. [Fitting method, Clauset, Shalizi and Newman (2009)](https://doi.org/10.1137/070710111)

[Degree probabilities](degree_distribution.csv) · [Tail-fit statistics](power_law_tail_fits.csv) · [PNG results table](power_law_tail_fits.png) · [Analysis code](degree_distribution.py)
