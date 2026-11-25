# Question (h) · Degree correlations

All three networks are **weakly disassortative overall**. Low-degree neurons often connect to much higher-degree neurons. The curves fall sharply at low degrees, fluctuate at intermediate degrees and reach very low neighbor degrees for the largest hubs.

![Mean neighbor degree versus neuron degree, on log–log axes, for each of the three networks.](neighbor_degree_by_degree.png)

| Minimum synapses | Mean neighbor degree at k = 1 | Mean neighbor degree at k = 10 | Mean neighbor degree of the largest hub | Edge-end Pearson r |
|---:|---:|---:|---:|---:|
| 5 | 574.54 | 62.09 | 2.74 | −0.0545 |
| 10 | 574.54 | 62.09 | 2.74 | −0.0545 |
| 20 | 712.07 | 38.30 | 1.65 | −0.0642 |

**Comparison.** Thresholds 5 and 10 have the same curve. At threshold 20, degree-one neurons have higher-degree neighbors on average, while the largest hub's neighbors average only 1.65 connections. The slightly more negative Pearson coefficient agrees with stronger overall mixing between unlike degrees. The coefficients are close to zero and the individual degree classes vary considerably.

**Calculation.** For a neuron $v$ of degree $k_v$, its mean neighbor degree is $\sum_{u\in N(v)} k_u/k_v$. Average this value equally across all neurons of each degree $k$, from 1 to the observed maximum. Classes without neurons have no defined mean. As a check, correlate the degrees at the two ends of retained edges, giving each edge both orientations with equal weight.

[Values for every observed degree](neighbor_degree_by_degree.csv) · [Assortativity coefficients](degree_assortativity.csv) · [PNG results table](degree_assortativity.png) · [Analysis code](neighbor_degrees.py)
