# Part (e) · Node count, average degree and average clustering

| Minimum synapses | Nodes | Undirected edges | Average degree | Nodes in clustering average | Average local clustering |
|---:|---:|---:|---:|---:|---:|
| 5 | 102,757 | 310,090 | 6.0354 | 76,374 | 0.22604 |
| 10 | 102,757 | 310,090 | 6.0354 | 76,374 | 0.22604 |
| 20 | 81,409 | 198,167 | 4.8684 | 50,268 | 0.24075 |

**Comparison.** Thresholds 5 and 10 have identical statistics. The input retains each directed connection only when it totals at least five synapses across neuropils, so every reciprocal pair already has at least ten synapses across the two directions. Raising the cutoff to 20 removes 111,923 edges and leaves 21,348 fewer neurons with a retained connection. Average degree falls from 6.0354 to 4.8684. Average local clustering rises from 0.22604 to 0.24075. Among neurons with at least two retained neighbors, the mean fraction of connected neighbor pairs rises from 22.60% to 24.08%. The set of neurons in this average changes with the threshold.

**Calculation.** Each network contains the distinct neuron IDs in its part (d) edge list, across all connected components. Each retained pair contributes one unweighted edge. With $N$ nodes and $L$ edges, the average degree is $2L/N$, including degree-1 nodes. For node $v$ with degree $k_v$ and $T_v$ incident triangles, its local clustering coefficient is $C_v=2T_v/[k_v(k_v-1)]$. The reported clustering value is the arithmetic mean of $C_v$ over all nodes with $k_v\geq 2$. A node of degree two or more with no triangle contributes zero. This excludes 26,383 degree-1 nodes at thresholds 5 and 10 and 31,141 at threshold 20.

The program computes all three rows directly from the edge lists in question (d). The full-precision results are in [network_statistics_by_threshold.csv](network_statistics_by_threshold.csv).

[View all seven measures as a PNG table](network_statistics_by_threshold.png).
