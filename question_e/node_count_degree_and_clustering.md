# Part (e) · Node count, average degree and average clustering

| Measure | ≥ 5 synapses | ≥ 10 synapses | ≥ 20 synapses |
|---|---:|---:|---:|
| Neurons/ Total Number of Nodes | 102,757 | 102,757 | 81,409 |
| Mean degree | 6.0354 | 6.0354 | 4.8684 |
| Average Clustering Coefficient (Mean Local Clustering) | 0.22604 | 0.22604 | 0.24075 |

**Comparison.** Thresholds 5 and 10 give identical results because every reciprocal pair in the filtered input already has at least ten synapses in total. At threshold 20, fewer neurons retain a connection and their mean degree falls from 6.0354 to 4.8684. Among neurons with at least two neighbors, the average clustering coefficient rises from 0.22604 to 0.24075.

**Calculation.** We count each distinct neuron ID in the corresponding part (d) edge list once, across all connected components. The mean degree is $2L/N$, where $L$ is the number of undirected edges and $N$ is the total number of nodes. For each neuron with $k\geq 2$ neighbors, we divide the number of connected pairs of its neighbors by the $k(k-1)/2$ possible pairs. The average clustering coefficient is the arithmetic mean of these fractions, including zeros.

[View the PNG table](network_statistics_by_threshold.png) or [the full-precision results](network_statistics_by_threshold.csv).
