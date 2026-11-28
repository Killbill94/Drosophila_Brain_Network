# Question (g) · Average distance, diameter and small-world behaviour

The average distance $\langle d\rangle$ is the average number of links in a shortest path between two neurons, taken over all pairs in the same connected component. All three networks are disconnected, so their diameters over all neuron pairs are infinite. The finite diameters below refer to the giant connected component (GCC) of each network.

| Measure | ≥ 5 synapses | ≥ 10 synapses | ≥ 20 synapses |
|---|---:|---:|---:|
| Average distance $\langle d\rangle$ between connected neuron pairs | 6.895017 | 6.895017 | 7.615189 |
| Diameter $d_{\max}$ of the GCC | 36 | 36 | 37 |
| Classification of the GCC | Small-world | Small-world | Small-world |

For each GCC, the measured average distance differs by less than one link from the small-world estimate $\ln N/\ln\langle k\rangle$, which gives 6.28, 6.28 and 6.89 links using each component’s number of neurons and average degree. Thresholds 5 and 10 give identical networks, so the two distinct network sizes cannot establish the $\ln\ln N$ growth characteristic of an ultra-small world.

[Full-precision results](shortest_path_statistics.csv) · [PNG results table](shortest_path_statistics.png)
