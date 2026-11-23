# Question (d) · Construct the three undirected networks

| Minimum combined synapses | Undirected edges | Distinct neuron IDs in the file | Edge list |
|---:|---:|---:|---|
| 5 | 310,090 | 102,757 | [edges_th5.txt](edge_lists/edges_th5.txt) |
| 10 | 310,090 | 102,757 | [edges_th10.txt](edge_lists/edges_th10.txt) |
| 20 | 198,167 | 81,409 | [edges_th20.txt](edge_lists/edges_th20.txt) |

**Construction.** We read the 5,342,446 connection rows from the original filtered FlyWire download and retained the exact integer neuron IDs. For each ordered pair, we summed the synapse counts across every neuropil. We then kept each pair of distinct neurons for which both A→B and B→A occurred. We added the two directional totals and applied each cutoff independently. Each qualifying pair appears on one line as two space-separated IDs, with the smaller ID first.

**Why the first two edge lists coincide.** The 3,732,460 distinct directed pairs in this filtered input each have at least five synapses. Every reciprocal pair therefore has at least ten across both directions. The lists for thresholds 5 and 10 have identical contents. At threshold 20, 198,167 reciprocal pairs remain.

**Checks.** The assignment example gives directional totals of 7 and 1, for a combined weight of 8. The test retains that pair at threshold 5 only. Other tests exercise one-way connections, exact cutoff values, repeated neuropil rows and adjacent 18-digit neuron IDs. An independent sparse-matrix calculation from the original connection rows reproduced all three output files byte for byte.

The builder records input checksums, directed-pair counts, edge counts and output checksums in [build_summary.json](edge_lists/build_summary.json).

[View the edge-list summary as a PNG table](edge_lists/build_summary.png).
