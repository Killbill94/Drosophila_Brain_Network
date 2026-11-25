# Question (i) · Connection probability by physical distance

**Connection probability falls with physical distance at every threshold.** Within 1 µm, 5.091% of pairs are connected at thresholds 5 and 10, compared with 2.139% at threshold 20. At 100.00–121.15 µm, the respective probabilities are 0.00965% and 0.01072%. Across all three networks there are no retained edges in either of the two bins above 562.34 µm.

![Probability of a reciprocal connection versus three-dimensional distance at all three thresholds, using common logarithmic bins.](connection_probability_by_distance.png)

| Physical distance | Threshold 5 | Threshold 10 | Threshold 20 |
|---|---:|---:|---:|
| 0–1 µm | 5.091% | 5.091% | 2.139% |
| 10.00–12.12 µm | 0.2713% | 0.2713% | 0.2031% |
| 100.00–121.15 µm | 0.00965% | 0.00965% | 0.01072% |
| 562.34–818.54 µm (two bins) | 0% | 0% | 0% |

**Counting pairs.** Use the neurons occurring in each part (d) network, across all components. All 102,757 endpoints at thresholds 5 and 10 and all 81,409 at threshold 20 have coordinate records. Treat each distinct marked position for a neuron once and take their arithmetic centroid to give each neuron one 3D position. The supplied coordinate file contains marks without a soma label. Convert nanometres to micrometres before calculating Euclidean distance.

Use a shared 0–1 µm first bin and then 12 logarithmic bins per decade, ending at the largest measured pair distance, 818.54 µm. An upper edge belongs to its bin. In each bin, divide the number of connected unordered pairs by **all** distinct unordered neuron pairs in that network and bin. Include pairs in different components and distinct neurons at the same position. Self-pairs are excluded. The denominators sum to 5,279,449,146 pairs for each lower threshold and 3,313,671,936 for threshold 20. The corresponding numerators sum to 310,090 and 198,167 edges. The plot shows probability as a fraction. Zero probabilities are retained in the data table.

**Comparison.** Thresholds 5 and 10 coincide. The threshold-20 curve is lower at short distances and is slightly higher in several middle-distance bins. Every threshold-20 edge also occurs at threshold 5. The crossover is possible because fewer neurons, and therefore fewer candidate pairs, remain in the threshold-20 denominator.

**Comparison with Figure 1(g–i).** Zhang and colleagues find decreasing connection probability and report fitted spatial exponents α of 0.75 for the larva, 0.85 for the adult hemibrain and 0.70 for the adult whole brain. Panel (i) is the closest biological comparison. Our curves agree with the direction of the effect, but their slope steepens at longer distances. These results give qualitative agreement only. The paper uses directed connectivity and soma positions, while this analysis uses thresholded reciprocal connectivity and centroids of marked positions. [Zhang et al., *Physical Review Letters* 133, 138401 (2024), Figure 1](https://doi.org/10.1103/PhysRevLett.133.138401)

[Connected and possible pairs in every bin](connection_probability_by_distance.csv) · [Analysis code](spatial_connectivity.py)
