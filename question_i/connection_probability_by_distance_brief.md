# Question (i) · Connection probability by physical distance

**Nearby neurons are more likely to be connected in all three networks.** We measured the straight-line distance between neurons using their marked coordinates. For a neuron with multiple distinct marked positions, we used their average as its position. We used the same 36 distance bins for all three networks, starting with 0–1 µm and continuing in logarithmic intervals up to the maximum distance of 818.54 µm.

Within each network, we counted each pair of distinct neurons once. For a distance bin $B$, the percentage of pairs that are connected is

$$
100\,P(\text{connected}\mid d\in B)
= 100\,\frac{\text{connected neuron pairs in }B}{\text{all neuron pairs in }B\text{ from that network}}.
$$

For example, at ≥5 synapses, 1,941 of the 38,126 pairs within 1 µm are connected, giving **5.091%**.

![Single log–log plot of connection probability against physical distance. The circles for ≥5 synapses and crosses for ≥10 overlap. Triangles show ≥20 synapses.](connection_probability_by_distance.png)

### Do the results agree with Fig. 1(g–i)?

**Yes, qualitatively.** All three panels show that connection probability decreases as physical distance increases. Panel (i) is the closest comparison because it shows the adult whole brain. The paper reports a power-law exponent of 0.70 over the fitted range in that panel. Our curves steepen at longer distances. The paper measures distances between cell bodies and counts directed connections, while part (d) requires a connection in both directions and we use marked neuron positions. These differences limit a numerical comparison. [Zhang et al., Fig. 1(g–i)](https://doi.org/10.1103/PhysRevLett.133.138401)

### How do the three networks compare?

| Physical distance | ≥5 synapses | ≥10 synapses | ≥20 synapses |
|---|---:|---:|---:|
| 0–1 µm | 5.091% | 5.091% | 2.139% |
| 10.00–12.12 µm | 0.2713% | 0.2713% | 0.2031% |
| 100.00–121.15 µm | 0.00965% | 0.00965% | 0.01072% |
| 562.34–818.54 µm (two bins) | 0% | 0% | 0% |

The ≥5 and ≥10 curves coincide exactly because their part (d) edge lists are identical. At ≥20 synapses the percentage is lower at short distances. It is slightly higher in several intermediate bins, including 100.00–121.15 µm, where the number of possible pairs falls proportionately more than the number of connected pairs. The last two bins contain neuron pairs but no connections at any threshold, so their 0% values appear in the table and CSV. The logarithmic axis shows positive values only.

[Pair counts, probabilities and percentages for all 36 bins](connection_probability_by_distance.csv) · [Analysis code](spatial_connectivity.py)
