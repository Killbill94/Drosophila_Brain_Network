# Question (g) · Average distance, diameter and small-world behaviour

Each full network is disconnected. Its mean over **all** unordered pairs and its diameter are infinite when unreachable pairs have infinite distance. The largest connected component in each network shows **small-world behaviour**. The finite results below count one hop per retained edge.

| Minimum synapses | Components | Largest component | Mean hops in largest component | Its diameter | Mean hops over all reachable pairs | Maximum finite distance |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1,621 | 98,583 neurons | 6.895024 | 36 | 6.895017 | 36 |
| 10 | 1,621 | 98,583 neurons | 6.895024 | 36 | 6.895017 | 36 |
| 20 | 1,846 | 75,849 neurons | 7.615216 | 37 | 7.615189 | 37 |

**Comparison.** The largest component covers 95.94% of the neurons at thresholds 5 and 10, and 93.17% at threshold 20. Removing weaker reciprocal connections increases the average trip by 0.72 hops and the longest finite trip by one hop. The near equality of the two finite means reflects how many reachable pairs lie inside the largest component.

**Classification.** For the largest components, the random-graph distance benchmark $\ln N/\ln\langle k\rangle$ is 6.28 hops at thresholds 5 and 10 and 6.89 at threshold 20. The measured averages are about 10% above these benchmarks. Part (e) also found substantial local clustering across the networks (0.2260 and 0.2408), while equally dense random graphs have expected clustering of about 0.00006. Short paths at this scale together with high clustering support a small-world interpretation. Ultra-small worlds have a characteristic $\ln\ln N$ growth law. The two distinct thresholded graphs change both size and connectivity, so they cannot establish that scaling. [Network Science, chapter 4](https://networksciencebook.com/chapter/4)

**Calculation.** Run exact, unweighted shortest paths inside every component. In large components, each breadth-first expansion tracks up to 64 sources at once. For the all-reachable mean, sum the within-component distances and divide by the total count of reachable pairs. This weights a component of size $s$ by $s(s-1)/2$. The reported diameter is the greatest observed shortest path in the stated population.

[Full-precision path statistics](shortest_path_statistics.csv) · [PNG results table](shortest_path_statistics.png) · [Analysis code](path_lengths.py)
