# CSE524 Drosophila Brain Network

## Parts (d) and (e)

The three part (d) edge lists have been verified against the original FlyWire connections. Part (e) compares node count, mean degree and average local clustering for those edge lists. The official brief is `Network_Science - Assignment_2_2026.pdf`. Pages 18–19 of `524 network science notes.pdf` give the professor’s classroom explanations.

| Minimum combined synapses | Edge-list file | Undirected edges | Distinct neurons appearing in the file |
|---:|---|---:|---:|
| 5 | `outputs/edges_th5.txt` | 310,090 | 102,757 |
| 10 | `outputs/edges_th10.txt` | 310,090 | 102,757 |
| 20 | `outputs/edges_th20.txt` | 198,167 | 81,409 |

The neuron counts above include every ID that appears at least once in that edge list. Each line contains two exact integer neuron IDs separated by one space. The smaller ID comes first. The files have no header or weights.

## Run on Windows in VS Code

1. Extract the full ZIP. In VS Code, use **File → Open Folder** and select the extracted `Drosophila_Brain_Network` folder that contains this README.
2. Open a PowerShell terminal in that folder. These commands use the Python 3.12 launcher and install the versions used for the verified run.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

3. Run the professor’s worked example and the threshold-boundary checks.

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

4. Rebuild and verify all three edge lists. Both programs use the included inputs in `data/raw`. The builder writes to `outputs`. Each program also accepts `--data-dir` and `--output-dir`.

```powershell
.\.venv\Scripts\python.exe build_networks.py
.\.venv\Scripts\python.exe verify_networks.py
```

5. Reproduce the statistics for all three thresholds. The program writes the full-precision results to `results/part_e.csv`. The method, table and comparison for the report are in [Part (e)](report/part_e.md).

```powershell
.\.venv\Scripts\python.exe network_statistics.py
```

## How part (d) is computed

1. Check both original compressed files against their recorded SHA-256 checksums. Read neuron IDs as 64-bit integers so adjacent 18-digit IDs remain distinct.
2. Group the connection rows by ordered pair `(pre_root_id, post_root_id)`. Sum `syn_count` across every neuropil where that direction occurs.
3. Keep a pair of distinct neurons only if both directions exist. Sum the two directional totals. Apply the three inclusive cutoffs of 5, 10, and 20 independently.
4. Export each undirected pair once. Record the input counts, output counts, and file checksums in `outputs/build_summary.json`.

The example in the assignment has A→B counts of 3 and 4 in two regions, and a B→A count of 1. Its total is 8, so only the threshold-5 file contains that pair. The automated tests also cover a strong one-way pair, a self-connection, adjacent 18-digit IDs, and weights exactly on each cutoff.

The supplied filtered dataset has **5,342,446 rows** and **3,732,460 distinct directed pairs** after grouping. Its minimum directed total is 5. Every reciprocal pair therefore has at least 10 synapses across both directions. This explains the identical threshold-5 and threshold-10 outputs. The code retains the two independently generated files required by the assignment.

For a second check, `verify_networks.py` builds a SciPy sparse matrix directly from the raw connection rows. It identifies reciprocal entries from the matrix and reconstructs the expected bytes for each threshold. All three files matched byte for byte.

The coordinate archive contains **238,909 mark rows** for **139,255 distinct neuron IDs**. Of those neurons, **50,495** have more than one mark row. Coordinates are in nanometres. The edge lists depend only on connectivity. The choice of physical position for each neuron belongs to part (i).

## Remaining assignment work

| Part | Next calculation |
|---|---|
| (f) | Compute and overlay the three degree distributions on log–log axes. Assess power-law behaviour and estimate the exponent where supported. |
| (g) | Check connected components before computing mean shortest-path distance and diameter. State the node set for each distance result and justify the small-world classification. |
| (h) | Plot mean neighbor degree by node degree on log–log axes and interpret degree correlations. |
| (i) | Document the position rule for multiply marked neurons. For each distance bin, divide connected pairs by all eligible pairs in that bin. Plot the three curves together and compare with Figure 1(g–i) of *Geometric Scaling Law in Real Neuronal Networks*. |
| Submission | Put the three edge lists, all analysis code, and the justified PDF report with all plots and both team members’ names into one submission ZIP. |

Git tracks the source code, tests, report text and results table. The part (d) ZIP supplies the original archives in `data/raw` and the generated edge lists in `outputs`. These directories are excluded from Git tracking.
