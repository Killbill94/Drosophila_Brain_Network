# CSE524 Drosophila Brain Network

## Run on Windows

From the repository root in PowerShell, create the Python 3.12 environment, install the dependencies and run the tests.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -v
```

The edge lists for ≥5, ≥10 and ≥20 synapses are in `question_d/edge_lists/`. To rebuild and verify them, first place the original `connections_princeton.csv.gz` and `coordinates.csv.gz` in `data/raw/`.

```powershell
.\.venv\Scripts\python.exe -m question_d.build_reciprocal_edge_lists
.\.venv\Scripts\python.exe -m question_d.verify_reciprocal_edge_lists
```

Questions (e)–(i) use the saved edge lists. Question (i) also requires `data/raw/coordinates.csv.gz`.

```powershell
.\.venv\Scripts\python.exe -m question_e.calculate_network_statistics
.\.venv\Scripts\python.exe render_result_tables.py  # PNG tables for (d) and (e)
.\.venv\Scripts\python.exe -m question_f.degree_distribution
.\.venv\Scripts\python.exe -m question_g.path_lengths
.\.venv\Scripts\python.exe -m question_h.neighbor_degrees
.\.venv\Scripts\python.exe -m question_i.spatial_connectivity
```

## Results

| Folder | Results |
|---|---|
| [question_d](question_d/) | [Three edge lists](question_d/edge_lists/) · [Network construction summary](question_d/edge_lists/build_summary.png) |
| [question_e](question_e/) | [Node count, mean degree and average local clustering](question_e/network_statistics_by_threshold.png) · [CSV](question_e/network_statistics_by_threshold.csv) |
| [question_f](question_f/) | [Degree distributions](question_f/degree_distribution.png) · [Graph with fitted power laws](question_f/degree_distribution_with_power_law_fits.png) · [Power-law results table](question_f/power_law_tail_fits.png) |
| [question_g](question_g/) | [Average distance, diameter and small-world behaviour](question_g/shortest_path_statistics.png) |
| [question_h](question_h/) | [Average degree of nearest neighbors](question_h/neighbor_degree_by_degree.png) · [Assortativity](question_h/degree_assortativity.png) |
| [question_i](question_i/) | [Connection probability by physical distance](question_i/connection_probability_by_distance.png) |
