# CSE524 Drosophila Brain Network

## Find the results

| Folder | Status | Results |
|---|---|---|
| `question_d/` | Complete | [Reciprocal network summary](question_d/edge_lists/build_summary.png) · [Three edge lists](question_d/edge_lists/) |
| `question_e/` | Complete | [Node count, mean degree and average local clustering](question_e/network_statistics_by_threshold.png) |
| `question_f/` | Complete | [Degree distributions](question_f/degree_distribution.png) · [Graph with fitted power laws](question_f/degree_distribution_with_power_law_fits.png) · [Power-law results table](question_f/power_law_tail_fits.png) |
| `question_g/` | Complete | [Average distance, diameter and small-world behaviour](question_g/shortest_path_statistics.png) |
| `question_h/` | Complete | [Average degree of nearest neighbors](question_h/neighbor_degree_by_degree.png) · [Assortativity](question_h/degree_assortativity.png) |
| `question_i/` | Complete | [Connection probability by physical distance](question_i/connection_probability_by_distance.png) |

Each graded question has its own folder for its code, tests, figures and results. Name files for the calculation or finding they contain. Commit each completed answer separately. Later questions read the edge lists produced by question (d) from `question_d/edge_lists/`.

Report only the results requested for each question in the final PDF, tables and figures. Save a readable PNG beside each result table, using the same filename stem as its data file.

## Shared inputs

Keep the original `connections_princeton.csv.gz` and `coordinates.csv.gz` in `data/raw/`. The complete working ZIP includes both. Git tracks the question folders, including the three edge lists and the full-precision statistics table. A fresh Git checkout needs the two original archives in `data/raw/` to rebuild question (d).

Follow the original `Network_Science - Assignment_2_2026.pdf` for every subquestion. Pages 18–19 of `524 network science notes.pdf` clarify the professor’s methods. Read *Network statistics of the whole-brain connectome of Drosophila* for background. Question (i) asks for a comparison to *Geometric Scaling Law in Real Neuronal Networks*.

## Run on Windows in VS Code

Open the project folder containing this README. From its PowerShell terminal, create the environment, install the dependencies, and run the tests.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -v
```

Rebuild the three edge lists from the original downloads, independently verify them, and reproduce the statistics table.

```powershell
.\.venv\Scripts\python.exe question_d\build_reciprocal_edge_lists.py
.\.venv\Scripts\python.exe question_d\verify_reciprocal_edge_lists.py
.\.venv\Scripts\python.exe question_e\calculate_network_statistics.py
```

Question (d) writes to `question_d/edge_lists/`. Question (e) reads those files and writes [network_statistics_by_threshold.csv](question_e/network_statistics_by_threshold.csv). Each script also accepts `--help` for custom input and output locations.

To refresh the question (d) and (e) PNG tables from the saved JSON and CSV, run `.\.venv\Scripts\python.exe render_result_tables.py`.

From the same project root, reproduce questions (f) through (i). Each command writes the full-precision results and requested figures or tables into its question folder.

```powershell
.\.venv\Scripts\python.exe -m question_f.degree_distribution
.\.venv\Scripts\python.exe -m question_g.path_lengths
.\.venv\Scripts\python.exe -m question_h.neighbor_degrees
.\.venv\Scripts\python.exe -m question_i.spatial_connectivity
```

Questions (f), (g) and (h) use the part (d) edge lists. Question (i) also uses `data/raw/coordinates.csv.gz`. The calculations can reuse a result when two input edge lists have the same SHA-256 digest. All three thresholds appear in the output. The plotted crosses and open circles coincide for thresholds 5 and 10 in the supplied dataset.

## Final submission

The assignment requires one ZIP containing the three edge-list files, all the code used for the analysis, and a PDF report with justified answers, figures, and both team members’ names.
