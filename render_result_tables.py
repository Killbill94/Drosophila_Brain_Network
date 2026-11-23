"""Render the saved result tables for questions (d) and (e) as adjacent PNGs."""

import csv
import json
import tempfile
from decimal import Decimal
from pathlib import Path

from matplotlib.figure import Figure


ROOT = Path(__file__).resolve().parent


def save_table(source: Path, question: str, title: str, thresholds: list[str],
               rows: list[list[str]], note: str) -> Path:
    """Draw one column per threshold so that each measure can be compared across networks."""
    if not thresholds:
        raise ValueError(f"No thresholds in {source}")
    margin = 0.05
    table_height = 0.46 * (len(rows) + 1)
    footer_height = 0.78
    height = 1.02 + table_height + footer_height
    figure = Figure(figsize=(9.5, height), dpi=200, facecolor="white")
    figure.text(
        margin, 1 - 0.21 / height, f"CSE524   /   Drosophila brain network   /   Question {question}",
        fontsize=10, color="#24645e", va="top",
    )
    figure.text(
        margin, 1 - 0.44 / height, title, fontsize=23, weight="bold", color="#162d39", va="top",
    )

    axes = figure.add_axes((margin, footer_height / height, 1 - 2 * margin, table_height / height))
    axes.set_axis_off()
    headings = ["Measure", *[f"≥ {value} synapses" for value in thresholds]]
    table = axes.table(
        cellText=rows, colLabels=headings, cellLoc="right", colLoc="right",
        colWidths=[0.40] + [0.60 / len(thresholds)] * len(thresholds), bbox=(0, 0, 1, 1),
    )
    table.auto_set_font_size(False)
    table.set_fontsize(12)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_linewidth(1.2)
        cell.PAD = 0.07
        label = cell.get_text()
        if col == 0:
            label.set_ha("left")
        if row == 0:
            cell.set_facecolor("#225a56")
            label.set_color("white")
            label.set_weight("bold")
        else:
            cell.set_facecolor("#edf3f2" if row % 2 else "#f7f9f8")
            label.set_color("#162d39")

    figure.text(margin, 0.52 / height, note, fontsize=10.2, color="#283d46", va="center")
    figure.text(margin, 0.25 / height, f"Data from {source.name}", fontsize=9, color="#4b626b", va="center")
    output = source.with_suffix(".png")
    with tempfile.TemporaryDirectory(dir=source.parent) as folder:
        staged = Path(folder) / output.name
        figure.savefig(staged)
        staged.replace(output)
    return output


def render_edge_list_summary(source: Path) -> Path:
    networks = json.loads(source.read_text(encoding="utf-8"))["networks"]
    thresholds = sorted(networks, key=int)
    records = [networks[threshold] for threshold in thresholds]
    rows = [
        ["Undirected edges", *[f"{record['undirected_edges']:,}" for record in records]],
        ["Neurons with a retained edge", *[f"{record['distinct_endpoints']:,}" for record in records]],
        ["Edge-list file", *[record["file"] for record in records]],
    ]
    return save_table(
        source, "D", "Reciprocal edge lists by synapse threshold", thresholds, rows,
        "Each threshold uses the sum of synapses in both directions across all neuropils.",
    )


def render_network_statistics(source: Path) -> Path:
    with source.open(newline="", encoding="utf-8") as stream:
        records = sorted(csv.DictReader(stream), key=lambda record: int(record["threshold"]))
    thresholds = [record["threshold"] for record in records]
    measures = [
        ("nodes", "Neurons", ",.0f"),
        ("undirected_edges", "Undirected edges", ",.0f"),
        ("mean_degree", "Mean degree", ".4f"),
        ("mean_local_clustering", "Mean local clustering", ".5f"),
        ("degree_one_nodes", "Neurons of degree 1", ",.0f"),
        ("clustering_nodes", "Neurons in clustering average", ",.0f"),
        ("triangles", "Triangles", ",.0f"),
    ]
    rows = []
    for key, label, format_spec in measures:
        values = [format(Decimal(record[key]), format_spec) if record[key] else "—"
                  for record in records]
        rows.append([label, *values])
    return save_table(
        source, "E", "Network statistics by synapse threshold", thresholds, rows,
        "Mean degree includes all nodes. Mean local clustering includes nodes with at least two neighbors.",
    )


if __name__ == "__main__":
    print(render_edge_list_summary(ROOT / "question_d" / "edge_lists" / "build_summary.json"))
    print(render_network_statistics(ROOT / "question_e" / "network_statistics_by_threshold.csv"))
