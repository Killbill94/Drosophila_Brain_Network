"""Reproduce CSE524 Assignment 2, part (d), from the original FlyWire downloads."""

import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd


QUESTION_DIR = Path(__file__).resolve().parent
RAW_DATA_DIR = QUESTION_DIR.parent / "data" / "raw"
EDGE_LIST_DIR = QUESTION_DIR / "edge_lists"
CONNECTIONS = "connections_princeton.csv.gz"
COORDINATES = "coordinates.csv.gz"
THRESHOLDS = (5, 10, 20)
ORIGINAL_SHA256 = {
    CONNECTIONS: "445f996bf6c4b1803b9ba186189138a3061ff8623aa94c0abcf38af30a5bd48b",
    COORDINATES: "14337121f451f98c2576cee72c24409ada5aaf7948b7c7ca8de9040296840e05",
}


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_original(data_dir: Path, name: str) -> Path:
    path = data_dir / name
    if not path.is_file():
        raise FileNotFoundError(f"Missing {path}. Use the original FlyWire .csv.gz file.")
    digest = sha256(path)
    if digest != ORIGINAL_SHA256[name]:
        raise ValueError(f"{name} differs from the original course input (SHA-256 {digest}).")
    return path


def inspect_coordinates(path: Path) -> dict:
    marks = pd.read_csv(
        path,
        dtype={"root_id": "int64", "position": "string", "supervoxel_id": "uint64"},
    )
    valid_positions = marks["position"].str.fullmatch(
        r"\[\s*-?\d+\s+-?\d+\s+-?\d+\s*\]", na=False
    )
    if not valid_positions.all():
        raise ValueError("Expected three integer coordinates per marked position.")
    mark_counts = marks["root_id"].value_counts()
    return {
        "data_rows": len(marks),
        "distinct_neuron_ids": len(mark_counts),
        "neurons_with_multiple_mark_rows": int((mark_counts > 1).sum()),
        "position_units": "nm",
    }


def aggregate_directions(rows: pd.DataFrame) -> pd.DataFrame:
    """Sum every neuropil row for each ordered pair. Keep even weak directions."""
    return rows.groupby(
        ["pre_root_id", "post_root_id"], sort=False, as_index=False
    )["syn_count"].sum()


def reciprocal_pairs(directed: pd.DataFrame) -> pd.DataFrame:
    """Match low→high to high→low exactly once, then sum both directional weights."""
    pre = directed["pre_root_id"]
    post = directed["post_root_id"]
    forward = directed.loc[pre < post].rename(
        columns={"pre_root_id": "id_1", "post_root_id": "id_2", "syn_count": "forward_synapses"}
    )
    backward = directed.loc[pre > post].rename(
        columns={"post_root_id": "id_1", "pre_root_id": "id_2", "syn_count": "backward_synapses"}
    )
    pairs = forward.merge(backward, on=["id_1", "id_2"], how="inner", validate="one_to_one")
    pairs["total_synapses"] = pairs["forward_synapses"] + pairs["backward_synapses"]
    return pairs[["id_1", "id_2", "total_synapses"]].sort_values(
        ["id_1", "id_2"], ignore_index=True
    )


def export_edge_lists(pairs: pd.DataFrame, destination: Path) -> dict:
    summary = {}
    for threshold in THRESHOLDS:
        edges = pairs.loc[pairs["total_synapses"] >= threshold, ["id_1", "id_2"]]
        path = destination / f"edges_th{threshold}.txt"
        edges.to_csv(path, sep=" ", header=False, index=False, lineterminator="\n", encoding="ascii")
        endpoints = np.union1d(edges["id_1"], edges["id_2"])
        summary[str(threshold)] = {
            "file": path.name,
            "undirected_edges": len(edges),
            "distinct_endpoints": len(endpoints),
            "sha256": sha256(path),
        }
    return summary


def build(data_dir: Path, output_dir: Path) -> dict:
    connections_path = check_original(data_dir, CONNECTIONS)
    coordinates_path = check_original(data_dir, COORDINATES)
    coordinates_info = inspect_coordinates(coordinates_path)
    columns = ["pre_root_id", "post_root_id", "syn_count"]
    rows = pd.read_csv(connections_path, usecols=columns, dtype={name: "int64" for name in columns})
    input_rows = len(rows)
    directed = aggregate_directions(rows)
    del rows
    connections_info = {
        "data_rows": input_rows,
        "distinct_directed_pairs": len(directed),
        "self_directed_pairs": int((directed["pre_root_id"] == directed["post_root_id"]).sum()),
        "minimum_synapses_per_directed_pair": int(directed["syn_count"].min()),
    }
    pairs = reciprocal_pairs(directed)
    del directed
    output_dir.mkdir(parents=True, exist_ok=True)
    # Finish calculating and writing all outputs before replacing any previous result.
    with tempfile.TemporaryDirectory(dir=output_dir) as temp:
        staging = Path(temp)
        networks = export_edge_lists(pairs, staging)
        summary = {
            "inputs": {
                CONNECTIONS: {**connections_info, "sha256": ORIGINAL_SHA256[CONNECTIONS]},
                COORDINATES: {**coordinates_info, "sha256": ORIGINAL_SHA256[COORDINATES]},
            },
            "reciprocal_pairs_before_thresholding": len(pairs),
            "networks": networks,
        }
        summary_path = staging / "build_summary.json"
        summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
        for item in networks.values():
            (staging / item["file"]).replace(output_dir / item["file"])
        summary_path.replace(output_dir / summary_path.name)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=RAW_DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=EDGE_LIST_DIR)
    args = parser.parse_args()
    summary = build(args.data_dir, args.output_dir)
    for threshold, network in summary["networks"].items():
        print(
            f"Threshold {threshold:>2} | {network['undirected_edges']:,} edges | "
            f"{network['distinct_endpoints']:,} distinct endpoints | {network['file']}"
        )
    print(f"Full build record: {args.output_dir / 'build_summary.json'}")


if __name__ == "__main__":
    main()
