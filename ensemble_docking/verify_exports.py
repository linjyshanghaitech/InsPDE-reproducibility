"""Optional audit for holders of the original IDH1 analysis CSV exports."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from .check_tables import check_pdf
from .pocket8 import ARMS, COMPOUNDS, MODELS
from .replay import replay

ROOT = Path(__file__).resolve().parent


def require(condition, label):
    if not condition:
        raise ValueError(f"Source mismatch: {label}")


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def audit(directory, supplement=None):
    hashes = json.loads((ROOT.parent / "docs/sources.json").read_text())["analysis_sources"]
    for name, digest in hashes.items():
        require(hashlib.sha256((directory / name).read_bytes()).hexdigest() == digest, name)

    original = rows(directory / "all43_cluster_assignments.csv")
    published = rows(ROOT / "template_selection.csv")
    fields = ["original_rank", "frameid", "kmeans_cluster", "kmeans_cluster_size",
              "selected", "selected_template"]
    original.sort(key=lambda row: int(row["original_rank"]))
    require([[r[k] for k in fields] for r in original] == [list(r.values()) for r in published],
            "template_selection.csv")
    kept = {r["original_batch"] for r in published if r["retained"] == "True"}
    ligands = COMPOUNDS
    batches = rows(directory / "all_batch_selection_audit.csv")
    tasks = {r["task"]: r for r in batches}
    require(len(tasks) == len(batches) == 3600, "paired batch count")
    counts = defaultdict(list)
    for r in batches:
        require(r["rank"] in kept and r["compound"] in ligands, r["task"])
        counts[MODELS[r["model"]], ARMS[r["arm"]]].append(r)
    for r in rows(ROOT / "batch_summary.csv"):
        group = counts[r["method"], r["condition"]]
        require({(v["compound"], v["rank"]) for v in group}
                == {(name, rank) for name in ligands for rank in kept}, "batch coverage")
        raw = [int(v["raw_candidates"]) for v in group]
        selected = [int(v["selected_count"]) for v in group]
        values = [len(group), min(raw), max(raw), sum(n > 5 for n in raw),
                  min(selected), max(selected), sum(selected)]
        require(values == list(map(int, list(r.values())[2:])), "batch_summary.csv")

    replay(directory / "assignments.csv", directory / "sidechain")
    if supplement:
        check_pdf(supplement)
        print("Verified Tables S6, S7 and S9.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--supplement", type=Path)
    args = parser.parse_args()
    audit(args.directory, args.supplement)
    print("Verified source hashes, template choices, batch counts, cluster winners, "
          "recovery and correlations.")
