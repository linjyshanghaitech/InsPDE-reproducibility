"""Optional audit for holders of the original IDH1 analysis CSV exports."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

from .check_tables import METHODS, LIGANDS, check_pdf, negative_mean, summarize

ROOT = Path(__file__).resolve().parent
MODELS = dict(zip(("glide", "physdock1", "boltz2", "af3", "bioemu2"), METHODS))
ARMS = {"static": "Static", "ensemble": "InsPDE"}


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

    def analysis(suffix):
        name, = [f for f in hashes if f.endswith(suffix + "_20261207.csv")]
        return [r for r in rows(directory / name) if r["dataset"] == "IDH1"]

    original = rows(directory / "all43_cluster_assignments.csv")
    published = rows(ROOT / "template_selection.csv")
    fields = ["original_rank", "frameid", "kmeans_cluster", "kmeans_cluster_size",
              "selected", "selected_template"]
    original.sort(key=lambda row: int(row["original_rank"]))
    require([[r[k] for k in fields] for r in original] == [list(r.values()) for r in published],
            "template_selection.csv")
    kept = {r["original_batch"] for r in published if r["retained"] == "True"}
    ligands = {name.replace("-", "_").replace(" ", "_"): name for name in LIGANDS}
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

    def key(r):
        return r["model"], r["compound"], r["arm"]

    winners = defaultdict(list)
    for r in analysis("_winners"):
        require(key(tasks[r["inference_task"]]) == key(r), r["inference_task"])
        require(r["PB_valid"] == r["batch_KMeans5_selected"] == "True", r["key"])
        winners[key(r)].append(r)
    points = defaultdict(list)
    top5_hits = defaultdict(int)
    source_rows = {}
    for r in analysis("_paired_points"):
        group = winners.pop(key(r))
        require(len(group) == len({w["cluster"] for w in group})
                == min(10, int(r["eligible_poses"])), key(r))
        scores = sorted(float(w["GlideScore"]) for w in group)
        top = [w for w in group if w["selected_for_mean"] == "True"]
        require(sorted(float(w["GlideScore"]) for w in top) == scores[:5], key(r))
        # The export's success field considers ALL cluster winners. S9 only
        # considers winners selected for the mean (up to five per condition).
        require((min(float(w["PAL_RMSD_A"]) for w in group) < 2) == (r["success"] == "True"),
                key(r))
        recovered = min(float(w["PAL_RMSD_A"]) for w in top) < 2
        top5_hits[r["model"], r["arm"]] += int(recovered)
        outcome = negative_mean(scores)
        require(math.isclose(outcome, float(r["negative_mean_GlideScore"]), abs_tol=1e-10), key(r))
        label = MODELS[r["model"]], ligands[r["compound"]], ARMS[r["arm"]]
        source_rows[label] = int(r["eligible_poses"]), outcome, recovered, float(r["pActivity"])
        points[r["model"], r["arm"]].append((outcome, float(r["pActivity"])))
    require(not winners and len(points) == 10, "ligand panel")
    for r in analysis("_correlations"):
        panel = points.pop((r["model"], r["arm"]))
        require(len(panel) == 9, "ligand count")
        values = summarize(*zip(*panel))
        for field, value in zip(("Pearson_r", "Spearman_rho"), values):
            require(math.isclose(value, float(r[field]), abs_tol=1e-10), field)
    require(not points, "correlation coverage")
    require(len(source_rows) == 90, "unique ligand/method/condition combinations")
    if supplement:
        check_pdf(supplement, source_rows=source_rows)
        print("Verified 90 condition rows against Tables S6/S9 and correlations against S7.")
    for model, method in MODELS.items():
        print(method, "Top5 recovery counts (Static, InsPDE)",
              top5_hits[model, "static"], top5_hits[model, "ensemble"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--supplement", type=Path)
    args = parser.parse_args()
    audit(args.directory, args.supplement)
    print("Verified source hashes, template choices, batch counts, cluster winners, "
          "recovery and correlations.")
