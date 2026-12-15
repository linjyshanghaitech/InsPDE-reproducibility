"""Replay the second selection from archived distance exports."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from .pocket8 import (COMPOUNDS, MODELS, ROOT, cluster, eligible, read_csv,
                      representatives, table_rows)


def replay(assignments, matrices):
    groups = defaultdict(list)
    for row in read_csv(assignments):
        if eligible(row) != (row["Pocket8"] == "True"):
            raise ValueError(f"Eligibility mismatch for {row['key']}")
        groups[row["model"], row["compound"]].append(row)
    if set(groups) != {(m, c) for m in MODELS for c in COMPOUNDS}:
        raise ValueError("Incomplete method and ligand coverage")
    reps = []
    for (model, cid), rows in groups.items():
        rows.sort(key=lambda r: r["key"])
        pal = np.load(matrices / f"{model}_{cid}.npy", allow_pickle=False)
        labels = cluster(rows, pal)
        expected = {r["key"]: int(float(r["Pocket8_cluster"])) for r in rows if eligible(r)}
        if labels != expected:
            raise ValueError(f"Check PAL order or cluster fit for {model} {cid}")
        reps.extend(representatives(rows, labels))
    expected_reps = read_csv(ROOT / "representatives.csv")
    for actual, expected in zip(sorted(reps, key=lambda r: r["key"]),
                                sorted(expected_reps, key=lambda r: r["key"]), strict=True):
        for field, value in expected.items():
            if str(actual[field]) != value:
                raise ValueError(f"Mismatch for {expected['key']} in {field}")
    if table_rows(reps) != table_rows():
        raise ValueError("Table S9 mismatch")
    print(f"Verified {len(groups)} PAL matrices and {len(reps)} representatives.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignments", type=Path)
    parser.add_argument("matrices", type=Path)
    args = parser.parse_args()
    replay(args.assignments, args.matrices)
