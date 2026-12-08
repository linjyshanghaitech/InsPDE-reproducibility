#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
"""Metric-only production sampling; no trajectory preprocessing or extraction."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.stats import gaussian_kde
from .energy_sampler import sample as adaptive_sample

def pseudo_energy(rg, rmsd):
    """Legacy regular-data density formula; degenerate KDE uses explicit histogram fallback.

    min-max normalization cancels any positive k*T factor; the released score
    has no physical energy unit. No truncated-array remapping is permitted.
    """
    rg, rmsd = np.asarray(rg, float), np.asarray(rmsd, float)
    if len(rg) != len(rmsd) or len(rg) == 0 or not np.all(np.isfinite([rg, rmsd])):
        raise ValueError("Pseudo-energy requires complete, finite matching metrics")
    n = len(rg)
    method = "constant"
    if n == 1:
        density = np.ones(n)
    else:
        use_kde = n <= 2000
        if use_kde:
            try:
                points = np.vstack((rg, rmsd))
                kde = gaussian_kde(points, bw_method="silverman" if n <= 10 else None)
                if n <= 10:
                    kde.set_bandwidth(kde.factor * 1.5)
                density = kde(points)
                method = "KDE_silverman_x1.5" if n <= 10 else "KDE_scott"
            except np.linalg.LinAlgError:
                use_kde = False
        if not use_kde:
            bins = int(np.clip(np.sqrt(n / 10), 32, 256))
            if np.isclose(np.ptp(rg), 0) or np.isclose(np.ptp(rmsd), 0):
                density = np.ones(n)
                method = "legacy_constant_axis_equal_density"
            else:
                hist, xe, ye = np.histogram2d(rg, rmsd, bins=bins)
                xi = np.clip(np.searchsorted(xe, rg, side="right") - 1, 0, bins - 1)
                yi = np.clip(np.searchsorted(ye, rmsd, side="right") - 1, 0, bins - 1)
                density = hist[xi, yi] / n
                method = f"histogram_{bins}x{bins}" + ("_singular_KDE_fallback" if n <= 2000 else "")
    density = np.maximum(density, np.finfo(float).eps)
    raw = np.log(np.max(density) / density)
    score = np.zeros(n) if np.allclose(density, density[0]) or np.ptp(raw) < np.finfo(float).eps else (raw - raw.min()) / np.ptp(raw)
    return score, {"method": method, "score": "min-max normalized log(p_max/p); dimensionless",
                   "density_fit_population": "complete pooled ensemble", "frames": n}


def sample_metrics(rmsd, rg, case_id, seed=20261013, condition_index=None):
    """Return the paper design (epsilon=.10, T=20), with 1-based Full IDs.

    rmsd and rg must cover every Full frame in the same order and units as
    the exported metrics. condition_index optionally labels each Full frame.
    """
    rmsd, rg = np.asarray(rmsd, float), np.asarray(rg, float)
    if rmsd.ndim != 1 or rg.ndim != 1:
        raise ValueError("RMSD and Rg must be one-dimensional")
    if not isinstance(case_id, str) or not case_id.strip():
        raise ValueError("A nonempty case ID is required")
    energy, evidence = pseudo_energy(rg, rmsd)
    encoded = json.dumps({"case": case_id, "seed": int(seed)}, sort_keys=True, ensure_ascii=False).encode()
    derived_seed = int(hashlib.sha256(encoded).hexdigest()[:12], 16)
    result = adaptive_sample(np.column_stack((rmsd, rg)), energy,
                             epsilon=.10, threshold=20, seed=derived_seed)
    ids = result["frame_ids"]
    result["pseudo_energy"] = energy
    result["metadata"].update(case_id=case_id, base_seed=int(seed), energy=evidence,
        ordering="ascending one-based Full frame ID", seed_policy="SHA256 JSON(case, seed), first 12 hex digits",
        metric_reference="inherited complete-ensemble metrics; no refit after selection")
    if condition_index is not None:
        conditions = np.asarray(condition_index)
        if conditions.ndim != 1 or len(conditions) != len(rg):
            raise ValueError("condition_index must cover all Full frames")
        result["condition_index"] = conditions[ids - 1]
    return result


def read_metric(path):
    """Read all series in exported InsPDE chart JSON in original frame order."""
    doc = json.loads(Path(path).read_text())
    ids = np.asarray(doc["xAxis"]["data"],dtype=float)
    values = np.asarray([v for series in doc["series"] for v in series["data"]],dtype=float)
    if values.ndim!=1 or not len(values) or len(values)!=len(ids) or not np.array_equal(ids,np.arange(1,len(values)+1)) or not np.isfinite(values).all():
        raise ValueError("Metrics must cover all Full frame IDs 1..N, once and in order")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rmsd", required=True)
    parser.add_argument("--rg", required=True)
    parser.add_argument("--case-id", required=True, help="Use the same stable case ID for reproducibility")
    parser.add_argument("--seed", type=int, default=20261013)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        parser.error("Output directory must be new or empty")
    rmsd, rg = read_metric(args.rmsd), read_metric(args.rg)
    result = sample_metrics(rmsd, rg, args.case_id, args.seed)
    out.mkdir(parents=True, exist_ok=True)
    selected = set(map(int, result["frame_ids"]))
    with (out/"frames.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["frameid", "weight", "rmsd", "rg", "pseudo_energy"])
        for fid, weight in zip(result["frame_ids"], result["weights"]):
            writer.writerow([int(fid), float(weight), rmsd[fid-1], rg[fid-1], result["pseudo_energy"][fid-1]])
    rows = [{"frameid": i+1, "rmsd": float(x), "rg": float(y), "Pseudo-energy": float(e), "selected": i+1 in selected}
            for i,(x,y,e) in enumerate(zip(rmsd,rg,result["pseudo_energy"]))]
    (out/"pseudo_energy_all.json").write_text(json.dumps(rows, indent=2, allow_nan=False)+"\n")
    result["metadata"]["inputs_sha256"] = {key: hashlib.sha256(Path(value).read_bytes()).hexdigest()
                                            for key,value in [("rmsd",args.rmsd),("rg",args.rg)]}
    result["metadata"]["frame_ids"] = result["frame_ids"].tolist()
    result["metadata"]["frame_weights"] = result["weights"].tolist()
    (out/"provenance.json").write_text(json.dumps(result["metadata"], indent=2, allow_nan=False)+"\n")

if __name__ == "__main__":
    main()
