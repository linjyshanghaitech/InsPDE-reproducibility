"""Verify a native profile against the prepared heavy atoms and build."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(prepared, build, output):
    meta = json.loads((output / "provenance.json").read_text())
    if not meta["success"] or not meta["selected"]["valid"]:
        raise ValueError("No valid selected path")
    if (len(meta["candidates"]) != meta["runs"] or
            sum(c["valid"] for c in meta["candidates"]) != meta["valid_runs"]):
        raise ValueError("Inconsistent search counts")
    for name, digest in meta["input_sha256"].items():
        if Path(name).name != name or sha256(prepared / name) != digest:
            raise ValueError(f"Prepared input mismatch for {name}")
    manifest = json.loads((build / "manifest.json").read_text())
    binaries = {v["family"]: v["binary_sha256"] for v in manifest["variants"]}
    if binaries != meta["binary_sha256"] or set(binaries) != {"base", "central", "guide", "taper"}:
        raise ValueError("Inconsistent build manifest")
    for family, digest in binaries.items():
        if sha256(build / family / "exe/hole") != digest:
            raise ValueError(f"Binary mismatch for {family}")
    with np.load(output / "profile.npz") as profile:
        centers, heights, radii = (profile[k] for k in ("centers_A", "z_A", "radius_A"))
    if centers.shape != (145, 3) or heights.shape != (145,) or radii.shape != (145,):
        raise ValueError("Expected 145 layers")
    if not np.isfinite(centers).all() or not np.isfinite(radii).all() or radii.min() < 0:
        raise ValueError("Invalid centers or radii")
    np.testing.assert_allclose(heights, np.linspace(-20, 15.8, 145), atol=1e-12, rtol=0)
    np.testing.assert_allclose(centers[:, 1], heights, atol=1e-4, rtol=0)
    csv = np.loadtxt(output / "profile.csv", delimiter=",", skiprows=1)
    np.testing.assert_allclose(csv, np.c_[heights, centers[:, 0], centers[:, 2], radii],
                               atol=1e-12, rtol=0)
    with np.load(prepared / "geometry.npz") as geometry:
        atoms, vdw = geometry["coords"], geometry["radii"]
    clearance = [np.min(np.linalg.norm(atoms - c, axis=1) - vdw) for c in centers]
    np.testing.assert_allclose(radii, clearance, atol=1e-10, rtol=0)
    return float(np.max(np.abs(radii - clearance)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("prepared", "build-dir", "profile"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    error = verify(args.prepared, args.build_dir, args.profile)
    print(f"Verified input and binary hashes and 145 layers. Max radius difference {error:g} Å.")
