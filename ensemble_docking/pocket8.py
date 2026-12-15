"""IDH1 Pocket8 geometry, condition-specific pose selection and score summaries."""
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent
METHODS = ("Glide SP", "PhysDock", "Boltz2", "AF3", "BioEmu2")
MODELS = dict(zip(("glide", "physdock1", "boltz2", "af3", "bioemu2"), METHODS))
ARMS = {"static": "Static", "ensemble": "InsPDE"}
LIGANDS = (
    "Zheng compound 3", "Wu compound 16", "Wu compound 22", "SYC-435",
    "IDH125", "IDH146", "HMS-101", "McCoy compound 4", "McCoy compound 1",
)
COMPOUNDS = {name.replace("-", "_").replace(" ", "_"): name for name in LIGANDS}
SCALE_A = 6.678131713961804


def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def regional_atoms(residues, region, numbering="InsPDE"):
    """Map a residue -> atom name -> xyz lookup to ordered backbone and protein heavy atoms."""
    if numbering not in ("InsPDE", "3INM_B"):
        raise ValueError("Unknown numbering")
    ids = [int(row[numbering]) for row in read_csv(ROOT / "pocket_residues.csv")
           if row["region"] == region]
    if not ids:
        raise ValueError("Unknown region")
    backbone = [residues[i][atom] for i in ids for atom in ("N", "CA", "C", "O")]
    heavy = [xyz for i in ids for atom, xyz in residues[i].items()
             if atom != "OXT" and not atom.lstrip("0123456789").startswith("H")]
    return np.asarray(backbone, dtype=float), np.asarray(heavy, dtype=float)


def xyz(points):
    a = np.asarray(points, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or not len(a) or not np.isfinite(a).all():
        raise ValueError("Expected finite, nonempty N x 3 coordinates")
    return a


def pocket_distance(ligand, backbone, references):
    """Maximum nearest GT protein distance in Å after separate regional backbone fits.

    ligand contains predicted heavy atoms. Each same-region reference is
    (ordered backbone, pocket protein heavy atoms), with no GT ligand atoms.
    """
    ligand, backbone = xyz(ligand), xyz(backbone)
    center = backbone.mean(axis=0)
    mobile = backbone - center
    if np.linalg.matrix_rank(mobile) < 2:
        raise ValueError("Degenerate regional backbone")
    nearest = []
    for ref, protein in references:
        ref, protein = xyz(ref), xyz(protein)
        if ref.shape != backbone.shape:
            raise ValueError("Backbone correspondence required")
        origin = ref.mean(axis=0)
        u, _, vt = np.linalg.svd(mobile.T @ (ref - origin))
        u[:, 2] *= np.linalg.det(u @ vt)
        moved = (ligand - center) @ (u @ vt) + origin
        nearest.append(cdist(moved, protein).min(axis=1))
    if not nearest:
        raise ValueError("Missing GT pockets")
    return float(np.min(nearest, axis=0).max())


def eligible(row):
    """Input starts after within-batch selection. Only an explicit PB pass qualifies."""
    score, distance = float(row["GlideScore"]), float(row["Pocket8_A"])
    return (row["PB_valid"] in (True, "True") and math.isfinite(score)
            and 0 <= distance <= 8.0)


def cluster(rows, pal):
    """One method and ligand, with a square PAL matrix in the same pose order."""
    from sklearn.cluster import KMeans
    from threadpoolctl import threadpool_limits

    pal = np.asarray(pal, dtype=float)
    if (pal.shape != (len(rows), len(rows)) or not np.isfinite(pal).all()
            or not np.allclose(pal, pal.T) or not np.allclose(pal.diagonal(), 0)
            or np.any(pal < 0)):
        raise ValueError("Invalid pairwise PAL matrix")
    if len(set(r["key"] for r in rows)) != len(rows) or any(r["arm"] not in ARMS for r in rows):
        raise ValueError("Check pose IDs and conditions")
    keep = [i for i, row in enumerate(rows) if eligible(row)]
    if not keep:
        return {}
    profiles = pal[np.ix_(keep, keep)] / (SCALE_A * math.sqrt(len(keep)))
    assignments = {}
    for arm in ARMS:
        idx = [i for i, pos in enumerate(keep) if rows[pos]["arm"] == arm]
        labels = range(len(idx))
        if len(idx) > 5:
            with threadpool_limits(limits=1):
                labels = KMeans(n_clusters=5, n_init=50, max_iter=1000, random_state=0,
                                algorithm="lloyd").fit_predict(profiles[idx])
            if len(set(labels)) != 5:
                raise ValueError("Fewer than five distinct PAL clusters")
        for j, label in zip(idx, labels):
            assignments[rows[keep[j]]["key"]] = int(label) + 1
    return assignments


def rank(row):
    return -int(row["size_n"]), float(row["GlideScore"]), row["key"]


def representatives(rows, assignments):
    """Group within one method and ligand, keeping conditions separate."""
    groups = defaultdict(list)
    for row in rows:
        if row["key"] in assignments:
            groups[row["arm"], assignments[row["key"]]].append(row)
    output = []
    for members in groups.values():
        best = min(members, key=lambda r: (float(r["GlideScore"]), r["key"]))
        output.append(dict(best, size_n=len(members)))
    return output


def outcome(reps):
    """Count, negative score of one selected pose and recovery by any representative."""
    if not reps:
        return 0, None, None
    n = sum(int(r["size_n"]) for r in reps)
    if (n > 200 or len(reps) != min(n, 5) or any(
            int(r["size_n"]) < 1 or not math.isfinite(float(r["GlideScore"]))
            or not 0 <= float(r["PAL_RMSD_A"]) < math.inf for r in reps)):
        raise ValueError("Invalid cluster representatives")
    selected = min(reps, key=rank)
    return n, -float(selected["GlideScore"]), any(float(r["PAL_RMSD_A"]) < 2 for r in reps)


def table_rows(reps=None):
    if reps is None:
        reps = read_csv(ROOT / "representatives.csv")
    activities = {r["compound"]: float(r["pIC50"]) for r in read_csv(ROOT / "ligands.csv")}
    groups = defaultdict(list)
    for r in reps:
        groups[r["model"], r["compound"], r["arm"]].append(r)
    result = {}
    for model, method in MODELS.items():
        for cid, ligand in COMPOUNDS.items():
            for arm, label in ARMS.items():
                values = outcome(groups.pop((model, cid, arm), []))
                result[method, ligand, label] = (*values, activities[cid])
    if groups:
        raise ValueError("Unknown groups")
    return result
