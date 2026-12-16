"""Exercise the bundled example, cross-check the published manifests and table math."""
import csv
import hashlib
import json
import math
import re
import unittest
from collections import defaultdict
from pathlib import Path

from adaptive_sampling.workflow import read_metric, sample_metrics
from ensemble_docking.check_tables import LIGANDS, METHODS, check, correlations, summarize
from ensemble_docking.pocket8 import (cluster, eligible, outcome, pocket_distance,
                                      regional_atoms, table_rows)

ROOT = Path(__file__).resolve().parents[1]
DOCK = ROOT / "ensemble_docking"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class TraceabilityTests(unittest.TestCase):
    def test_figure_2a(self):
        demo = ROOT / "adaptive_sampling/examples/IPDE00047065"
        expected = json.loads((demo / "expected.json").read_text())
        metrics = {}
        for kind in ("rmsd", "rg"):
            path = demo / f"{kind}_all.json"
            self.assertEqual(digest(path), expected["inputs_sha256"][kind])
            metrics[kind] = read_metric(path)
        result = sample_metrics(**metrics, case_id=expected["case_id"], seed=expected["base_seed"])
        for field in ("n_full", "strata", "k"):
            self.assertEqual(result["metadata"][field], expected[field])
        self.assertEqual(len(set(result["frame_ids"])), 97)
        self.assertAlmostEqual(sum(result["weights"]), 1.0)
        self.assertAlmostEqual(result["metadata"]["exact_density_noise"],
                               expected["exact_density_noise"], places=8)

    def test_figures_and_inputs(self):
        sources = json.loads((ROOT / "docs/sources.json").read_text())
        self.assertEqual(set(sources["figures"]), {"1", "2A", "5B"})
        for entry in sources["figures"].values():
            self.assertEqual(digest(ROOT / entry["path"]), entry["sha256"])
        meta = json.loads((DOCK / "provenance.json").read_text())
        for entry in meta["inputs"]:
            self.assertEqual(digest(ROOT / entry["release"]), entry["release_sha256"])
        examples = ROOT / "gpcr_hole_cavity/examples"
        run = json.loads((examples / "IPDE00038001_frame668_run.json").read_text())
        self.assertEqual(digest(examples / "IPDE00038001_frame668.json"), run["mapping_sha256"])
        self.assertEqual(run["frame_one_based"], 668)

    def test_documentation_links(self):
        for path in [ROOT / "README.md", *ROOT.glob("*/README.md"), ROOT / "docs/traceability.md"]:
            for link in re.findall(r"\]\(([^)]+)\)", path.read_text()):
                if "://" not in link:
                    self.assertTrue((path.parent / link.split("#")[0]).exists(), (path, link))

    def test_paired_selection(self):
        meta = json.loads((DOCK / "provenance.json").read_text())
        design = meta["full_design"]
        rows = read_csv(DOCK / "template_selection.csv")
        groups = defaultdict(list)
        self.assertEqual([int(r["original_batch"]) for r in rows], list(range(1, 44)))
        self.assertEqual("MD_frame" + rows[0]["lite_frame"], meta["ensemble_receptor"])
        for flag, key in [("True", "retained_original_batches"), ("False", "excluded_original_batches")]:
            self.assertEqual([int(r["original_batch"]) for r in rows if r["retained"] == flag],
                             design[key])
        for row in rows:
            groups[row["kmeans_cluster"]].append(row)
        self.assertEqual(len(groups), 40)
        for members in groups.values():
            winner, = [r for r in members if r["retained"] == "True"]
            for r in members:
                self.assertEqual(r["selected_template"], "MD_frame" + winner["lite_frame"])
                self.assertEqual(int(r["cluster_size"]), len(members))
        self.assertEqual(rows[27]["selected_template"], "MD_frame9525")
        self.assertEqual(rows[33]["lite_frame"], "9525")

    def test_batch_counts(self):
        rows = read_csv(DOCK / "batch_summary.csv")
        pairs = {(r["method"], r["condition"]) for r in rows}
        self.assertEqual(pairs, {(m, c) for m in METHODS for c in ("Static", "InsPDE")})
        self.assertEqual(len(rows), 10)
        for r in rows:
            self.assertEqual(int(r["batches"]), 9 * 40)
            self.assertEqual(int(r["raw_max"]), 40)
            self.assertEqual(int(r["selected_max"]), 5)
            self.assertLessEqual(int(r["selected_total"]), 9 * 200)
        self.assertEqual(sum(int(r["batches_over_five"]) for r in rows
                             if r["method"] == "Glide SP"), 629)
        for arm in ("static", "ensemble"):
            dock = (DOCK / f"glide/{arm}/dock.in").read_text().splitlines()
            self.assertIn("POSES_PER_LIG 40", dock)
            self.assertIn("POSTDOCK_NPOSE 40", dock)

    def test_pocket8(self):
        bb = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        rotated = [[7, 2, 1], [7, 3, 1], [6, 2, 1]]
        refs = [(bb, [[0, 0, 0]]), (rotated, [[7, 22, 1]])]
        # Each ligand atom can use a different reference after fitting.
        self.assertAlmostEqual(pocket_distance([[0, 0, 0], [20, 0, 0]], bb, refs), 0)
        self.assertAlmostEqual(pocket_distance([[0, 0, 0], [11, 0, 0]], bb, refs), 9)
        for pb, score, distance, expected in [
            ("True", -7, 8, True), ("False", -7, 7, False),
            ("True", math.nan, 7, False), ("True", -7, 8.001, False)
        ]:
            self.assertEqual(eligible(dict(PB_valid=pb, GlideScore=score, Pocket8_A=distance)), expected)

    def test_numbering(self):
        rows = read_csv(DOCK / "pocket_residues.csv")
        self.assertEqual([sum(r["region"] == k for r in rows) for k in "ABC"], [15, 33, 17])
        for r in rows:
            self.assertEqual(int(r["3INM_B"]), int(r["InsPDE"]) + 3)
        self.assertIn(dict(region="B", InsPDE="106", **{"3INM_B": "109"}, residue="ARG"), rows)
        coords = {i: {a: [i, 0, 0] for a in ["N", "CA", "C", "O", "CB", "H"]}
                  for i in range(1, 411)}
        for name, first in [("InsPDE", 106), ("3INM_B", 109)]:
            bb, atoms = regional_atoms(coords, "B", name)
            self.assertEqual(bb[0, 0], first)
            self.assertEqual(len(atoms), 33 * 5)

    def test_cluster_scores(self):
        import numpy as np
        rows = [dict(arm="static", key=str(i), PB_valid=True, GlideScore=-i, Pocket8_A=3)
                for i in range(7)]
        rows[-1]["Pocket8_A"] = 9
        pal = np.abs(np.subtract.outer(np.arange(7), np.arange(7)))
        self.assertEqual(len(set(cluster(rows, pal).values())), 5)
        self.assertEqual(cluster(rows[:2], pal[:2, :2]), {"0": 1, "1": 2})
        reps = [dict(key=str(i), size_n=n, GlideScore=score, PAL_RMSD_A=error)
                for i, (n, score, error) in enumerate([
                    (4, -3, 2), (4, -4, 3), (3, -8, 1), (2, -1, 5), (1, -2, 6)])]
        self.assertEqual(outcome(reps), (14, 4, True))
        self.assertEqual(outcome([]), (0, None, None))
        self.assertEqual(outcome([dict(reps[0], size_n=1)]), (1, 3, False))
        with self.assertRaises(ValueError):
            summarize([1, 2], [4])

    def test_current_tables(self):
        rows = table_rows()
        self.assertEqual(len(rows), 90)
        self.assertEqual(sum(r[0] for r in rows.values()), 6704)
        self.assertEqual(sum(r[0] > 0 for r in rows.values()), 86)
        expected = [(9, 9, -.571, .752, -.600, .667), (8, 9, .520, .749, .595, .783),
                    (8, 9, .667, .692, .595, .750), (9, 9, .345, .543, .417, .450),
                    (8, 8, .596, .699, .548, .595)]
        stats = correlations(rows)
        for method, values in zip(METHODS, expected):
            self.assertEqual(tuple(round(x, 3) for x in stats[method]), values)
        meta = json.loads((ROOT / "docs/sources.json").read_text())
        for f, checksum in meta["pocket8_tables"].items():
            self.assertEqual(digest(DOCK / f), checksum)

    def test_table_reader(self):
        # Synthetic activities in nM give pIC50 = 9, 8, ..., 1.
        s6, s7, s9 = [], [], []
        for i, ligand in enumerate(LIGANDS):
            s6.append(f"{ligand} 1ABC {10**i} [1]")
            s9.append(ligand)
            for j, method in enumerate(METHODS):
                s9.append(f"{method} 1/5 {9-i}.000 / {i+1}.000 No/No")
                if j == 0:
                    s9.append(f"{9-i}.00")
        for method in METHODS:
            s7.append(f"{method} 9 9 1.000 -1.000 1.000 -1.000")
        a, b, c = (" ".join(parts) for parts in (s6, s7, s9))
        records = {(m, ligand, arm): (1 if arm == "Static" else 5,
                                      9 - i if arm == "Static" else i + 1,
                                      False, 9 - i)
                   for i, ligand in enumerate(LIGANDS)
                   for m in METHODS for arm in ("Static", "InsPDE")}
        self.assertEqual(len(check(a, b, c, source_rows=records)), 5)
        with self.assertRaises(ValueError):
            check(a, b, c.replace("No/No", "Yes/No", 1), source_rows=records)
        current = "Ligand Region Method GlideScore (kcal/mol) " + re.sub(
            r"(?<![.0-9])([0-9]+[.]000)", r"-\1", c)
        for ligand, region in zip(LIGANDS, "AAAABBCBB"):
            current = current.replace(ligand, f"{ligand} {region}")
        self.assertEqual(check(a, b, current, source_rows=records),
                         check(a, b, c, source_rows=records))
        for bad in (current.replace(" A Glide", " B Glide", 1),
                    current.replace("-9.000", "9.000", 1)):
            with self.assertRaises(ValueError):
                check(a, b, bad, source_rows=records)
        for wrong in [(a, b.replace("1.000", "0.900"), c),
                      (a, b, c.replace("9.00 ", "8.00 ", 1)),
                      (a, b, c.replace("1/5", "0/5", 1))]:
            with self.assertRaises(ValueError):
                check(*wrong, source_rows=records)
        records["Glide SP", LIGANDS[0], "Static"] = (0, None, None, 9)
        b = b.replace("Glide SP 9 9", "Glide SP 8 9")
        c = c.replace("1/5 9.000 / 1.000 No/No", "0/5 NA / 1.000 NA/No", 1)
        self.assertEqual(check(a, b, c, source_rows=records)["Glide SP"][:2], (8, 9))
        with self.assertRaises(ValueError):
            check(a, b, c.replace("NA /", "0.000 /", 1), source_rows=records)
