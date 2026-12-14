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
from ensemble_docking.check_tables import LIGANDS, METHODS, check, negative_mean, summarize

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

    def test_cluster_scores(self):
        self.assertEqual(negative_mean([-4]), 4)
        self.assertEqual(negative_mean([-7, -2, -3]), 4)
        self.assertEqual(negative_mean([-5, -1, -2, -4, -3, 20]), 3)
        for invalid in ([], [math.nan], [0, math.inf]):
            with self.assertRaises(ValueError):
                negative_mean(invalid)
        with self.assertRaises(ValueError):
            summarize([1, 2], [4])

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
            s7.append(f"{method} 1.000 -1.000 1.000 -1.000")
        a, b, c = (" ".join(parts) for parts in (s6, s7, s9))
        self.assertEqual(len(check(a, b, c)), 5)
        records = {(m, ligand, arm): (1 if arm == "Static" else 5,
                                      9 - i if arm == "Static" else i + 1,
                                      False, 9 - i)
                   for i, ligand in enumerate(LIGANDS)
                   for m in METHODS for arm in ("Static", "InsPDE")}
        self.assertEqual(len(check(a, b, c, source_rows=records)), 5)
        with self.assertRaises(ValueError):
            check(a, b, c.replace("No/No", "Yes/No", 1), source_rows=records)
        for wrong in [(a, b.replace("1.000", "0.900"), c),
                      (a, b, c.replace("9.00 ", "8.00 ", 1)),
                      (a, b, c.replace("1/5", "0/5", 1))]:
            with self.assertRaises(ValueError):
                check(*wrong)
