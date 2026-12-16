#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
import json
from pathlib import Path
import unittest
import yaml

ROOT=Path(__file__).resolve().parents[1]/"ensemble_docking"
class DockingTests(unittest.TestCase):
    def test_documents_and_conditions(self):
        for method in ["af3","boltz2","physdock1","bioemu2","glide"]:
            for arm in ["static","ensemble"]:
                folder=ROOT/method/arm
                self.assertTrue(folder.is_dir())
                for p in folder.iterdir():
                    text=p.read_text()
                    self.assertNotIn("/home/",text);self.assertNotIn("/101045/",text)
                    if p.suffix==".json":self.assertIsInstance(json.loads(text),dict)
                    if p.suffix==".yaml":self.assertIsInstance(yaml.safe_load(text),dict)
        provenance=json.loads((ROOT/"provenance.json").read_text())
        self.assertEqual(provenance["compound_id"],"HMS_101")
        self.assertEqual(provenance["target"],"IDH1 R132H")
        self.assertEqual(provenance["expected_formal_charge"],2)
        self.assertEqual(provenance["full_design"]["excluded_original_batches"],[27,28,31])
        self.assertEqual(len(provenance["full_design"]["retained_original_batches"]),40)
        design=provenance["full_design"]
        self.assertEqual(design["final_clusters_per_input_at_most"],5)
        self.assertEqual(design["activity_cluster_winners_at_most"],1)
        bio_run=design["bioemu2_execution"]
        self.assertEqual(sum(bio_run["default_chunk_sizes"]),design["raw_outputs_requested_per_AI_batch"])
        self.assertEqual(bio_run["tasks_at_batch_size_1"]+bio_run["tasks_at_batch_size_32"],9*2*40)
        for arm in ["static","ensemble"]:
            af=json.loads((ROOT/f"af3/{arm}/input.json").read_text())
            self.assertEqual(af["modelSeeds"],[provenance["example_seed"]])
            protein=af["sequences"][0]["protein"]
            self.assertEqual(len(protein["sequence"]),407)
            self.assertEqual(protein["sequence"][128],"H")
            ligand=[r["ligand"] for r in af["sequences"] if "ligand" in r][0]
            self.assertEqual(ligand["smiles"],provenance["smiles"])
            bol=yaml.safe_load((ROOT/f"boltz2/{arm}/input.yaml").read_text())
            self.assertEqual(bol["sequences"][1]["ligand"]["smiles"],provenance["smiles"])
            self.assertTrue(bol["templates"][0]["force"])
            self.assertEqual(bol["templates"][0]["threshold"],2.)
            self.assertEqual(bol["sequences"][0]["protein"]["sequence"],protein["sequence"])
            for model,key in [("af3","num_diffusion_samples"),("boltz2","diffusion_samples")]:
                runtime=yaml.safe_load((ROOT/f"{model}/{arm}/runtime.yaml").read_text())
                self.assertEqual(runtime[key],40)
            pocket=json.loads((ROOT/f"physdock1/{arm}/pocket.json").read_text())
            self.assertEqual(pocket["sequence"],protein["sequence"])
            self.assertEqual(pocket["cutoff_A"],10.)
            self.assertFalse(pocket["gt_ligand_coordinates_supplied"])
            for query,native in zip(pocket["template_residues_1based"],pocket["template_native_residues"]):
                self.assertEqual(query+3,native)
            bio=yaml.safe_load((ROOT/f"bioemu2/{arm}/parameters.yaml").read_text())
            self.assertEqual(bio["sampling"]["num_samples"],40)
            self.assertEqual(bio["ligand_smiles"],provenance["smiles"])
            self.assertEqual(bio["template_reference"]["coordinate_positions"],356)
            docking=(ROOT/f"glide/{arm}/dock.in").read_text()
            self.assertIn("POSTDOCK_NPOSE 40",docking)
            self.assertIn("OUTERBOX 20.25,20.25,20.25",(ROOT/f"glide/{arm}/grid.in").read_text())
    def test_scoring_is_inplace(self):
        text=(ROOT/"scoring/inplace.in").read_text()
        self.assertIn("DOCKING_METHOD inplace",text)
        self.assertIn("POSTDOCK False",text)
        self.assertIn("POSTDOCKLIGMIN False",text)
        self.assertNotIn("mininplace",text)
        grid=(ROOT/"scoring/grid.in").read_text()
        self.assertIn("<predicted_target_heavy_atom_centroid_x>",grid)
        self.assertIn("OUTERBOX 30,30,30",grid)
