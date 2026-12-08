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
        self.assertEqual(provenance["compound_id"],"CHEMBL78659")
        for arm in ["static","ensemble"]:
            af=json.loads((ROOT/f"af3/{arm}/input.json").read_text())
            self.assertEqual(af["modelSeeds"],[1])
            ligand=[r["ligand"] for r in af["sequences"] if "ligand" in r][0]
            self.assertEqual(ligand["smiles"],provenance["smiles"])
            bol=yaml.safe_load((ROOT/f"boltz2/{arm}/input.yaml").read_text())
            self.assertEqual(bol["sequences"][1]["ligand"]["smiles"],provenance["smiles"])
            self.assertTrue(bol["templates"][0]["force"])
            self.assertEqual(bol["templates"][0]["threshold"],2.)
    def test_scoring_is_inplace(self):
        text=(ROOT/"scoring/inplace.in").read_text()
        self.assertIn("DOCKING_METHOD inplace",text)
        self.assertIn("POSTDOCK False",text)
        self.assertNotIn("mininplace",text)
