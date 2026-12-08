#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
from adaptive_sampling import sample_metrics, pseudo_energy
from adaptive_sampling.workflow import read_metric

class SamplingTests(unittest.TestCase):
    def test_full_branch(self):
        x=np.arange(20,dtype=float)
        result=sample_metrics(x,x*x,"small",condition_index=np.repeat([1,2],10))
        np.testing.assert_array_equal(result["frame_ids"],np.arange(1,21))
        np.testing.assert_allclose(result["weights"],.05)
        np.testing.assert_array_equal(result["condition_index"],np.repeat([1,2],10))
    def test_compression_reproducibility_and_weights(self):
        rng=np.random.default_rng(17);x=rng.normal(size=(100,2))
        a=sample_metrics(x[:,0],x[:,1],"synthetic");b=sample_metrics(x[:,0],x[:,1],"synthetic")
        np.testing.assert_array_equal(a["frame_ids"],b["frame_ids"])
        np.testing.assert_array_equal(a["weights"],b["weights"])
        self.assertTrue(20<len(a["frame_ids"])<100)
        self.assertAlmostEqual(float(a["weights"].sum()),1.)
        self.assertLessEqual(a["metadata"]["exact_density_noise"],.10+1e-11)
        ids=a["frame_ids"]-1
        np.testing.assert_allclose(a["weights"],a["population"][a["labels"][ids]]/(100*a["allocation"][a["labels"][ids]]))
    def test_degenerate_metrics(self):
        result=sample_metrics(np.ones(100),np.ones(100),"constant")
        self.assertEqual(len(result["frame_ids"]),21)
        np.testing.assert_array_equal(result["pseudo_energy"],np.zeros(100))
    def test_invalid_inputs(self):
        for x,y in [([],[]),([1],[1,2]),([1,np.nan],[1,2]),([[1,2]],[1,2])]:
            with self.assertRaises(ValueError):sample_metrics(x,y,"bad")
    def test_multiple_metric_series(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"metric.json"
            p.write_text(json.dumps({"xAxis":{"data":["1","2","3"]},"series":[{"data":[2.,3.]},{"data":[4.]}]}))
            np.testing.assert_array_equal(read_metric(p),[2,3,4])
            p.write_text(json.dumps({"xAxis":{"data":[1,3]},"series":[{"data":[2,3]}]}))
            with self.assertRaises(ValueError):read_metric(p)
