#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from gpcr_hole_cavity.prepare import prepare,DZ
from gpcr_hole_cavity.profile import Geometry,assess,portfolio

class CavityTests(unittest.TestCase):
    def test_synthetic_tube_and_collision(self):
        with tempfile.TemporaryDirectory() as d:
            xyz=[];helices={}
            for i in range(7):
                theta=2*np.pi*i/7;ids=[]
                for height in [-30.,-15.,0.,15.,30.]:
                    ids.append(len(xyz));xyz.append([8*np.cos(theta),height,8*np.sin(theta)])
                helices[f"TM{i+1}"]=ids
            prepare(xyz,["C"]*len(xyz),helices,Path(d)/"input")
            g=Geometry(Path(d)/"input");points=np.c_[np.zeros(145),g.z_A,np.zeros(145)]
            report,radii=assess(g,points)
            self.assertTrue(report["valid"]);self.assertEqual(report["reason"],"accepted");self.assertEqual(len(radii),145)
            self.assertLessEqual(len(list(portfolio(g))),328)
            broken=points.copy();broken[72,0]=2
            self.assertFalse(assess(g,broken)[0]["valid"])
            self.assertFalse(assess(g,points[:-1])[0]["valid"])
            # Both endpoints have positive clearance, but the joining segment hits an atom.
            g.coords=np.array([[0.,0.,0.]]);g.radii=np.array([1.])
            self.assertGreater(g.radius([[-2,0,0],[2,0,0]]).min(),0)
            self.assertAlmostEqual(g.segment_min(np.array([-2,0,0]),np.array([2,0,0])),-1.)
