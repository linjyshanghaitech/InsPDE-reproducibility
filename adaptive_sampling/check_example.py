#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
"""Optional manual-download regression check against a frozen current-code example."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .workflow import read_metric,sample_metrics

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--entry",required=True,choices=["IPDE00000265","IPDE00000613"])
    p.add_argument("--rmsd",required=True);p.add_argument("--rg",required=True)
    a=p.parse_args();f=Path(__file__).parent/"examples"/(a.entry+".expected.json")
    expected=json.loads(f.read_text())
    actual_hash={name:hashlib.sha256(Path(path).read_bytes()).hexdigest() for name,path in [("rmsd_all.json",a.rmsd),("rg_all.json",a.rg)]}
    result=sample_metrics(read_metric(a.rmsd),read_metric(a.rg),a.entry)
    if actual_hash!=expected["input_sha256"]:
        print(json.dumps({"status":"different_input_snapshot","k":len(result["frame_ids"]),"input_sha256":actual_hash},indent=2))
        raise SystemExit(2)
    np.testing.assert_array_equal(result["frame_ids"],expected["selected_ids"])
    np.testing.assert_allclose(result["weights"],expected["weights"],rtol=1e-12,atol=1e-14)
    print(json.dumps({"status":"matched","entry":a.entry,"k":len(result["frame_ids"])},indent=2))

if __name__ == "__main__":
    main()
