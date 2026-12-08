#!/usr/bin/env python3
"""Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn

HOLE method: Smart OS, Neduvelil JG, Wang X, Wallace BA, Sansom MSP (1996).
HOLE: A program for the analysis of the pore dimensions of ion channel structural models.
Journal of Molecular Graphics 14(6):354-360, 376.
https://doi.org/10.1016/S0263-7855(97)00009-X
HOLE2 source: https://github.com/osmart/hole2
Upstream terms: third_party/HOLE_LICENSE (Apache-2.0).
InsPDE adds geometric constraints; these are not part of standard HOLE.
"""
"""Prepare one oriented frame and the seven-helix envelope. Units: Angstrom."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull

LOW, HIGH, DZ = -20., 15.8, 35.8/144
RAD = {"C":1.85,"N":1.75,"O":1.65,"S":2.,"P":2.1}


def prepare(xyz_A, elements, helices, out):
    """xyz_A: all topology atoms, already transformed to the HOLE frame.

    helices maps TM1..TM7 to zero-based CA atom indices in xyz_A.
    """
    xyz = np.round(np.asarray(xyz_A,dtype=float),3)
    elements = np.asarray(elements)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(elements)!=len(xyz) or not np.isfinite(xyz).all():
        raise ValueError("Expected finite Nx3 coordinates and N element symbols")
    if set(helices) != {f"TM{i}" for i in range(1,8)}:
        raise ValueError("Explicit CA mappings for TM1..TM7 are required")
    hel = {}
    for key, values in helices.items():
        ids = np.asarray(values)
        if ids.ndim != 1 or len(ids)<4 or not np.issubdtype(ids.dtype,np.integer) or np.any(ids<0) or np.any(ids>=len(xyz)):
            raise ValueError("Each helix requires at least four valid integer CA indices")
        hel[key] = xyz[ids]
    heavy = np.flatnonzero(~np.isin(elements,["H","D"]))
    if not len(heavy): raise ValueError("No heavy atoms in input")
    if len(heavy)>99999: raise ValueError("PDB/constraint capacity exceeded: at most 99999 heavy atoms")
    coords = xyz[heavy]
    aliases = [e if e in RAD else "C" for e in elements[heavy]]
    radii = np.array([RAD[e] for e in aliases])
    planes = np.linspace(LOW,HIGH,577)
    eq = np.zeros((577,7,3)); counts=[]
    for j,z in enumerate(planes):
        centers=[]
        for a in hel.values():
            end=np.clip(z,a[:,1].min(),a[:,1].max()); delta=a[:,1]-end
            w=np.exp(-.5*(delta/3)**2); w/=w.max()
            fit=np.linalg.lstsq(np.c_[np.ones(len(a)),delta]*np.sqrt(w[:,None]),a[:,[0,2]]*np.sqrt(w[:,None]),rcond=None)[0][0]
            centers.append(fit)
        e=ConvexHull(centers).equations; counts.append(len(e));eq[j,:len(e)]=e
    out=Path(out)
    if out.exists() and any(out.iterdir()): raise ValueError("Output directory must be new or empty")
    out.mkdir(parents=True,exist_ok=True)
    lines=[]
    for i,(p,element) in enumerate(zip(coords,aliases),1):
        lines.append(f'ATOM  {i:5d} {(" "+element+"X").ljust(4)} ALA A{1:4d}    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {element:>2s}')
    (out/"protein.pdb").write_text("\n".join(lines)+"\nEND\n")
    (out/"matched.rad").write_text("".join(f"VDWR {e}??? ??? {r:.2f}\n" for e,r in RAD.items())+"BOND ???? 0.85\n")
    text=[f"577 {LOW:.12f} {DZ/4:.12f}"]
    for n,e in zip(counts,eq):
        text.append(str(n));text.extend(" ".join(f"{v:.12f}" for v in a) for a in e[:n])
    (out/"envelope.dat").write_text("\n".join(text)+"\n")
    np.savez_compressed(out/"geometry.npz",coords=coords,radii=radii,z_A=np.linspace(LOW,HIGH,145),
                        hull_equations=eq,hull_counts=counts,**hel)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdb",required=True)
    p.add_argument("--xtc")
    p.add_argument("--frame",type=int,default=1,help="One-based Full trajectory frame")
    p.add_argument("--mapping",required=True,help="JSON: helix_CA_atom_indices and optional fixed-frame transform")
    p.add_argument("--out",required=True)
    args=p.parse_args()
    import mdtraj as md
    mapping=json.loads(Path(args.mapping).read_text())
    if mapping.get("topology_sha256") and hashlib.sha256(Path(args.pdb).read_bytes()).hexdigest()!=mapping["topology_sha256"]:
        p.error("Topology hash differs from the mapping example; verify atom indices before use")
    if args.frame<1: p.error("frame must be >=1")
    if "frame_one_based" in mapping and args.frame!=mapping["frame_one_based"]:
        p.error("The fixed-frame transform is valid only for the frame recorded in the mapping")
    tr=md.load_frame(args.xtc or args.pdb,args.frame-1,top=args.pdb if args.xtc else None)
    xyz=tr.xyz[0].astype(float)*10
    transform=mapping.get("transform")
    if transform:
        xyz=xyz@np.array(transform["rotation"])+np.array(transform["translation_A"])
    prepare(xyz,[a.element.symbol if a.element else a.name[0] for a in tr.topology.atoms],mapping["helix_CA_atom_indices"],args.out)
    evidence={"frame_one_based":args.frame,"input_sha256":{key:hashlib.sha256(Path(v).read_bytes()).hexdigest() for key,v in [("pdb",args.pdb),("mapping",args.mapping)]}}
    (Path(args.out)/"preparation.json").write_text(json.dumps(evidence,indent=2)+"\n")

if __name__ == "__main__":
    main()
