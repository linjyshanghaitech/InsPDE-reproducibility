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
"""Run the frozen <=328-search native HOLE portfolio for one prepared frame."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import numpy as np
from scipy.spatial.distance import cdist
from .prepare import LOW,HIGH,DZ

TAPER=[(.02,0.,0.),(.02,0.,.01),(.01,0.,.01),(.03,0.,.01),(.03,8.,0.),(.03,8.,.01),(.05,8.,0.),(.05,8.,.01)]

class Geometry:
    def __init__(self,path):
        with np.load(Path(path)/"geometry.npz") as data:
            for key in ["coords","radii","z_A","hull_equations","hull_counts"]:
                setattr(self,key,data[key])
    def radius(self,points):
        return (cdist(np.atleast_2d(points),self.coords)-self.radii).min(axis=1)
    def margin(self,points):
        points=np.atleast_2d(points)
        j=np.clip(np.rint((points[:,1]-LOW)/(DZ/4)).astype(int),0,576)
        e=self.hull_equations[j]
        values=e[:,:,0]*points[:,None,0]+e[:,:,1]*points[:,None,2]+e[:,:,2]
        values[np.arange(7)[None,:]>=self.hull_counts[j,None]]=-np.inf
        return -values.max(axis=1)
    def segment_min(self,a,b):
        v=b-a;t=np.clip(((self.coords-a)@v)/max(float(v@v),1e-30),0,1)
        return float((np.linalg.norm(self.coords-(a+t[:,None]*v),axis=1)-self.radii).min())

def starts(g,indices=(0,36,72,108,144),nmax=4):
    out=[]
    for j in indices:
        e=g.hull_equations[4*j,:g.hull_counts[4*j]]
        # Find polygon vertices by pairwise supporting-line intersections.
        v=[]
        for a in range(len(e)):
            for b in range(a):
                try:q=np.linalg.solve(e[[a,b],:2],-e[[a,b],2])
                except np.linalg.LinAlgError:continue
                if (e[:,:2]@q+e[:,2]<=1e-7).all():v.append(q)
        v=np.array(v);x,y=np.meshgrid(np.arange(v[:,0].min(),v[:,0].max()+.1,.25),np.arange(v[:,1].min(),v[:,1].max()+.1,.25))
        q=np.c_[x.ravel(),y.ravel()];q=q[(q@e[:,:2].T+e[:,2]<=0).all(axis=1)]
        p=np.c_[q[:,0],np.full(len(q),g.z_A[j]),q[:,1]];r=g.radius(p)
        selected=[]
        for ix in np.argsort(-r,kind='stable'):
            if r[ix]<.05:break
            if any(np.linalg.norm(q[ix]-q[k])<2. for k in selected):continue
            selected.append(ix)
            if len(selected)==nmax:break
        for rank,k in enumerate(selected):out.append(dict(plane=j,rank=rank,start=p[k].tolist(),clearance_A=float(r[k])))
    return out

def portfolio(g):
    ss=starts(g)
    for s in ss:
        for lam in [0.,.03]:
            yield "base",np.array(s["start"]),lam,None,None
    for s in ss:
        for alpha in [.005,.02,.05,.1]:
            yield "central",np.array(s["start"]),.03,[alpha],None
    for s in ss:
        for alpha,sigma,lam in TAPER:
            yield "taper",np.array(s["start"]),lam,[alpha,sigma,-2.1],None
    ends=starts(g,indices=(0,144),nmax=4)
    for low in [s for s in ends if s["plane"]==0]:
        for high in [s for s in ends if s["plane"]==144]:
            lo=np.array(low["start"])[[0,2]];hi=np.array(high["start"])[[0,2]];mid=(lo+hi)/2
            e=g.hull_equations[4*72,:g.hull_counts[4*72]]
            x,y=np.meshgrid(np.arange(mid[0]-5,mid[0]+5.01,.25),np.arange(mid[1]-5,mid[1]+5.01,.25))
            q=np.c_[x.ravel(),y.ravel()];q=q[(q@e[:,:2].T+e[:,2]<=0).all(axis=1)]
            if not len(q):continue
            xyz=np.c_[q[:,0],np.full(len(q),g.z_A[72]),q[:,1]];rad=g.radius(xyz);ok=rad>=0
            if not ok.any():continue
            xyz,rad=xyz[ok],rad[ok]
            for alpha in [.005,.02,.05]:
                start=xyz[(rad-alpha*((xyz[:,[0,2]]-mid)**2).sum(axis=1)).argmax()]
                yield "guide",start,.01,None,[alpha,*lo,*hi]


def assess(g,points):
    """Check exact accepted native coordinates, without smoothing/interpolation."""
    points=np.asarray(points,float)
    if points.shape!=(145,3) or not np.isfinite(points).all() or abs(points[:,1]-g.z_A).max()>1e-4:
        return {"valid":False,"reason":"incomplete_or_off_grid"},None
    radii=g.radius(points)
    dense=np.concatenate([a+np.linspace(0,1,5)[:,None]*(b-a) for a,b in zip(points[:-1],points[1:])])
    margin=float(g.margin(dense).min())
    segment=min(g.segment_min(a,b) for a,b in zip(points[:-1],points[1:]))
    steps=np.linalg.norm(np.diff(points[:,[0,2]],axis=0),axis=1)
    valid=bool(radii.min()>=-1e-7 and margin>=-1e-7 and segment>=-1e-7 and steps.max()<=2*DZ+1e-5)
    return {"valid":valid,"reason":"accepted" if valid else "geometry_violation","min_clearance_A":float(radii.min()),"min_envelope_margin_A":margin,
            "min_segment_clearance_A":segment,"max_lateral_step_A":float(steps.max()),
            "score_A2":float(radii.sum()*DZ-.5*(steps**2).sum()/DZ)},radii


def run_profile(prepared,build,out,timeout=90):
    prepared,build,out=map(lambda p:Path(p).resolve(),[prepared,build,out])
    if out.exists() and any(out.iterdir()):raise ValueError("Output directory must be new or empty")
    out.mkdir(parents=True,exist_ok=True)
    g=Geometry(prepared);records=[];best=None
    binaries={family:build/family/"exe/hole" for family in ["base","central","taper","guide"]}
    for p in binaries.values():
        if not p.is_file():raise FileNotFoundError(p)
    for index,(family,start,lam,central,guide) in enumerate(portfolio(g)):
        dest=out/"runs"/f"{index:03d}_{family}";dest.mkdir(parents=True)
        for name in ["protein.pdb","matched.rad","envelope.dat"]:shutil.copyfile(prepared/name,dest/name)
        (dest/"constraints.in").write_text(f"2 0 2 {lam} {LOW} {HIGH}\n")
        if central:(dest/"centrality.in").write_text(" ".join(map(str,central))+"\n")
        if guide:(dest/"guidance.in").write_text(" ".join(map(str,guide))+"\n")
        text="\n".join(["coord protein.pdb","radius matched.rad","sphpdb spheres.sph","cvect 0 1 0",
           "cpoint "+" ".join(f"{x:.10f}" for x in start),f"sample {DZ:.12f}","raseed 123456",
           "mcstep 3000","mcdisp 0.1","mckt 0.1","endrad 15","shorto 1"])+"\n"
        (dest/"hole.inp").write_text(text)
        with (dest/"hole.out").open("w") as log:
            try:
                proc=subprocess.run([str(binaries[family])],input=text,text=True,cwd=dest,stdout=log,stderr=subprocess.STDOUT,timeout=timeout)
                ret=proc.returncode
            except subprocess.TimeoutExpired:ret=-999
        info={"index":index,"family":family,"returncode":ret,"valid":False,"reason":"missing_centers"}
        p=dest/"accepted_centers.txt"
        if p.exists() and p.stat().st_size:
            raw=np.loadtxt(p,ndmin=2);points=np.full((145,3),np.nan)
            for v in raw:
                j=int(round((v[1]-LOW)/DZ))
                if 0<=j<145:points[j]=v
            checks,radii=assess(g,points);info.update(checks)
            info["valid"]=checks["valid"] and ret==0
            if info["valid"] and (best is None or info["score_A2"]>best[0]["score_A2"]):
                best=(info.copy(),points.copy(),radii.copy())
        records.append(info)
        if len(records)%40==0:
            print(f"HOLE searches: {len(records)}, valid: {sum(r['valid'] for r in records)}",flush=True)
    summary={"runs":len(records),"valid_runs":sum(r["valid"] for r in records),"seed":123456,
       "binary_sha256":{key:hashlib.sha256(p.read_bytes()).hexdigest() for key,p in binaries.items()},
       "input_sha256":{name:hashlib.sha256((prepared/name).read_bytes()).hexdigest() for name in ["geometry.npz","protein.pdb","matched.rad","envelope.dat"]},
       "selection":"maximum sum(radius)*dz - 0.5 A * sum(lateral_step**2)/dz; complete valid native paths only",
       "candidates":records,"success":best is not None}
    if best:
        info,points,radii=best;summary["selected"]=info
        np.savez_compressed(out/"profile.npz",centers_A=points,radius_A=radii,z_A=g.z_A)
        np.savetxt(out/"profile.csv",np.c_[g.z_A,points[:,0],points[:,2],radii],delimiter=",",header="height_A,lateral_x_A,lateral_z_A,radius_A",comments="")
    (out/"provenance.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    if best is None:raise RuntimeError("No complete valid HOLE path; see provenance.json; no missing layers filled")
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared",required=True);p.add_argument("--build-dir",required=True);p.add_argument("--out",required=True)
    args=p.parse_args();r=run_profile(args.prepared,args.build_dir,args.out)
    print(json.dumps({k:r[k] for k in ["runs","valid_runs","success","selected"]},indent=2))

if __name__ == "__main__":
    main()
