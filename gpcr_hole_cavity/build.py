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
"""Build four HOLE variants from a verified, user-supplied upstream checkout."""
import argparse
import difflib
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, help="Pinned upstream HOLE2 checkout")
    parser.add_argument("--build-dir", required=True, help="New/empty directory")
    parser.add_argument("--fc", default="gfortran")
    parser.add_argument("--cc", default="gcc")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    source, build = Path(args.source).resolve(), Path(args.build_dir).resolve()
    if build == source or source in build.parents:
        parser.error("Keep the build directory outside the upstream source tree")
    if build.exists() and any(build.iterdir()):
        parser.error("Build directory must be new or empty")
    pin = json.loads((root/"patches/upstream.json").read_text())
    raw = (source/"src/holcal.f").read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin["holcal_f_sha256"]:
        parser.error("Upstream holcal.f differs from the pinned source; patch not applied")
    build.mkdir(parents=True, exist_ok=True)
    manifests = []
    for family in ["base", "central", "taper", "guide"]:
        dest = build/family
        shutil.copytree(source, dest, ignore=shutil.ignore_patterns(".git", "*.o", "*.a", "*.exe"))
        # Force a clean binary and object build, including pre-existing upstream executables.
        for p in (dest/"exe").iterdir():
            if p.is_file(): p.unlink()
        subprocess.run(["patch", "-p1", "-i", str(root/"patches/holcal.f.diff")], cwd=dest, check=True, stdout=subprocess.DEVNULL)
        if hashlib.sha256((dest/"src/holcal.f").read_bytes()).hexdigest() != pin["patched_holcal_f_sha256"]:
            raise RuntimeError("Patched source hash mismatch")
        src = dest/"src"
        shutil.copyfile(root/f"hooks/{family}.c", src/"custom_constraints.c")
        make = (src/"Makefile").read_text()
        if make.count("FILES :=  addend.o") != 1: raise RuntimeError("Unexpected upstream Makefile")
        make = make.replace("FILES :=  addend.o", "FILES := custom_constraints.o addend.o")
        make += "\ncustom_constraints.o: custom_constraints.c\n\t$(CC) -O3 -c custom_constraints.c -o custom_constraints.o\n\t$(AR) -rcv hole.a custom_constraints.o\n"
        (src/"Makefile").write_text(make)
        flags = "-O2 -fd-lines-as-comments -fbackslash -std=legacy -ffixed-line-length-none -fallow-argument-mismatch"
        cmd = ["make", "-j1", "../exe/hole", f"FC={args.fc}", f"CC={args.cc}", f"FFLAGS={flags}"]
        with (build/f"{family}.log").open("w") as log:
            subprocess.run(cmd, cwd=src, stdout=log, stderr=subprocess.STDOUT, check=True)
        binary = dest/"exe/hole"
        manifests.append({"family":family,"binary_sha256":hashlib.sha256(binary.read_bytes()).hexdigest(),"command":cmd,
                          "hook_sha256":hashlib.sha256((src/"custom_constraints.c").read_bytes()).hexdigest()})
    (build/"manifest.json").write_text(json.dumps({"upstream":pin,"variants":manifests},indent=2)+"\n")
    print(build)

if __name__ == "__main__":
    main()
