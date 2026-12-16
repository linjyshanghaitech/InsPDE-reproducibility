# Measure a GPCR cavity

Calculate the cavity radius at 145 heights along a constrained HOLE path
for one protein frame. The output is a CSV with distances in Å.

## Build HOLE2

Complete the [Python setup](../README.md#install). Install Git, GCC, GNU Fortran
(with `-fallow-argument-mismatch` support), make, patch, ar and ranlib.
Run from the repository root with new or empty output directories.

```bash
git clone https://github.com/osmart/hole2.git inputs/hole2
git -C inputs/hole2 checkout a8eaf6121ba66625446933f4acd7d6aa336dbb47
python -m gpcr_hole_cavity.build --source inputs/hole2 --build-dir outputs/hole
```

## Profile one frame

Download the Full archive for [IPDE00038001](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00038001).
Place `pdb.pdb` and `traj_all_aligned.xtc` in `inputs/`.
The bundled mapping and orientation apply only to frame 668 of this entry.

```bash
python -m gpcr_hole_cavity.prepare \
  --pdb inputs/pdb.pdb --xtc inputs/traj_all_aligned.xtc --frame 668 \
  --mapping gpcr_hole_cavity/examples/IPDE00038001_frame668.json \
  --out outputs/prepared
python -m gpcr_hole_cavity.profile --prepared outputs/prepared \
  --build-dir outputs/hole --out outputs/profile
```

Plot `radius_A` against `height_A` from `outputs/profile/profile.csv`.
The [reference run](examples/IPDE00038001_frame668_run.json) spans 1.20–5.41 Å.
If no path passes the checks, inspect `outputs/profile/runs/`.

## Verify the output

```bash
python -m gpcr_hole_cavity.verify_profile --prepared outputs/prepared \
  --build-dir outputs/hole --profile outputs/profile
```

For other frames, supply your own orientation and TM1–TM7 Cα mapping.
The [preparation code](prepare.py) takes zero-based atom indices and uses
the Y axis for height. The CLI counts frames from 1.

Please cite the [original HOLE method](https://doi.org/10.1016/S0263-7855(97)00009-X).
Keep the [license](third_party/HOLE_LICENSE) and [notice](third_party/NOTICE)
when redistributing modified HOLE software.
