# Constrained HOLE single-frame profiles

This package retains HOLE's native layer-by-layer simulated annealing. It adds
geometric rejection and optional search restraints through small C hooks and a
Fortran patch. It is a modified HOLE workflow; standard HOLE alone does not apply
these constraints. No custom DP/SLSQP cavity solver is used here.

![Constrained HOLE cavity profiles and representative human A2A receptor structures](../docs/assets/gpcr_hole_cavity_figure4b.png)

*Main Figure 4B: receptor-balanced cavity-radius profiles for five human class A
GPCR neighborhoods, with representative human A2A snapshots showing the selected
HOLE-path radius envelopes. Heights are relative to BW6.44 Cα. Bands, strokes
and shading show the 45–55%, 25–75% and 5–95% weighted percentile ranges.
This panel illustrates the manuscript analysis; the single-frame demo below
reproduces the core-profile calculation, not the full cohort analysis.*

## Build

Install a C compiler, GNU Fortran, make and patch. Obtain the HOLE2 source from
https://github.com/osmart/hole2 at commit
`a8eaf6121ba66625446933f4acd7d6aa336dbb47`. Keep upstream licensing files with that
checkout. From the release repository root:

```bash
python -m gpcr_hole_cavity.build --source /path/to/hole2 --build-dir /path/to/new_hole_build --fc gfortran
```

The builder verifies the original `holcal.f` hash, applies the inspectable patch,
and builds base, central, taper and guide variants from clean objects. An explicit
`--fc /path/to/gfortran` accepts an existing compiler; no compiler or binary is
redistributed. Logs and binary/source hashes are recorded in the build directory.
The source snapshot hash and commit reference are recorded in `patches/upstream.json`.
The hash check certifies the patched source file; the full upstream checkout must
still be the specified revision. HOLE's Apache 2.0 license and an attribution
notice are retained in `third_party/`.

## Official frame example

Manually download the **Full** topology and aligned trajectory for
[IPDE00038001](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00038001).
Use one-based Full frame **668**, the P3 representative. No structure or trajectory
is bundled. `examples/IPDE00038001_frame668.json` supplies the seven-helix CA mapping
and the frozen transform for that exact topology/frame. Verify the topology hash
recorded in it. The transform was derived by Kabsch fitting shared identity-matched
TM1–TM5/TM7 CA atoms, excluding landmark positions, to the production reference;
height zero is the 6.44 CA. It is not a reusable transform for other frames.
Install the extraction dependencies with `python -m pip install -r requirements-cavity.txt`
from the project root, then:

```bash
python -m gpcr_hole_cavity.prepare --pdb /path/to/pdb.pdb --xtc /path/to/traj_all_aligned.xtc --frame 668 --mapping gpcr_hole_cavity/examples/IPDE00038001_frame668.json --out /path/to/new_prepared
python -m gpcr_hole_cavity.profile --prepared /path/to/new_prepared --build-dir /path/to/new_hole_build --out /path/to/new_profile
```

For other frames, supply an appropriate orientation and explicit TM1..TM7 CA atom
mapping. The Python `prepare(xyz_A, elements, helices, out)` API takes coordinates
already in the HOLE frame; `helices` maps each TM to zero-based CA atom indices in
the complete input atom array. Coordinates are in Å and are rounded to 0.001 Å,
matching the production geometry. Coordinate 1 (Y) is height; coordinates 0 and 2
are lateral. The input protein heavy atoms should be the same protein-only atom
set used for the structural analysis. Hydrogen/deuterium atoms are excluded.
Element-based radii (Å): C 1.85, N 1.75, O 1.65, S 2.00, P 2.10; unrecognized
elements follow the production carbon fallback. Atom aliases make HOLE radius
assignment unambiguous. Seven-helix envelopes are convex hulls of locally fitted
helix centers with a 3 Å Gaussian weighting scale, sampled at quarter-layer spacing.

## Frozen search and selection

- Height −20.0 to 15.8 Å: 145 layers, dz=35.8/144 Å.
- Native MCSTEP=3000, MCDISP=0.1 Å, MCKT=0.1, RASEED=123456, ENDRAD=15 Å.
- Starts: layers 0/36/72/108/144; up to four nonoverlapping free-space probes per
  layer, 0.25 Å search grid, minimum 2 Å lateral separation, clearance >=0.05 Å.
- At most 328 runs: base 40, central 80, taper 160, endpoint-guided 48. Fewer
  starts produce fewer runs. Exact centrality/taper constants are in `profile.py`.
- Geometric checks: nonnegative atom clearance; centers and quarter-segment
  samples inside the seven-helix envelope; lateral steps <=2*dz; exact segment–atom
  clearance. Incomplete or invalid paths cannot win.

Complete valid paths maximize
`S = dz*sum(r_j) - beta*sum(||u_(j+1)-u_j||²)/dz`, where beta=0.5 Å, r is raw
atom-surface clearance and u=(x,z) is the lateral center. S has units Å².
The ranking weight was calibrated empirically; it is not a physical energy parameter.
Search restraint energies do not replace physical radius values. No cached
reference radius or reference path is read during search or path selection.

`profile.npz`/`profile.csv` retain all 145 heights, accepted centers and physical
radii. The runner reads high-precision `accepted_centers.txt`, without interpolation,
smoothing or correction of radii. `provenance.json` records every candidate,
validity checks, selected path and input/binary hashes; `runs/` retains native logs.
If no complete valid path exists, it exits with an error and retains diagnostics.

This module covers the 145-layer core profile. Terminal extension analyses in the
paper used a separate anchored native-HOLE search; they are not reproduced by this
core-profile demo. Cohort scheduling, plotting and statistics are outside this module.

## HOLE attribution and citation

This module builds and invokes a source-modified version of
[HOLE2](https://github.com/osmart/hole2). Please cite the original HOLE method
when publishing results obtained with this module:

Smart, O. S., Neduvelil, J. G., Wang, X., Wallace, B. A. & Sansom, M. S. P.
(1996). HOLE: A program for the analysis of the pore dimensions of ion channel
structural models. *Journal of Molecular Graphics* **14**(6), 354–360, 376.
[doi:10.1016/S0263-7855(97)00009-X](https://doi.org/10.1016/S0263-7855(97)00009-X).

The InsPDE wrappers and geometric constraints are additions to HOLE. Upstream
license and attribution are retained in [third_party/HOLE_LICENSE](third_party/HOLE_LICENSE)
and [third_party/NOTICE](third_party/NOTICE); citing the method does not replace
those license obligations. The pinned source revision is in
[patches/upstream.json](patches/upstream.json).
