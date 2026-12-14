# Constrained HOLE single-frame profiles

This module adds geometric constraints to HOLE's native layer-by-layer simulated
annealing through C hooks and a Fortran patch.

![Constrained HOLE cavity profiles and representative human A2A receptor structures](../docs/assets/gpcr_hole_cavity_figure_5b.png)

*Figure 5B. Receptor-balanced cavity-radius profiles for five human class A
GPCR neighborhoods, with representative human A2A snapshots showing the selected
HOLE-path radius envelopes. Heights are relative to BW6.44 Cα. Bands, strokes
and shading show the 45th–55th, 25th–75th and 5th–95th weighted percentile ranges.
The demo below covers single-frame core profiles, excluding terminal extensions
and cohort analyses.*

## Build

Install C/GNU Fortran compilers, make, patch, ar and ranlib. GNU Fortran must
support `-fallow-argument-mismatch`. Obtain the HOLE2 source from
https://github.com/osmart/hole2 at commit
`a8eaf6121ba66625446933f4acd7d6aa336dbb47`. Keep upstream licensing files with that
checkout. From the release repository root:

```bash
python -m gpcr_hole_cavity.build --source /path/to/hole2 --build-dir /path/to/new_hole_build --fc gfortran
```

The builder checks `holcal.f`, applies the patch and builds base, central, taper
and guide variants, recording logs and hashes. Use the exact upstream revision
in `patches/upstream.json`; the file hash does not verify the entire checkout.
Compiler runtime libraries must remain available.

## Official frame example

Manually download the **Full** topology and aligned trajectory for
[IPDE00038001](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00038001).
Use one-based Full frame **668**, a separate single-frame example.
Figure 5B illustrates P3 with IPDE00055542 frame 904. The example here tests
the same profile calculation on a different frame. Download both files before running the example. `examples/IPDE00038001_frame668.json` supplies the seven-helix CA mapping
and the frozen transform for that exact topology/frame. Verify the topology hash
recorded in it. The stored transform represents a Kabsch fit of shared
identity-matched TM1–TM5/TM7 CA atoms, excluding landmark positions, to the
production reference; height zero is the 6.44 CA. It is not a reusable transform for other frames.
Install the shared dependencies with `python -m pip install -r requirements.txt`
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
The ranking weight is empirical. Radii represent atom-surface clearance, not
restraint energies; selection does not read cached reference paths or radii.

`profile.npz`/`profile.csv` retain all 145 heights, accepted centers and physical
radii. The runner reads high-precision `accepted_centers.txt`, without interpolation,
smoothing or correction of radii. `provenance.json` records every candidate,
validity checks, selected path and input/binary hashes; `runs/` retains native logs.
If no complete valid path exists, it exits with an error and retains diagnostics.

## Verify a profile

Check the input and executable hashes, compare the CSV with the NPZ, and
independently recompute all 145 radii from the distance between each probe
center and the nearest heavy-atom van der Waals surface.

```bash
python -m gpcr_hole_cavity.verify_profile --prepared /path/to/new_prepared --build-dir /path/to/new_hole_build --profile /path/to/new_profile
```

## Reference run

For the example above, the reference run completed 328 searches, found 318
valid paths and selected central candidate 81. Radii span 1.19864–5.41304 Å.
[Reference fingerprints](examples/IPDE00038001_frame668_run.json) identify
the input files, executable builds and output CSV. Compiler and floating-point
differences can affect candidate selection. Compare file hashes only for
identical inputs and builds.

## HOLE attribution and citation

Please cite the original HOLE method:

Smart, O. S., Neduvelil, J. G., Wang, X., Wallace, B. A. & Sansom, M. S. P.
(1996). HOLE: A program for the analysis of the pore dimensions of ion channel
structural models. *Journal of Molecular Graphics* **14**(6), 354–360, 376.
[doi:10.1016/S0263-7855(97)00009-X](https://doi.org/10.1016/S0263-7855(97)00009-X).

Retain the upstream [license](third_party/HOLE_LICENSE) and
[attribution](third_party/NOTICE) when distributing modified HOLE software.
