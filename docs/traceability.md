# Reproduction notes

Run `python -m unittest discover -s tests -v` from the repository root to check
the bundled examples. Record `git rev-parse HEAD` to identify your checkout.
[Source hashes](sources.json) identify the archived inputs and earlier revisions.

| Result | Files to check |
|---|---|
| Figure 1 | [Workflow](assets/inspde_workflow.png). MD time is counted per chain. |
| Figure 2A, S5–S6 | [Sampling example](../adaptive_sampling/examples/IPDE00047065/expected.json) and [workflow diagram](assets/adaptive_sampling_figure_2a.png) |
| Figure 5B | [Single-frame example](../gpcr_hole_cavity/README.md) and [reference profile metadata](../gpcr_hole_cavity/examples/IPDE00038001_frame668_run.json) |
| Figures 6 and S15–S19 | [Template selection](../ensemble_docking/template_selection.csv), [batch counts](../ensemble_docking/batch_summary.csv) and [representatives](../ensemble_docking/representatives.csv) |
| Tables S6–S9 | [Activity and score checks](../ensemble_docking/check_tables.py) and [S8 residue map](../ensemble_docking/pocket_residues.csv) |

## Sampling and cavity profiles

IPDE00047065 yields 97 frames in 95 strata with an expected relative RMS
density error of 9.931%. For density reconstruction, use the sampling weights
and the Full bandwidth. Frame IDs depend on the case key and seed.
The website uses the original directory name as its key.

The [cavity panel](assets/gpcr_hole_cavity_figure_5b.png) combines multiple
frames. The demo computes one core profile for IPDE00038001, frame 668.
The [search code](../gpcr_hole_cavity/profile.py) defines the path constraints
and ranking. Compiler differences can change the winning path.

## Docking

- **Templates.** Of 103 conformations, 76 passed screening and 43 medoids
  were docked. Retrospective clustering retained 40 batches per condition,
  excluding 27, 28 and 31. Boltz2 Top20 pose recovery informed one tie-break
  (frame 9525 over 19858). Ligand potencies did not enter this choice.
- **Inputs.** [Batch 01](../ensemble_docking/provenance.json) pairs 3INM chain B
  with Lite frame 8844. Keep original batch numbers for AI seeds
  (`2026103700 + batch`). Up to five candidates per batch enter filtering.
- **Scores.** Use the Glide SP score on each final pose. For Glide SP poses,
  read `r_i_glide_gscore` from `candidates.sdf`. For the four AI methods,
  use [in-place scoring](../ensemble_docking/scoring/inplace.in) on the paired receptor.
- **Filtering.** Of 10,517 PoseBusters-valid poses with finite scores, 6,704
  pass [Pocket8](../ensemble_docking/pocket8.py). After regional backbone
  alignment, every ligand heavy atom must lie within 8 Å of a pocket protein
  heavy atom in at least one reference from that region. Different ligand
  atoms may match different references. InsPDE Arg106 maps to 3INM Arg109.
- **Selection.** Cluster pooled pocket-aligned ligand RMSD profiles separately
  by condition. Use five clusters or one per pose if fewer than five qualify.
  Select the lowest GlideScore in the largest cluster, breaking size ties
  by lower score. Table S9 reports raw GlideScore. Correlations use its negative.
  Recovery requires any cluster representative to have PAL RMSD below 2 Å.

## Verify archived docking exports

The full exports are external. Preserve the file layout in
`analysis_sources` in [sources.json](sources.json), including `sidechain/`.
Install the [PDF dependency](../ensemble_docking/requirements-pdf.txt) to
include the supplement in the check.

```bash
python -m ensemble_docking.verify_exports /path/to/exports --supplement /path/to/SI.pdf
```

The audit verifies hashes and replays filtering and clustering using saved
distances and matrices. AF3 and Boltz2 use full predicted coordinates for
regional geometry with archived scores and validation flags.
