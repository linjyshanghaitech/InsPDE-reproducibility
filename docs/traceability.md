# Manuscript crosswalk

This checkout follows the figure and table numbering of the InsPDE manuscript
(main revision 361, supplement revision 118). Record the exact checkout with
`git rev-parse HEAD`. Use the commit ID when citing or comparing results.

| Article location | Evidence in this checkout | Scope |
|---|---|---|
| Figure 1 | [Workflow](assets/inspde_workflow.png) | Duration is accumulated after splitting MD records by chain. |
| Figure 2A, S5A, S6, Note 2 | [IPDE00047065](../adaptive_sampling/examples/IPDE00047065), [sampling code](../adaptive_sampling/workflow.py) | Full metrics to frame IDs, weights and expected KDE error. A particular website draw may use another seed key. |
| Figure 5B | [Single-frame procedure](../gpcr_hole_cavity/README.md), [reference run](../gpcr_hole_cavity/examples/IPDE00038001_frame668_run.json) | One core profile. Reproducing the entire panel requires neighborhood sampling, weighting and additional frames. |
| Figure 6B, S15A | [Template choices](../ensemble_docking/template_selection.csv) | 43 initial medoids and 40 retained batches, including the retrospective tie-break. |
| Figure S15B | [Per-method counts](../ensemble_docking/batch_summary.csv), [inputs](../ensemble_docking/README.md) | Candidates and retained representatives at different stages. |
| Figures 6C, S15C, S16, Tables S6, S7 and S9 | [PDF check](../ensemble_docking/check_tables.py) | Checks 9 activities and 20 correlation coefficients against printed values. |
| Figure 6F and S17 | [Batch 01 inputs](../ensemble_docking/provenance.json) | Five paired HMS-101 input examples. Predictions and paired structures are external. |
| Figures 6C–F, S17–S19 | [Cluster representatives](../ensemble_docking/representatives.csv) | Cluster sizes, pose identifiers, scores, Pocket8 distances and PAL RMSD to the GT pose. |
| Table S8, IDH1 regional pockets | [Corrected residue numbers](../ensemble_docking/pocket_residues.csv) | One-based query positions and 3INM chain B positions, with residue identities. |

## Reading the docking counts

Both [Static](../ensemble_docking/glide/static/dock.in) and
[InsPDE](../ensemble_docking/glide/ensemble/dock.in) Glide SP inputs set
`POSTDOCK_NPOSE` to 40. Figure S15B reports the representatives retained
after selection within each batch. Across 40 batches per ligand and receptor
condition, Glide SP retained up to five per batch (up to 200 total), and
each AI method retained five per batch (200 total). Eligible poses in
Table S9 also pass PoseBusters and Pocket8 and have finite GlideScores.

The selection and scoring steps below follow the analysis records.
PCA displays the selected templates. K-means uses aligned pocket-backbone
coordinates. The [template notes](../ensemble_docking/README.md#receptor-templates-figure-6b-and-figure-s15a)
explain how Boltz2 pose recovery informed one tied choice. The [Pocket8 implementation](../ensemble_docking/pocket8.py)
selects the lowest-GlideScore representative of the largest cluster, with
lower GlideScore breaking size ties. The [table check](../ensemble_docking/check_tables.py)
uses one score per eligible ligand within each method and condition.
For mapping, start from the 407-residue sequence. Supplement revision 118 corrects both
columns of Table S8 to match the analysis map. Each number in revision 117
was three positions too high. The corrected table pairs InsPDE Arg106 with
3INM chain B Arg109. The change leaves the analysis and Table S7 unchanged.
The earlier PDF hashes are retained under `historical_docking_sources`.

## Evidence and file identity

[Source fingerprints](sources.json) identify the source figure PDFs and
original analysis exports using SHA-256. PDF clips use points from the top
left and were rendered with an isotropic scale of 3. The website landscape
SVG is a separate illustration inherited from commit
[4b3ccad](https://github.com/linjyshanghaitech/InsPDE-reproducibility/tree/4b3ccadd74178df807207cc92f05db9b82a6f6ee).
The archived workflow name in docking provenance identifies an earlier
source file and retains its original numbering.

The [supplement source history](sources.json) records the original Figure S18 PDFs
for revisions 90–92. The workflow now appears in Figure S15. Revision 90 labeled the five-pose limit as
`POSTDOCK_NPOSE`. Revision 91 corrected the label and the Glide SP totals.
Revision 92 clarified the counts for all five methods in the caption.
The Figure S5 layout has its own revision number because it is included
from a separate TeX file.

The `docking_sources` hashes identify the current Figure 6 and SI assets.
The older figure clips retain the original rendering provenance.
The `historical_analysis_sources` hashes document the superseded analysis.
The full analysis exports are external. Their fingerprints allow an author
or reader with a copy to identify the same inputs. To check a source file,
run `sha256sum FILE` and compare the digest with the matching entry.

- `all43_cluster_assignments.csv` supplies the original rank, Lite frame,
  K-means cluster, size, retention flag and selected template.
- `all_batch_selection_audit.csv` supplies the raw and selected counts.
  Each summary row covers 9 ligands × 40 paired batches for one method and
  condition. Totals precede the score and PoseBusters filters.
- `assignments.csv` supplies the per-pose Pocket8 distances, scores,
  recovery RMSDs and archived labels. The 45 matrices in `sidechain/`
  use pose IDs in ascending lexical order within each method–ligand pair.
  Matrix entries are pairwise PAL RMSDs in Å. AF3 and Boltz2 use full
  predicted coordinates for regional geometry with the original frozen
  scores and validation flags.

In [docking provenance](../ensemble_docking/provenance.json), `source_sha256`
refers to an original input before paths were replaced. `release_sha256`
refers to the distributed copy. The sampling example records its metric
hashes in [expected.json](../adaptive_sampling/examples/IPDE00047065/expected.json).
The HOLE reference identifies the input hashes separately from the
compiler-dependent executable and output hashes.


## Verify archived docking exports

Place the files named in `analysis_sources` under a common directory,
preserving the `sidechain/` subdirectory. To check the manuscript too,
install the [PDF dependency](../ensemble_docking/requirements-pdf.txt).

```bash
python -m ensemble_docking.verify_exports /path/to/exports --supplement /path/to/SI.pdf
```

The audit checks SHA-256 fingerprints, template selection and counts for
3,600 batches. It replays the 8 Å filter from stored distances, fits
condition-specific clusters from the matrices and verifies every archived
label and representative. It does not rerun docking or require raw coordinates.
For the earlier export format see [the archived audit](https://github.com/linjyshanghaitech/InsPDE-reproducibility/tree/adcc58e87092626c23c0354257412ef3f467333d).
