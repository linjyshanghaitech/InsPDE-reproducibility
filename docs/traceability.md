# Manuscript crosswalk

This checkout follows the figure and table numbering of the InsPDE manuscript
(main revision 333, supplement revision 92). Record the exact checkout with
`git rev-parse HEAD`. Use the commit ID when citing or comparing results.

| Article location | Evidence in this checkout | Scope |
|---|---|---|
| Figure 1 | [Workflow](assets/inspde_workflow.png) | Duration is accumulated after splitting MD records by chain. |
| Figure 2A, S5A, S6, Note 2 | [IPDE00047065](../adaptive_sampling/examples/IPDE00047065), [sampling code](../adaptive_sampling/workflow.py) | Full metrics to frame IDs, weights and expected KDE error. A particular website draw may use another seed key. |
| Figure 5B | [Single-frame procedure](../gpcr_hole_cavity/README.md), [reference run](../gpcr_hole_cavity/examples/IPDE00038001_frame668_run.json) | One core profile. Reproducing the entire panel requires neighborhood sampling, weighting and additional frames. |
| Figure 6B, S18A | [Template choices](../ensemble_docking/template_selection.csv) | 43 initial medoids and 40 retained batches, including the retrospective tie-break. |
| Figure S18B | [Per-method counts](../ensemble_docking/batch_summary.csv), [inputs](../ensemble_docking/README.md) | Candidates and retained representatives at different stages. |
| Figures 6C, S18C, S19, Tables S6, S7 and S9 | [PDF check](../ensemble_docking/check_tables.py) | Checks 9 activities and 20 correlation coefficients against printed values. |
| Figure 6F and S20 | [Batch 01 inputs](../ensemble_docking/provenance.json) | Five paired HMS-101 input examples. Predictions and paired structures are external. |

## Reading the docking counts

Both [Static](../ensemble_docking/glide/static/dock.in) and
[InsPDE](../ensemble_docking/glide/ensemble/dock.in) Glide SP inputs set
`POSTDOCK_NPOSE` to 40. Figure S18B reports the representatives retained
after selection within each batch. Across 40 batches per ligand and receptor
condition, Glide SP retained up to five per batch (up to 200 total), and
each AI method retained five per batch (200 total). Eligible poses in
Table S9 have additionally passed score and quality filters.

The selection and scoring steps below follow the analysis records.
PCA displays the selected templates. K-means uses aligned pocket-backbone
coordinates. The [template notes](../ensemble_docking/README.md#receptor-templates-figure-6b-and-figure-s18a)
explain how Boltz2 pose recovery informed one tied choice. For score–activity
analysis, each PAL cluster contributes its best-scoring pose. The metric is
the negative mean of up to five such scores. All nine ligands contribute even
when a condition has fewer than five representatives.

## Evidence and file identity

[Source fingerprints](sources.json) identify the source figure PDFs and
original analysis exports using SHA-256. PDF clips use points from the top
left and were rendered with an isotropic scale of 3. The website landscape
SVG is a separate illustration inherited from commit
[4b3ccad](https://github.com/linjyshanghaitech/InsPDE-reproducibility/tree/4b3ccadd74178df807207cc92f05db9b82a6f6ee).
The archived workflow name in docking provenance identifies an earlier
source file and retains its original numbering.

The [supplement source history](sources.json) records the Figure S18 PDF
for each revision of `SI.tex`. Revision 90 labeled the five-pose limit as
`POSTDOCK_NPOSE`. Revision 91 corrected the label and the Glide SP totals.
Revision 92 clarified the counts for all five methods in the caption.
The Figure S5 layout has its own revision number because it is included
from a separate TeX file.

The full analysis exports are external. Their fingerprints allow an author
or reader with a copy to identify the same inputs. To check a source file,
run `sha256sum FILE` and compare the digest with the matching entry.

- `all43_cluster_assignments.csv` supplies the original rank, Lite frame,
  K-means cluster, size, retention flag and selected template.
- `all_batch_selection_audit.csv` supplies the raw and selected counts.
  Each summary row covers 9 ligands × 40 paired batches for one method and
  condition. Totals precede the score and PoseBusters filters.
- The PAL-only winner, paired-point and correlation exports cover multiple
  systems. The IDH1 subset contains 850 cluster winners and 90 ligand,
  method and condition combinations. The public PDF check needs only the
  supplement. It uses scores printed to three decimals, so it cannot recover
  per-pose values.

In [docking provenance](../ensemble_docking/provenance.json), `source_sha256`
refers to an original input before paths were replaced. `release_sha256`
refers to the distributed copy. The sampling example records its metric
hashes in [expected.json](../adaptive_sampling/examples/IPDE00047065/expected.json).
The HOLE reference identifies the input hashes separately from the
compiler-dependent executable and output hashes.


## Verify archived docking exports

Holders of the five CSV files named in `analysis_sources` can place them
together in a directory and run the [export audit](../ensemble_docking/verify_exports.py)
from the repository root. The supplement is optional and requires the
[PDF dependency](../ensemble_docking/requirements-pdf.txt).

```bash
python -m ensemble_docking.verify_exports /path/to/exports --supplement /path/to/SI.pdf
```

The audit checks file identity, retained frame choices, both conditions of
each batch, the source task for each cluster winner, the negative mean
GlideScore and both correlation coefficients. With the PDF, it also compares
each of the 90 eligible counts, scores, recovery flags and activities to the
printed tables at their reported precision.

The paired-point export's `success` field covers all cluster winners.
Table S9 counts only winners selected for the score (up to five). The audit
calculates the two endpoints separately. For example, the Static PhysDock
prediction for Zheng compound 3 has a hit at rank 8. It does not count as
Top5 recovery.
