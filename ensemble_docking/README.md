# IDH1 R132H docking inputs and score checks

Figure 6F shows **HMS-101** (PDB 6Q6F, ligand HJQ). Each method has one
`static/` and one `ensemble/` example from original batch 01. Static uses
3INM chain B. InsPDE uses frame 8844 from
[IPDL00026884](https://intpdd.slst.shanghaitech.edu.cn/inspde-lite/case/IPDL00026884).
The paired AI seed is 2026103701. [provenance.json](provenance.json) records
the doubly protonated ligand, template mapping and original source hashes.
The filenames and configuration keys retain the run identifiers `HMS_101`
and `physdock1`.

## Receptor templates (Figure 6B and Figure S18A)

Of 103 sampled conformations, 76 passed the pocket screen against all nine
ground-truth (GT) references. Complete-linkage clustering yielded 43 medoids.
The predictions used those 43 original batches. A retrospective K-means fit
on aligned pocket-backbone coordinates grouped them into 40 clusters. PCA
provides the visualization.

[template_selection.csv](template_selection.csv) maps all 43 original batches
to Lite frame IDs, clusters and selected templates. Three clusters had two
geometrically tied medoids apiece. Of the eight possible combinations, the
analysis used Boltz2 Top20 GT pose recovery to resolve one tie, retaining
frame 9525 (batch 34) in place of frame 19858 (batch 28). This choice used
pose outcomes. The activity correlations and ligand potencies did not enter
the tie-break. The final Top5 recovery endpoint in Table S9 differs from
the Top20 criterion used for the retrospective choice.

Exclude batches 27, 28 and 31 in **both** conditions. Keep the original indices
when computing AI seeds as `2026103700 + original batch index`. Static repeats
one receptor. InsPDE uses a different template for each retained batch. The
GT complexes supply reference pockets, transferred ligand centroids for
Glide SP and PhysDock, and evaluation poses. They are excluded as templates.

## Two selection stages (Figure S18B–C)

```mermaid
flowchart TD
    A["40 paired batches per ligand and method in each condition"] --> B["Up to 40 raw candidates per batch"]
    B --> C["Within-batch selection of up to 5 representatives"]
    C --> D["Pool up to 200 representatives per condition"]
    D --> E["PoseBusters checks and finite GlideScores"]
    E --> F["Separate PAL profile clustering per condition, up to 10 clusters"]
    F --> G["Lowest GlideScore per cluster"]
    G --> H["Negative mean of up to 5 best cluster winners"]
```

| Method | Generation per batch |
|---|---|
| AF3, Boltz2, BioEmu2 | Request 40 candidates. |
| PhysDock | Accept up to 40 candidates in rounds of five, with at most 100 rounds. |
| Glide SP | Start from one prepared conformer. Both `POSES_PER_LIG` and `POSTDOCK_NPOSE` are 40. |

The first selection applies the PhysDock distance-profile KMeans5 procedure
within each batch. [batch_summary.csv](batch_summary.csv) summarizes 3,600
batches across nine ligands, two receptor conditions and five methods.
Glide SP generated more than five candidates in 629 of 720 batches. In the
SI revision described [here](../docs/traceability.md), the five-pose limit
in Figure S18B applies to retained representatives. For the original search
parameters see [Static](glide/static/dock.in) and [InsPDE](glide/ensemble/dock.in).

For the second selection, eligible poses from both conditions supply common
reference columns for pocket-aligned ligand (PAL) RMSD profiles. K-means
fits are separate for each ligand, method and condition. Each occupied
cluster contributes its lowest-GlideScore pose. Rank those winners by
ascending GlideScore. Use the negative arithmetic mean of the first five
GlideScores, or of all available winners when fewer than five remain.
For Table S9 recovery, at least one selected pose must have a symmetry-corrected
ligand heavy-atom RMSD below 2 Å to the GT after experimental 10 Å pocket
backbone alignment.

## Check Tables S6, S7 and S9

Run from the repository root with a text-searchable copy of the supplement.
This optional check reads the manuscript table layout directly.

```bash
python -m pip install -r ensemble_docking/requirements-pdf.txt
python -m ensemble_docking.check_tables /path/to/SI.pdf
```

With uv, install the optional file using `uv pip install -r ensemble_docking/requirements-pdf.txt`.
The check calculates pIC₅₀ as 9 − log₁₀(IC₅₀ in nM) from S6 and checks the
rounded S9 activities. The S6 estimates and mixture proxy are used as listed.
For each method and condition it uses the nine printed S9 scores to check
Pearson and Spearman correlations in S7 to three decimals (Figure 6C and
Figure S19). The calculation uses the full precision of the converted
activities. PDF layout changes or rounding at a boundary may require manual
review. This check starts from reported scores. It does not regenerate
poses, fit clusters or rerun scoring.

## Configuration files

- `af3/*/input.json`: native AF3 inputs with the original sequence, ligand,
  seed and template-index mappings; `runtime.yaml` records separate launch options.
- `boltz2/*/input.yaml`: native Boltz2 inputs with enforced templates
  (`force: true`, threshold 2 Å); `runtime.yaml` records command-line options.
- `physdock1/*/overrides.txt`: inference overrides for the project adapter.
  Pass the corresponding `pocket.json` as its first positional argument.
  The adapter derives the pocket mask from the recorded residue indices;
  a 10 Å sphere around the transferred reference-ligand centre defines that mask.
  Prepared system, CCD and MSA features remain required.
- `bioemu2/*/parameters.yaml`: parameter records for the InsPDE template-guided
  adaptation, rather than stock BioEmu2 CLI inputs. `template_mapping.json`
  supplies its 356-position reference mask; CB coordinates (CA for glycine)
  come from the corresponding receptor template.
- `glide/*/grid.in` and `dock.in`: original SP search settings with relative
  file paths. Inference grids use the recorded reference-pocket centres,
  a 10 Å inner box and a 20.25 Å outer box.
- `scoring/grid.in` and `inplace.in`: subsequent AI-pose scoring settings.

Replace `inputs/...`, `models/...` and `outputs/...` placeholders relative to
your working directory. The 407-residue query covers native IDH1 positions
4–410. AF3/Boltz2 templates retain the original 2,764 observed heavy atoms;
PhysDock/Glide inputs use 3,225 heavy atoms. Preserve the model-specific
template preparation and mappings. HMS-101 has no cofactor in these inputs.
Receptor coordinates, MSA files, prepared features, model weights and predicted
poses are not bundled; external programs require separate installation.

## In-place scoring

Glide-generated poses retain their native SP scores. AI poses use their paired
predicted receptors; PhysDock uses the existing paired relaxed coordinates.
Preparation assigns protein protonation at pH 7.4 and optimizes hydrogens while
preserving the supplied heavy-atom positions and ligand chemical state.

The IDH1 scoring grid is centred on the predicted target ligand's heavy-atom
centroid, with 10 Å and 30 Å inner and outer boxes. This differs from the
reference-centred inference grid. `DOCKING_METHOD inplace`, `POSTDOCK False`
and `POSTDOCKLIGMIN False` preserve the analyzed pose during scoring.
This step does not redock or optimize heavy atoms.

Offline tests check configuration consistency without launching predictions
or scoring.
