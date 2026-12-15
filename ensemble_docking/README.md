# IDH1 R132H docking inputs and score checks

Figure 6F shows **HMS-101** (PDB 6Q6F, ligand HJQ). Each method has one
`static/` and one `ensemble/` example from original batch 01. Static uses
3INM chain B. InsPDE uses frame 8844 from
[IPDL00026884](https://intpdd.slst.shanghaitech.edu.cn/inspde-lite/case/IPDL00026884).
The paired AI seed is 2026103701. [provenance.json](provenance.json) records
the doubly protonated ligand, template mapping and original source hashes.
The filenames and configuration keys retain the run identifiers `HMS_101`
and `physdock1`.

## Receptor templates (Figure 6B and Figure S15A)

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
the tie-break. The final recovery endpoint in Table S9 differs from
the Top20 criterion used for the retrospective choice.

Exclude batches 27, 28 and 31 in **both** conditions. Keep the original indices
when computing AI seeds as `2026103700 + original batch index`. Static repeats
one receptor. InsPDE uses a different template for each retained batch. The
GT complexes supply reference pockets, transferred ligand centroids for
Glide SP and PhysDock, and evaluation poses. They are excluded as templates.

## Two selection stages (Figure S15B–C)

```mermaid
flowchart TD
    A["40 paired batches per ligand and method in each condition"] --> B["Up to 40 raw candidates per batch"]
    B --> C["Within-batch selection of up to 5 representatives"]
    C --> D["Pool up to 200 representatives per condition"]
    D --> E["PoseBusters pass, finite GlideScore and Pocket8"]
    E --> F["PAL profile clustering per condition, K = 5 or singleton clusters"]
    F --> G["Lowest GlideScore per cluster"]
    G --> H["Largest cluster, lower GlideScore breaks ties"]
    H --> I["Negative GlideScore of one selected pose"]
```

| Method | Generation per batch |
|---|---|
| AF3, Boltz2, BioEmu2 | Request 40 candidates. |
| PhysDock | Accept up to 40 candidates in rounds of five, with at most 100 rounds. |
| Glide SP | Start from one prepared conformer. Both `POSES_PER_LIG` and `POSTDOCK_NPOSE` are 40. |

The first selection applies the PhysDock distance-profile KMeans5 procedure
within each batch. [batch_summary.csv](batch_summary.csv) summarizes 3,600
batches across nine ligands, two receptor conditions and five methods.
Glide SP generated more than five candidates in 629 of 720 batches.
Figure S15B summarizes the [retained counts](../docs/traceability.md#reading-the-docking-counts)
before quality filtering. See the [Static](glide/static/dock.in) and
[InsPDE](glide/ensemble/dock.in) inputs for the original search parameters.

## Pocket8 and residue numbering

[The residue map](pocket_residues.csv) lists 15, 33 and 17 positions in
regions A, B and C. The one-based 407-residue InsPDE sequence starts at
3INM residue 4. Add three exactly once to obtain the 3INM chain B number.
For example, sequence Arg106 corresponds to 3INM Arg109. Match residues by
sequence when the input uses another numbering convention.

For each PoseBusters-valid pose with a finite score, align the predicted receptor to each
ground-truth receptor in the assigned region using corresponding N, CA, C
and O atoms. For each predicted ligand heavy atom, find its nearest pocket
protein heavy atom over all those alignments. Different atoms can use
different references. The maximum of these minima must be at most 8 Å.
The test includes backbone and side-chain heavy atoms and excludes GT ligand
atoms. The GT controls in [ligands.csv](ligands.csv) reach 7.062 Å for
Zheng compound 3 and 6.795 Å for IDH146. Eight is the smallest whole-Å
cutoff retaining all nine controls.

[regional_atoms and pocket_distance](pocket8.py) accept heavy-atom coordinates
in Å. Pass residue dictionaries keyed by position and then atom name, and
use the same regional order for every receptor. For example:

```python
from ensemble_docking.pocket8 import regional_atoms, pocket_distance

backbone, _ = regional_atoms(predicted_residues, region, "InsPDE")
refs = [regional_atoms(gt, region, "InsPDE") for gt in aligned_numbering_gt_residues]
distance = pocket_distance(predicted_ligand_xyz, backbone, refs)
```

## Scoring and recovery (Figures 6C–F and S15C–S19)

Start with 10,517 PoseBusters-valid, finite-score poses from the retained
batches. Pocket8 leaves 6,704. For each method and ligand, pool the eligible
Static and InsPDE poses as reference columns of the pairwise pocket-aligned
ligand (PAL) RMSD matrix. Divide by the archived ligand scale times the
square root of the pooled count. Fit rows separately by condition with
K-means (K = 5, Lloyd, 50 starts, seed 0). With at most five poses, each
forms a singleton. The 2D PCA projections are for display only.

Each cluster contributes its lowest-GlideScore pose. Choose the largest
cluster, breaking size ties by lower GlideScore, then by pose ID.
The selected pose supplies both the score and the reference for diversity
calculations. Table S9 reports its **negative GlideScore**. Recovery is a
separate endpoint. Any representative with a symmetry-corrected ligand
heavy-atom RMSD below 2 Å after experimental 10 Å pocket backbone alignment
counts as a hit. With no eligible pose both outcomes are NA.

## Reproduce Table S7 and check Tables S6 and S9

Run from the repository root. The first command uses only the bundled
[403 representatives](representatives.csv) and [activities](ligands.csv).
The optional PDF command also checks the printed tables.

```bash
python -m ensemble_docking.check_tables
python -m pip install -r ensemble_docking/requirements-pdf.txt
python -m ensemble_docking.check_tables /path/to/SI.pdf
```

The PDF check converts IC₅₀ in nM to pIC₅₀ using 9 − log₁₀(IC₅₀). It checks
the reported counts, rounded scores, recovery and activities against the
unrounded data and calculates Pearson and Spearman coefficients at full
precision. Each method and condition includes all ligands with a selected
pose. Of 90 combinations, 86 contribute scores.

| Method | Static n | InsPDE n | Pearson Static | Pearson InsPDE |
|---|---:|---:|---:|---:|
| Glide SP | 9 | 9 | −0.571 | 0.752 |
| PhysDock | 8 | 9 | 0.520 | 0.749 |
| Boltz2 | 8 | 9 | 0.667 | 0.692 |
| AF3 | 9 | 9 | 0.345 | 0.543 |
| BioEmu2 | 8 | 8 | 0.596 | 0.699 |

The Static sets exclude McCoy compound 4 for PhysDock and HMS-101 for
Boltz2. BioEmu2 excludes HMS-101 in both conditions. Interpret differences
descriptively. See [the export audit](../docs/traceability.md#verify-archived-docking-exports)
to rerun the second clustering stage from external matrices.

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
