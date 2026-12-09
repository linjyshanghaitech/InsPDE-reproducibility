# IDH1 R132H docking input examples

The example is **HMS101**, the ligand in main Figure 5F (reference complex
6Q6F, ligand HJQ). `provenance.json` records the submitted SMILES, charge,
source hashes and sampling design. Each method has a `static/` example using
3INM chain B and an `ensemble/` example using InsPDE template **MD_frame8844**
from **IPDL00026884**. Both examples represent original batch 01, with seed
2026103701.

![IDH1 R132H template selection, docking and pose analysis](../docs/assets/ensemble_docking_figure_s17.png)

*IDH1 R132H workflow adapted from Supplementary Figure S17. Panel B shows
the production settings: up to 40 candidates per batch, then up to five
representatives. The template reduction is retrospective and includes an
outcome-informed tied-medoid substitution (Methods).*

## Sampling design

The current analysis retains 40 of the original 43 template–seed batches
(original indices 27, 28 and 31 are excluded). Static repeats one receptor;
InsPDE uses a different receptor in each batch. Both inputs use the same seed
for each paired batch: `2026103700 + original batch index`.

| Stage | Configuration |
|---|---|
| AF3, Boltz2 and BioEmu2 | 40 requested candidates per batch. |
| PhysDock1 | Up to 40 accepted candidates; five per round, with at most 100 rounds for its internal acceptance procedure. |
| Glide SP | One prepared ligand starting conformer per batch; up to 40 output poses (`POSTDOCK_NPOSE 40`). |
| First selection | Native PhysDock distance-profile KMeans5 selects up to five representatives per batch, before score/PoseBusters filtering. |
| Retained pool | Up to 200 representatives per ligand, method and input across 40 batches. |
| Activity analysis | Eligible representatives undergo separate PAL-profile K-means fits for each input, with up to ten clusters; the five best cluster-winner GlideScores are averaged. |

These are input examples, not an inference or analysis launcher. They do not
bundle the project-specific adapters or execute the clustering stages.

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
PhysDock1/Glide inputs use 3,225 heavy atoms. Preserve the model-specific
template preparation and mappings. HMS101 has no cofactor in these inputs.
Receptor coordinates, MSA files, prepared features, model weights and predicted
poses are not bundled; external programs require separate installation.

## In-place scoring

Glide-generated poses retain their native SP scores. AI poses use their paired
predicted receptors; PhysDock1 uses the existing paired relaxed coordinates.
Preparation assigns protein protonation at pH 7.4 and optimizes hydrogens while
preserving the supplied heavy-atom positions and ligand chemical state.

The IDH1 scoring grid is centred on the predicted target ligand's heavy-atom
centroid, with 10 Å and 30 Å inner and outer boxes. This differs from the
reference-centred inference grid. `DOCKING_METHOD inplace`, `POSTDOCK False`
and `POSTDOCKLIGMIN False` preserve the analyzed pose during scoring.
This step does not redock or optimize heavy atoms.

Offline tests check configuration consistency without launching predictions
or scoring.
