# A2A input configuration examples

The shared example ligand is **CHEMBL78659**, shown in main Figure 5F. Its exact
submitted SMILES and InChIKey are recorded in `provenance.json`. Each method has a
`static/` and `ensemble/` example: 4EIY chain A versus A2A_WT_template_01. Each
example represents slot 01 (seed 1, up to five candidates), **one member** of the
full 40-slot design. It does not reproduce all ensemble sampling by itself.
Static repeats used seeds 1–40; ensemble used seed 1 for each of 40 templates.
Glide used 40 prepared ligand starting conformations instead of seeds. Both arms
requested up to 200 poses per compound and method; failed outputs were not topped up.

![Supplementary Figure S17: static and ensemble docking workflow](../docs/assets/ensemble_docking_figure_s17.png)

*Supplementary Figure S17 summarizes receptor-template selection, the matched
static/ensemble sampling budgets, and pose clustering and score–activity analysis.
The figure covers both A2A and IDH1; this module supplies only the A2A
CHEMBL78659 configuration examples described above. The supplied scoring recipe
uses Glide in-place scoring with the supplied heavy-atom coordinates preserved.
Template selection, prediction, clustering and plotting are not implemented by
these configuration files.*

## Files and interpretation

- `af3/*/input.json`: actual archived AlphaFold 3 input with path substitution;
  `runtime.yaml` records launch options supplied separately from the JSON.
- `boltz2/*/input.yaml`: actual archived Boltz-2 input with path substitution;
  `runtime.yaml` records command-line options (not an additional Boltz input).
- `physdock1/*/overrides.txt`: actual Hydra-style inference overrides, one per line.
  `overrides.yaml` is a readable equivalent, not a new native input schema.
  Prepared CCD, system pickle, MSA and pocket features are required. The production
  run used the `A2A_PhysDock_stereo_guard_v1_2` adaptation; these files do not supply
  that adaptation or the prepared features.
- `bioemu2/*/parameters.yaml`: a documented **parameter record for the InsPDE
  template-guided adaptation**, not a native BioEmu2 configuration. Running the
  stock BioEmu2 package with this YAML alone does not implement the adaptation.
- `glide/*/dock.in`: the SP docking input; `grid.in` uses that receptor's recorded
  input-template center. These are inference files, separate from subsequent scoring.
- `scoring/inplace.in`: the common **in-place** scoring recipe. Supplied heavy-atom
  coordinates are preserved; this is not a refine-only/mininplace calculation.
  `scoring/grid.in` requires the input-template center transferred by pocket CA
  registration to the paired receptor. Do not center it on the predicted ligand.

All `inputs/...`, `models/...` and `outputs/...` paths are placeholders relative
to a user-chosen working directory. Prepare the sequence, common MSA, corresponding
static/ensemble receptor templates, exact residue mapping and ligand features;
replace placeholder paths before running. No receptor, MSA, trajectory, feature
pickle, model weight, binary or predicted pose is bundled. Receptor coordinates
cover 289 matched WT positions; the shared model query has 305 residues. AF3 index
mappings and Boltz template settings are retained from the original inputs.

For scoring, use the input receptor for Glide poses and the paired predicted
receptor for AI poses, restricted to the common receptor atom set. Prepare
protonation/hydrogens at pH 7.4 while retaining supplied heavy-atom positions.
The `scoring/grid.in` center placeholders intentionally require receptor-specific
registration; one fixed numeric center is not valid for every predicted receptor.

These are configuration examples, not a packaged end-to-end inference workflow.
Install external tools under their own terms. File syntax and parameter consistency
are checked locally; external models and Glide are not launched by the tests.
JSON attribution is recorded here rather than adding unsupported JSON comments.
