# Compare IDH1 R132H docking scores

Compare static and ensemble docking for five methods using the bundled
[ligand activities](ligands.csv) and [cluster representatives](representatives.csv).
No docking software or model weights are needed for this comparison.

## Calculate correlations

After [installation](../README.md#install), run from the repository root.

```bash
python -m ensemble_docking.check_tables
```

Each pair of columns shows Static first and InsPDE second. For example,
Glide SP uses nine ligands in each condition and gives Pearson correlations
of −0.571 and 0.752. The calculation uses **−GlideScore** and pIC₅₀.
Check the ligand counts before comparing methods. Each condition excludes
ligands with no eligible pose.

## Check a supplementary PDF

```bash
python -m pip install -r ensemble_docking/requirements-pdf.txt
python -m ensemble_docking.check_tables /path/to/SI.pdf
```

This also checks activities, scores, pose counts, recovery and correlations
in Tables S6, S7 and S9 against the bundled data.

## Inspect the inputs

Each method has paired `static/` and `ensemble/` examples for HMS-101.
Start with [Glide SP](glide/), [PhysDock](physdock1/), [Boltz2](boltz2/),
[AF3](af3/) or [BioEmu2](bioemu2/). Follow the [residue map](pocket_residues.csv)
when matching the two receptor numbering schemes.

Running new predictions requires external software, structures, features and
model weights. PhysDock and BioEmu2 also require project-specific adapters.
See the [reproduction notes](../docs/traceability.md#docking) for selection
rules, template choices and export checks.
