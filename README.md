# InsPDE reproducibility materials

[**InsPDE website**](https://intpdd.slst.shanghaitech.edu.cn/inspde/home)

InsPDE: A unified, analysis-ready resource for protein conformational dynamics across
experimental and simulation datasets [Manuscript submitted for publication].
ShanghaiTech University.

This project provides selected computational methods and input examples used in
InsPDE: density-adaptive ensemble sampling, constrained HOLE cavity profiles and
A2A docking configurations. The public repository contains selected methods rather than the complete
InsPDE database, website or production pipeline.

![Construction workflow of InsPDE and InsPDE-Lite](docs/assets/inspde_workflow.png)

*Main Figure 1: construction workflow of InsPDE and InsPDE-Lite. This repository
provides the selected reproducibility modules described below.*

## Modules

| Module | Contents |
|---|---|
| [Adaptive sampling](adaptive_sampling/README.md) | Select frame IDs and weights from Full-ensemble RMSD/Rg measurements using density-adaptive partitioning. |
| [GPCR cavity profiles](gpcr_hole_cavity/README.md) | Build constrained HOLE variants and calculate a 145-layer profile for a prepared frame. |
| [Ensemble docking](ensemble_docking/README.md) | Static/ensemble A2A–CHEMBL78659 input examples for five methods and a Glide in-place scoring recipe. |

## Installation

Run commands from the repository root. Python dependencies were tested with
Python 3.10.12 on Linux x86_64:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

If Python lacks venv/ensurepip and `uv` is already installed:

```bash
uv venv --python python3 .venv
uv pip install --python .venv/bin/python -r requirements.txt
source .venv/bin/activate
```

`requirements.txt` pins the five tested direct dependencies, including MDTraj;
transitive dependencies and system libraries are not locked. HOLE additionally
requires its pinned upstream source, C/GNU Fortran compilers, make, patch, ar and
ranlib. Glide and AI docking programs require separate installations, model
weights and prepared inputs.

## Quick start

### Adaptive sampling

Obtain Full RMSD/Rg JSON from the [InsPDE website](https://intpdd.slst.shanghaitech.edu.cn/inspde/home).
Each JSON must contain `xAxis.data` with frame IDs 1..N and `series[].data` with
finite metric values. Multiple series are concatenated in order. Both inputs must
describe the same complete ensemble with unchanged references and units.

```bash
python -m adaptive_sampling --rmsd data_local/rmsd_all.json \
  --rg data_local/rg_all.json --case-id IPDE00000613 --out outputs/sampling
```

Outputs are `frames.csv` (selected one-based IDs, weights and metrics),
`pseudo_energy_all.json` (all-frame scores and selection flags), and
`provenance.json` (settings, seed and input hashes). The module selects IDs and
weights; trajectory extraction is separate. See the [module README](adaptive_sampling/README.md)
for the API, input examples, weighting and fixed sampling settings.

### GPCR cavity profiles

Follow the [HOLE module README](gpcr_hole_cavity/README.md) to build the pinned
HOLE2 source, prepare a protein frame and run the profile search. The supplied
mapping is specific to IPDE00038001 Full frame 668 and its recorded topology.
The demo covers the 145-layer core profile, excluding terminal extensions and
cohort analyses. Successful runs produce `profile.csv`, `profile.npz`,
`provenance.json` and per-search logs.

### Ensemble docking

The [docking module README](ensemble_docking/README.md) explains the five methods'
`static/` and `ensemble/` configurations and `scoring/inplace.in`. Each example
represents one of 40 sampling slots for A2A–CHEMBL78659, not a complete experiment.
Replace placeholder paths and prepare the required receptor, MSA and ligand
features. PhysDock/BioEmu2 adaptation records are documented; those adaptations
are not bundled as executable code. This module does not launch predictions.

## Tests and working files

```bash
python -m unittest discover -s tests -v
```

The eight offline tests cover sampling invariants, invalid inputs, cavity
geometry and configuration consistency. They do not launch HOLE, Glide or AI
models.

Use new or empty output/build directories. Input trajectories, structures,
features, upstream software and model weights are not bundled. Suggested local
data/results directories and `validation_local/` are ignored by Git; local
validation records and builds are excluded from the source archive.

## License and attribution

Original InsPDE code, documentation and authored configuration examples are
licensed under the [MIT License](LICENSE), copyright (c) 2026 Jinyu Lin.
The HOLE Fortran patch contains upstream code and retains the applicable Apache
License 2.0 terms. Its [license](gpcr_hole_cavity/third_party/HOLE_LICENSE) and
[attribution](gpcr_hole_cavity/third_party/NOTICE) are retained; building the
wrappers with HOLE does not remove those obligations. Please also cite the
[original HOLE method](https://doi.org/10.1016/S0263-7855(97)00009-X) when using
the cavity module.

Third-party database names and logos in the workflow figure retain their owners'
rights. External software, libraries, model weights and research datasets retain
their respective terms and are not relicensed by this repository.
