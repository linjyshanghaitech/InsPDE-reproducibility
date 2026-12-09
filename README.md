# InsPDE

[**InsPDE website**](https://intpdd.slst.shanghaitech.edu.cn/inspde/home)

InsPDE: A unified, analysis-ready resource for protein conformational dynamics across
experimental and simulation datasets [Manuscript submitted for publication].
ShanghaiTech University.

This repository provides InsPDE adaptive sampling, constrained HOLE cavity
profiling and IDH1 R132H docking input examples.

![Construction workflow of InsPDE and InsPDE-Lite](docs/assets/inspde_workflow.png)

*Main Figure 1: construction workflow of InsPDE and InsPDE-Lite.*

## Modules

| Module | Contents |
|---|---|
| [Adaptive sampling](adaptive_sampling/README.md) | Select frame IDs and weights from Full-ensemble RMSD/Rg measurements using density-adaptive partitioning. |
| [GPCR cavity profiles](gpcr_hole_cavity/README.md) | Build constrained HOLE variants and calculate a 145-layer profile for a prepared frame. |
| [Ensemble docking](ensemble_docking/README.md) | Static/ensemble IDH1 R132H–HMS101 input examples for five methods and a Glide in-place scoring recipe. |

## Installation

Run commands from the repository root. The tested environment uses Python
3.10.12 on Linux x86_64:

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

`requirements.txt` pins direct Python dependencies. HOLE additionally requires
its pinned source and native build tools; docking programs, weights and features
require separate installation. See each module README for details.

## Quick start

### Adaptive sampling

Download Full RMSD/Rg JSON from the InsPDE website, then run:

```bash
python -m adaptive_sampling --rmsd data_local/rmsd_all.json \
  --rg data_local/rg_all.json --case-id IPDE00000613 --out outputs/sampling
```

See the [sampling README](adaptive_sampling/README.md) for input formats,
outputs and the Python API.

### GPCR cavity profiles

Follow the [HOLE README](gpcr_hole_cavity/README.md) to build HOLE2, prepare a
frame and calculate its 145-layer core profile. The example mapping applies only
to IPDE00038001 Full frame 668 and its recorded topology.

### Ensemble docking

See the [docking README](ensemble_docking/README.md) for five methods'
static/ensemble IDH1 R132H–HMS101 configurations and in-place scoring. This module
provides input examples only; it does not launch predictions.

## Tests and working files

```bash
python -m unittest discover -s tests -v
```

The eight offline tests cover sampling invariants, invalid inputs, cavity
geometry and configuration consistency. They do not launch HOLE, Glide or AI
models.

Use new or empty output/build directories. Research inputs, external software,
model weights and local validation records are not bundled.

## License and attribution

Original InsPDE code, documentation and authored configuration examples are
licensed under the [MIT License](LICENSE), copyright (c) 2026 Jinyu Lin.
The HOLE Fortran patch retains the upstream Apache 2.0
[license](gpcr_hole_cavity/third_party/HOLE_LICENSE) and
[attribution](gpcr_hole_cavity/third_party/NOTICE). Cite the
[original HOLE method](https://doi.org/10.1016/S0263-7855(97)00009-X) when using
the cavity module.

Third-party database names and logos in the workflow figure retain their owners'
rights. External software, libraries, model weights and research datasets retain
their respective terms and are not relicensed by this repository.
