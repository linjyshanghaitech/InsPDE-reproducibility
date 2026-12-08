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

## Problem and implemented functions

The materials address three reproducibility needs: selecting a compact, weighted
subset from an ensemble's RMSD/Rg measurements; generating a geometrically checked
GPCR cavity profile; and documenting the inputs used to compare static and
ensemble receptors in docking.

| Module | Actual implementation | Inputs | Outputs |
|---|---|---|---|
| `adaptive_sampling/` | Python CLI/API for dimensionless pseudo-energy, partition-tree/DP sampling, selected frame IDs, weights and provenance | Full-frame RMSD/Rg chart JSON, or metric arrays through the API | `frames.csv`, `pseudo_energy_all.json`, `provenance.json` |
| `gpcr_hole_cavity/` | Four native HOLE constraint hooks, source patch, builder, single-frame preparation and 145-layer profile runner | External HOLE2 source; protein frame; seven-helix mapping/orientation | Four built HOLE variants; prepared geometry; profile CSV/NPZ and native search logs |
| `ensemble_docking/` | Input/configuration examples for five methods, both static and ensemble; common in-place scoring recipe | A2A/CHEMBL78659 settings with placeholder paths | Configuration documents only; no prediction launcher or analysis pipeline |

Sampling fixes epsilon=0.10 and T=20 in the public API. It returns frame IDs and
weights; trajectory extraction is not implemented in that module. Cavity code
covers the core profile, not terminal extensions or cohort statistics. Docking
examples cover the main Figure 5F ligand CHEMBL78659 and one of 40 sampling slots
per condition; they do not execute the complete docking experiment.

## Technology and environment

- Python 3.10 or newer: command-line tools and numerical processing. The recorded
  validation environment uses Python 3.10.12 on Linux x86_64; other platforms and
  dependency combinations have not been verified.
- NumPy, SciPy and Numba: sampling, geometry and compiled numerical kernels.
- PyYAML: reading configuration examples in the test suite.
- MDTraj: optional PDB/XTC reading for the cavity preparation CLI. It is not needed
  for metric-only sampling, offline tests, or preparation from coordinate arrays.
- C and external HOLE2 Fortran source: constrained native HOLE search. Building
  requires GNU Fortran supporting `-fallow-argument-mismatch`, a compatible C
  compiler, GNU make, patch, ar and ranlib. The tested compilers are GNU Fortran
  16.2.0 and GCC 11.4.0; compilers and their runtime libraries must remain installed.

There is no web server, database service, Node.js application or model-serving
entry point in this project. Glide and the AI docking programs are external tools
with separate dependencies and terms; installing this project's requirements does
not install those programs, adaptations, model weights or prepared features.

## Project structure

```text
.
├── README.md
├── docs/assets/inspde_workflow.png  # Manuscript Figure 1 workflow
├── requirements.txt                 # Core Python dependencies and offline tests
├── requirements-cavity.txt          # Core dependencies plus MDTraj
├── requirements-tested.txt          # Tested top-level Python dependency versions
├── .gitignore
├── LICENSE                         # MIT license for original InsPDE material
├── LICENSE_STATUS.md                # Scope and third-party exceptions
├── PROVENANCE.json                  # Source provenance and source hashes
├── SHA256SUMS                       # Distributed-file checksums
├── VALIDATION.md / VALIDATION.json  # Earlier method-validation evidence
├── PROJECT_AUDIT.md                 # Current documentation/dependency audit
├── adaptive_sampling/
│   ├── __main__.py                  # python -m adaptive_sampling
│   ├── workflow.py                  # Metric input, public API and output writing
│   ├── energy_sampler.py            # Numerical sampling core
│   ├── check_example.py             # Optional exact-snapshot regression check
│   ├── examples/                    # Expected results, not input trajectories
│   └── README.md
├── gpcr_hole_cavity/
│   ├── build.py / prepare.py / profile.py
│   ├── hooks/                      # base, central, taper and guide C hooks
│   ├── patches/                    # Fortran patch and pinned upstream record
│   ├── examples/                   # One frame-specific mapping/transform JSON
│   ├── third_party/                # HOLE upstream license and attribution
│   └── README.md
├── ensemble_docking/
│   ├── af3/ / boltz2/ / physdock1/ / bioemu2/ / glide/
│   │   └── static/ / ensemble/     # Configurations for each condition
│   ├── scoring/                    # In-place scoring and grid examples
│   ├── provenance.json
│   └── README.md
└── tests/                          # Python unittest suite
```

`validation_local/` is a local, ignored directory containing builds, detailed
verification logs and working data. It is excluded from the review archive.
`data_local/`, `outputs/` and `models/` are suggested local working directories;
they are not supplied inputs or installed model directories.

## Installation

Download the repository source archive, extract it, open a terminal in this directory, and create an
isolated environment. No package installation entry point is defined: there is no
`pyproject.toml` or `setup.py`, so run the module commands from this project root.

The standard `venv` route needs Python's venv/ensurepip components. On
Debian/Ubuntu, a Python installation without them needs the matching
`python3-venv` or `python3.10-venv` system package. With those components installed:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

If `uv` is already installed, this alternative does not require system ensurepip:

```bash
uv venv --python python3 .venv
source .venv/bin/activate
uv pip install --python .venv/bin/python -r requirements.txt
```

To use the PDB/XTC preparation CLI, install the optional dependency set:

```bash
python -m pip install -r requirements-cavity.txt
```

For the recorded Python 3.10 validation versions instead of the version ranges:

```bash
python -m pip install -r requirements-tested.txt
```

For a uv-created environment without pip, use `uv pip install --python
.venv/bin/python -r requirements-cavity.txt` or `-r requirements-tested.txt`
instead of the corresponding `python -m pip install` command.

The tested requirements pin direct dependencies, not the full transitive
dependency tree or system libraries. Pip resolves the declared package
constraints; broad version ranges do not imply that every combination was tested.

## Environment and input configuration

The Python tools do not read a `.env` file and require no API key, token, password
or application-specific environment variable. Consequently no `.env.example` is
needed. Activate the environment and provide paths through CLI arguments.
For HOLE, make sure its build tools and compiler runtime libraries are available;
use `--fc /path/to/gfortran` and `--cc /path/to/gcc` if the compilers are not on
`PATH`. These are CLI options, not variables loaded from `.env`.

Research data, HOLE upstream source, receptor templates, MSAs and model weights
are not bundled. Download required data manually as described in the module
READMEs. Place local data in `data_local/` and generated results in `outputs/`.
All configuration paths under `inputs/...`, `models/...` and `outputs/...` are
examples to replace; they do not refer to bundled files.

## Run and use

There is no persistent application to start. Invoke the relevant command from the
project root after installing its dependencies.

### Metric-only adaptive sampling

A minimal, valid RMSD input has this chart structure:

```json
{"xAxis":{"data":["1","2","3"]},"series":[{"data":[1.2,1.4,1.1]}]}
```

Its matching Rg input can be:

```json
{"xAxis":{"data":["1","2","3"]},"series":[{"data":[12.0,12.2,11.9]}]}
```

Save them as `data_local/rmsd_all.json` and `data_local/rg_all.json`, respectively.
Both must describe the same complete ensemble in frame order 1..N. Multiple
`series[].data` arrays are concatenated in order. Metrics must be finite and must
retain the reference and units of their Full-ensemble analysis.

```bash
python -m adaptive_sampling \
  --rmsd data_local/rmsd_all.json \
  --rg data_local/rg_all.json \
  --case-id demo \
  --out outputs/sampling_demo
```

For this three-frame example, all frames are retained with weight 1/3. The output
CSV has columns `frameid,weight,rmsd,rg,pseudo_energy`. The other outputs are:

| File | Content |
|---|---|
| `frames.csv` | Selected one-based Full frame IDs, normalized weights and inherited metrics |
| `pseudo_energy_all.json` | Every Full frame's metrics, dimensionless score and selection flag |
| `provenance.json` | Settings, derived seed, input hashes, selected IDs and weights |

The same functionality is available without files:

```python
from adaptive_sampling import sample_metrics

result = sample_metrics([1.2, 1.4, 1.1], [12.0, 12.2, 11.9], case_id="demo")
print(result["frame_ids"].tolist())  # [1, 2, 3]
```

For a real-data check, manually obtain the Full metrics for IPDE00000265 (1AB2,
20 frames) or IPDE00000613 (1AWO, 100 frames), then use the same CLI. An optional
regression command compares exact input snapshots and current-code outputs:

```bash
python -m adaptive_sampling.check_example --entry IPDE00000613 \
  --rmsd data_local/rmsd_all.json --rg data_local/rg_all.json
```

Use actual 1AWO inputs for that command, not the three-frame demo. Exit status 2
with `different_input_snapshot` means the input hashes differ from the fixture;
it does not establish an algorithm failure. See [sampling details](adaptive_sampling/README.md).

### HOLE build, preparation and profile generation

Obtain the external HOLE2 source at the revision recorded in
`gpcr_hole_cavity/patches/upstream.json`, and keep it in `data_local/hole2/`.
The builder does not download it. It verifies the patched source file's hash,
applies the supplied patch and builds four variants:

```bash
python -m gpcr_hole_cavity.build --source data_local/hole2 \
  --build-dir build/hole2 --fc gfortran
```

Manually obtain the topology and Full aligned trajectory for IPDE00038001. The
provided example JSON is specific to its hashed topology and Full frame 668:

```bash
python -m gpcr_hole_cavity.prepare \
  --pdb data_local/pdb.pdb --xtc data_local/traj_all_aligned.xtc --frame 668 \
  --mapping gpcr_hole_cavity/examples/IPDE00038001_frame668.json \
  --out outputs/cavity_prepared
python -m gpcr_hole_cavity.profile --prepared outputs/cavity_prepared \
  --build-dir build/hole2 --out outputs/cavity_profile
```

Preparation writes `protein.pdb`, `matched.rad`, `envelope.dat`, `geometry.npz`
and `preparation.json`. Successful profiling writes:

```text
outputs/cavity_profile/
├── profile.csv      # height_A,lateral_x_A,lateral_z_A,radius_A; 145 rows
├── profile.npz      # centers_A (145,3), radius_A (145,), z_A (145,)
├── provenance.json  # Every candidate, validity checks, hashes and selected path
└── runs/            # Per-search HOLE inputs, accepted centers and logs
```

The profile spans −20.0 to 15.8 Å. Failed or incomplete paths cannot win; if no
complete valid path exists the command raises an error and retains diagnostics.
See [cavity details](gpcr_hole_cavity/README.md) for orientation, geometric checks,
search parameters and the coordinate-array API.

### A2A docking configurations

Inspect `ensemble_docking/<method>/static/` and `ensemble/`. AF3 JSON and Boltz-2
YAML retain native input fields, whereas their `runtime.yaml` files record
separate launch options. PhysDock files document Hydra-style overrides; BioEmu2
YAML documents the parameters of the InsPDE template-guided adaptation and is not
a native BioEmu2 input. There is no command here that launches these workflows.

Prepare the required inputs and adaptations in the external tool environments,
then replace placeholder paths. `ensemble_docking/scoring/inplace.in` records
`DOCKING_METHOD inplace` with post-docking minimization disabled. See the
[docking README](ensemble_docking/README.md) for each file's role and limitations.

## Verification and operational notes

```bash
python -m unittest discover -s tests -v
```

The eight offline tests cover sampling invariants, degenerate/invalid input,
cavity geometry and configuration consistency. They do not launch HOLE, Glide or
AI models. Earlier real-data and build checks are documented in
[VALIDATION.md](VALIDATION.md); the current project audit is in
[PROJECT_AUDIT.md](PROJECT_AUDIT.md).

- Output/build directories must be new or empty; choose a new directory for each
  run. There is no resume or overwrite CLI option.
- Keep the same case key, seed, metric precision and numerical environment when
  comparing sample IDs. Public website selections can come from an older run.
- Reconstruct sampled density using returned frame weights and the Full density
  bandwidth. A pseudo-energy score is dimensionless, not a physical energy.
- The frame-668 cavity transform cannot be reused for another frame/topology.
- Numba creates local compilation caches on first use. HOLE builds and retained
  native search logs can consume substantially more space than this source package.
- External software, prepared docking features and model weights require their
  own installation. This package does not provide the whole InsPDE production pipeline.

## License

Original InsPDE code, original documentation and authored configuration examples
are licensed under the [MIT License](LICENSE), copyright (c) 2026 Jinyu Lin.
See [LICENSE_STATUS.md](LICENSE_STATUS.md) for the scope and third-party exceptions.
The HOLE Fortran patch retains the applicable upstream Apache License 2.0 terms;
HOLE's license and attribution are included under `gpcr_hole_cavity/third_party/`.
The root MIT License does not relicense third-party code, external programs,
model weights or datasets.
