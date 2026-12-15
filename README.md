# InsPDE

**InsPDE: a unified resource for comparative analysis of protein conformational ensembles from experiments and simulations**

[InsPDE website](https://intpdd.slst.shanghaitech.edu.cn/inspde/home) · [Manuscript crosswalk and provenance](docs/traceability.md) · [Source fingerprints](docs/sources.json)

Run the sampling example offline, calculate a constrained HOLE profile for a
single frame, or inspect the IDH1 R132H docking inputs. Run `python -m ensemble_docking.check_tables`
to reproduce the correlations from the bundled full-precision representatives.

![Figure 1. Construction of InsPDE and InsPDE-Lite](docs/assets/inspde_workflow.png)

*Figure 1. The 172.03 ms total counts retained MD time separately for each chain.*

| Module | Manuscript | What you can check |
|---|---|---|
| [Adaptive sampling](adaptive_sampling/README.md) | Figure 2A, Figures S5–S6, Note 2 | Run the 1,001-frame example and inspect the selected frame IDs, weights and expected density error. |
| [GPCR cavity profiles](gpcr_hole_cavity/README.md) | Figure 5B, HOLE Methods | Build four constrained HOLE variants and compute a 145-layer profile for a prepared frame. |
| [IDH1 docking](ensemble_docking/README.md) | Figure 6, Figures S15–S19, Tables S6–S9 | Inspect paired batch 01 for five methods, trace the template choices and check Table S7 against Tables S6 and S9. |

## Installation

Use Python 3.10 on Linux x86_64 (tested with 3.10.12). From the repository root:

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Alternatively, with `uv` installed:

```bash
uv venv --python 3.10 .venv
uv pip install --python .venv/bin/python -r requirements.txt
source .venv/bin/activate
```

[requirements.txt](requirements.txt) pins direct Python dependencies. The
pinned versions do not support Python 3.14. HOLE also requires native tools
and a specific HOLE2 source revision. The PDF check has one optional dependency.

## Run the sampling example

```bash
demo=adaptive_sampling/examples/IPDE00047065
python -m adaptive_sampling --rmsd "$demo/rmsd_all.json" \
  --rg "$demo/rg_all.json" --case-id IPDE00047065 --out outputs/sampling
```

Expect **97 frames in 95 strata** and **9.931%** expected relative RMS density
error. Inspect `outputs/sampling/frames.csv` and compare `provenance.json` with
[expected.json](adaptive_sampling/examples/IPDE00047065/expected.json).
Use a new or empty output directory for each run.

## Validate the checkout

```bash
python -m unittest discover -s tests -v
```

The offline tests cover sampling, cavity geometry, docking inputs, selection
records and score calculations. They do not launch HOLE, Glide or AI models.
The [HOLE example](gpcr_hole_cavity/README.md) requires a separate structure
and trajectory download. The [docking examples](ensemble_docking/README.md)
provide configurations and audit data. Running the predictions requires
external software, weights, features and project-specific adapters.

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
