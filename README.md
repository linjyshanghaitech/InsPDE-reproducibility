# InsPDE

Sample protein conformations, measure a GPCR cavity or compare docking scores.
Run the examples below from the repository root.

| Task | What you need | Output |
|---|---|---|
| [Sample an ensemble](adaptive_sampling/README.md) | Bundled example or your RMSD and Rg files | Frame IDs and weights |
| [Measure a GPCR cavity](gpcr_hole_cavity/README.md) | HOLE2, a topology and a trajectory | Cavity radius by height |
| [Compare IDH1 docking scores](ensemble_docking/README.md) | Bundled scores and activities | Pearson and Spearman correlations for five methods |

## Install

Use Python 3.10 on Linux x86_64.

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Run the sampling example

```bash
demo=adaptive_sampling/examples/IPDE00047065
python -m adaptive_sampling --rmsd "$demo/rmsd_all.json" \
  --rg "$demo/rg_all.json" --case-id IPDE00047065 --out outputs/sampling
```

Open `outputs/sampling/frames.csv` to see the **97 frames** selected from 1,001.
Use a new or empty output directory for each run.

## License

Original code and documentation use the [MIT License](LICENSE).
The HOLE patch retains its [upstream license](gpcr_hole_cavity/third_party/HOLE_LICENSE)
and [attribution](gpcr_hole_cavity/third_party/NOTICE). External data, software,
model weights and logos retain their own terms.

See the [reproduction notes](docs/traceability.md) for data sources and checks.
