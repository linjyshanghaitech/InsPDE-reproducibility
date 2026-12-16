# Sample an ensemble

Select representative frames using backbone RMSD and radius of gyration (Rg).
The [quick start](../README.md#run-the-sampling-example) runs offline.

![Selected frames overlaid on the full ensemble in the right panel](../docs/assets/adaptive_sampling_landscape.svg)

## Use your own data

Use the Full RMSD and Rg JSON files from the same [InsPDE entry](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00000613).
After [installation](../README.md#install), run from the repository root.

```bash
python -m adaptive_sampling --rmsd data/rmsd_all.json --rg data/rg_all.json \
  --case-id IPDE00000613 --out outputs/IPDE00000613
```

Replace the paths and case ID with yours. Both files must list the same frames
in order, with IDs 1 through N in `xAxis.data` and N finite values across
`series[].data`. Choose a new or empty output directory.

## Read the results

- `frames.csv` lists one-based Full frame IDs, weights and structural metrics.
  Subtract one when indexing a zero-based trajectory array.
- `pseudo_energy_all.json` shows which frames were selected.
- `provenance.json` records the seed, settings and input hashes.

Use the weights when reconstructing the ensemble density. Extract coordinates
separately using the frame IDs. Ensembles with 20 or fewer frames keep all frames.

## Use Python arrays

```python
from adaptive_sampling import sample_metrics

result = sample_metrics(rmsd, rg, case_id="IPDE00000613")
frame_ids, weights = result["frame_ids"], result["weights"]
```
