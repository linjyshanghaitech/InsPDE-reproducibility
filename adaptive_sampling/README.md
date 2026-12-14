# Density-adaptive sampling

![Figure 2A. Density-adaptive sampling workflow](../docs/assets/adaptive_sampling_figure_2a.png)

*Figure 2A. Density estimation, candidate partition trees, joint
pruning and sample allocation, and weighted density reconstruction.*

![Full RMSD–Rg landscape and sampled-frame coverage](../docs/assets/adaptive_sampling_landscape.svg)

*[IPDE00047065](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00047065):
1,001 Full frames → 97 Sampled frames (90.3% fewer). These website SVG exports
share axes and color scales. Both backgrounds show the Full-ensemble landscape.
The right panel overlays sampled frames.*

Run the [bundled example](../README.md#run-the-sampling-example) to reproduce
the budget in Figure 2A and Figure S5A. The two Full metric series come from
IPDE00047065 (8E9X, chain A). The figure shows 86 core and 11 sparse draws.
The diagram illustrates the design. The website SVG below it shows a saved
draw, whose frame IDs can differ from a fresh run with the demo seed.

## Other entries

From the repository root, install `requirements.txt`, then run:

```bash
python -m adaptive_sampling --rmsd /path/to/rmsd_all.json --rg /path/to/rg_all.json --case-id IPDE00000613 --out /path/to/new_output
```

Download **Full** RMSD/Rg JSON through the official entry pages:

| Entry | PDB | UniProt | Full frames | Purpose |
|---|---|---|---:|---|
| [IPDE00000265](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00000265) | 1AB2 | P00519 | 20 | Retain-all branch |
| [IPDE00000613](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00000613) | 1AWO | P00519 | 100 | Compression branch |

Each JSON contains `xAxis.data` with IDs 1..N and finite `series[].data`
values totaling N frames. Multiple series concatenate in order. Both inputs
represent the same Full ensemble; retain their references and units.

```python
from adaptive_sampling import sample_metrics
result = sample_metrics(rmsd, rg, case_id="IPDE00000613")
# result['frame_ids']: ascending one-based Full IDs
# result['weights']: normalized design weights, aligned with selected IDs
```

## Design and outputs

The complete pooled ensemble defines the dimensionless pseudo-energy
`E_i = (log(p_max/p_i) - min(log(p_max/p))) / ptp(log(p_max/p))`.
Equal-density inputs receive zero scores. RMSD/Rg are
standardized before the 96×96 density-grid design. Two energy bands seed the
candidate partition forest. Axis-aligned cuts at quartiles generate a KD-tree-like
candidate hierarchy; dynamic programming selects its pruning and integer quotas.
The API fixes epsilon=0.10 and T=20. Ensembles with N<=20 retain all
frames; otherwise K=min(N,max(K_noise,21)).

Within stratum h, m_h of N_h frames are drawn without replacement. A selected
frame receives `w_i=N_h/(N*m_h)`; weights sum to one. Reconstructed sample density
must use these weights and the **Full** density bandwidth. The reported exact
noise measures expected KDE sampling error; it does not bound each realized draw.

`frames.csv` contains selected IDs, weights and inherited metrics;
`pseudo_energy_all.json` contains all Full frames plus selection flags;
`provenance.json` records settings, derived seed, hashes, IDs and weights.
An optional API `condition_index` vector maps selected frames to source conditions.
The base seed defaults to 20261013; SHA256 of sorted JSON `{case, seed}` supplies
its case-specific seed. Reproducing production selections requires the original
case directory name as the seed key; official IPDE IDs provide stable demo seeds.

Exact sampled IDs depend on metric precision, case seed and numerical environment.
Legacy website selections can differ from current-code outputs.

This module returns frame IDs and weights; trajectory extraction is separate.
