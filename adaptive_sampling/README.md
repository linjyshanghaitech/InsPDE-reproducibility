# Density-adaptive sampling

![Supplementary Figure S5A: density-adaptive sampling workflow](../docs/assets/adaptive_sampling_figure_s5a.png)

*Supplementary Figure S5A: density estimation, candidate partition trees, joint
pruning and sample allocation, and weighted density reconstruction.*

From the repository root, install `requirements.txt`, then run:

```bash
python -m adaptive_sampling --rmsd /path/to/rmsd_all.json --rg /path/to/rg_all.json --case-id IPDE00000613 --out /path/to/new_output
```

Download **Full** RMSD/Rg JSON through the official entry pages:

| Entry | PDB | UniProt | Full frames | Purpose |
|---|---|---|---:|---|
| [IPDE00000265](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00000265) | 1AB2 | P00519 | 20 | Retain-all branch |
| [IPDE00000613](https://intpdd.slst.shanghaitech.edu.cn/inspde/case/IPDE00000613) | 1AWO | P00519 | 100 | Compression branch |

Data are not bundled or downloaded automatically. JSON must contain `xAxis.data`
with IDs 1..N and one or more `series[].data` arrays concatenating to N values.
Use the Full reference metrics unchanged. Do not recompute RMSD against the sample.

```python
from adaptive_sampling import sample_metrics
result = sample_metrics(rmsd, rg, case_id="IPDE00000613")
# result['frame_ids']: ascending one-based Full IDs
# result['weights']: normalized design weights, aligned with selected IDs
```

The complete pooled ensemble defines the dimensionless pseudo-energy
`E_i = (log(p_max/p_i) - min(log(p_max/p))) / ptp(log(p_max/p))`.
Equal-density inputs receive zero scores. Density estimation and singular-data
fallbacks match the current production `pseudo_energy` function. RMSD/Rg are
standardized before the 96×96 density-grid design. Two energy bands seed the
candidate partition forest. Axis-aligned cuts at quartiles generate a KD-tree-like
candidate hierarchy; dynamic programming selects its pruning and integer quotas.
The paper-facing API fixes epsilon=0.10 and T=20. Ensembles with N<=20 retain all
frames; otherwise K=min(N,max(K_noise,21)).

Within stratum h, m_h of N_h frames are drawn without replacement. A selected
frame receives `w_i=N_h/(N*m_h)`; weights sum to one. Reconstructed sample density
must use these weights and the **Full** density bandwidth. The reported exact
noise is a design-based expected KDE sampling error, not a realized discrepancy
bound for every individual random draw or a biological accuracy estimate.

`frames.csv` contains selected IDs, weights and inherited metrics;
`pseudo_energy_all.json` contains all Full frames plus selection flags;
`provenance.json` records settings, derived seed, hashes, IDs and weights.
An optional API `condition_index` vector maps selected frames to source conditions.
The base seed defaults to 20261013; SHA256 of sorted JSON `{case, seed}` supplies
its case-specific seed, matching the production rule. Use the original production
case directory name to reproduce its seed; using an official IPDE identifier is a
stable public-demo convention but may select different IDs.

The public website contains an older selection. A previous check of rounded
public 1AWO metrics gave 39 retained frames with current code, but different IDs
from its legacy 39-frame sample. Tests freeze **current implementation** outputs
and do not force agreement with old website selections. The present local source
metrics may differ in precision from the public downloads; input hashes identify
which data were used for a validation run.

`energy_sampler.py` preserves the verified numerical core, including development
helpers for other precision targets. The supported paper API above exposes only
the agreed epsilon/T settings. This module selects IDs/weights; it does not extract
trajectories or perform preprocessing/structural analysis.
