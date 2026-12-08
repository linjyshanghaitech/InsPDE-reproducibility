# Validation — 8 December 2026

Jinyu Lin

ShanghaiTech University

linjy2022@shanghaitech.edu.cn

| Check | Result |
|---|---|
| Offline tests | 8 passed, 0 failed; also passed in a separate copied directory |
| IPDE00000265 / 1AB2 | 20 Full → 20 selected; repeated IDs and weights identical |
| IPDE00000613 / 1AWO | 100 Full → 39 selected; repeated IDs and weights identical |
| Sampling CLI and frozen examples | Passed with the local input snapshots recorded in the expected JSON files |
| Official HOLE example preparation | IPDE00038001, Full frame 668; 2,384 heavy atoms; coordinates/radii match production preparation |
| HOLE clean source build | Four variants built; all four binary SHA-256 values match production binaries |
| HOLE upstream check | 291 files match the pinned upstream archive; zero mismatches |
| HOLE real-frame repeats | Each: 328 searches, 318 valid paths; full 145-layer output; selected centers/radii identical |
| Docking examples | Five methods × two conditions; JSON/YAML syntax, compound identity and key settings checked |
| In-place scoring recipe | Confirmed inplace; post-docking and ligand minimization disabled |
| Attribution / package contents | Source headers present; no original workstation paths, credentials, binaries or research structures bundled |

The selected real-frame path has minimum atom clearance 1.19864 Å, minimum segment
clearance 1.19808 Å, minimum envelope margin 5.06703 Å and maximum lateral step
0.40503 Å (permitted maximum 0.49722 Å). Full machine-readable results, input hashes,
binary hashes and software versions are in `VALIDATION.json`.

The two full native repeats exercised the numerical implementation. A subsequent
metadata-only correction gives successful paths the reason `accepted`; the final
validator was rerun on the real output and its reason field has a regression test.

## Limits and remaining author decision

- Original InsPDE material is now licensed under MIT after author confirmation.
  The HOLE patch and retained upstream notices keep their Apache 2.0 terms;
  see `LICENSE_STATUS.md`. The reviewed source is published at
  https://github.com/linjyshanghaitech/InsPDE-reproducibility.
- The real HOLE check covers one official frame, not a rerun of the entire cohort.
  This release implements the core 145-layer profile; terminal extensions are not included.
- The example transform is fixed to Full frame 668 and the hashed topology.
- Docking is a configuration demo only. External inference and Glide scoring were
  not rerun. PhysDock/BioEmu2 adaptations and prepared input features are not bundled.
- Sampling regression fixtures identify the current local metric snapshot. Public
  rounded metrics and legacy website samples can differ. Different hashes return
  `different_input_snapshot` rather than asserting an invalid exact-match claim.

Local builds and detailed logs remain under ignored `validation_local/` and are
excluded from the review ZIP. The superseded preliminary scripts were preserved
in the adjacent `InsPDE_code_release_superseded_20261208/` directory; they are not
part of this release. No Overleaf files were changed.
