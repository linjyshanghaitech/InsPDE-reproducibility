# License scope

Jinyu Lin

ShanghaiTech University

linjy2022@shanghaitech.edu.cn

The original InsPDE code, original documentation and authored configuration
examples in this package are licensed under the MIT License in the root `LICENSE`.
Copyright (c) 2026 Jinyu Lin. The author confirmed the licensing decision before
this license was added.

## Third-party exceptions

- `docs/assets/inspde_workflow.png` reproduces manuscript Figure 1. Third-party
  database names and logos in the figure retain their owners' rights and are not
  relicensed under this repository's MIT License.

- `gpcr_hole_cavity/patches/holcal.f.diff` contains context from upstream HOLE2
  Fortran code and modifications to it. Preserve the upstream Apache License 2.0
  terms and attribution; the root MIT License does not replace them.
- `gpcr_hole_cavity/third_party/HOLE_LICENSE` is the retained upstream license.
- `gpcr_hole_cavity/third_party/NOTICE` identifies HOLE2 and the modifications.

The original InsPDE C constraint hooks and Python wrappers remain covered by the
root MIT License. Building them with HOLE does not remove HOLE's license and
notice requirements from the resulting combined distribution.

External libraries, upstream HOLE2 source, docking programs, model weights and
research datasets retain their respective terms. They are not relicensed by this
package. Local builds, virtual environments and research data are excluded from
the distributed source archive.
