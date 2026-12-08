# Project audit — 8 December 2026

Jinyu Lin

ShanghaiTech University

linjy2022@shanghaitech.edu.cn

## Actual project and scope

The inspected project is the local `InsPDE_code_release_review_20261208` package.
It contains 13 Python source files, four C hooks, one Fortran source patch, JSON/
YAML/Glide configuration examples, three module READMEs and a unittest suite.
The local working-data/build directory is not part of the distributed source.

The implementation provides metric-based adaptive sampling with weights and
provenance, native HOLE core-profile preparation/build/run tools, and static versus
ensemble A2A/CHEMBL78659 docking input examples. It does not contain the InsPDE
website/database, a full production pipeline, or a docking launcher. BioEmu2
parameters describe a custom adaptation that is not supplied as executable code.
No application server, database service, Node.js package or frontend build exists.

All public Python files, C hooks, entry points, imports, configuration families,
requirements files, existing documentation and ignore rules were inspected.
The 17 Python/C source files are unchanged from the preceding source checksums;
this audit changes documentation, dependency manifests and ignore rules only.
Existing native-build hashes were rechecked against all four binaries and their
current C hooks. The scientific native-build/repeat records are archived locally
and are not distributed; this documentation audit did not rerun the full native search.

## Documentation changes

The root README now describes the actual purpose and implemented functions,
technology/platform requirements, directory tree, installation, environment/input
configuration, module entry points, CLI/API use, actual input/output formats,
operational limitations and license status. Each usage claim maps to current
arguments or output-writing code. The three-frame JSON example and its documented
CLI/API outputs were executed in a separate working directory.

Module documentation retains the method details and clarifies optional MDTraj
installation. Author name, affiliation and email are displayed in separate
paragraphs. No new computational feature or service is claimed.

## Dependencies and environment

| Requirement | Evidence and action |
|---|---|
| Core dependencies | Actual imports require NumPy, SciPy and Numba; PyYAML is needed by configuration tests. `requirements.txt` covers them. |
| Optional structure reader | MDTraj is imported inside the preparation CLI. Added installable `requirements-cavity.txt`, including the core requirements. |
| Tested versions | Added `requirements-tested.txt` with observed direct-dependency versions. It is explicitly not a full transitive lock file. |
| Python packaging | There is no `pyproject.toml`/`setup.py`; commands run as modules from the project root. No installable console script is claimed. |
| Native tools | HOLE requires an external pinned checkout, C/GNU Fortran, make, patch, ar and ranlib; compiler runtime libraries must remain available. |
| Environment variables | Public Python code does not read application environment variables or dotenv. Inputs/options are supplied explicitly; no `.env.example` is necessary. |
| External docking | Programs, model weights, prepared features and adaptations are separate prerequisites. Python requirements do not install the docking workflows. |

The local system Python 3.10.12 lacks ensurepip, so standard `python3 -m venv`
failed. No system package was installed. The README documents the missing
venv/ensurepip prerequisite and an alternative using an existing `uv` installation.
A new isolated environment was created with uv 0.11.21 and
`include-system-site-packages = false`; installing `requirements-tested.txt`
succeeded. Eight tests passed there, as did all five CLI help entry points.

Tested direct dependencies are NumPy 1.26.4, SciPy 1.15.3, Numba 0.61.0,
PyYAML 6.0.2 and MDTraj 1.10.3. The installer resolved transitive dependencies;
this audit does not assert compatibility with every version in the broad ranges.

## Ignore rules and local material

The existing `.gitignore` was expanded for virtual environments, Python/Numba and
other caches, native compilation artifacts, logs, temporary files, IDE/system
files, dotenv files, private-key formats, and root-local data/results/model/cache/
database directories. `.env.example` remains explicitly allowed if a future
implementation actually needs it. Required source, patches, JSON/YAML examples and
requirements files are not ignored.

Ignore behavior was checked with ripgrep's ignore parser in a disposable fixture
without running repository commands: 22 local/generated-file examples were
excluded and 11 required source/template examples remained visible. All 48 actual
module source/configuration/example files were checked and remained visible.
Local data and builds are excluded from the review ZIP; no files were deleted to
implement the ignore rules. If such files were already tracked elsewhere, ignore
rules alone would not remove them from that history.

## Verification and remaining decisions

- Fresh isolated environment: dependency installation and eight tests passed.
- CLI help: sampling, example checker, HOLE builder, preparation and profile runner passed.
- README example: three input frames produced IDs 1/2/3 and weights 1/3 through both CLI and API.
- Existing scientific implementation: source hashes unchanged; existing four HOLE binary/hook pairs verified.
- Public text/configuration scan: no credential assignment/private-key patterns or original workstation paths found; this is a pattern check, not a guarantee against every possible secret format.
- Documentation links, distributed-file checksums and the local archive were checked after editing.

After the initial audit, the author confirmed MIT licensing for original InsPDE
material. The root `LICENSE`, README and `LICENSE_STATUS.md` now record that
decision and explicitly retain the HOLE patch's upstream Apache 2.0 scope.
HOLE's separate license and attribution remain included.

The initial documentation audit did not initialize, stage, commit or upload a
repository. Subsequent author approval authorized licensing updates, selection
of the `main` branch, pre-commit safety checks and a local initial commit.
The author subsequently supplied the public repository URL, and the reviewed
source was published at https://github.com/linjyshanghaitech/InsPDE-reproducibility.
No Overleaf files were changed.
