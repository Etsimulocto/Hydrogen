# AngleCore v0.1 — headless solver core

First step of separating the solver from the GUI (review priority 4). Pure Julia
standard library; it does not load GLMakie, read `ARGS`, or build data when
included, so it runs on a server or in CI and can fit many problems in one session.

| Piece | What it is |
| --- | --- |
| `Observation` | One typed A-B-C angle row (degrees, molecule, split, source). |
| `load_observations(path; symbols, split_file)` | Same validity filter as `angle_solver.jl`. With `split_file`, a frozen split from `spiral/splits/` replaces the CSV's own split column. Returns rows plus a report with SHA-256 hashes. |
| `build_problem(obs; symbols, dimension)` | An explicit `AngleProblem`. No hidden globals. |
| `lossgrad`, `score`, `solve`, `best_of` | Identical maths and defaults to `angle_solver.jl` v0.2, plus convergence status, iteration count and gradient norm in every result. |
| `write_manifest(path, fields)` | JSON manifest with git commit, Julia version, input and split hashes, and settings. |

Headless run (writes a new numbered folder under `spiral/exports/`):

    julia spiral/run_core.jl --imported --split spiral/splits/holdout_v1.csv

Tests: `julia spiral/test_core.jl` (also run by `.github/workflows/headless-tests.yml`).

Unchanged on purpose: `angle_solver.jl`, `palette.jl`, `palette_diagnostics.jl`,
`import_nist.py`, every launcher, dataset and export. They keep working as before.
Moving the GUIs onto this core, and changing the loss or optimiser, are separate
follow-ups so each change can be compared against the current behaviour.

Status: written in an environment without Julia; first execution is the CI run.
