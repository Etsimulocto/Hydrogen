# SpiralFieldMap v0.3 changes (2026-11-29)

This folder is a copy of `SpiralFieldMap`. The original folder is unchanged and is also zipped as
`SpiralFieldMap_backup_20261129_before_review_fixes.zip`. Run this version with
`.\SpiralFieldMap_v2\run.bat`. `run.bat --check --render` passes 60 of 60 tests (v0.2 had 48).

## 1. God's Palette: real held-out set

**Data.** `tools/scrape_cccbdb.py` downloaded every experimental bond angle listed by NIST CCCBDB
Release 22 (211 angle types, 1,718 rows) into `data/cccbdb_angles_raw.csv`, unedited. One angle type
(`aN#CZn`, 1 row) could not be fetched. Its `#` breaks the URL, and it is recorded as failed.
`build_angles.jl` turns the download into `data/angles_cccbdb.csv`. Every row is kept, with a status:

| status | rows | meaning |
|---|---|---|
| used | 322 | three different elements; usable by every model |
| environment_only | 535 | vertex element repeats at one end (H–C–C); only the environment model can place it |
| same_end_elements | 742 | both ends are the same element (H–O–H, C–C–C); zero angle in any point model |
| assumed_value | 100 | the authors marked the value "assumed", so it was not measured |
| non_element_symbol | 10 | D (deuterium) or X (dummy atom); not remapped |
| ion | 9 | charged species |

**Split.** The split is by molecule. A fixed hash of the CAS number sends about 30% of molecules to the
test set, so no molecule appears on both sides. The hash never sees the angle.

| | v0.2 (seed file) | v0.3 (CCCBDB) |
|---|---|---|
| elements constrained | 9 | 17 (element model), plus 23 vertex states |
| training angles | 13 | 225 (element model) / 613 (environment model) |
| held-out angles | 3 | 95–97 (element-representable) + 147 environment-only |

The old files `angle_constraints.csv` and `angle_imported.csv` are unchanged. Use them with
`--seed` / `--imported`.

## 2. Baselines and controls (`angle_benchmark.jl`, "Run held-out benchmark" button)

Held-out angles from molecules the fit never saw. The comparison uses the 94 rows both fitted models
can place. Results are from `exports/run_000003`.

| model | held-out MAE | median abs. error |
|---|---|---|
| Global training median (no geometry) | 5.64° | 3.51° |
| Median by vertex element | 5.20° | 3.29° |
| Median by vertex environment (element + bond orders) | **3.30°** | 2.22° |
| Median by element triple | 4.65° | 2.52° |
| Element points, fitted (3D) | 28.90° | 23.44° |
| Element points, shuffled training angles (3 runs) | 26.8–27.9° | 22.7–24.3° |
| Element points, random unfitted | 74.03° | 79.95° |
| Environment points, fitted (3D) | 11.13° | 5.17° |
| Environment points, shuffled training angles (3 runs) | 10.7–12.0° | 4.2–6.8° |

**What this says (negative result, kept on purpose).**
- One point per element cannot hold real molecular angles. Even in 16 dimensions the training error
  stays at about 25°. The angles a point layout gives must be mutually consistent across all vertices,
  and real chemistry is not. The v0.2 figure of 4.87° held-out error came from 3 angles and does not
  hold up.
- The fitted element layout does no better than a layout fitted to *shuffled* angles. It has learned
  the typical angle, not anything element-specific.
- Environment states (vertex = element + its two bond orders from the CCCBDB descriptor) cut the error
  from about 29° to 11°. That gain matches the shuffled control, though, so it comes from the extra
  freedom, not from learned chemistry.
- A lookup table of median angle by vertex environment (3.3°) beats every geometric model.

Dimension check (element model, 8 starts): 2D 33.8°, 3D 28.8°, 5D 24.0°, 8D 22.3°, 16D 22.9° held-out.

## 3. Hydrogen Lab convergence

The solver now applies Richardson extrapolation: grid N and grid 2N+1, combined as (4E_fine − E_coarse)/3.
It also shows the exact Coulomb model computed from the same constants, so numerical error and
model error are reported separately.

| at 6000 radial samples | v0.2 | v0.3 |
|---|---|---|
| ionization (eV) | 13.597343 | 13.598287 |
| error vs exact Coulomb model | 9.4e-4 eV | 3e-8 eV |
| Lyman α (nm) | 121.579932 | 121.568446 (exact model 121.568445) |
| Hα (nm) | 656.493264 | 656.469605 (exact model 656.469605) |
| NIST ionization | 13.598435 | 13.598435 |

Model − NIST = −1.5e-4 eV. That gap is physics the model leaves out (fine structure, QED, nuclear size).
It is not grid error.

## 4. Interface

- Tick labels are no longer clipped. The panel grids use `alignmode=Outside()`.
- The element map and the Reynolds curve show element symbols (toggle "Symbols").
- The Research tab is two aligned columns with entry counts, and its text is wrapped.
- God's Palette: the relationship inspector lists only the selected element's rows, the footer shows
  held-out baselines next to the fit, and a new "Run held-out benchmark" button writes a numbered
  export.
- The angle solver's gradient no longer allocates per row (same maths), so the larger set stays interactive.

## 5. Thermal View review (2026-11-30)

The Thermal View tab (`thermal.jl`, `thermal_model.jl`, `data/thermal_density.json`) was already in
this folder. Before any change, it was backed up as `SpiralFieldMap_v2_backup_20261130_before_thermal_review.zip`.

- Checked against the design: there is a 0 K cold end, a 59 °F / 288.15 K / 1 atm reset where
  every marker sits at its map position, and a log scale up to 100 GK. Direction is kept, and the
  radius scales with spacing relative to Earth. Phase colours come from ELEMENTS7.1
  `phase_transitions.json`, which is byte-identical to the ELEMENTS7.1 export. Only H and He move.
- **Fixed:** above 2000 K, H and He snapped back to their Earth positions in full colour (He went
  from 1.91× to 1.00× between 1999 K and 2001 K). Any marker without a spacing estimate is now
  drawn faded at its Earth position, and the inspector says why.
- The H/He ratio chart is now coloured by the current phase.
- Density sources were checked against the cited documents. He at 0 K (145.1) and He at 4.22 K (125.0)
  were confirmed in the sources. H₂ liquid (70.8) could not be machine-read from the PDF image; NIST
  WebBook gives 70.827. H₂ solid 88.61 is printed in the NASA table, but the scan is misaligned, so it
  may belong to 5 K rather than 6 K. That changes the spacing by under 0.1%. Each row now carries a
  `review` note.
- Proposed next data addition: `data/density_by_phase_PROPOSED.csv`. It has one row per (element, phase,
  T, P) with a source, a table/page, a method and a review status. It is not used by the app yet.

## 6. Density-by-phase table wired into Thermal View (2026-11-30)

- `tools/fetch_webbook_isobar.py` downloads the 0.101325 MPa isobar for every elemental fluid the
  NIST Chemistry WebBook offers: H₂ (normal), ⁴He, N₂, O₂, F₂, Ne, Ar, Kr and Xe. The raw replies
  and their query URLs are saved in `data/webbook_raw/`. Cl₂, Br₂, I₂, Rn and Hg are not in the WebBook.
- `tools/build_density_table.py` writes `data/density_by_phase.csv` (2,607 rows). Each row has the
  phase, T, P, density, method, source, URL, retrieval date and review status. Literature points from
  `thermal_density.json` are kept. Two are still used, because the WebBook has nothing there: solid H₂, and ⁴He
  at 0 K. Two are marked `used=no` because the WebBook covers the same state.
- `data/density_gaps.csv` lists the 109 elements with no temperature-dependent density, plus the single
  ELEMENTS7.1 density where one exists (87 of them). Nothing was estimated for these.
- Thermal View now reads the table. Rules: interpolate linearly in T only between rows of the same
  phase. A phase with one sourced row is held constant over its ELEMENTS7.1 interval (solid H₂ only).
  Outside the data there is no estimate, so the marker is drawn faded at its Earth position.
  The Earth reference spacing comes from the same table at 288.15 K. The old ideal-gas formula is no
  longer used.
- Data ranges at 1 atm: H₂ 13.96–1000 K (plus the 6 K solid point); He 0–2000 K; N₂, O₂ and Ar
  up to 2000 K; Ne 720 K; Kr and Xe 740 K; F₂ 300 K. None of the WebBook curves covers solids, so
  for example Ar, Kr and Xe stay faded below their melting points.
- Checks: 101 of 101 pass. New tests confirm every used row has a source and URL, N₂ is about 0.11× at
  77 K, the eight gases are about 1.34× at 700 K, and F at 1000 K, Xe at 1000 K and Fe all have no estimate.
