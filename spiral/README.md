# Spiral Field Map v0.1
Standalone Julia/GLMakie wireframe. Run run.bat on Windows. The launcher installs project dependencies automatically; no separate Makie download needed.

66 historical chart entries (including Didymium, a mixture), 18 manually curated example compounds. The historical CSV is copied from the Hydrogen Lab transcription; uncertain values are retained. Spiral mode maps historical mass to radius and azimuth and class to height, placing H at the origin. Flat mode preserves the two source axes. Free graph mode uses a deterministic classical force-directed layout with composition links, not quantum simulation; isolated nodes are not scientifically constrained. Compound placement in spiral/flat modes is a stoichiometric centroid with a display offset, not a calculated molecular shape or reaction. No physical significance is assigned to map distances. Higher biological layers and bond-angle validation are not implemented. Local GLMakie runtime testing required.

## v0.2 — research workspace and diagnostics

- Camera presets (oblique, top XY, front XZ, side YZ), orthographic projection, fit button.
- View X/Y/Z stretch is display-only. Log mass changes the actual mapping; it is not the original historical axis.
- Independent trace, compound and composition-link toggles, pair-only compound filtering, selected labels and three-element map-angle measurements. Map angles are not molecular bond angles; repeated or coincident coordinates yield undefined angles.
- Windows process working-set and CPU-time counters (CPU expressed as percent of one core, so may exceed 100%), peak RSS and Julia GC-live bytes where supported, system free RAM and counts. Startup delta uses a snapshot taken after Julia/GLMakie initialization and UI control construction, not an empty-process baseline. No GPU or FPS instrumentation yet. Diagnostics CSV only written when requested.
- Synthetic packed-array storage benchmark from 1,000 to 1,000,000 nodes with 10 edges per node. Measures CPU construction time, allocated bytes and packed array bytes; does not render or simulate those nodes. First timing may include compilation. Run from smaller sizes first. Existing free graph optimizer is quadratic and is not used for this benchmark.
- CSV coordinate export contains model coordinates, not display stretch. Runtime integration needs validation on Windows.

## v0.3 — Bond Angle Validation

The inset displays the actual model-space A–B–C angle (B is the vertex) as gold unit rays, the matching molecular reference as a cyan dashed ray, AB and BC map distances, and signed error (map minus reference). Display stretch does not affect measurements. Auto match selects the first reference for the current triple; use the molecule menu to choose another context. Reversed outer atoms match the same reference. Repeated element symbols are not distinct molecular sites: same-endpoint map angles collapse to zero and no comparison error is reported. Coincident vertex vectors are undefined. Reference rays are comparisons, not generated molecular models.

Reference sources: NIST CCCBDB experimental angles: https://cccbdb.nist.gov/expangle2x.asp?all=0&descript=aHOC (methanol, ethanol, formic acid, phenol); https://cccbdb.nist.gov/expangle2x.asp?all=0&descript=aHOH (water); https://cccbdb.nist.gov/expangle2x.asp?all=0&descript=aHNH (ammonia); https://cccbdb.nist.gov/listangleexp3x.asp?bi=4&descript=aHCH&mi=1 (methane); https://cccbdb.nist.gov/listangleexp3x.asp?bi=31&descript=aHSH&mi=59 (hydrogen sulfide). CO2 and BF3 use ideal symmetry reference angles, not separately verified measured values. No measurement uncertainties supplied in this seed table.

Pure geometry tests: from repository root run `julia spiral/test_bond_geometry.jl`. These tests do not require GLMakie. Runtime tests still needed.

Automatic full-table layout is a future experiment: normalize independent elemental descriptors, use reproducible feature embeddings/constraint optimization, separate training and held-out molecular geometries, compare with periodic and shuffled baselines. The current free graph uses composition links only and is not a validated physical layout. A single elemental coordinate cannot reproduce molecular-context-dependent bond angles; distinct atom sites and local environment are required for that task.
