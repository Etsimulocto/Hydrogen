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

## Angle-only inverse geometry experiment

Run `angle.bat` (Windows) separately from the original viewer. The original 118 element IDs and XYZ coordinates are transcribed from ELEMENTS6.xlsm Sheet1 A2:B119 and G2:I119, not replaced; the workbook remains unchanged. Some original XYZ coordinates coincide. The angle solver does not consume these coordinates or other element properties during fitting.

The seed constraints CSV has 16 NIST CCCBDB entries: 13 training and 3 held-out molecular contexts, 7 distinct triples, 9 constrained elements. Source URLs per row. Held-out examples share triples with training, so this tests context variation, not generalization to entirely new triples. The loss is mean squared cosine error; displayed scores are mean absolute angular errors in degrees. Solver uses random starts, normalized coordinates (translation and scale gauge), analytic gradient and backtracking. Eight-seed selection uses training loss only. No spiral, mass, group or prescribed radial ordering. A unique embedding is not identifiable from this sparse seed; directions, lengths and unconstrained coordinates are not measured. Repeated-element angles cannot be fit by a single elemental point and are excluded. Unconstrained elements are omitted from the fit and exported with blank coordinates. Full 118-element placement is not scientifically justified by the current angle dataset. 

The angle CSV can be extended with independently sourced rows using the same schema (no commas inside fields). Run local Windows runtime test before relying on the UI. Generated angle_fit.csv is not scientific evidence by itself.

## v0.2 — import and reproducibility tools

From repository root on Windows:

    .\spiral\import_angles.bat --limit 25
    .\spiral\angle.bat --imported

For a larger import use `--limit 0` (all indexed, parseable descriptors); cached pages are reused. Python 3 standard library only, no pip dependencies. Network access to NIST is required for uncached pages. The importer requests one experimental table at a time with at least a one-second delay, parses numeric angles, retains original HTML and JSON audit, excludes any qualified/commented rows conservatively and repeated-element site triples, and preserves the original seed CSV. Special descriptors such as aN#CZn are not parsed. A partial import can occur if pages fail; check the audit. The live importer was designed against the public index and example table but has not been network-tested on the user's PC. Source: https://cccbdb.nist.gov/expangle1x.asp and https://cccbdb.nist.gov/expangle2x.asp?all=0&descript=aHOC .

Imported data uses deterministic complete-triple holdout where training retains all involved elements; this is stronger than holding out another molecule of the same triple, but molecules can overlap across triple types and selection is not random. No guarantee all 118 elements have measurements. The older seed values are not a fully audited reference dataset. Run parser fixture tests with `python spiral/test_import_nist.py`.

Compare 32 seeds exports angle_seed_scores.csv and angle_pair_stability.csv. Near-best = training cosine loss within 10% of best plus 1e-8; pair distance divided by mean pair distance for each run; spread = max minus min across near-best seeds. Lower spread is reproducibility under this solver/data, not physical confidence or proof of uniqueness. Disconnected or weakly constrained elements, scale ambiguity and molecular environment conflicts remain. Compare held-out MAE, training MAE, and seed variability before asserting patterns. No spiral objective or coordinates fed to fit. Windows Open output folder and explicit data bounds also added. These Julia changes need local runtime validation. No background collection or automatic uploads.

## God's Palette — unified research GUI prototype v0.1

From the repository root, run `spiral\\palette.bat` for the bundled seed data or `spiral\\palette.bat --imported` for your locally imported angles. No network import is performed by this launcher. The prior spiral and angle solver launchers remain available. The angle solver entry point is now guarded so the Palette can share its numerical functions without opening a second window.

The GUI uses one current coordinate model and three observation lenses: Construction (training relationships), Bonding (highlight selected A–B–C vectors and compare the angle with its molecular context), and Data coverage (cyan training-constrained points, gray unconstrained points in original-chart mode). The original chart and random start are explicitly separate comparison models, not additional projections of the fit. Unconstrained points have no fitted coordinates. The inspector reads all 118 IDs/names; current source data is the selected angle CSV. The original chart coordinates are retained. Solve 1/8/32 seeds, selecting by training cosine loss only. The footer displays fitted, not displayed comparison-model, metrics. Manual export writes palette_layout.csv (fit only), and Open data folder locates it. The existing angle solver remains the tool for exporting detailed ensemble stability metrics.

Temperature, pressure, bond lengths, energies and charge/phase are reserved sections only; no synthetic thermal motion or unsupported physics is implemented. This is a GUI and integration prototype, not a validated universal construction model. No new measurements were collected. Requires local GLMakie runtime validation; Julia is not available in the authoring environment.
