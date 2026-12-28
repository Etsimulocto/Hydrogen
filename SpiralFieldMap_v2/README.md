# Spiral Field Map

## Thermal View

Use the **Thermal View** tab to compare pure elements at **1 atm**. The slider runs from **0 K** to **100 billion K**, with **Earth · 59 °F (288.15 K)** at the midpoint. The hotter half of the slider is logarithmic. Try **0 K → 10 K → Earth** to see hydrogen and helium move through different phase sequences.

- Phase colors use paired, ordered thresholds from ELEMENTS7.1 as approximate 1 atm values, with sourced melting points for aluminum and lead. The view handles helium explicitly and leaves carbon, arsenic, predicted states, and incomplete thresholds unclassified. Use **Previous transition** and **Next transition** to inspect the recorded boundaries.
- The map normalizes cube-root volume per particle to the Earth setting. Markers move radially where density data cover the selected temperature. The view refits as temperature changes to keep the moving markers and Earth reference in frame. Hydrogen is at the map origin, so its halo scales. Faded markers lack a spacing estimate. The table interpolates within a single phase and does not extrapolate its curves.
- Twelve elements have density data. Nine use NIST WebBook reference isobars, with supplemental cold points for hydrogen and helium. The aluminum and lead rows are calculated from the authors’ published Tait equations at 1 atm. Aluminum covers 10–933.473 K in the solid and 933.473–2,360 K in the liquid. Lead covers 50–600.612 K in the solid and 600.612–1,600 K in the liquid. The lead coefficients give 9,428 kg/m³ at 1,600 K, about 0.17% above the 9,412 kg/m³ value reported in the paper. [Aluminum model](https://doi.org/10.3390/met12081346) · [Lead model](https://doi.org/10.3390/met12010016)
- Copper covers **224.15–578.15 K** in the solid and **1,400–2,400 K** in the liquid. The solid curve combines the measured linear expansion of electrolytic copper with an independent density anchor. The liquid curve uses the Assael reference-density column reproduced by Schmon et al. Both are ambient-pressure approximations in the 1 atm view. The marker fades in the gap and outside the ranges. [Solid expansion, p. 28](https://nvlpubs.nist.gov/nistpubs/Legacy/circ/nbscircular73e2.pdf) · [Density anchor, Table 1](https://srd.nist.gov/jpcrdreprint/1.555614.pdf) · [Liquid reference data, pp. 113–114](https://www.tugraz.at/fileadmin/user_upload/Institute/IEP/Thermophysics_Group/Files/DA-schmon_alexander_2016.pdf)
- **Metal comparison** pins copper, aluminum, and lead side by side. Each column shows estimated phase and spacing as a percentage of that element’s 59 °F spacing. A dash marks an unavailable estimate. Select Cu in the inspector to see both coverage ranges.
- Run `python -B tools/build_density_table.py` from the `SpiralFieldMap_v2` folder to regenerate the density table and gaps list. The table keeps the method and source locator for each row. Approximate phase coloring stops above 6,000 K. The stellar presets remain temperature landmarks.

One Julia desktop window brings together the historical Reynolds Curve, the ELEMENTS7.1 reference data, Hydrogen Lab, and God’s Palette.

**v0.3 (this folder, `SpiralFieldMap_v2`)**: God's Palette now uses every experimental angle in NIST CCCBDB, split by molecule, with baselines and shuffled-label controls. Hydrogen Lab uses Richardson-extrapolated energies. See `CHANGES.md` for what changed and the before/after numbers, including the negative benchmark result. Launch it with `.\SpiralFieldMap_v2\run.bat`. To rebuild the angle data, run `python tools\scrape_cccbdb.py data\cccbdb_angles_raw.csv`, then `julia --project=. build_angles.jl`. Pass `--seed` or `--imported` to use the original hand-picked angle files.

## Open on Windows

From PowerShell in the project workspace, run:

```powershell
.\SpiralFieldMap\run.bat
```

You can also double-click `run.bat` inside `SpiralFieldMap`. Julia and OpenGL graphics support are required. The launcher looks for Juliaup in the user profile and falls back to Julia on PATH. Set `JULIA_EXE` to a full executable path to select a specific installation. The first launch may need internet access to install the packages in `Project.toml`. No Python server is required.

The desktop window opens at 1600 × 900. The four tabs stay in the same top bar as the window resizes. The map and construction plots expand into the available workspace.

## Start with hydrogen

1. In **Spiral Field Map**, choose **H** and click **Open H in Lab**.
2. Click **Run Julia**. Rotate the probability cloud or choose 1s, 2s, or 2p. Change the radial sample count to check convergence.
3. Compare ionization, Lyman α, and Balmer α with the NIST references in ELEMENTS7.1. The wavelength reference uses level-energy differences. The Coulomb solver uses independently specified constants and omits fine structure and QED.
4. Select **He** on the map and open it in the Lab to browse neutral helium spectra. The numerical solver models hydrogen. The spectra retain observed and Ritz values, air/vacuum labels, and version-qualified line IDs.

## Views

| View | What you can do |
|---|---|
| Spiral Field Map | Inspect all 118 elements, rotate the assigned 3D coordinates, and switch to the historical curve. Use the element menu when points overlap. Physical sizes and assigned geometry are separate quantities. |
| Hydrogen Lab | Run the radial eigensolver, plot probability, compare benchmarks, and browse H I and He I spectra. Changing the electron mass pauses the natural-hydrogen comparison. |
| God’s Palette | Use the shared element selector, examine angle constraints, solve multiple starts, compare dimensions 2–8, and export diagnostics. The optimizer uses training angles. The held-out data and original chart are available for comparisons. |
| Research | Browse physical boundaries and tracked unknowns, including entries for the selected element and the Eighth Field. The Eighth Field remains an open hypothesis. |

God’s Palette uses the bundled seed constraints by default. Pass `--imported` to use the bundled imported constraints. Exports go into numbered folders under `SpiralFieldMap/exports/`. Unconstrained elements lack fitted coordinates. Angles alone leave scale and absolute orientation undetermined.

The bundled reference tables are unedited JSON exports from ELEMENTS7.1. The standalone tools cover additional workflows, including the original geometry viewer and all six Hydrogen Lab parameter multipliers.

Run `run.bat --check` to test reference loading, the map-to-lab workflow, and the shared selection across views. Add `--render` to test drawing all four tabs on a machine with OpenGL access.
