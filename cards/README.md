# God's Palette: indexed info cards

**Where things stand:** three maps share these files. `layers/index.html` is the newest: layers by distance, bonding angles by direction. It is live at spiralside.com/gods-palette/ and is the base for the Julia app; see [JULIA_PLAN.md](JULIA_PLAN.md). `angles/index.html` is the same without layers. `map/index.html` is the older recipe map with the tour.

One card per thing, one file per kind, one index over all of it. The map draws what is in the files.

| File | What it holds |
|---|---|
| `data/index.csv` | Every card: id, band, kind, name, file |
| `data/links.csv` | The branches: what is part of what, with atom counts |
| `data/elements.csv` | 118 element cards |
| `data/shapes.csv` | Element + bonding shape, with the typical angle and its range |
| `data/molecules.csv` | 525 molecules that have measured angles |
| `data/angles.csv` | 1,593 measured angles behind the shapes, each with its NIST page |
| `data/gaps.csv` | What is missing or needs checking |
| `wave/` | The electron wave solver (Julia, plus a Python twin) |
| `snap/` | Snap Lab, the self-assembly toy, and its ring test |
| `data/crystals.csv`, `crystal_corners.csv` | 1,724 measured crystals and their corners |
| `data/famous.csv` | 83 famous molecules with calculated shapes |
| `data/layer_map.csv`, `structure_map.csv` | Where every dot sits, with and without layers |
| `data/structure_paths.csv`, `bond_paths.json`, `path_neighbors.csv` | Things moving with heat, pressure and bonding, and what they pass |
| `data/structure_*_test.csv` | Checks against chance |
| `layers/index.html` | The layered structure map (newest) |
| `map/index.html` | The older recipe map. Open it in a browser (it loads three.js from the web) |

Card ids: `E006` element, `S-C-single-single` shape, `M-67641` molecule (CAS number without dashes).

## Element card layout

Ordered by what each layer of the map needs, inside to outside.

1. **Name:** id, number, symbol, name
2. **Place on the wave:** step, side, wave shape (s p d f), whether it closes a set
3. **Shapes:** measured angles by bond type
4. **Electrons and bonding:** configuration, ionization energy, electronegativity, electron affinity, charges, bond radius
5. **In bulk:** state, crystal, melting, boiling, density
6. **Core:** weight, commonest isotope, stable forms, longest half-life
7. **History:** year found, original phasing and magnetic class

**Left in ELEMENTS7.1, off the card:** repeated text copies of numbers, per-value status and reference columns, all 6,019 ionization stages, spectral lines, energy levels, the assigned XYZ grid.

**Added, because ELEMENTS7.1 lacks it:** bonding angles and shapes, bond radius, crystal type, and the wave position (its `waveform_position` and `reynolds_curve_class` columns were empty).

## The wave check

`wave/root_wave.jl` solves the electron wave equation for each atom from Z = 1 to 118 and fills the lowest waves first. No periodic table, period lengths or filling order is typed in.

Results from the Python twin (`wave/root_wave_reference.csv`):

- All 118 atoms settled.
- Only seven atoms have every wave full with a gap above 4 eV to the next one: He, Ne, Ar, Kr, Xe, Rn, Og. Those are the noble gases. The next largest is Zn at 3.7 eV, so the cut falls in a clear break, but 4 eV was picked after seeing the numbers.
- Compared with the configurations in ELEMENTS7.1, 83 atoms are within about half an electron, and 117 of 118 within two. The misses are mostly d and f atoms.

This is known physics (Herman-Skillman type atoms), reproduced here, not a new discovery. It leaves out relativity and correlation.

**The Julia version** was first run on 27 December 2026 on a Windows PC, for all 118 elements, in about 3 minutes. All 118 matched the Python twin (same last wave, gap within 0.05 eV), and the big closures came out as 2, 10, 18, 36, 54, 86, 118. The two programs use the same method, so this checks the code, not the physics.

    julia cards/wave/root_wave.jl 36
    julia cards/wave/root_wave.jl

The first line is a quick test on light atoms.

## How the map places things

**Elements.** Electrons fill wave sets of 2, 6, 10 and 14 seats (s, p, d, f), lowest n+l first, then lowest n. Each set gets a ring on the sphere. Giving every seat equal area puts ring `l` between cap areas `l^2/16` and `(l+1)^2/16`, so 2 + 6 + 10 + 14 = 32 seats cover the sphere exactly. Longitude is the seat number. Distance from the centre is the period.

What follows without being set separately: the columns of the periodic table line up along single directions, and seats across a ring share a wave shape with opposite spin. Helium lands with beryllium and magnesium, because it ends on an s wave.

**Everything built from atoms.** Direction = the average of its atoms' directions, weighted by atom count. Molecule distance grows with the log of the number of atoms. Points with nearly the same make-up are nudged apart (typically about 3 degrees for small molecules, more for the large labelled items).

**Choices, not physics:** one ring per wave set, equal area per seat, the starting longitude of each ring, and the distance scale. About 20 elements have ground states that bend the standard filling order. Make-up of living things and rocks is rounded.

## Shapes from the wave

`solve_shapes.py` starts five molecules with their atoms in crooked random positions and lets the electron wave pull them into place. Told: which atoms, and the laws. Not told: any bond length, angle or shape. On Windows, double-click `solve_shapes.bat` (it uses the Python environment made by `qchem/setup_qchem.ps1`).

| Molecule | Started at | Quick | Careful | Measured |
|---|---|---|---|---|
| Water | 89 | 101.9 | 103.6 | 104.5 |
| Ammonia | 78, 91, 140 | 103.9 | 105.7 | 106.7 |
| Methane | 63 to 134 | 109.5 | 109.5 | 109.5 |
| Carbon dioxide | 103 | 180.0 | 180.0 | 180.0 |
| BH3 | 63, 68, 80 | 120.0 | 120.0 | 120.0 |

Quick is MP2 with the cc-pVDZ basis (about 10 seconds for all five). Careful is CCSD(T) with cc-pVTZ (about 9 minutes on two cores). Both were chosen before the results. The remaining 1 degree for water and ammonia is mostly the size of the basis: the November water run reached 104.1 with a larger one. The quick pass gave identical angles on a second computer (Windows). One random start per molecule. Methane, carbon dioxide and BH3 are exact because of symmetry, which the solver found but was not given.

## The cube

Take the directions from a cube's centre to its 8 corners, 12 edge middles and 6 face middles. The angles between two directions of the same kind are:

- corners: 70.53, 109.47, 180
- edges: 60, 90, 120, 180
- faces: 90, 180

That covers the ideal shapes: line, flat three, tetrahedron, octahedron, and fcc and bcc metals. Hcp metals use the same 12 edges with three turned by 60 degrees.

**Test** (`python cards/cube_test.py`, results in `data/cube_test.csv`):

| | Every measured angle | One per kind of angle |
|---|---|---|
| Angles | 1,592 | 258 |
| Within 5 degrees | 84% | 76% |
| Average distance off | 2.8 | 3.2 |
| Random sets, average off | 7.9 | 7.5 |
| Random sets that fit as well | 0.4% | 1.5% |

**What it is not.** The ideal angles are standard chemistry (VSEPR, hybrid orbitals, cubic crystals), and the cube's symmetry is well known in crystallography. The cube gathers them in one picture; it does not explain them. The set was written down before the test but by someone who knew these ideal angles. For 89% of the data the nearest cube angle is 109.5 or 120, and most of it is carbon. Corner and edge directions differ, so when a tetrahedral atom bonds to a flat one the second cube must turn. Molecules as a whole do not sit on one grid.

**Use.** `off_by_deg` in `angles.csv` and `most_off_cube_deg` in `molecules.csv` give how far each real angle bends from the frame. The map colours molecules by it: 339 within 5 degrees, 166 within 12, 20 beyond. The 20 are mostly small strained rings, plus nitrogen dioxide and its relatives.

## Minerals and crystals

`python cards/build_crystals.py` (needs `pip install larixite`) makes 1,653 crystal cards (1,724 with the COD files and ice) from measured atom positions.

- **Source:** American Mineralogist Crystal Structure Database (Downs and Hall-Wallace 2003, American Mineralogist 88, 247-250), using the trimmed copy packaged with larixite. It has 1,704 named minerals with a structure; 51 were left out (theory only, no angles, or unreadable). Some common ones are missing from that copy, such as talc, kaolinite, malachite and borax.
- **One structure per name:** room conditions first, then the cleanest formula, then the most recent. 43 have only high-pressure or off-room-temperature data and say so.
- **Angles:** worked out here from the cell, symmetry and positions. An atom counts as bonded up to 1.2 times the nearest neighbour (1.12 in metals) and within 1.35 times the summed bond radii. Those cut-offs are choices; they matter most for lopsided surroundings.
- **Left out:** hydrogens, bends at oxygen-like atoms (such as Si-O-Si, about 144 degrees in quartz), and half-filled spots that sit too close together.
- **Checked against textbook values:** halite, quartz, calcite, fluorite, diamond, galena, sphalerite, graphite, cuprite, magnetite, uraninite.
- Files: `crystals.csv`, `crystal_corners.csv`, `crystal_notes.csv` (plain-word notes, entered by hand), `crystal_test.csv`.

**Cube test on crystals:** of 52,937 angles, 69% are within 5 degrees of a cube angle; average distance 4.5 against 9.3 for random sets, and none of 4,000 random sets fit as well. It fits less well than for molecules (84%). By number of neighbours it is strong for 3, 4 and 12, and weak for 2, 5, 6, 7 and 9 (8 is in between), where about 9% to 25% of random sets do as well. Crystal symmetry forces many of these angles, and similar minerals repeat them, so they are not independent evidence.

## Famous molecules and the tour

`python cards/build_famous.py --solve` (needs `pip install rdkit tblite ase`, about 3 minutes) makes 87 cards such as caffeine, aspirin and nylon.

- **Told:** which atom joins which (`data/famous_list.txt`, typed by hand). Each recipe has to match a separately typed formula or it is left out. Left- and right-handed centers in the sugars, steroids, vitamins and drugs were checked against their standard names.
- **Not told:** any angle or length. RDKit makes a rough start; GFN2-xTB, an approximate electron-wave method, relaxes it.
- **Test:** `famous_test.py` solves 20 small molecules the same way and compares 68 lab angles: 0.7 degrees off on average, 3.8 at worst (`data/famous_test.csv`).
- **Limits:** floppy molecules can fold many ways and one is shown. Plastics and beeswax are short pieces. The plain-word notes (`famous_list.txt`, `famous_notes.csv`) are entered by hand and not individually sourced.

The page opens with a 9-stop tour. Its words are in `STEPS` in `map/index.html`.

## Structure map (test page)

`python cards/build_angles.py` writes `angles/index.html`: 2,261 crystals and molecules placed by bonding angles alone.

- **Blueprint:** each corner's angles become a smooth curve (9 degree smear), averaged over the corners. Crystals include bends at oxygen-like atoms. Elements, lengths and recipes are not used.
- **Map:** PCA on the square roots of the blueprints; three axes keep 79% of the differences. The axes are frozen in `data/axes.json`, so adding things never moves the old crystals and molecules. (Before 29 December 2026 each rebuild fitted them again and shifted the map a little.) `--refit` starts over. Elements and corners still move when they gain evidence, since they are averages.
- **Test** (`data/structure_test.csv`): share of a crystal's five nearest neighbors with the same space group, which was not used to build it. Angle map 27%, full blueprint 32%, live recipe map 10%, chance 2%. Symmetry limits which angles are possible, so the two are related; this shows the map is organized, not that angles cause symmetry.
- **Known families it finds:** corundum with hematite, eskolaite, karelianite and ilmenite; halite with bunsenite, alabandite and altaite; quartz with berlinite.
- **Paths** (`data/structure_paths.csv`): 95 series where one paper measured one mineral at four or more heats or pressures. Median move is 0.13 on a map about 18 across; the big moves are changes of structure. Six are shown. Some large ones in the file come from disorder or a neighbor crossing the distance cut-off, so check before using.
- **Bonding** (`bond_paths.py`): BF3 + NH3 and CO2 + OH-, relaxed with GFN2-xTB at fixed distances, angles weighted by bond order.
- **Spiral check** (`structure_checks.py`, `data/structure_blur_test.csv`): between 60 and 130 degrees the single-angle curve is close to a growth spiral, but its growth per quarter turn moves between 1.33 and 1.48 as the blur goes from 3 to 22 degrees, with no trend toward 1.62. It is a product of the method. The placement of crystals holds up better: neighbors share symmetry 24% to 28% of the time at every blur.
- **Space check** (`data/structure_space_test.csv`): 1,653 made-up crystals with real neighbor counts and minimum gaps but random directions. 36% of real crystals sit more than 10% of the map away from any random one; two random batches miss each other 3% of the time. 15% of the random ones land far from anything real. Random means geometry only: no energy or chemistry. **This gap did not survive the fair test below.**
- The curve of single angles is a product of the method. Which parts are crowded is data.

## Layered structure map (test page)

`python cards/build_layers.py` writes `layers/index.html`. Distance from the center is the layer (zero point, quarks and electrons, nucleons, elements, corners, molecules, crystals); direction is the blueprint from the angle map above.

- **Aim:** a corner (an element with a set number of neighbors) points along the average of every time it was seen; an element points along the average of its corners. 34 elements have no angles in the data and wait in a ring at the bottom. Quarks, electron and nucleons are placed by hand.
- **Cost of the layers:** neighbors sharing symmetry drops from 27% (cloud) to 23%; chance is 2%.
- **Haze:** 2,912 fair random crystals from `fair_test.py` (`data/fair_haze.csv`). Stability not checked.
- **Adjustments for seeing:** elements and corners are pushed apart where they overlap; molecules and crystals get a fixed nudge of up to 1 degree.
- Stops at layer 6: there are no measured angles for cells or whole things.
- **Getting around:** zoom goes to the pointer, right-drag or two fingers slide, W A S D Q E fly, tapping a picked dot flies to it.
- **Build a corner:** runs the same placing formula in the page (checked against this Python version to 0.006 on a unit sphere). A corner is compared with 2,558 distinct real corners that have the same number of neighbors; with a bend added, it is compared with whole things. Under 0.05 reads "real", under 0.1 "close". Random four-neighbor corners pass 0.1 about one time in ten, but random eight-neighbor ones do more than half the time, so "close" means little when there are many neighbors. Angles only, no stability.
- **A-Z lists:** everyday things (grouped), minerals and crystals, molecules, elements, corners. Tested on desktop and phone sizes.
- **Search:** names, symbols, formulas and the plain-word notes. If nothing matches, each unknown word is corrected to the closest word on the map (swapped letters, doubled letters and mixed-up vowels count less), then searched again.
- **Heat & squeeze:** 36 heated and 42 squeezed crystals, one published series each, moved by one slider. Straight lines between measurements; where the space group changes, the jump is drawn halfway because the exact point was not measured. Twelve series are left out: the neighbor count changed without a symmetry change (our distance cut-off, or half-filled spots). 28 of the 78 turn less than 1 degree over their whole range. The "10 times bigger" switch changes only the view.
- **Watch it move:** any one or two of 103 paths (36 heated, 42 squeezed, 25 calculated bonds). Two of the same kind share the real temperature or pressure; a dot waits, gray, where it was not measured. Dashed parts are changes of structure. "Degrees apart" is the angle between the two directions on the map.
- **Info sheets:** every dot. Elements: bulk, electrons, corners, lab angles, core, where it shows up. Corners: angle range, bond lengths, partners. Crystals: weight mix, corners with bond lengths, shape family, box, density, conditions, paper. Molecules: 3D picture, weight mix, angles, weakest bond, source. Missing values are listed as missing.
- **Mixes** (`data/blends.csv`): things made of several molecules, such as petrichor. They have no angles of their own, so the dot sits at the average direction of its parts and links to each one. Add a line to add a mix.
- **3D pieces:** crystals show 30 to 46 atoms or fewer, walked outward along bonds from one atom at its measured positions (no hydrogen). Corners show one real example. Famous molecules show the calculated shape. The 525 lab molecules have angles only, so no model.
- **Filters:** elements, number of neighbors, kind, and main angle (read from the 4 degree bars).

**What a path passes** (`path_neighbors.py`): as hydroxide joins carbon dioxide, the carbon's angle mix passes tungstite (163 degrees), cristobalite (147), then berlinite and quartz (143, bond 53% formed), and ends by flat three-way molecules such as nitryl chloride. Gap to quartz 0.05, against 0.57 for two random things. This is a match of angle mixes, not of chemistry: quartz gets its mix from two kinds of corner, silicon and oxygen, while here one carbon has all of it. It has not been tested against chance yet.

## Heat on the map

- **Elements:** solid, liquid or gas from the melting and boiling points on their cards (1 atm).
- **Small molecules:** `comes_apart_K_rough` in `molecules.csv` is the heat where the weakest listed bond would break about once a second, `k = 1e13 exp(-D/RT)`, with rounded average bond energies. Rough: many molecules have easier ways to break. 57 have a bond type with no energy in the table and stay faint.
- **Big structures, cells and whole things:** `data/heat.csv`, rounded limits entered by hand and not individually sourced yet. Edit that file to change them.

## The fair random test

`fair_test.py` scrambles each real crystal but keeps its box, space group, recipe, kinds of sites and closest distances, then runs the same bond and blueprint code. 1,421 crystals could be scrambled in all 10 batches; 174 have nothing free to move, and 129 were left out (disordered, too crowded or too big). Results: `data/fair_test.csv`.

- **The empty space was mostly symmetry.** Against randoms that ignore symmetry, 39% of these crystals sat far from any random one. Against fair ones, 4% do (random against random: 7%).
- **Blank directions are mostly unsampled.** One fair batch leaves as much of the sphere blank as the real crystals do (22%). Ten batches reach 96% of the real blanks.
- **Sharing symmetry with neighbors is partly automatic.** Full blueprints: real 28%, fair random 11%, chance 2%. Remove near-twins and the lead shrinks: 9% against 5% at a gap of 0.05, 4% against 4% at 0.1. So the score comes mostly from families of minerals built alike, which the map does find from angles alone.
- **Not a fitting trick:** axes fitted on one half score 22% on the other half, the same as axes fitted on that half.

## Spin and magnetism

`build_spin.py` writes `data/element_spin.csv` from the open `mendeleev` package: unpaired electrons, core spin, core magnetic strength, turning rate and polarizability. Shown on element sheets. Magnetic order in crystals is next.

## Magnets: does the bend decide the spins?

Rules set before looking: oxides and fluorides with one kind of 3d metal (Cr to Cu), 60 drawn at random from 407 formulas in MAGNDATA (Bilbao Crystallographic Server; Gallego et al. 2016, J. Appl. Cryst. 49, 1750), 20 of them held out. `mag_test.py` finds each metal - oxygen or fluorine - metal bridge with the map's bond rule and compares the two moments. LaMnO3 comes out as known (8 links the same way, 4 opposite, all near 154 degrees). 39 were usable (29 to learn on, 10 held out); in the others no ordered metals share an oxygen or fluorine, or the file was wave-like. Each magnet counts once.

| Bend | Magnets | Opposite, of links not at a slant | 95% range |
|---|---|---|---|
| 125 to 180 | 22 | 95% | 88 to 100 |
| 105 to 125 | 10 | 61% | 36 to 85 |
| 80 to 105 | 21 | 44% | 29 to 60 |

- **It sorts:** the chance that an opposite link has the wider bend is 0.83 (0.74 to 0.91); on held-out magnets 0.81 (0.61 to 0.92).
- **It missed the mark set in advance:** a 118 degree cutoff learned on the first group got 72% of held-out links right; always saying "opposite" gets 87%. Balanced for that, 82% against 50%.
- This is the known Goodenough-Kanamori rule, not a discovery. The bend alone cannot call the 90 degree cases: which metal, and how its electrons are arranged, matters.
- **Data access:** the whole of MAGNDATA is only for approved academic accounts, so it was not bulk downloaded. Single entries are open; their files are not in this repo. Derived numbers: `data/magnet_bridges.csv`, `data/magnet_test.csv`, `data/magnets.json`.

## Magnets, part two: add the electron count

Each metal's charge comes from the recipe balancing to zero, checked against its bond lengths (bond valence, O'Keeffe and Brese 1991), so outer electrons = bare atom's minus charge. Known miss: Ag2NiO2 comes out as 8 and should be 7; left alone.

Five rules were fitted on the first 39 magnets. The one with the lowest leave-one-out log loss was locked in `data/magnet_rule_locked.json` (commit 9e76155) before 40 fresh entries were opened. 24 of those were usable at the time. Pass mark: beat always "opposite" and the bend alone.

| Rule | Fresh links right | 95% range |
|---|---|---|
| **Locked choice: bend + one number per electron count** | 73% | 58 to 87 |
| Bend alone | 76% | 62 to 89 |
| Always opposite | 69% | 53 to 83 |
| Not chosen: bend + distance from half full | 90% | 81 to 97 |

- **The locked rule failed.** It has eight numbers to learn from 38 magnets, which is too many.
- **The 90% is a lead, not a result:** it was one of several rules looked at. It needs its own fresh sample.
- After the test the reader was taught deuterium, which adds 2 magnets: 75, 77, 70 and 91%. Same conclusion.
- **All 65 magnets together** (not a prediction): bends under 125 degrees are opposite 81% of the time when both metals are half full (13 magnets, range 70 to 91) and 30% when both have 6 to 9 (23 magnets, 15 to 46). Bends of 125 and up: 92% (34 magnets, 85 to 98).
- About 100 single entries of MAGNDATA have been used so far.
- **Permission:** on 30 December 2026 the Bilbao Crystallographic Server team (Emre S. Tasci) cleared the whole database for this project by email, with rules:
  - Non-commercial use only.
  - Share only what we work out. Never the .mcif files, or enough to rebuild a crystal (space group number, symmetries, positions and cell sizes together).
  - Say plainly that the work depends on MAGNDATA, and cite the site and both articles: Gallego et al. 2016, J. Appl. Cryst. 49, 1750 and 49, 1941.
  - Register and take the one compressed file, not entry by entry.

## Tour (layered map)

Ten stops in `STOPS` in `layers/index.html`: title, words, what the map does, live line, buttons, names to label. Each stop drives the real map. First-time visitors are asked if they want it; the Tour button replays it; a link ending in `#tour` starts it right away. Arrow keys and Escape work.

## Particles

`build_particles.py` reads the Particle Data Group's 2026 database (`pip install pdg`, CC BY 4.0; F. Takahashi et al., Int. J. Mod. Phys. A 41, 2630011, 2026) and writes `data/particles.csv`, then puts `layers/particles.part.html` and its data into `layers/index.html`. Edit the view in the part file, never in index.html. It runs on its own; `build_layers.py` leaves it alone.

- 798 dots. Across = isospin, front to back = strangeness, height = mass (log scale), round a column = spin and parity, dot size = how long it lasts. The six groups, and the order of leptons and force carriers, are placed by hand.
- Baryons, leptons and quarks share a dot with their antimatter twin. Mesons keep both, because the pattern needs both.
- Isospin comes from charge = I3 + (baryon number + strangeness + charm + bottomness + topness)/2. Quark make-up comes from name and charge; it agrees with the standard ID number for all 434 that can be compared (neutral light mesons only count as "a matching pair").
- 707 masses are listed, 86 are read from the name and marked. 5 particles with no mass at all are left out.
- 1,566 decay ways are drawn. General names ("N pi") are turned into real particles that keep charge, baryon number and lepton number balanced. 2,956 listed ways are not drawn (loose wording like "anything", or past the top seven), and 1,810 were looked for and not seen. Cards count both.
- Following the commonest drawn way each time, 597 of 619 end as only electrons, protons, neutrinos and light, or their antiparticles.
- The blank spot: with today's masses the ten step 1232, 1385, 1533; one more step gives 1684 and the Omega-minus is 1672.5.

## Reactions: can the map tell a real one from a made-up one?

**No.** `reaction_test.py` relaxes 25 textbook reactions (one new partner joins an atom) with GFN2-xTB and asks whether the real finish sits closer to its start than finishes swapped in from the same group (same element, same partner counts). Reactions, swaps and pass mark were locked in `data/reaction_test_locked.json` and committed (`51b2854`) before anything was calculated.

- Locked result: p = 0.0435, "weak" by the locked rule (pass needed p < 0.01). The real finish was the closest one 6 times in 25; chance is 5.
- It does not hold up: without carbonyl fluoride + fluoride p = 0.21, without trimethylaluminum + ammonia p = 0.18.
- Average angle only: p = 0.25. Direction on the map: p = 0.0145, closest 5 of 25.
- Seen afterwards, so a lead and not a test: the 25 roads fall into three, by partner count (2 to 3, 3 to 4, 4 to 5). The closest other road has the same partner count for 25 of 25 (about 11.5 by chance), the same element for 18. Much of this is automatic, since the partner count largely sets the angles.
- One finish (methyltrifluorosilane + fluoride) needed a second starting guess to settle; the script tries fixed seeds in order.
- The method shares charge too easily at long range, so negative partners show some bond too early and the first step of those roads is rough. Seven roads stop short of the farthest distances for the same reason.
- `data/reaction_test.csv` has every reaction; `data/reaction_paths.json` has the roads, shown under Watch it move, "All 25 reactions at once".

## Energy: downhill or uphill, and how high is the hump?

`energy_test.py` checks two calculation methods against published numbers. Reactions, humps and pass marks were locked in `data/energy_test_locked.json` and committed (`acae0e3`) before any energy was calculated. The locked order was quick method first, stronger one only if it failed.

| | Energy given off, 60 reactions (pass: direction right 90%, median error 20 kJ/mol) | Hump, 68 different ones in BH76 (pass: median error 20 kJ/mol) |
|---|---|---|
| Quick, GFN2-xTB | direction 56 of 60, error 42: **fail** | error 66: **fail** (always guessing the middle hump gives 31) |
| Stronger, M06-2X | direction 60 of 60, error 11: **pass** | error 4.2: **pass** |

- Answers: part 1 is measured (Active Thermochemical Tables 1.112, 0 K, through the `chemicals` package). Part 2 is high-level calculation, not direct measurement (BH76, github.com/grimme-lab/GMTKN55, branch v2).
- Always saying "downhill" would get 38 of the 60.
- M06-2X was tuned on data that overlaps BH76, so its hump score is flattering.
- Biggest miss: trans-2-butene + peroxynitrous acid, 93 kJ/mol off. Cause not looked into.
- Shapes and zero-point energy come from GFN2-xTB in part 1. In part 2 the published shapes were used, so finding the top of a hump ourselves is **not** tested.
- Tested on H, C, N, O, F and Cl, with a little S and P in the humps. Not tested: boron, aluminum, silicon, or how much energy is given off by reactions of charged pieces, which most of the 25 roads have.
- `data/energy_test.csv`, `data/hump_test.csv`: every reaction. `.energy_cache.json`: the finished energies and shapes, so the script scores in a second; delete it to calculate everything again (about 40 minutes).

## Reactions section

`build_reactions.py` puts 369 things and 76 known reactions into the page (29 KB). Pick one or two things; the page works out in the browser every way the atoms balance with one or two products.

- **Heat:** measured heats of formation at 25 C, each thing in its everyday form (solid, liquid or gas). Gases from the Active Thermochemical Tables 1.112 where listed (51), the rest from the CRC Handbook (243), elements zero by definition (75).
- **Known reactions:** `data/reactions_known.txt`, typed from general chemistry. The build stops if one does not balance or uses something not on the list.
- **Solids:** `data/reaction_solids.txt`, typed by hand with CAS numbers, because formula matching was not safe: many crystal cards leave out hydrogen, and some looked-up formulas are wrong. Each formula is checked against its map card, hydrogen aside.
- **On paper** means balanced only. Products must be on the list, so real products can be missing.
- **Slots for the Julia app:** the hump and any calculated energy. The card says "hump: not known yet". `data/reaction_things.csv` and `data/reactions_known.txt` are plain files that both can read.
- Left out on purpose: explosives, chemical weapon ingredients, and most very toxic gases.
- Baryte and Celestine had no oxygen in their recipe (BaS, SrS). Both came from the same 1925 paper. Fixed 29 December: Baryte is just another spelling of Barite, so its dot is gone, and Celestine uses a 1998 measurement. A search for other minerals whose record lacks oxygen that a second record has found only these two.

## Alloys and mixes

`data/mixes.txt`: 60 recipes (31 alloys, 10 gases, 19 drinks, foods, rocks and more), plus petrichor in `data/blends.csv`. Add a line to add one; the build stops if a part is not on the map or the shares do not add up to 100.

- **Alloys sit by their own angles.** 27 of 31 keep a crystal pattern that is already on the map (brass has copper's, stainless steel has hot iron's), so the dot points where that crystal points. The other 4, and all other mixes, sit between their parts, weighted by share.
- **Counts:** alloy recipes are by weight and are turned into atoms with the element weights. Gases are by volume, which is the same as counting molecules. Everything else is by weight.
- **Source:** typical recipes, typed from general knowledge. Checked on the web: Galinstan, Field's and Wood's metal, Inconel 718, the mercury share of fillings (FDA), Mars and Venus air (NASA, MIT). The rest were not checked against a source.
- Mixes are left out of the crystal and molecule counts, the heat tool and the filters by kind.

## Room left

`build_layers.py` prints a ROOM line. One page may hold 16 MB; past about 5 MB of download, phones suffer. On 29 December 2026 it is 2.9 MB, 1.1 MB to download. Each crystal costs about 1.0 KB (0.4 KB to download), so about 10,000 more fit this way. After that: load info sheets on tap, then the app.

## Extra crystals from the Crystallography Open Database

`data/cod/` holds 66 public-domain structure files for well-known minerals the packaged database lacks (talc, malachite, borax, turquoise, epidote...). `list.csv` names them. All were measured at room conditions.

1. `python cards/add_cod.py amcsd_cif1.db merged.db` (needs `pip install gemmi`)
2. `build_crystals.py merged.db` (this also rewrites the older `map/index.html`)
3. `build_layers.py merged.db`, then `build_melting.py`, then `build_layers.py merged.db` again

To add one: put its CIF in `data/cod/`, add a line to `list.csv`, and rebuild. Fetch single files slowly, one connection with a few seconds between files, as the site asks. For everything, use their 18 GB archive.  **Ice** (Ice, II, IV, VI, VII) gets its own rule in `build_crystals.py`: two oxygens are linked when they are within 3.1 Å and, where hydrogens were measured, one sits on the line between them.

## Heat everything (layered map)

Heat & squeeze opens on **Heat everything**: all elements, corners, molecules and crystals, or your own picks.

- **Wobble:** `heat_all.py` reads the measured atom displacements in each crystal's own study (1,203 of 1,719 have them). It grows with the square root of temperature, and lighter things shake faster.
- **Letting go:** `data/melting.csv`, written by `build_melting.py` from the open `chemicals` package (CRC Handbook, Bradley open melting point set, NIST WebBook and others; every row names its source). Crystals match by recipe, so forms of one recipe share a number. `data/crystal_heat.csv` holds the ones that break down first, plus a few typed melting points; those are rounded and from general knowledge. Elements use their own points. Molecules no longer show a break-apart temperature: it was guessed from the weakest bond, and that is not a real decomposition point.
- **Left out:** estimated values, boiling points from lists that mix in vacuum values, plastics (we only draw a short piece), and melting points that clash with the boiling point.
- **Unknown:** crystals with no number stay gray and only shake.
- **Tried and dropped:** the Lindemann rule (melts when wobble is about a tenth of the neighbor distance). On 57 crystals with known melting points it landed within 25% for 26% of them; guessing the middle value every time got 46%.

## Snap Lab: self-assembly

Open `snap/index.html`. Loose C, H, N and O atoms drift, meet and bond. `snap/snap.js` is the engine.

- **Told:** bonds per atom, bond lengths (card bond radii), the median measured angle per bond type (`data/shapes.csv`), average bond energies (textbook values).
- **Not told:** any molecule, formula or ring size.

**Ring test** (`node cards/snap/ring_test.js`, results in `snap/ring_test.csv`): 60 C + 60 H, 12 runs per rule, only the angle rule changes.

| Angle rule | 3 | 4 | 5 | 6 | 7 | 8+ |
|---|---|---|---|---|---|---|
| Measured | 0 | 12 | 28 | 14 | 4 | 9 |
| All 90 degrees | 30 | 229 | 5 | 0 | 0 | 0 |
| All 140 degrees | 0 | 0 | 0 | 0 | 0 | 1 |

So in this model the 5- and 6-sided rings come from the measured angles. The strain penalty strength was set by hand and not tuned to the result.

An earlier version with no reaction barriers gave the same pattern with more rings (measured: 20, 74, 54, 13 and 3 rings of 4, 5, 6, 7 and 8+).

Heat: finished molecules need a push to swap partners (`PUSH` in `snap.js`, two rounded hand-set barriers). From 80 H + 40 O, the average number of waters after the same time was 9 at heat 300, 18 at 2500 and 31 at 4000 (4 runs each).

Limits: equal atom weights, one barrier per kind of reaction, a round container, no charges or hydrogen bonds. It shows what the shapes allow, not real reaction rates or amounts.

## Where the data comes from

- Element values: ELEMENTS7.1 (PubChem, NIST ASD, NIST atomic weights, IAEA; see its sources sheet)
- Angles: NIST CCCBDB experimental angles, from the SpiralFieldMap_v2 download. Ions, dummy atoms and values marked assumed or fixed are left out.
- Bond radius (Cordero) and crystal type: the `mendeleev` Python package, a secondary source
- Crystal angles: calculated for ideal fcc, bcc, hcp and diamond lattices. Real hcp metals such as Zn and Cd are stretched.

Shape families are labels set by the median angle: line 170 and up, flat 114, tetrahedron 107.5, bent 97, tight below that.

The map also has hand-placed parts that are not in these files yet: the large labelled molecules, big structures, cells and whole things, and some crystal and compound shapes from textbooks. That is why it shows shapes for more elements than `shapes.csv` does.

## Rebuild

    pip install pandas mendeleev
    python cards/build_cards.py ELEMENTS7.1_export/csv SpiralFieldMap_v2/data/angles_cccbdb.csv
    python cards/build_snap.py
    python cards/build_crystals.py
    python cards/build_famous.py --solve
    python cards/bond_paths.py
    python cards/build_layers.py      (runs build_angles.py too)
    python cards/build_particles.py
    python cards/build_reactions.py
    python cards/reaction_test.py     (before build_layers.py)

## Constellations (the view from the center)

The **Sky** button puts you at the zero point looking out. Direction on the map means angles, so crystals with the same angles line up from there. The slider backs you out, or walks you around to the side of a chosen constellation.

- `constellation_test.py` looks for clumps in the real sky and in 20 scrambled skies. Rules were locked first in `data/constellation_test_locked.json`.
- **The locked test failed.** The real sky has 24 clumps and luck makes 12.4 on average. The rule asked for 5 times luck.
- **Chosen after seeing that result**, so weaker evidence: `build_sky.py` keeps only clumps whose lead over luck is more than 6 stars. Six remain. Garnets (lead 16) and spinels (15) beat every scrambled sky, whose best lead was 10. Stacked Sheets (10), Zircons (9), Four Arms (9) and Jades (7) beat 19 of the 20 (each sky's own best lead).
- Six more groups (metals, salt, diamond, fluorite) are pinned by symmetry, so scrambling cannot test them. They are drawn in yellow.
- Names, words and which members the lines go through are picked by hand. The lines are the shortest web between those members as seen from the center.
- Run order: `build_layers.py`, then `build_sky.py`. Members are in `data/constellations.csv`.

## Pictures of the small molecules

`build_small.py` draws the 525 molecules whose angles come from lab tables. Those tables give no positions, so the shape is calculated (GFN2-xTB) and then checked. The rule was set first: show it only if every measured angle that can be compared is within 8 degrees.

- **491 of 525** have a picture. 75 three-atom ones are bent to the measured angle itself, so only their bond lengths are calculated. For the other 416 the biggest miss per molecule is 1.6 degrees for the middle one and under 4.2 for nine in ten.
- "Compared" means the picture's closest angle of the same three elements, which is a forgiving check when a molecule has several.
- The 34 left out are in `data/small_shapes.csv` with the reason.
- The starting points were improved once after the first run, because bent things started out straight got stuck. The 8 degree rule did not change.
- Which atoms join: the `chemicals` package by CAS number, or `data/small_smiles.txt`, typed by hand.

## Buttons, map key and trips

Three groups: Explore, Transform, Research (`tab` in `layers/index.html`). Trips use the tour engine: `TRIP.main`, `TRIP.water`, `TRIP.carbon`. Links ending in `#water` and `#carbon` start them.

## Frozen places for elements and corners

They are pushed apart a little so they can be seen, and one changed average used to ripple through all of them (fixing two crystals moved Neodymium by 1 unit). `data/seats.json` now holds their places. `build_layers.py --reseat` works them out again.

## Frozen data for Julia

`make_pack.py merged.db 1.0.0` writes `release/v1.0.0/` and a zip: every id, place, raw angle, fingerprint, the placing formula, all test results and checksums. `check.py` inside it rebuilds every place from the raw angles. A finished version is never edited; make a new number instead.
