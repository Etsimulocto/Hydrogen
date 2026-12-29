# God's Palette: plan for the Julia app

Status, 28 December 2026: planning. No app code yet. The layered structure map (`layers/index.html`) is the design to build on. It is also live at spiralside.com/gods-palette/ (since 28 December), in place of the older recipe map and its tour.

## The idea

Everything grows out of one zero point. Distance is the layer, direction is the bonding angles, and the data draws it. We are making a plotter: the measurements belong to the people who made them, and their names go up front.

## Decided

1. **Angles are the blueprint.** They choose the direction. The recipe map stays as a second view.
2. **Layers are distance.** Zero point, quarks and electrons, nucleons, elements, corners, molecules, crystals. More complex things sit farther out inside a layer.
3. **Nothing measured is placed by hand.** Position comes from a formula. The five things below the elements have no angles and are the exception.
4. **Change is movement.** Heat, pressure and bonding move a dot along a path.
5. **Every fact is labelled** measured, calculated or drawn. Possible-but-unproven things are haze, never solid dots.
6. **Stop at layer 6 for now.** Cells and whole things have no measured angles.
7. **First user is the Architect.** A version for everybody comes later.
8. **Math and window are separate.** Julia does the data and the math; the window is a web page it serves on the same PC, like `lab_server.py` here. The window can be swapped later.

## Rules, so we do not paint ourselves into a corner

- One database that every view reads. No facts that live only inside a page.
- Permanent ids. Never number things by their order in a list.
- The placing formula is saved with its numbers and a version. Adding things must not move old things. The axes come from today's 2,261 things, so freeze them before adding more.
- Load what is on screen, more as you zoom in. Pairs of elements: 6,903. Threes: 266,916. Fives: about 175 million.
- Check a claim against chance before believing it.

## What the app does that a page cannot

1. Hold the open crystal databases (500,000+).
2. **Pick an empty spot, build something that fits, and calculate whether it holds together.**
3. Move things with real physics: heat, squeeze, bond.
4. Report what a moving thing passes on the way.
5. Rerun every test with one button.

## Controls (agreed 28 December)

- Every slider says what it is: measured, calculated, or just the view.
- Built in the test page, to carry over: corner builder, filters, free camera, A-Z lists, forgiving search, heat and squeeze.
- Heat and squeeze move only what was measured; the rest stays gray, never guessed. The app could calculate more, labelled calculated.
- Math knobs such as the blur go in a separate lab drawer. Anything that vanishes when they turn was not nature.
- Reactions as paths: run many real and fake ones and see if real ones share stops.

## Start here (29 December 2026)

The site part is done. Import `release/v1.0.0/`, never the web page. First Julia milestone: do what its `check.py` does and get PASS. Energy method that passed: M06-2X/def2-TZVP. Waiting: humps for reactions, energies for any reaction, the 535,000-crystal database, a fresh test of the 90% magnet rule, error ranges.

## Build order

1. Database and frozen formula, checked against this Python version dot for dot.
2. Julia server and the current layered page on top of it.
3. Bigger crystal data, loaded by zoom.
4. The empty-spot finder, then the stability calculation.

## Still open

- Which method decides "holds together", and how it is tested on crystals we know exist.
- How much memory and what graphics card the PC has.
- Whether oxygen-type bends should count the same as the other corners.
- Licences and credit for each database before copying it in bulk.

## Found so far

| Question | Answer |
|---|---|
| Do angles alone find known families? | Yes. Ruby lands by hematite, eskolaite and ilmenite; salt by the rock-salt minerals; quartz by berlinite. |
| Neighbors with the same symmetry | 27% cloud, 23% layered, 10% recipe map, 2% chance |
| Is the spiral a law of nature? | No. Its growth changes with the blur setting (1.33 to 1.48 per quarter turn). |
| Is empty space impossible? | Not all of it. 15% of random crystals that would have room land far from anything known. |
| Do real crystals look random? | No. 36% sit where random ones almost never land; random against random is 3%. |
| Do heat and pressure move things? | Usually under 1% of the map in 95 series. The big jumps are mostly changes of structure. |
| What does carbon dioxide pass as it becomes bicarbonate? | Halfway through (bond 53% formed) its angle mix is nearly quartz's. It ends beside other flat three-way molecules. See `path_neighbors.py`. |
