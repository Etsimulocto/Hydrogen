# God's Palette data

Everything the God's Palette map is made of, frozen so another program can rebuild it without reading the web page. Made by one person, the Architect (Etsimulocto), with Claude. Every measurement belongs to the people who made it; see Sources.

**Check it:** `python check.py` (needs numpy). It confirms no file changed, then rebuilds every crystal's and molecule's place from its raw angles.

| File | What it holds |
|---|---|
| `things.csv` | Every dot: permanent id, name, formula, layer, kind, how it was placed, exact direction (`dir`), drawn place (`x y z`), place in the cloud view, source |
| `corner_angles.jsonl` | The raw angles, one thing per line, corner by corner |
| `fingerprints.csv` | The angle fingerprint of each thing, 71 numbers from 40 to 180 degrees |
| `placing.json` | The formula and its frozen numbers: grid, blur, mean, axes, scale, median, spread, and each step in words |
| `seats.json` | Frozen places of elements and corners |
| `tests/` | Every test, passed or failed. Files ending in `_locked.json` were written before the test was run |
| `data/` | Source tables and calculated shapes |
| `MANIFEST.json` | Version, date, the commit it was built from, and a checksum for each file |

## Know this before you use it

- **Measured:** crystal atom positions, and the angles of the 525 small molecules. **Calculated** (GFN2-xTB): 87 famous molecules, pictures of 491 small ones, 25 reaction roads. **Worked out:** crystal angles, fingerprints, places.
- `neighbors` is empty for the 525 small molecules, because the lab tables don't say how many neighbors an atom has.
- Crystal angles leave out hydrogen and use a distance rule for what counts as bonded.
- Error ranges are missing. Our copies of the source tables don't carry them.
- Mix recipes, reaction solids and a few melting points were typed from general knowledge. The rows say so.
- The axes were fitted on 2,336 things. One of them (Baryte, a second spelling of Barite whose record had no oxygen) has since been removed and Celestine's record was replaced for the same reason. The axes did not change, and the fair random, constellation and symmetry tests were run before that fix. It touches 2 of 1,724 crystals.
- **Results that failed:** telling real reactions from made-up ones, the locked magnet rule, the quick energy method, and the constellation test. The 90% magnet rule was noticed after the fact and still needs fresh magnets.

## Test splits

- Magnets: `tests/magnet_bridges.csv`, column `set`. "first" is the 39 magnets the rules were made on (10 of them held out of the first bend test). "fresh" was opened only after the rule was locked.
- Reactions and energies: the lists are inside the `_locked.json` files.
- Fair random crystals: `tests/fair_haze.csv`, column `copies`, gives the real crystal each one was scrambled from.

## Sources

American Mineralogist Crystal Structure Database (Downs and Hall-Wallace, 2003) · Crystallography Open Database · NIST CCCBDB · MAGNDATA, Bilbao Crystallographic Server (Gallego et al., 2016; only numbers we worked out, not their files) · Particle Data Group 2026 (CC BY 4.0) · Active Thermochemical Tables 1.112, CRC Handbook and others through the `chemicals` package · element data through the `mendeleev` package · BH76 from GMTKN55. Each keeps its own terms. Check them before you pass the data on.
