# God's Palette, the Julia app

**First time:** double-click `palette-icon.bat` in the main folder. It puts a Gods Palette icon on the desktop. Right-click it and pin it to the taskbar.

**After that:** click the icon. Julia starts out of sight, rebuilds the map from the raw angles, and the map opens in its own window. Close the window and Julia quits by itself about 15 seconds later.

| File | Job |
|---|---|
| `palette.jl` | The math: reads the frozen data, rebuilds every crystal and molecule from its angles, compares |
| `server.jl` | The window's engine. Listens on 127.0.0.1:8770 only, so nothing outside this computer can reach it |
| `check.jl` | The same check in a black window. Double-click `palette-check.bat` |
| `open.ps1`, `make-icon.ps1` | The icon's launcher and the icon maker |

Needs Julia 1.8 or newer, no packages. If something goes wrong, look in `app/log.txt`.

**What Julia does so far:** crystals and molecules in the window sit where Julia puts them. Elements, corners and mixes still use the places saved in the map page. The page itself is `cards/layers/index.html`, the same one as the site. Match limits were set before the first run and are in `LIMIT` in `palette.jl`.

First run, 29 December 2026, Julia 1.13.4 on Linux: 2,335 of 2,335 match. The launcher's logic was tested with PowerShell on Linux; the icon and hidden start on Windows were not.

## Energies

**One time:** double-click `palette-energy-setup.bat`. It downloads about 290 MB into `%LOCALAPPDATA%\GodsPalette\energy-kit` (about 1.3 GB installed, 4 GB free needed while it works), then repeats six reactions we already checked and says PASS or FAIL. Delete that folder to remove it. Run it again any time to repeat the check. A copy of the result is in `app/energy/last-check.txt`.

Julia runs the show (`energy.jl`). The quantum chemistry is done by open programs it calls: PySCF 2.15.1 and tblite 0.8.0. `energy/worker.py` uses the same recipe that passed on 60 measured reactions: shape and zero-point energy from GFN2-xTB, energy from M06-2X/def2-TZVP. `energy/windows-kit.txt` lists every package with a checksum.

First run, 29 December 2026, Linux: all six reactions within 0.1 kJ/mol of our earlier answers, with every atom moved a little first so the shape really had to be found again. "Same" means same as our earlier calculation, not the same as measured: in the 60-reaction test the middle miss from measured was 11 kJ/mol. The first Windows try installed fine but could not load PySCF: its Windows build needs the MKL math library and I had swapped in a smaller one. Fixed the same day.

## The Work it out button

On any reaction card in the app (not on the site). It takes the molecules by name from `energy/molecules.json`, works each one out, and keeps the answer in `%LOCALAPPDATA%\GodsPalette\energies.jsonl`, so nothing is done twice. Closing the window doesn't stop it. Files: `work.jl` (work list and answer book), `extra.js` (the card), `energy/build_molecules.py` (which things can be worked out, and why not).

- **What it can do:** 176 of the 369 things: single molecules made only of H, C, N, O, F, Cl, S and P. 37 of the 76 known reactions. Salts, metals and other elements are turned away with the reason.
- **What the number means:** heat at 25 C with every molecule alone, as a gas. The number at the top of the card uses everyday forms (liquid water), so the two differ.
- **Test, rules locked first** (`energy/known_locked.json`, commit f8123e4; results in `energy/known_test.csv`): 29 known reactions against measured gas values. Direction right in 29 of 29, middle miss 13.2 kJ/mol for one of the first ingredient (pass mark 90% and 20). **Pass.** Nine in ten are under 58.
- **Weak spot, seen afterwards:** oxygen reactions that make water came out low all 10 times, by 2 to 9%. Oxygen to ozone missed by 51 kJ per oxygen. No correction is applied.
- Sulfur and phosphorus are barely tested. How fast a reaction goes is still not known.

## The hump

The hump is the top of the energy hill between start and finish. `energy/hump.py` finds it with nothing but the start shapes and what is bonded at the end. It lays a string of shapes from start to finish, lets it sag into the valley, steps to the exact top, and checks that both sides lead where they should.

- **On the cards:** the **Find the hump** button on reaction cards, usually 2 to 10 minutes. It works for 5 of the 76 known reactions. The rest need three or more molecules to meet at once, or have loose electrons, metals, salts or untested elements. Limits: one or two molecules in, 7 atoms besides hydrogen, only H, C, N, O and S.
- **Test, rules locked first** (`energy/hump_locked2.json`, commit 08d76bf; results in `energy/hump_test2.csv`): 12 fresh reactions with published humps. It needed 10 right (within 20 kJ/mol), at most 1 wrong, and a middle miss of 10 or less. **Pass: 11 right, 1 wrong, none not found, middle miss 4.0.**
- **The wrong one:** methane + ethylene, 361.7 against 402.4 published. Our top has a different shape from the published one, and with the same energy method it sits 33 lower. It could be an easier way over that the published set doesn't use, or a mistake in the method. It counts as wrong.
- **Loose atoms, not counted:** 4 of 6 found, all four within 6. The app turns these away.
- **Tried through the app:** ethylene + water 224, ethylene oxide + water 234. The other three (carbon monoxide + water, ethylene + hydrogen, sulfur trioxide + water) were not found. Those may really go in smaller steps, or the search missed. There is no published number for any of the five here to check against.
- Heights leave out the zero-point wiggle.

**The first version failed** (`energy/hump_locked.json`, commit d6cf40f; `energy/hump_test.csv`): 7 of 15 found, one of them a wrong top. What was wrong with it: its slopes were too rough to settle on, it climbed from a single guess, and its downhill check could stop too early. Those 15 became practice for the string version, which finds 14 of them.
