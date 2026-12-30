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
