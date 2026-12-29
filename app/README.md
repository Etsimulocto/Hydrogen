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
