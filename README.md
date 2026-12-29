# Hydrogen — Element 001

> **This branch also holds God's Palette**, a map of matter from a zero point out to 1,719 measured crystals, drawn by their bonding angles. Start at [cards/README.md](cards/README.md). The plan for the Julia app is in [cards/JULIA_PLAN.md](cards/JULIA_PLAN.md).

Experiment: how little source code is needed to numerically reproduce hydrogen's atomic properties? No orbital radius, energy levels, or spectral wavelengths are supplied to the numerical solver.

## Windows PC
Install Julia from https://julialang.org/downloads/ and ensure julia is on PATH. Clone this repository, open PowerShell in its directory, and run:

    julia hydrogen.jl
    julia runtests.jl

No third-party Julia packages required. Output is written to output/radial.csv, which can be plotted in any spreadsheet. Double-click run.bat to run the model and tests.

## Model
The relative motion of an existing electron and proton is modeled with the nonrelativistic Schrödinger equation and Coulomb potential. Reduced mass is calculated from measured particle masses. Spherical symmetry is assumed; each angular momentum sector is discretized using a second-order radial finite difference and solved as a symmetric tridiagonal eigenproblem. The numerical eigenvalues and eigenvectors determine binding energies, radial probabilities and candidate photon wavelengths. The 2p to 1s line is an allowed electric dipole transition; actual emission dynamics are not simulated.

## Scientific limits
This is a bound-state calculation, not spontaneous atom formation or a fundamental field simulation. It assumes known particles and physical laws. It omits spin, fine/hyperfine structure, radiative corrections, proton internal structure, and environmental interactions. Grid and domain convergence must be checked. Benchmarks are isolated in runtests.jl. The radial probability peak is not a hard atomic boundary. Source line count excludes Julia and its libraries.

## Next experiments
- Grid and domain convergence sweeps and numerical error reporting.
- Visualize radial and angular probability distributions.
- Time-dependent wavefunction and photon interactions.
- Extend to multi-electron atoms, explicitly accounting for electron interactions.

## Interactive Hydrogen Laboratory v0.2

On Windows run `lab.bat` or `py -3 lab_server.py`. Open http://127.0.0.1:8766 if the browser does not open automatically. Requires Julia on PATH and Python 3. No additional packages. Stop the server with Ctrl+C.

Change the six physical constant multipliers and click Run experiment. The Julia solver derives length and energy scales from the modified constants and solves the dimensionless radial eigenproblem. The browser samples the numerical radial probability density and the analytical angular factors for s and p (m=0) states. Drag to rotate and scroll to zoom. Grid convergence diagnostic compares full and half resolution at fixed domain; it is not a rigorous error bound. Spectrum displays candidate dipole transitions between computed s and p levels without intensities or emission dynamics. CPU threads and system RAM are hardware snapshots, not process utilization. Source count includes both Julia files, not Python/HTML or runtime libraries. Natural constant benchmark is disabled when constants are changed.

The original v0.1 tests remain available via `julia runtests.jl`. The lab integration requires local runtime validation.
