# Hydrogen — Element 001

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
