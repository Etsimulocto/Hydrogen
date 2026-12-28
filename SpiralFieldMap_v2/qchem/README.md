# Quantum chemistry solver (headless)

Computes molecules from first principles: the electronic Schrödinger equation in a Gaussian basis, solved with PySCF. Nothing is drawn, so the GUI, scripts and `check.jl` call the same code.

## Setup (once)

```powershell
.\qchem\setup_qchem.ps1
```

This creates a Python environment at `%USERPROFILE%\.spiralfieldmap\qchem-venv` with the pinned packages in `requirements.txt` (PySCF 2.15.1, which has a Windows wheel). Set `SFM_QCHEM_PYTHON` to use another interpreter.

## Use

```julia
include("qchem/QChem.jl")
solver = PySCFSolver()
water  = qchem_ab2("O", "H"; name="H2O")
result = qchem_solve(solver, QChemTask(water, "ccsd(t)", "cc-pvtz"; frozen_core=true))
bond_angstrom(result), result.variables["theta"], result.energy_hartree
```

- **Molecules are rules.** Symbols, a Z-matrix with named variables, a charge. Multiplicity is the lowest the electron count allows, using Z from ELEMENTS7.1. Every geometry starts at 1.0 Å and 90°, so no experimental value enters a calculation.
- **Methods:** `hf`, `mp2`, `ccsd`, `ccsd(t)`, `fci`, and `vqe_uccsd` (a UCCSD variational quantum eigensolver on an exact statevector simulator, Jordan–Wigner mapping, up to 14 qubits).
- **Tasks:** `:energy` at given values, or `:optimize` (Brent for one variable, Nelder–Mead for more).
- **Interface:** `abstract type QChemSolver`, with `qchem_solve(solver, task; dir)`, `qchem_available` and `qchem_methods`. A later solver plugs in by defining those three.
- **Runs are kept.** Each job writes `<job>_request.json` and `<job>_result.json`, including the package versions, every energy evaluated during optimization, and the error text when a job fails.

## Benchmark

```powershell
julia --project=. qchem/run_benchmark.jl           # through cc-pVQZ, about an hour
julia --project=. qchem/run_benchmark.jl --quick   # STO-3G and cc-pVDZ, a few minutes
```

It writes `qchem/runs/run_NNNNNN_*/results.csv` and `summary.md`. Those compare H2, HeH+, LiH and H2O with the CCCBDB experimental geometries in `experimental_geometries.json` (raw pages in `data/sources/cccbdb_geom/`) and the H–O–H angle with the God's Palette median lookup. HeH+ has no CCCBDB experimental bond length, so that comparison is left empty.
