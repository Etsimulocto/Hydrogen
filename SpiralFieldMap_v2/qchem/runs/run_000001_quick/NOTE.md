# Superseded run, kept on purpose

This run used backend code with a sign error in the Z-matrix conversion: the third atom was placed at 180° − θ instead of θ. Energies and bond lengths are those of real geometries, but the reported H2O angle `theta` is the supplement of the true H–O–H angle (80° reported means 100° actual). The diatomic results are unaffected.

Fixed on 2026-11-30 in `qchem/pyscf_backend.py`, and `check.jl` now measures the angle on the Cartesian geometry the backend used. Use the later runs.
