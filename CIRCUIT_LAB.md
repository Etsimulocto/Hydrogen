# Quantum Circuit Lab v0.3
Run circuit.bat in Windows, or py -3 circuit_server.py. Local port 8767. Original lab.bat remains unchanged.
Reference data: rounded first ionization energies from NIST Atomic Spectra Database (https://physics.nist.gov/asd); representative stable isotopes and idealized common hydride geometries are manually curated reference values, not newly retrieved or independently audited. BH3 and BeH2 refer to isolated molecular models. No claim of universal element-specific angles.
Julia computes photon energy, thermal energy scale, bare Coulomb potential and field, and indicative external electric/magnetic energy scales. Ionization threshold is necessary, not sufficient; cross sections, selection rules, screened fields, multi-electron structure, pressure, and dynamics are not solved. Circuit labels are analogies only. No Eighth Field assumptions.
Run julia circuit_tests.jl and julia runtests.jl. New integration has not been executed on the user's PC.
