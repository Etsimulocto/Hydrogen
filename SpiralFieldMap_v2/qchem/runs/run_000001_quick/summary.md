# First-principles benchmark: H2, HeH+, LiH, H2O

Run on 2026-11-30 01:06. Every geometry starts at 1.0 Å bonds and a 90° angle. Experimental values come from `qchem/experimental_geometries.json` (NIST CCCBDB). Unit conversion uses the ELEMENTS7.1 Bohr radius, 0.529177210544 Å.

| Molecule | Method | Basis | Core | Energy (Eh) | E − FCI (mEh) | r (Å) | r − exp (Å) | θ (°) | θ − exp (°) | Status |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| H2 | hf | sto-3g | all electrons | -1.117506 | 19.800 | 0.7122 | -0.0292 |  |  | ok |
| H2 | ccsd | sto-3g | all electrons | -1.137306 | -0.000 | 0.7349 | -0.0065 |  |  | ok |
| H2 | fci | sto-3g | all electrons | -1.137306 | 0.000 | 0.7349 | -0.0065 |  |  | ok |
| H2 | hf | cc-pvdz | all electrons | -1.128746 | 34.927 | 0.7480 | 0.0066 |  |  | ok |
| H2 | ccsd | cc-pvdz | all electrons | -1.163673 | -0.000 | 0.7609 | 0.0195 |  |  | ok |
| H2 | fci | cc-pvdz | all electrons | -1.163673 | 0.000 | 0.7609 | 0.0195 |  |  | ok |
| HeH+ | hf | sto-3g | all electrons | -2.854369 | 8.326 | 0.9295 |  |  |  | ok |
| HeH+ | ccsd | sto-3g | all electrons | -2.862695 | -0.000 | 0.9135 |  |  |  | ok |
| HeH+ | fci | sto-3g | all electrons | -2.862695 | 0.000 | 0.9135 |  |  |  | ok |
| HeH+ | hf | cc-pvdz | all electrons | -2.923675 | 37.266 | 0.7838 |  |  |  | ok |
| HeH+ | ccsd | cc-pvdz | all electrons | -2.960941 | 0.000 | 0.7902 |  |  |  | ok |
| HeH+ | fci | cc-pvdz | all electrons | -2.960941 | 0.000 | 0.7902 |  |  |  | ok |
| LiH | hf | sto-3g | all electrons | -7.863382 | 19.380 | 1.5108 | -0.0841 |  |  | ok |
| LiH | ccsd | sto-3g | frozen 1s | -7.882538 | 0.000 | 1.5474 | -0.0475 |  |  | ok |
| LiH | ccsd(t) | sto-3g | frozen 1s | -7.882538 | 0.000 | 1.5474 | -0.0475 |  |  | ok |
| LiH | fci | sto-3g | frozen 1s | -7.882538 | 0.000 | 1.5474 | -0.0475 |  |  | ok |
| LiH | fci | sto-3g | all electrons | -7.882762 | 0.000 | 1.5475 | -0.0474 |  |  | ok |
| LiH | hf | cc-pvdz | all electrons | -7.983686 | 31.089 | 1.6190 | 0.0241 |  |  | ok |
| LiH | ccsd | cc-pvdz | frozen 1s | -8.014421 | 0.000 | 1.6191 | 0.0242 |  |  | ok |
| LiH | ccsd(t) | cc-pvdz | frozen 1s | -8.014421 | 0.000 | 1.6191 | 0.0242 |  |  | ok |
| LiH | fci | cc-pvdz | frozen 1s | -8.014421 | 0.000 | 1.6191 | 0.0242 |  |  | ok |
| LiH | fci | cc-pvdz | all electrons | -8.014775 | 0.000 | 1.6154 | 0.0205 |  |  | ok |
| H2O | hf | sto-3g | all electrons | -74.965901 |  | 0.9894 | 0.0316 | 79.97 | -24.50 | ok |
| H2O | ccsd | sto-3g | frozen 1s | -75.023072 | 0.150 | 1.0283 | 0.0705 | 83.24 | -21.24 | ok |
| H2O | ccsd(t) | sto-3g | frozen 1s | -75.023144 | 0.078 | 1.0284 | 0.0706 | 83.23 | -21.25 | ok |
| H2O | fci | sto-3g | frozen 1s | -75.023222 | 0.000 | 1.0285 | 0.0707 | 83.24 | -21.23 | ok |
| H2O | hf | cc-pvdz | all electrons | -76.027054 |  | 0.9463 | -0.0115 | 75.39 | -29.09 | ok |
| H2O | ccsd | cc-pvdz | frozen 1s | -76.238206 |  | 0.9649 | 0.0071 | 77.82 | -26.66 | ok |
| H2O | ccsd(t) | cc-pvdz | frozen 1s | -76.241305 |  | 0.9663 | 0.0085 | 78.09 | -26.39 | ok |
| H2 | vqe_uccsd | sto-3g | all electrons | -1.137306 | 0.000 | 0.7349 | -0.0065 |  |  | ok |
| HeH+ | vqe_uccsd | sto-3g | all electrons | -2.862695 | 0.000 | 0.9135 |  |  |  | ok |
| LiH | vqe_uccsd | sto-3g | frozen 1s | -7.882538 | 0.000 | 1.5474 | -0.0475 |  |  | ok |
| H2O | vqe_uccsd | sto-3g | frozen 1s | -75.023118 | 0.104 | 1.0285 | 0.0707 | 83.24 | -21.23 | single point |
| H2O | fci | sto-3g | frozen 1s | -75.023222 | 0.000 | 1.0285 | 0.0707 | 83.24 | -21.23 | single point |

## H–O–H angle against the God's Palette baseline

Vertex-environment median lookup for O[single,single] (30 training angles): 107.65°, which is 3.17° from experiment (104.4776°).
The same lookup has a held-out MAE of 4.69° over 244 test angles.

HeH+ has no experimental bond length in CCCBDB, so its r − exp column is empty on purpose.
