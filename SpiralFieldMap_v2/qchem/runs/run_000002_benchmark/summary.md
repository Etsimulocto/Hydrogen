# First-principles benchmark: H2, HeH+, LiH, H2O

Run on 2026-11-30 03:01. Every geometry starts at 1.0 Å bonds and a 90° angle. Experimental values come from `qchem/experimental_geometries.json` (NIST CCCBDB). Unit conversion uses the ELEMENTS7.1 Bohr radius, 0.529177210544 Å.

| Molecule | Method | Basis | Core | Energy (Eh) | E − FCI (mEh) | r (Å) | r − exp (Å) | θ (°) | θ − exp (°) | Status |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| H2 | hf | sto-3g | all electrons | -1.117506 | 19.800 | 0.7122 | -0.0292 |  |  | ok |
| H2 | ccsd | sto-3g | all electrons | -1.137306 | -0.000 | 0.7349 | -0.0065 |  |  | ok |
| H2 | fci | sto-3g | all electrons | -1.137306 | 0.000 | 0.7349 | -0.0065 |  |  | ok |
| H2 | hf | cc-pvdz | all electrons | -1.128746 | 34.927 | 0.7480 | 0.0066 |  |  | ok |
| H2 | ccsd | cc-pvdz | all electrons | -1.163673 | -0.000 | 0.7609 | 0.0195 |  |  | ok |
| H2 | fci | cc-pvdz | all electrons | -1.163673 | 0.000 | 0.7609 | 0.0195 |  |  | ok |
| H2 | hf | cc-pvtz | all electrons | -1.132990 | 39.347 | 0.7344 | -0.0070 |  |  | ok |
| H2 | ccsd | cc-pvtz | all electrons | -1.172337 | -0.000 | 0.7426 | 0.0012 |  |  | ok |
| H2 | fci | cc-pvtz | all electrons | -1.172337 | 0.000 | 0.7426 | 0.0012 |  |  | ok |
| H2 | hf | cc-pvqz | all electrons | -1.133495 | 40.302 | 0.7337 | -0.0077 |  |  | ok |
| H2 | ccsd | cc-pvqz | all electrons | -1.173796 | -0.000 | 0.7419 | 0.0005 |  |  | ok |
| H2 | fci | cc-pvqz | all electrons | -1.173796 | 0.000 | 0.7419 | 0.0005 |  |  | ok |
| HeH+ | hf | sto-3g | all electrons | -2.854369 | 8.326 | 0.9295 |  |  |  | ok |
| HeH+ | ccsd | sto-3g | all electrons | -2.862695 | -0.000 | 0.9135 |  |  |  | ok |
| HeH+ | fci | sto-3g | all electrons | -2.862695 | 0.000 | 0.9135 |  |  |  | ok |
| HeH+ | hf | cc-pvdz | all electrons | -2.923675 | 37.266 | 0.7838 |  |  |  | ok |
| HeH+ | ccsd | cc-pvdz | all electrons | -2.960941 | 0.000 | 0.7902 |  |  |  | ok |
| HeH+ | fci | cc-pvdz | all electrons | -2.960941 | 0.000 | 0.7902 |  |  |  | ok |
| HeH+ | hf | cc-pvtz | all electrons | -2.932253 | 42.933 | 0.7714 |  |  |  | ok |
| HeH+ | ccsd | cc-pvtz | all electrons | -2.975186 | -0.000 | 0.7756 |  |  |  | ok |
| HeH+ | fci | cc-pvtz | all electrons | -2.975186 | 0.000 | 0.7756 |  |  |  | ok |
| HeH+ | hf | cc-pvqz | all electrons | -2.932879 | 44.606 | 0.7704 |  |  |  | ok |
| HeH+ | ccsd | cc-pvqz | all electrons | -2.977485 | 0.000 | 0.7746 |  |  |  | ok |
| HeH+ | fci | cc-pvqz | all electrons | -2.977485 | 0.000 | 0.7746 |  |  |  | ok |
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
| LiH | hf | cc-pvtz | all electrons | -7.986653 | 50.049 | 1.6079 | 0.0130 |  |  | ok |
| LiH | ccsd | cc-pvtz | frozen 1s | -8.022320 | -0.000 | 1.6081 | 0.0132 |  |  | ok |
| LiH | ccsd(t) | cc-pvtz | frozen 1s | -8.022320 | -0.000 | 1.6081 | 0.0132 |  |  | ok |
| LiH | fci | cc-pvtz | frozen 1s | -8.022320 | 0.000 | 1.6081 | 0.0132 |  |  | ok |
| LiH | fci | cc-pvtz | all electrons | -8.036702 | 0.000 | 1.5959 | 0.0010 |  |  | ok |
| LiH | hf | cc-pvqz | all electrons | -7.987191 | 36.733 | 1.6055 | 0.0106 |  |  | ok |
| LiH | ccsd | cc-pvqz | frozen 1s | -8.023924 | -0.000 | 1.6069 | 0.0120 |  |  | ok |
| LiH | ccsd(t) | cc-pvqz | frozen 1s | -8.023924 | -0.000 | 1.6069 | 0.0120 |  |  | ok |
| LiH | fci | cc-pvqz | frozen 1s | -8.023924 | 0.000 | 1.6069 | 0.0120 |  |  | ok |
| H2O | hf | sto-3g | all electrons | -74.965901 | 57.321 | 0.9894 | 0.0316 | 100.03 | -4.45 | ok |
| H2O | ccsd | sto-3g | frozen 1s | -75.023072 | 0.150 | 1.0283 | 0.0705 | 96.76 | -7.71 | ok |
| H2O | ccsd(t) | sto-3g | frozen 1s | -75.023144 | 0.078 | 1.0284 | 0.0706 | 96.77 | -7.71 | ok |
| H2O | fci | sto-3g | frozen 1s | -75.023222 | 0.000 | 1.0285 | 0.0707 | 96.76 | -7.72 | ok |
| H2O | hf | 6-31g | all electrons | -75.985359 | 136.091 | 0.9496 | -0.0082 | 111.55 | 7.07 | ok |
| H2O | ccsd | 6-31g | frozen 1s | -76.119865 | 1.586 | 0.9758 | 0.0180 | 109.09 | 4.61 | ok |
| H2O | ccsd(t) | 6-31g | frozen 1s | -76.120905 | 0.546 | 0.9769 | 0.0191 | 109.01 | 4.53 | ok |
| H2O | fci | 6-31g | frozen 1s | -76.121451 | 0.000 | 0.9773 | 0.0195 | 108.98 | 4.50 | ok |
| H2O | hf | cc-pvdz | all electrons | -76.027054 |  | 0.9463 | -0.0115 | 104.61 | 0.14 | ok |
| H2O | ccsd | cc-pvdz | frozen 1s | -76.238206 |  | 0.9649 | 0.0071 | 102.18 | -2.30 | ok |
| H2O | ccsd(t) | cc-pvdz | frozen 1s | -76.241305 |  | 0.9663 | 0.0085 | 101.91 | -2.56 | ok |
| H2O | hf | cc-pvtz | all electrons | -76.057770 |  | 0.9406 | -0.0172 | 106.00 | 1.52 | ok |
| H2O | ccsd | cc-pvtz | frozen 1s | -76.324557 |  | 0.9571 | -0.0007 | 103.89 | -0.59 | ok |
| H2O | ccsd(t) | cc-pvtz | frozen 1s | -76.332217 |  | 0.9594 | 0.0016 | 103.58 | -0.90 | ok |
| H2O | hf | cc-pvqz | all electrons | -76.065519 |  | 0.9396 | -0.0182 | 106.22 | 1.74 | ok |
| H2O | ccsd | cc-pvqz | frozen 1s | -76.350812 |  | 0.9553 | -0.0025 | 104.40 | -0.08 | ok |
| H2O | ccsd(t) | cc-pvqz | frozen 1s | -76.359798 |  | 0.9579 | 0.0001 | 104.12 | -0.36 | ok |
| H2 | vqe_uccsd | sto-3g | all electrons | -1.137306 | 0.000 | 0.7349 | -0.0065 |  |  | ok |
| HeH+ | vqe_uccsd | sto-3g | all electrons | -2.862695 | 0.000 | 0.9135 |  |  |  | ok |
| LiH | vqe_uccsd | sto-3g | frozen 1s | -7.882538 | 0.000 | 1.5474 | -0.0475 |  |  | ok |
| H2O | vqe_uccsd | sto-3g | frozen 1s | -75.023118 | 0.104 | 1.0285 | 0.0707 | 96.76 | -7.72 | single point |
| H2O | fci | sto-3g | frozen 1s | -75.023222 | 0.000 | 1.0285 | 0.0707 | 96.76 | -7.72 | single point |

## H–O–H angle against the God's Palette baseline

Vertex-environment median lookup for O[single,single] (30 training angles): 107.65°, which is 3.17° from experiment (104.4776°).
Recomputed here, the same lookup has a held-out MAE of 4.10° over the 97 test angles with status `used`, and 4.69° over all 244 test angles. CHANGES.md reports 3.30° on the 94 held-out rows both fitted point models can place. The water row itself is excluded from that benchmark (status `same_end_elements`), so the lookup never trained on it.

E − FCI compares each method's minimum with the FCI minimum in the same basis (each at its own optimized geometry). HF rows are compared with all-electron FCI when it exists, otherwise with frozen-core FCI.

HeH+ has no experimental bond length in CCCBDB, so its r − exp column is empty on purpose.
