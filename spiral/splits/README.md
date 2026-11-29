# Frozen evaluation splits

A split file lists held-out elemental triples. Every row of an angle CSV whose
canonical triple `(min(a,c), b, max(a,c))` appears in the file is test data;
every other row is training data, whatever its own `split` column says.
Split files are append-only history: never edit one after it is used. A new
held-out set gets a new version (`holdout_v2.csv`), so results on v1 stay
comparable.

## holdout_v1.csv

- Frozen 2026-11-29 from the split `import_nist.py` assigned to the 134-row
  `angle_imported.csv` behind the whitepaper v0.1 dimension table
  (97 train / 37 test rows, 36 / 9 triples, 16 elements).
- Recovered from the user's `palette_constraint_errors.csv` export, which lists
  all 134 rows with their split. SHA-256 of the 7-column CSV rebuilt from that
  export: `cdc3e1b34c6ea36cfac3c1ee9918900238b85843a584ca64cdfdb9f1d534645c`.
  The original local file was not available, so its own hash is not recorded.
- `rows_at_freeze` is informational. 25 of the 37 test rows come from two
  triples (C-O-H and H-C-O), so the effective test size is about 9 clusters.
- Why: `import_nist.py` recomputes the split over all merged rows on every
  import, so importing more pages can move a held-out triple into training.
  `spiral/core/AngleCore.jl` applies this file instead. The importer and the
  existing GUI tools are unchanged and still use the CSV's own `split` column.
- Triples imported after the freeze are training data under v1. Hold some of
  them out as `holdout_v2` to get a genuinely fresh test.
