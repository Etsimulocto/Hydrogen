# Status note: the 2D–8D angle-embedding result

**God's Palette · Labs · 29 November 2026 · Result: negative, kept on record**

## In one paragraph

We asked whether chemical elements can be placed as points in a shared space so
that measured bond angles can be read off as geometric angles between those
points. In an early test, held-out error looked lower in 4 to 8 dimensions
(best: 22.9° at 7D) than in 2D or 3D (59.5°). Independent checks show this
does not reflect the measured angles. Always guessing the same angle gets 5.4°
error on the same test, which is four times better than any embedding. An embedding fitted to
**randomly shuffled** angles predicts the test set as well as one fitted to the
real angles. The apparent gain from extra dimensions comes from the way the
data is structured and from the optimiser, not from the chemistry. We are
publishing this because a negative result is still a result, and because the
original numbers have already been shared.

## What was tested

- **Data:** 134 experimental bond angles (A–B–C, B at the vertex) from the
  NIST Computational Chemistry Comparison and Benchmark Database (CCCBDB),
  covering 16 elements and 45 distinct element triples.
- **Split:** 9 triples (37 rows) held out completely and 36 triples (97 rows) used
  for fitting. 25 of the 37 test rows come from just two triples (C–O–H and
  H–C–O), so the test is small. This split is now frozen as
  `spiral/splits/holdout_v1.csv`.
- **Model:** one point per element in d dimensions (d = 2 to 8). Each angle is
  predicted as the Euclidean angle at the vertex element's point. The best of 8
  random starts per dimension was kept, chosen on training error only.

## Results on the held-out triples

Mean absolute angle error in degrees. Lower is better.

| Predictor | Uses geometry? | 3D | 4D | 7D | 8D |
| --- | --- | ---: | ---: | ---: | ---: |
| Always predict the training median angle | no | 5.4 | 5.4 | 5.4 | 5.4 |
| Median angle for the same central element | no | 5.2 | 5.2 | 5.2 | 5.2 |
| Embedding, original run (whitepaper v0.1) | yes | 59.5 | 30.5 | 22.9 | 29.3 |
| Embedding, independent rerun | yes | 52.9 | 27.9 | 29.5 | 31.3 |
| Embedding fitted to shuffled angles (null) | yes | 40.3 | 29.4 | 29.4 | 29.7 |

At 7D, the embedding is 18.7° to 40.7° worse than the central-element median.
That is a 95% bootstrap interval that resamples whole held-out triples. At every
dimension the interval lies entirely above zero.

## Why this happened

- **Too much freedom.** From 3D up, the model has more free coordinates
  than there are distinct training triples. How it predicts an unseen triple then
  depends mostly on where the optimiser happened to leave the loosely
  constrained points.
- **Unfinished fits.** The fits stopped before converging: training loss went
  up from 4D to 5D and from 7D to 8D, which a converged fit cannot do.
- **A blind spot near 180°.** The loss compares cosines, which barely changes
  near 180°. Nearly linear angles were almost free to miss.
- **One point per element is a strong assumption, not a neutral one.** It makes
  every angle at an element share the same directions. For example, measured
  H–O–K and H–O–Li angles of 180° would force the K–O–Li angle to be 0°.

## What this does not say

It does not say that elements have no useful shared representation, or that
higher-dimensional descriptions of chemistry are wrong. It says that **this
model, on this data, has not shown one.** Bond angles are known to depend
strongly on the central atom and its environment. Any shared geometry has to
beat that simple fact before it counts as evidence.

## What changes next

1. Every future result is reported next to the constant, central-element and
   shuffled-angle baselines, on the frozen split, with intervals.
2. Fits must report convergence. Unconverged runs are kept and labelled as
   failed, not reported as results.
3. The next models give each atom in each molecule its own position. Learned
   element properties are kept apart from physical 3D geometry, and bond lengths
   and energies are added alongside angles.
4. The original run's numbers stay in the whitepaper and exports, labelled
   with this note, and are not deleted.

## Reproduce it

From the repository root, with Python 3 and NumPy:

    py -3 spiral/analysis/angle_baseline_check.py spiral/angle_imported.csv --seeds 8 --perms 3

The input file is the local NIST import (`import_angles.bat`). The check
re-implements the repository's angle solver in NumPy. Its random starts differ
from Julia's, so individual seeds will not match exactly, but the pattern
should. Report any run that disagrees and it will be added here.

*Review and checks: Claude (Anthropic), working with the SpiralSide project.
Original prototype and data import: the Hydrogen / Spiral Field Map repository.*
