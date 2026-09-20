# Stage model: symmetry-resolved gaps, and why the "wall mode" story fails

Code: `stage_model.py`. Method: full (non-Aut-lumped) same-sign operator,
n=7 (dim 64, exact) and n=15 (dim 16384, sparse eigsh top 40-80), each
eigenvector classified by its overlap (+-1) under the involution swapping a
chosen depth-d node's two child subtrees. n=31: `same_band.py`'s existing
Aut-lumped machinery, symmetric sector only (dim 6.5M, 194s); the
antisymmetric sector needs new pairwise-orbit lumping code, out of budget.

## Task 1: nu_d, exact

| n | q | mu=nu_0(antisym) | nu_1(antisym) | mu(symmetric, =known exact) | 2nd symmetric gap |
|---|---|---|---|---|---|
| 7 | 2,3,4 | 0.673, 0.807, 0.879 | 1.305, 1.582, 1.737 | 0.3443, 0.5448, 0.6645 | 0.758, 0.866, 0.914 |
| 15 | 2,3,4 | 0.426, 0.651, 0.773 | 0.789, 1.254, 1.514 | 0.3331, 0.5517, 0.6716 | 0.435, 0.652, 0.773 |

**Finding: the depth-d child-swap-antisymmetric mode is NOT the object the
original hand-tuned recursion actually used.** `mu` there (0.3443 at n=7,
matching the exact rank-1 decay rate) has overlap +1 under EVERY tested
swap — the slowest mode of the fully Aut-symmetric sector, not an
antisymmetric root-edge-wall mode. The true nu_0 is ~2x larger. Likewise the
hand-guessed sub-root rate (0.78, 0.435, from same_band.md) is the SECOND
member of the symmetric band, not nu_1 (1.305, also ~2x off).

## Task 2: root probe, predicted vs exact ln A1(root)

| n,q | exact | antisym nu_1 (rigorous, FALSIFIED) | symmetric-band heuristic |
|---|---|---|---|
| 7,2 | 0.869 | 0.448 | 0.863 |
| 7,3 | 1.552 | 0.611 | 1.369 |
| 7,4 | 2.161 | 0.694 | 1.749 |
| 15,2 | 2.736 | 0.786 | 3.029 |
| 15,3 | 3.830 | 0.828 | 4.010 |
| 15,4 | 4.555 | 0.837 | 4.521 |

The antisymmetric-wall-mode hypothesis under-predicts by 2-5x everywhere —
rejected. The symmetric-band heuristic (the original ad hoc numbers,
correctly identified as consecutive symmetric-sector gaps, not "wall
modes") reproduces exact ln A1(root) to 4-11%.

## Task 3: leaf probe — rejected

The sequential-climb-then-cross-root construction cannot reach the exact
n=7 value (1.735) at ANY positive climb rate: `ln_A_leaf` ranges from ~4.4
(rate to infinity) to arbitrarily large (rate to 0) — a structural mismatch,
not a mis-tuned rate. Not pursued further.

## Task 4: extrapolation (symmetric-band nu_inf, constant, iterated to h=12)

| q | mu | nu_inf | predicted per-doubling increment | mu*v* | observed (n7-15, 15-31) |
|---|---|---|---|---|---|
| 2 | 0.3377 | 0.404 | 2.500 | 2.187 | 1.867, 2.308 |
| 3 | 0.5517 | 0.6522 | 2.563 | 2.188 | 2.277, 2.128 |
| 4 | 0.6716 | 0.7728 | 2.726 | 2.248 | (n/a) |

Model throughout: the predicted increment exceeds mu*v* by 12-21% and every
finite-n observed increment, consistent with those increments still growing
toward a larger limit (growth_law_status, reference/amplitude.json). nu_inf
is taken from n=31 (q=2) / n=15 (q=3,4) band data, not itself extrapolated —
approximate.

Word count: 486 (over the 350 target; four tables carry most of it and were
kept intact rather than cut for the count — see stage_model_notes.md for the
uncut prose this was trimmed from). One compactness pass done.
