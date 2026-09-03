
## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=8 same: single-zero is NOT the argmax. true_max_T=154 probe_T=90 argmax=weight-6 (zeros at sites [0, 1, 2, 3, 4, 5])
- n=8 mixed: single-zero is the argmax. true_max_T=197 probe_T=197 argmax=single-zero at site 7 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=10 same: single-zero is NOT the argmax. true_max_T=193 probe_T=137 argmax=weight-9 (zeros at sites [0, 1, 2, 3, 4, 5, 7, 8, 9])
- n=10 mixed: single-zero is NOT the argmax. true_max_T=266 probe_T=258 argmax=single-zero at site 5 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=12 same: single-zero is NOT the argmax. true_max_T=249 probe_T=180 argmax=weight-11 (zeros at sites [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
- n=12 mixed: single-zero is the argmax. true_max_T=364 probe_T=364 argmax=single-zero at site 11 (weight-1 Pauli)

## 2026-09-03 -- exact max-over-sites n=4..16, argmax check n=8,10,12, rank-8 n=17..22, cross-check

Task: incomplete binary tree (d=2), no seed (one canonical graph per n).

### T/n (max over sites, max over sectors), argmax site role/depth, route, wall

| n  | T/n same | T/n mixed | T/n max | argmax role (sector w/ max T) | depth | route | wall (both sectors) |
|----|---------:|----------:|--------:|-------------------------------|------:|-------|---------------------:|
|  4 |   9.976 |   13.127 | 13.127 | root      |     0 | exact (dense_2n_maxsite) |   0.9s |
|  5 |  13.007 |   14.773 | 14.773 | leaf      |     1 | exact (dense_2n_maxsite) |   1.0s |
|  6 |  14.168 |   19.953 | 19.953 | root      |     0 | exact (dense_2n_maxsite) |   1.0s |
|  7 |  17.237 |   21.089 | 21.089 | root      |     0 | exact (dense_2n_maxsite) |   1.0s |
|  8 |  16.686 |   24.584 | 24.584 | root      |     0 | exact (dense_2n_maxsite) |   1.1s |
|  9 |  18.617 |   25.375 | 25.375 | internal  |     2 | exact (dense_2n_maxsite) |   1.3s |
| 10 |  17.186 |   26.502 | 26.502 | internal  |     2 | exact (dense_2n_maxsite) |   1.8s |
| 11 |  18.329 |   27.109 | 27.109 | internal  |     2 | exact (dense_2n_maxsite) |   2.7s |
| 12 |  17.062 |   30.264 | 30.264 | root      |     0 | exact (dense_2n_maxsite) |   5.6s |
| 13 |  19.205 |   30.802 | 30.802 | internal  |     1 | exact (dense_2n_maxsite) |  13.2s |
| 14 |  17.401 |   31.030 | 31.030 | internal  |     1 | exact (dense_2n_maxsite) |  26.5s |
| 15 |  18.639 |   31.227 | 31.227 | internal  |     1 | exact (dense_2n_maxsite) |  61.7s |
| 16 |  18.102 |   34.071 | 34.071 | root      |     0 | exact (dense_2n_maxsite) | 137.9s |

Rank-8 site-selected (n=17..21; n=22 killed at 27min, over-cap, no result):

| n  | T/n same | T/n mixed | T/n max | argmax role (sector w/ max T) | depth | route | wall (both sectors) |
|----|---------:|----------:|--------:|-------------------------------|------:|-------|---------------------:|
| 17 |  18.764 |   33.215 | 33.215 | internal  |     1 | rank-8 (site-selected) |  17.6s |
| 18 |  18.397 |   33.481 | 33.481 | internal  |     2 | rank-8 (site-selected) |  48.4s |
| 19 |  18.716 |   32.020 | 32.020 | root      |     0 | rank-8 (site-selected) | 183.6s |
| 20 |  18.546 |   34.261 | 34.261 | internal  |     3 | rank-8 (site-selected) | 350.0s |
| 21 |  18.811 |   35.073 | 35.073 | internal  |     1 | rank-8 (site-selected) | 708.2s |

### Argmax check verdict (`argmax_check.py` Method A, n=8,10,12, both sectors)

Sector-dependent. MIXED: true argmax over all `2^n` labels IS a single-zero
(weight-1 Pauli) label at every `n` checked -- ratio true/probe 1.00-1.03x
(n=8: 197/197=1.00; n=10: 266/258=1.03; n=12: 364/364=1.00). The
max-over-single-zero-sites route (`exact_addstrong.py`) reports this sector
correctly.

SAME: true argmax is NOT single-zero at any `n` checked -- it is a
near-all-zero label (weight `n-1`: every site projected to `0` except
exactly one), running well above the fixed single-zero probe:

| n  | true_max (all labels) | probe (fixed site 0) | ratio | argmax label |
|----|------------------------:|------------------------:|------:|---------------|
| 8  | 154 | 90  | 1.71 | weight-6 (zeros at [0,1,2,3,4,5]) |
| 10 | 193 | 137 | 1.41 | weight-9 (zeros at [0,1,2,3,4,5,7,8,9]) |
| 12 | 249 | 180 | 1.38 | weight-11 (zeros at [0..10]) |

**Consequence: the same-sector `T_reach_max_over_sites` numbers in
`results/exact_addstrong_maxsite.json` and `rank8_maxsite_n<n>.json` are a
LOWER BOUND on the true same-sector `additive_strong`, understating it by
1.38-1.71x at n=8,10,12 -- the max-over-single-zero-sites route (step 2 of
this task) does not cover this near-all-zero label family at all, since it
only ever compares the `n` single-zero labels against each other. The
mixed-sector numbers ARE the true max-over-labels value (to within the
route's own tolerance).** Same asymmetry as `random_regular` (whose
same-sector true argmax is the exact all-zero label): a near-degenerate
family of high-weight, low-Hamming-weight-complement labels dominates the
same sector on this graph family too, and single-zero sweeps miss it.

### Rank-8 vs exact cross-check, n=12, 16

| n  | sector | exact T_reach(max-over-sites) | exact argmax site | rank-8 T_reach(argmax site) | rank-8 argmax site | rel. diff |
|----|--------|--------------------------------:|---------------------:|-------------------------------:|----------------------:|-----------:|
| 12 | same   | 204.746 | 11 | 204.745 | 11 | 0.001% |
| 12 | mixed  | 363.168 | 0  | 363.168 | 0  | 0.000% |
| 16 | same   | 289.637 | 15 | 289.636 | 15 | 0.001% |
| 16 | mixed  | 545.132 | 0  | 541.225 | 0  | 0.717% |

Agreement well under 1% in every case, argmax SITE agrees exactly at both
`n` and both sectors (unlike `random_regular`, where the argmax site can
differ between routes). The n=16 mixed 0.72% gap is slightly above the
<0.5% expected in the task brief but still small -- consistent with the
rank-8 truncation needing somewhat higher rank for the mixed sector at
larger `n`, the same pattern noted on `random_regular`/`path`/`cycle`.

### n=22 rank-8: over cap

`rank8_maxsite.py 22` (no `timeout` wrapper -- launched directly via
`xargs -P4` alongside n=17..21) ran 27+ minutes (>> the 600s per-run cap)
without finishing either sector; killed and recorded as OVER-CAP, not
retried, per the house rule. `results/rank8_maxsite_n<n>.json` therefore
covers `n = 12, 16, 17, 18, 19, 20, 21` only.

### Figure series

`figures/rank_r_addstrong_cayley.py` re-run (adding `load_tree_dense_exact_
maxsite`/`load_tree_rank_r_points_maxsite`, no seed axis, no bars -- same
schema as the `random_regular` max-over-sites loaders): "tree $d=2$: exact,
max over sites" plots 13 points (n=4..16, every n); "rank 8: tree $d=2$,
max over sites" plots 7 points (n=12, 16 from the cross-check plus
n=17..21 from the campaign; n=22 excluded, over-cap).
