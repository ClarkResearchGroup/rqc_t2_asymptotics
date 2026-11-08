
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

**[corrected 2026-11-08, F-tree-3: the role/depth columns in both tables below were attributed to the reversed vertex (site k read as vertex k, truly n-1-k). Corrected argmax role/depth for the sector with max T (mixed), from the regenerated JSONs: ALWAYS leaf; depth = 2,1,2,2,3,2,2,2,3,3,3,3,4 for n=4..16 and 3,3,4,3,4 for n=17..21. The 'root, depth 0' and 'internal' entries below are wrong. All T/n values are unaffected.]**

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

| n  | true_max (all labels) | probe (fixed `b=(1<<n)-2` = single-zero at vertex n-1, a LEAF; header said 'site 0') | ratio | argmax label |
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

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=16 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=132.41053518155124
- n=16 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.0

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=20 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=12.804532388619629
- n=20 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=104.34433206792392

## 2026-09-03 argmax_check.py

argmax_check: 1 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=16 same: single-zero is NOT the argmax. true_max_T=None probe_T=None argmax=None

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=13 same: single-zero is NOT the argmax. true_max_T=270 probe_T=199 argmax=weight-12 (zeros at sites [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11])
- n=13 mixed: single-zero is NOT the argmax. true_max_T=316 probe_T=None argmax=weight-2 (zeros at sites [0, 2])

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=14 same: single-zero is NOT the argmax. true_max_T=288 probe_T=None argmax=all-zero
- n=14 mixed: single-zero is NOT the argmax. true_max_T=280 probe_T=None argmax=weight-4 (zeros at sites [0, 1, 2, 3])

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=4 same: single-zero is NOT the argmax. true_max_T=49 probe_T=35 argmax=weight-2 (zeros at sites [0, 1])
- n=4 mixed: single-zero is NOT the argmax. true_max_T=53 probe_T=53 argmax=single-zero at site 2 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=5 same: single-zero is NOT the argmax. true_max_T=66 probe_T=58 argmax=weight-3 (zeros at sites [0, 1, 3])
- n=5 mixed: single-zero is NOT the argmax. true_max_T=74 probe_T=74 argmax=single-zero at site 2 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=6 same: single-zero is NOT the argmax. true_max_T=103 probe_T=73 argmax=weight-4 (zeros at sites [0, 1, 2, 3])
- n=6 mixed: single-zero is the argmax. true_max_T=120 probe_T=120 argmax=single-zero at site 5 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=7 same: single-zero is NOT the argmax. true_max_T=123 probe_T=108 argmax=weight-5 (zeros at sites [0, 1, 2, 3, 5])
- n=7 mixed: single-zero is NOT the argmax. true_max_T=148 probe_T=148 argmax=single-zero at site 3 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=9 same: single-zero is NOT the argmax. true_max_T=175 probe_T=139 argmax=weight-7 (zeros at sites [0, 1, 2, 3, 4, 5, 7])
- n=9 mixed: single-zero is NOT the argmax. true_max_T=229 probe_T=229 argmax=single-zero at site 5 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=17 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=11.912766866145965
- n=17 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.030701556018129

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=18 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=24.823629931292114
- n=18 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=2.327691052080813

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=11 same: single-zero is NOT the argmax. true_max_T=212 probe_T=176 argmax=weight-10 (zeros at sites [0, 1, 2, 3, 4, 5, 7, 8, 9, 10])
- n=11 mixed: single-zero is NOT the argmax. true_max_T=299 probe_T=289 argmax=single-zero at site 5 (weight-1 Pauli)

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=19 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=11.038269392435136
- n=19 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=97.14100015776745

## 2026-09-03 argmax_check.py

argmax_check: 2 row(s) written to `families/graphs/tree/results/argmax_check.json`.
- n=21 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=9.099582913733874
- n=21 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.0000000000005231

## 2026-09-03 truemax.py -- consistency re-read and reconciliation

`truemax.py --dense 15 16` and `truemax.py --rank8 17 18 19 20 21` (both
already run, data on disk at `results/truemax.json`, 24 rows: 3 candidates
x 2 sectors x 4 route/n combos + n=15,16 dense). Candidate family per
`candidate_labels(n)`: all-zero, single-zero-at-root (`b=(1<<n)-2`),
single-zero-at-last-site (`b=1`) [corrected 2026-11-08, F-tree-3: `(1<<n)-2` is single-zero at vertex n-1, a LEAF, not the root; `b=1` is a single-ONE label at that leaf, not single-zero. Now named single_zero_leaf / single_one_leaf in truemax.py.] Re-read against `results/argmax_check.json`
(Method A exhaustive at n=4..12, partial at n=13,14; Method B amplitude-proxy
at n=16..21) for consistency. Summary table, T_reach(1e-3), true max over
all labels vs. max over single-zero sites only (`exact_addstrong_maxsite.
json`):

| n  | sector | true max (all labels)      | max-over-single-zero-sites | ratio | argmax (popcount, structure) |
|----|--------|----------------------------:|-----------------------------:|------:|-------------------------------|
| 8  | same   | 154 (exhaustive)             | 133.49                       | 1.15  | weight-6: zeros at [0..5] (root+5 internal/leaf), sites 6,7 stay identity -- weight `n-2`, NOT `n-1` |
| 8  | mixed  | 197 (exhaustive)             | 196.68                       | 1.00  | weight-1: single-zero at site 7 (a leaf) |
| 10 | same   | 193 (exhaustive)             | 171.86                       | 1.12  | weight-9: zeros at [0,1,2,3,4,5,7,8,9] -- weight `n-1` |
| 10 | mixed  | 266 (exhaustive)             | 265.02                       | 1.00  | weight-1: single-zero at site 5 (internal) |
| 12 | same   | 249 (exhaustive)             | 204.75                       | 1.22  | weight-11: zeros at [0..10] -- weight `n-1` |
| 12 | mixed  | 364 (exhaustive)             | 363.17                       | 1.00  | weight-1: single-zero at site 11 (a leaf) |
| 13 | same   | 270 (PARTIAL, 5120/8192=62.5% scanned, timed out) | 249.66 | 1.08 (not certified) | weight-12: zeros at [0..11] -- weight `n-1`, same trend, but scan incomplete |
| 13 | mixed  | 316 (PARTIAL, 3584/8192=43.75% scanned, timed out) | 400.43 (single-zero-site max EXCEEDS the partial-scan true-max) | n/a | weight-2: zeros at [0,2] -- anomalous, does not fit the single-zero pattern, but likely an artifact of the incomplete scan (see verdict below) |
| 14 | same   | 288 (PARTIAL, 2048/16384=12.5% scanned, timed out) | 243.61 | 1.18 (not certified) | all-zero (weight `n`) -- the argmax the n=8..13 trend was approaching |
| 14 | mixed  | 280 (PARTIAL, 2048/16384=12.5% scanned, timed out) | 434.43 (single-zero-site max EXCEEDS the partial-scan true-max) | n/a | weight-4: zeros at [0,1,2,3] -- also anomalous; not certified |
| 16 | same   | 330.87 (exact, 3-candidate family, all-zero wins) | 289.64 | 1.14 | all-zero (weight `n`); single-zero-at-last-site is a near-tie at 330.16 [corrected 2026-11-08, F-tree-3: this is the single-ONE-at-leaf label, i.e. the weight-(n-1) near-all-zero type]|
| 16 | mixed  | 545.13 (exact, 3-candidate family, single-zero-root wins) | 545.13 | 1.00 | weight-1: single-zero at site 15 (root) [corrected 2026-11-08, F-tree-3: vertex 15 is a LEAF (depth 4); 'root' was the candidate name] -- matches max-over-sites exactly |

**Verdicts:**

1. **Mixed sector dominates same sector at every certified n** (8, 10, 12,
   16: mixed true-max is 1.28x-1.94x the same true-max). At n=13 and n=14
   the *partial-scan* numbers show same briefly at or above mixed (n=14:
   288 vs 280), but both are best-so-far over only 12.5-62.5% of the label
   space and the mixed-sector max-over-single-zero-sites value alone (400.4
   at n=13, 434.4 at n=14) already exceeds the partial-scan "true max" for
   mixed at both n -- i.e. the partial scan had not yet found mixed's real
   argmax when it timed out. This is a scan-budget artifact, not a real
   same/mixed crossover: n=15 and n=16 (both fully resolved, if only over
   the 3-candidate family) return decisively to mixed dominating (15: 468.4
   vs 307.2; 16: 545.1 vs 330.9). **Mixed sector still dominates at n=16;
   the n=13/14 apparent crossover does not survive at n=15/16 and should
   not be read as physical.**

2. **Same-sector ratio (true/single-zero-site-max) is NOT monotonically
   growing**: 8: 1.15, 10: 1.12, 12: 1.22, 16: 1.14 (13,14 uncertified,
   partial-scan only). No clean trend -- fluctuates in the 1.1-1.2x band
   through n=16, not diverging. (Using the alternative denominator of the
   single FIXED probe site [corrected 2026-11-08, F-tree-3: that probe is a LEAF (vertex n-1), not the root] rather than the max-over-sites value, the ratio
   is 1.71/1.41/1.38 at n=8/10/12, decreasing -- also not growing. Either
   way, no evidence of divergence through n=16.)

3. **F-tree-2's "132x amplitude" at n=16 same does NOT correspond to a
   large T_reach ratio.** The actual exact T_reach ratio at n=16 same is
   **1.14x** (330.87/289.64, from this run's dense candidate propagation),
   two orders of magnitude below the Method-B amplitude-proxy figure. The
   amplitude proxy (`sum_r c_r(b)*norm_r`) and T_reach (depth to reach
   epsilon under log-scale decay) are different units and do not track
   linearly -- a large amplitude gap gets compressed by the log/threshold
   readout into a modest T_reach gap. Confirms F-tree-2's resolution in
   `auditor_suggestions.md`.

4. **Candidate-family coverage check (Method B independent cross-check):**
   at n=16..21, Method B's amplitude top-5 stays within {all-zero,
   weight-13-ish near-all-zero labels} for `same` and {single-zero sites}
   for `mixed` -- consistent with the 3-label candidate family
   (`truemax.py`) containing the true argmax's *type* even where it isn't
   literally one of the 3 labels at every n (the top-5 same-sector labels
   at n=16 are weight-15/13, not exactly all-zero or single-zero-last [single-ONE at a leaf, F-tree-3], but
   close neighbors in Hamming weight -- the candidate family is a good but
   not perfect proxy past n=14).

## 2026-09-06 — dual growth process, QSD, and the amplitude (coordinator, unverified until dual_qsd.md lands)

Mixed sector at q: labels = Pauli supports, bit 1 = identity. Observables
x_S(b) = [S subset of identity set of b] are closed under the edge kernel:
K_e x_S = w1 x_{S\v} + (1-w1) x_{S+u} for a boundary edge (v in S, u not),
w1 = 1/(q^2+1). So the coefficient vector of f = sum_S c_S x_S evolves under a
Markov chain on subsets S: pick an edge; if it is a wall (boundary edge of S),
S shrinks w.p. w1 or grows w.p. 1-w1. Empty and full are absorbing. The slow
right eigenfunction is f_1(b) = Q(S subset I(b)) - phi_0 with Q the QSD of the
subset chain and phi_0 the QSD's probability of eventually dying (into empty)
rather than filling. Sign structure (+ at low Pauli weight, - at high) is
automatic. Amplitude on the single-zero label at v:
A(v) ~ (Q(v not in S) - phi_0)/phi_0 * E_pi|f_1|, so the n-growth of the
amplitude is 1/phi_0, the inverse dying probability of the QSD.

Path check: S = {1..k}, a single wall doing a biased walk (right w.p. 1-w1 = a,
left w.p. w1 = b). Killed-walk ground state: rate 1 - 2 sqrt(ab) cos(pi/n),
sqrt(ab) = q/(q^2+1) = p — the wall notes' p and the exact path rate. QSD is
tilted by (a/b)^{k/2} toward the filling end, so phi_0 ~ (b/a)^{n/2} = q^{-n}
at... (b/a = 1/q^2), ln(1/phi_0) ~ n ln q: the path's T ~ n^2 is n/mu times a
log-amplitude linear in n. Tree: same mechanism, but the QSD's tilt must be
per LEVEL not per vertex to give ln A ~ log n; that is the thing to read off
dual_qsd.md (Q by #walls and by subtree shape, phi_0 vs n).

Correction after dual_qsd.md: phi_0 = 1/(2^n+1) exactly (universal), so 1/phi_0
is NOT the amplitude driver; the driver is 1/N, N^2 = E_pi[(Q(S subset I(b)) -
phi_0)^2], which is set by the QSD's mass on MID-size few-wall subsets. Exact
identity (derived here, to be verified by fewwall.py): P(S -> S') =
q^{2(|S'|-|S|)} P(V\S -> V\S') because the wall count at the moving vertex is
the same in both pictures, so q^{2|S|} Q(V\S) is a left eigenvector too, hence
Q(S) = q^{2|S|-n} Q(V\S): the QSD is q^{|S|-n/2} times a complement-symmetric
function. Matches the measured ratios 1/2, 1/512, 1/8192 at n=15. Amplitude in
these terms: A(v) ~ E_pi|f_1| * Q(V\{v}) / N, with Q(V\{v}) flat in n and
1/N growing; the plan is a <=k-wall truncation of the QSD (polynomial state
space, reaches n = 127) as the heuristic, and a leaf-cluster fragment for mu(q).

### Amplitude as QSD statistics (coordinator derivation, 2026-09-06, checked at n=15 only)

Hole-set form of the dual: H = V\S, Q^(H) := Q(V\H). Exact: Q^(H) = q^{n-2|H|} Q^(V\H).
f_1(b) = (Q^(H ⊇ Z(b)) - phi_0)/N with Z(b) the Pauli support.
  phi_0 = E_pi[Q^(H ⊇ Z)] ~ q^{-n}  (= 1/(2^n+1) at q=2, dual_qsd.md)
  N^2   = q^{-n} m_n,  m_n := E_{Q^ x Q^}[ q^{2|G ∩ G'| - n} ]  (two independent QSD hole sets)
  E_pi|f_1| = 2 theta phi_0 / N,  theta in (0,1], theta = 0.47 at n=15
  => A_1(v) = f_1(b_v) E|f_1| = 2 theta Q^(v in H) / m_n.        [n=15: 82 vs exact 83]
m_n is dominated by mid-size few-wall hole sets (half-trees): the tilt q^{-2|H|} in
Q^ is cancelled by the pi-weight q^{-2|H^c|} there.  Measured m_n = 0.070, 0.0098,
0.0026 at n = 7, 11, 15.  If Q^(complete subtree of height j) ~ (kappa/#leaves) rho^j
with rho ~ 0.5 (n=15: 0.052, 0.046, 0.022 for j = 0,1,2), then Q^(half-tree) ~ 1/n^2,
m_n ~ n^{-4}, and the per-doubling growth of ln A is a ~ 2 ln2 + 2 ln(1/rho) - delta,
delta from Q^(v in H) ~ n^{-0.7}: 2.3-2.8 vs fitted 2.65.  So the q-dependence sits in
two local numbers of the hole process: mu(q) and rho(q).  Earlier worry that A_1 ~
q^{n/2} (=> n^2 at fixed eps) was an error: E|f_1| ~ q^{-n/2} cancels it.

### Lightcone + hole model, tested on the q sweep (2026-09-06, lightcone_model.py)

Front from the probe crosses each edge after Exp(a), a = q^2/(q^2+1); site at
distance k reached at Gamma(k,a); after arrival its hole cluster relaxes at mu(q)
with weight kappa.  eps ~ sum_leaves [P(tau_w > t) + kappa (a/(a-mu))^k e^{-mu t} ...].
q=8: pure first passage (kappa=0) reproduces T/(n-1) to 0.5-2% at n=7..31, no
fitted constant.  q=2: first passage is negligible at eps=1e-3; the hole term
carries all of it, and the weight the data demand grows with n: leaf kappa =
0.19, 0.32, 0.61, 0.88, 1.54 at n = 7, 11, 15, 23, 31 (~n^1.4), root ~n^1.0;
q=3 leaf 0.19 -> 0.46, q=4 0.12 -> 0.30, q=8 ~0.06 -> 0.11.  So the q-dependence of
the n log n coefficient has two sources: the arrival-time fluctuation factor
(a/(a-mu))^{2h} (exact in this model, dominant at large q) and the polynomial
growth of the hole-relaxation weight (the QSD amplitude, dominant at q=2).  The
latter is what the few-wall truncation should give as rho(q).

### Biased-walk first passage reproduces T at eps=1e-3 with no constants (2026-09-06)

front_chain.md: on a path the Pauli-support front is exactly a birth-death walk,
up a = q^2/(q^2+1), down b = 1/(q^2+1).  Quantile at eps of the killed-walk survival
over k = 2h edges (S = e0^T exp(Gt) 1, G rows = source) vs exact T/(n-1):
q=8 union over far leaves: +0.3..3.5% at all n, both probes; q=2 leaf probe, single
far leaf: +3.9, +3.3, +0.1, -0.7, -3.3% at n=7..31; q=2 root: union +2% at n>=23;
q=3,4 in between (1-10%).  The walk's tail rate is (sqrt a - sqrt b)^2 = 1-2p =
path mu (0.2 at q=2) < tree mu (0.336): so this model's eps-slope is too steep at
q=2 below 1e-3; the true eps->0 tail is the QSD slow mode.  Two regimes:
(R2) fixed eps ~ 1e-3, n up to ~100: T = (n-1) * quantile of the walk FPP on the
tree (walk_fpp.py pending: proper max over leaves with the shared climb);
(R1) eps -> 0 at fixed n: T = (n-1)/mu(q) [ln(1/eps) + ln A], mu(q) = 1 - p - 2p^2
+ 2p^3 - 2.91p^4 (mu_series.md), ln A polynomial from the QSD (fewwall2 pending).

### 2026-09-10 — weight-profile hypothesis for the same-sign slow mode: REFUTED

weight_profile.py part 1: fraction of E_pi[f_1^2] explained by Hamming weight
alone is 0.50 (n=7), 0.24 (n=11), falling; the linear Krawtchouk mode alone
0.43, 0.14.  So the same-sign slow mode is a wall mode too (the anatomy's
"close to weight-only" was wrong beyond n=7).  Part 2: the prop:sectorsim
transform between the sectors' slow modes is exact and site-local
(reproduces every mixed single-zero amplitude to 1e-12), but fed the linear
mode it overshoots A by x2-2.5, growing.  Consequence pursued next: the
same-sign amplitudes f_1(0), E|f_1| are QSD moments through that transform,
and those moments are dominated by few-wall hole sets — weak_qsd.py.

### 2026-09-10 — weak rows: rank-1 amplitude is O(1), the log n is a band (same_slowmode log)

Aut-lumped same-sign chain, all-zero row, q=2: f_1(0) = 1.18, 1.55, 1.86, 1.87,
1.72, 1.56 at n = 7, 11, 15, 19, 23, 31 (non-monotone), E_pi|f_1| = 0.88 flat.
But the anticoncentration depths give ln A_eff = mu T/(n-1) - ln 1e3 rising like
ln(0.22 n): the log is a band of near-degenerate modes (f_2(0) = 2.99 > f_1(0)
at n=23), the same structure as the mixed sector's packet.  Additive weak:
ln A_eff = 0.44, 0.43, 0.39 at n = 16, 24, 28 — flat, so that row is linear:
T = (n-1)/mu [ln(1/eps) + 0.4].  mu_anchored.md: the top mode is root-weighted
at n = 31, 63 (76-89% of L2 mass with the deepest wall at the top level),
contradicting the wall notes' "walls at the deepest level" (different gauge or
different mode); no small transfer matrix at q=2 (wall-count mass still rising
at K=6).  mu(2) corrected to 0.3392 (monotone n=15,31,63).

### 2026-09-10 — band analysis (same_band.md) settles the weak rows' structure

Anticoncentration K^T(0,0)/pi(0) - 1 = sum_k lam_k^T f_k(0)^2 exactly; rank-4
reproduces T(1e-3) to 4-5 digits.  The band |gap - mu| <= 0.15 has total weight
W_band ~ 0.84 n - 5 at q=2 (7.5, 10.9, 14.2 at n = 15, 19, 23), i.e. the
amplitude's growth with n is the band's total weight, linear in n, while the
top mode alone is O(1).  Effective amplitude A_eff(anti) ~ 0.146 n + 1.35
(n = 11..31), not the 0.22 n guessed by hand.  Additive weak: rank-1 with
f_1(0) E|f_1| ~ 1.5-1.6 (mode 1 carries 68% of the L1 sum), flat in n.
Strong relative: single-mode regime (eps-slope ln10/mu per decade), amplitude
f_1(b_v)^2 = (A_1/E|f_1^mixed|)^2 ~ q^n poly, measured ln A ~ 1.05 n at n<=24.

### 2026-09-11 — root mode + leaf band: two-term model validated (rootleaf_tight.md)

eps_anti(t) = f_1(0)^2 e^{-mu t} + W_band e^{-mu_leaf t}, parameters read at
(n,q) = (23,2)/(23,4), W_band scaled by leaf count: predicts T(1e-3) to 0.05-0.12%
at n=31 (q=2) and 0.67% (q=4), errors falling with n as the band fades; K=24 mode
sum exact to <0.01%.  Band: gaps 0.39-0.46 in both sectors, count ~ leaf count,
weight per leaf 0.5-0.9 (q=2), 1.2-1.6 (q=4), drifting.  rootleaf part 3's
"root mode not localised" (0.12% of pi-mass on top-3-level labels at n=31) is a
gauge artefact: pi itself gives such labels ~1e-3 mass; localisation is a
symmetric-gauge statement (mu_anchored: 76-89% at the top level).

### 2026-09-11 — structural tests of the slow mode, all negative (fraction of E_pi f_1^2 captured)

weight-only 0.50/0.24 (n=7/11); top-L region: ~0 for any fixed L at n=31;
cherry-additive 0.12 (n=15, pairwise cross-block 0.58); wall-linear 0.56, 0.21,
0.055, 0.015, 3e-5 (n = 7..31), wall-quadratic ~2x that.  Every fixed-order
ansatz decays with n.  Meanwhile the RATE is captured by a 6-wall truncation to
1e-8 and by the height-3 tree to 0.3%: the rate is a few-wall, near-vacuum
property; the amplitudes are normalisation properties of the mode on typical
many-wall labels (PATTERN 19's class-wide denominator), for which the tree has
no class variable.  The exact reductions that survive are the QSD moments
(A = 2 theta Q^(v in H)/m_n; f_1^same(0) as a QSD moment) — the tree's analogue
of the exchangeable class sum is the tilted overlap moment m_n of the dual
growth process, carried by the half-tree "eaten cascade" states.  Two-term
(root mode + leaf band) model reproduces anticoncentration depths to 0.1% at
n=31 with parameters read at n=23; mu_leaf(p) is a local quantity, the band
weight per leaf is not.

### 2026-09-11 — perfect-matching template transcribed to the tree (in progress)

PM's mixed row: boundary label (weight-1 Pauli) -> power of n from the Koenigs
linearizer (N^{2 alpha}, alpha = ln(1/lambda)/ln m); branching-phase pgf
conjugate to the mean map -> resonance (p_1 = lambda), E[W^{-alpha}] marginal ->
amplitude affine in depth, l1 clock shift ((alpha+1/2)/g) ln n.  Tree
analogue: branching phase = the support front (walk FPP); resonance = duality
(front arrival tail and hole survival share the gap); marginal moment = the
tilted overlap moment m_n / the MGF E[e^{mu tau}].  Running: branching_phase.py
(g(q), martingale left tail beta vs alpha = mu/g; check 2 alpha ~ 3.8),
front_bath.py (front on the spine with sibling bath: does its tail rate -> mu?),
smoothing.py (branching first passage: per-level increment -> BRW speed v*(a,b),
Bramson -(3/2s*) ln j correction).  QSD Markov-field test negative (qsd_markov):
the cascade recursion will not close on a short message; the first-passage
(smoothing transform) formulation is the remaining route.

smoothing_tight.md: the descent's per-level cost in T/(n-1) converges to the
binary branching-random-walk speed v* = inf_s [ln 2 + ln phi(s)]/s, phi the walk's
edge-crossing MGF (closed form): 6.45 (q=2), 2.84 (q=8); the walk recursion's
per-level increment (5.7, 2.75 at j<=14) is still drifting up to it (Bramson
-(3/2 s*) ln j correction present at ~0.7x).  So the n log n coefficient of the
R2 row is DERIVED from (a,b): c(q) = v*(q) for the root probe, climb + v* for the
leaf probe; the earlier c = 2(q^2+1)/(q^2-1) + ln2/mu was a coincidence.
Remaining for R2: the bath correction to the edge law (front_bath, pending),
which should move the tail rate from 1-2p to mu and hence the eps-slope.

## 2026-09-14 — PM-template round closed

Wins: v*(a,b) (branching-random-walk speed) is the derived n log n coefficient; leaf-probe per-doubling climb+v* = 8.53 vs exact 8.5 (q=2), 4.29 vs 4.5 (q=8). Front-with-bath tail rate 0.32-0.36 vs mu = 0.339 (q=2); width of the bath closes the gap, depth does not (front_bath2_tight.md).
Negatives: no Koenigs resonance (alpha = mu/g < beta by 2x); per-level QSD ratio route unsupported (rho_level_tight.md: k<=4 unresolved at n>=31, n=15 predicts 4.9 vs 3.8); >=3-wall share of m_n grows with n.
Still measured, not derived: mixed deep-tail exponent (~3.8 ln n), anticoncentration band amplitude 0.146n+1.35, additive-weak ln A = 0.42, strong-relative offset.
Next candidate: exact m_n at n = 23, 31 from an Aut-lumped subset chain, to pin the deep-tail exponent.

## 2026-09-20 — exact rank-1 amplitude

`spectral.py`'s rank-1 numbers (the "~3.8 ln n" ln A exponent quoted above and
in scaling_tight.md/theory.tex) were wrong: it ranks its 60-step
Arnoldi/ARPACK eigenvalues by raw magnitude and calls the top one "rank 1"
with no check that its *eigenvector* converged. Near the spectrum's top,
subtree symmetry packs eigenvalues into tight clusters (root: an exact
near-degenerate pair; n=23 site 11: four eigenvalues with gap 0.335-0.459)
that 60 Krylov vectors cannot resolve. Two concrete failures: at n=31 root,
Arnoldi returns a spurious complex-conjugate "mode 0" (arpack_diff 7.6e-4,
not converged) instead of ARPACK's real top eigenvalue; at n=23 site 11 the
eigenvalue is correct but the Ritz vector is contaminated by neighbors
20-30x its amplitude, undershooting the truth by that factor.

`mn_exact.py` (`dual_qsd`/`qsd_markov`, exact enumeration) and
`mn_exact.py --stage lanczos` (Stab(v)-lumped two-pass Lanczos, one
eigenvector converged deliberately, checked to 1e-9/1e-10 against the exact
route) avoid both failure modes. Two formula fixes went with this: (1) the
normalisation `N = -phi0/f1(0)` (phi0 the dual QSD's absorption rate at the
boundary, f1(0) the slow-mode eigenfunction at the reference site); (2)
`m_n = [(N^2+phi0^2)(q^(2n)-1)+1]/q^n`, replacing an ad hoc estimate.
`mn_exact.py`'s `phi0 = 1/(2^n+1)` is a q=2 coincidence, not general -- the
correct form, checked against the independent QSD-flux definition, is
`phi0 = 1/(q^n+1)` (mn_arity_tight.md); the arity sweep also found
`shape_lumped.py`'s shape combinatorics hard-wired to <=2 children, silently
reproducing the binary shape count on a d=3 build, fixed by rewriting the
multiset recursion.

Cap violations hit along the way: n=24 root Lanczos has an Arnoldi clock bug
that logged 1980 s wall (the run itself finished; the timer did not); n=31
leaf Lanczos was killed at 641 s (over the 600 s cap) and its stored result
is the approximate one flagged in mn_exact_tight.md (residual 5e-8, N
agreement 1e-4, vs 1e-15/3e-9 elsewhere); q=8, n=15 (`mn_arity.py`) was
killed at the 600 s cap with no partial result (dense `eigsh`, no
checkpoint).

Corrected `ln A1`, exact: mn_exact_tight.md (q=2, n=7,11,15,23,24,31,
root/leaf), amp_reconcile_tight.md (q=2 complete-tree summary + doubling
increments), mn_arity_tight.md (arity d and dimension q sweeps, q=3 leaf to
n=31). Result files: `results/mn_exact/*.json`, `results/mn_arity/*.json`,
emitted to `reference/amplitude.json` by `reference_emit.py:emit_amplitude`.
The growth law of ln A1 in n is open (q=2 increments still growing at n=31;
q=3 leaf increments nearly constant). theory.tex, scaling_tight.md and the
`form_tree_amplitude.png` figure now state and plot this instead of the
spectral.py number.

## 2026-09-20 (later) — what m_n is

mn_anatomy_tight.md: m_n = E_{Q̂⊗Q̂}[q^{-2|S∩T|}] exactly (complement identity), and 63-69% of it comes from S inside one root subtree (+root), T inside the other. So m_n ≈ c·p_n², p_n = Q̂(S⊆L) = 0.0756, 0.01366, 0.001794 (n=7,15,31), c = 15.1, 14.2, 12.8. −2Δln p_n = 3.42, 4.06 vs exact Δln(1/m_n) = 3.49, 4.16.
Candidate (NOT established): p_n ~ exp(−mu·τ_fill) with τ_fill ≈ v*·h, giving Δln(1/m_n) → 2·mu·v* = 4.37 (q=2), 4.38 (q=3), 4.50 (q=4) per doubling; observed 3.49→4.16 (q=2), 4.56→~4.1 (q=3, second value uncertain), 5.02 (q=4, first step). mu·v* is nearly q-independent (2.19-2.25). Obstacle: the path-walk MGF phi(s) diverges at s = (√a−√b)² = 0.2 < mu = 0.339, so E[e^{mu τ}] is not given by the bare walk; needs the bath-dressed front (front_bath2) whose tail rate ≈ mu, i.e. the moment is critical, which would produce slowly-converging increments.

## 2026-09-20 (evening) — p_n vs mu·v*

pn_q_tight.md: −Δln p_n per doubling = 1.71, 2.03 (q=2); 2.24, 2.22 (q=3, n=31 from root-probe branch only); 2.48 (q=4, one step) against mu·v* = 2.187, 2.188, 2.248. c_n = m_n/p_n² drifts slowly (15.1→12.8, 18.3→16.7, 22.0→20.6). The q=3 n=31 root/leaf 29% disagreement is a genuinely near-degenerate top eigenspace in the root lumping (each Lanczos run lands on a different member), not round-off; likely the L/R-swap symmetric/antisymmetric pair — to be checked. q=4 n=31 unreliable, excluded.
fill_moment_tight.md: exact last-exit identity p_n = Q_Bc·U·(λ1−T)^{-1}·1 verified to 1e-13, but the resolvent factor (the E[e^{mu τ_exit}] object from a confined start) is flat ≈2 in n; the n-scaling sits in the QSD weight at the confinement boundary, so the mechanism is "cost of getting confined", not "time to escape". Fleming–Viot MC for p_n works at n=15, collapses at n=31; no n=63 point.

## 2026-09-20 (night) — conjecture: ln A1 = mu × (cutoff time)

Reading A1 as a delay: t_delay := ln A1/mu_n (ring units). q=2 root: 2.6, 8.2, 14.9 (n=7,15,31), increments 5.6, 6.7 vs v* = 6.0 (r=3) .. 6.45 (r=inf). Deepest leaf: 5.0, 13.3, 23.0, increments 8.3, 9.7 vs climb+v* = 8.53. So the picture is cutoff-then-exponential: eps(t) ≈ 1 until the support has covered the tree (t_cut = the R2 walk/branching first-passage time, already derived), then eps ≈ C·exp(−mu (t − t_cut)). Then R1 and R2 are one formula: T = t_cut(n,v;q) + [ln(1/eps) + ln C]/mu, ln C = O(1), and ln(1/m_n) growing by ~2 mu v* per doubling, p_n ~ exp(−mu v* h), Q̂(root∈H) ~ exp(−mu v* h) are all the same statement.
Refinement expected: the right per-level cost is the exponential moment [ln 2 + ln φ(mu)] ≥ mu·v* (mu = 0.339 > s* = 0.185, so the first-moment bound is the relevant branch), with φ the per-level crossing-time MGF of the dressed front whose tail rates are the wall gaps of non-root edges (the 0.39–0.46 band in same_band.md), NOT the bare path walk (tail rate 0.2 < mu, MGF divergent). This would explain observed increments slightly above mu·v* (q=3 leaf: 3.68, 3.80 vs mu(climb+v*) = 3.16).
Near-degenerate top eigenspace at n=31 = walls at the two root edges (sym/antisym under L/R swap), presumably.
Test queued: t_delay(v,n,q) against the time exact eps(t) leaves 1, all probe depths.

## 2026-09-21 — cutoff test outcome

cutoff_test_tight.md. Confirmed (33 exact curves): eps(t) = plateau then single exponential at rate mu_n, within e^{0.1..0.3} of A1·λ^t from eps≈0.1 down. On complete trees root/leaf the offset drifts ~0.7 ring units per doubling (≈0.24 in ln A per doubling), consistent in sign/size with "exponential moment > typical time". Refuted: one universal C — incomplete trees / interior probes spread by 6e4 (probably near-degenerate wall modes with cancelling amplitudes; untested). Model-only formula t_0.5^modelB + ln(0.5/eps)/mu: mean err 6.1% at eps=1e-3, worse than plain Model B quantile (3.4%); t_delay − t_0.5^model drifts from <0 (n=7) to +3..+7 (n=31 leaf). So the structure is right but Model B's cutoff time is not accurate enough to carry the tail; next: per-level exponential-moment cost ln 2 + ln φ(mu) with φ from dressed wall-crossing times.

## 2026-09-21 — stage model

stage_model_tight.md. Sequential-stage model (tau_k = X_k + max of two copies; A1(root) = E[exp(mu·max)]) with stage rates = consecutive gaps of the fully symmetric sector reproduces exact ln A1(root) to 4–11% (q=2,3,4; n=7,15; n=31 q=2 ≈5.1 vs 5.04 by hand). My labelling of those gaps as "child-swap-antisymmetric wall modes at depth d" was wrong: the mu mode is +1 under every swap; the true antisymmetric gaps are ~2x larger and fail. But note 2nd symmetric gap ≈ root-swap-antisymmetric gap at n=15 (0.435/0.426, 0.652/0.651, 0.773/0.773 for q=2,3,4): a sym/antisym pair, presumably the wall one level below the root. Leaf-probe climb construction rejected (cannot reach n=7 value at any rate). Predicted asymptotic per-doubling increment 2.50/2.56/2.73 (q=2,3,4) vs mu·v* 2.19/2.19/2.25; observed 1.87→2.31 (q=2), 2.28, 2.13 (q=3). Status: R1 coefficient s(q) bracketed in [mu·v*, stage-model], not derived; stage rates are read from the exact spectrum, not from a,b.
