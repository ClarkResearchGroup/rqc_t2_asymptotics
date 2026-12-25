> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Tree: research log

Unmaintained notes in the order the work was done. Entries are not updated: where
they disagree with `theory.tex`, `theory.tex` holds. Review findings are in
`../../../notes/audits/tree.md`; scripts and notes named here may be in
`exploration/`. `results/` is output that is not tracked.

## argmax_check.py output

- n=4 same: single-zero is NOT the argmax. true_max_T=49 probe_T=35 argmax=weight-2 (zeros at sites [0, 1])
- n=4 mixed: single-zero is NOT the argmax. true_max_T=53 probe_T=53 argmax=single-zero at site 2 (weight-1 Pauli)
- n=5 same: single-zero is NOT the argmax. true_max_T=66 probe_T=58 argmax=weight-3 (zeros at sites [0, 1, 3])
- n=5 mixed: single-zero is NOT the argmax. true_max_T=74 probe_T=74 argmax=single-zero at site 2 (weight-1 Pauli)
- n=6 same: single-zero is NOT the argmax. true_max_T=103 probe_T=73 argmax=weight-4 (zeros at sites [0, 1, 2, 3])
- n=6 mixed: single-zero is the argmax. true_max_T=120 probe_T=120 argmax=single-zero at site 5 (weight-1 Pauli)
- n=7 same: single-zero is NOT the argmax. true_max_T=123 probe_T=108 argmax=weight-5 (zeros at sites [0, 1, 2, 3, 5])
- n=7 mixed: single-zero is NOT the argmax. true_max_T=148 probe_T=148 argmax=single-zero at site 3 (weight-1 Pauli)
- n=8 same: single-zero is NOT the argmax. true_max_T=154 probe_T=90 argmax=weight-6 (zeros at sites [0, 1, 2, 3, 4, 5])
- n=8 mixed: single-zero is the argmax. true_max_T=197 probe_T=197 argmax=single-zero at site 7 (weight-1 Pauli)
- n=9 same: single-zero is NOT the argmax. true_max_T=175 probe_T=139 argmax=weight-7 (zeros at sites [0, 1, 2, 3, 4, 5, 7])
- n=9 mixed: single-zero is NOT the argmax. true_max_T=229 probe_T=229 argmax=single-zero at site 5 (weight-1 Pauli)
- n=10 same: single-zero is NOT the argmax. true_max_T=193 probe_T=137 argmax=weight-9 (zeros at sites [0, 1, 2, 3, 4, 5, 7, 8, 9])
- n=10 mixed: single-zero is NOT the argmax. true_max_T=266 probe_T=258 argmax=single-zero at site 5 (weight-1 Pauli)
- n=11 same: single-zero is NOT the argmax. true_max_T=212 probe_T=176 argmax=weight-10 (zeros at sites [0, 1, 2, 3, 4, 5, 7, 8, 9, 10])
- n=11 mixed: single-zero is NOT the argmax. true_max_T=299 probe_T=289 argmax=single-zero at site 5 (weight-1 Pauli)
- n=12 same: single-zero is NOT the argmax. true_max_T=249 probe_T=180 argmax=weight-11 (zeros at sites [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
- n=12 mixed: single-zero is the argmax. true_max_T=364 probe_T=364 argmax=single-zero at site 11 (weight-1 Pauli)
- n=13 same: single-zero is NOT the argmax. true_max_T=270 probe_T=199 argmax=weight-12 (zeros at sites [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11])
- n=13 mixed: single-zero is NOT the argmax. true_max_T=316 probe_T=None argmax=weight-2 (zeros at sites [0, 2])
- n=14 same: single-zero is NOT the argmax. true_max_T=288 probe_T=None argmax=all-zero
- n=14 mixed: single-zero is NOT the argmax. true_max_T=280 probe_T=None argmax=weight-4 (zeros at sites [0, 1, 2, 3])
- n=16 same: single-zero is NOT the argmax. true_max_T=None probe_T=None argmax=None
- n=16 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=132.41053518155124
- n=16 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.0
- n=17 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=11.912766866145965
- n=17 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.030701556018129
- n=18 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=24.823629931292114
- n=18 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=2.327691052080813
- n=19 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=11.038269392435136
- n=19 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=97.14100015776745
- n=20 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=12.804532388619629
- n=20 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=104.34433206792392
- n=21 same [eigen k=8]: single-zero is NOT in the top-5 predicted amplitude. ratio_max/probe=9.099582913733874
- n=21 mixed [eigen k=8]: single-zero is in the top-5 predicted amplitude. ratio_max/probe=1.0000000000005231

## Exact max-over-sites n=4..16, argmax check n=8,10,12, rank-8 n=17..22, cross-check

Setup: incomplete binary tree (d=2), no seed (one canonical graph per n).

### T/n (max over sites, max over sectors), argmax site role/depth, route, wall

**Note on the role/depth columns in both tables below:** they refer to the
reversed vertex `n-1-k`, not to the maximising vertex `k`. In the sector with the
larger T (mixed) the maximising site is a leaf at every n, of depth
2,1,2,2,3,2,2,2,3,3,3,3,4 for n=4..16 and 3,3,4,3,4 for n=17..21. The T/n values
are correct.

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

| n  | true_max (all labels) | probe (fixed `b=(1<<n)-2` = single-zero at vertex n-1, a LEAF) | ratio | argmax label |
|----|------------------------:|------------------------:|------:|---------------|
| 8  | 154 | 90  | 1.71 | weight-6 (zeros at [0,1,2,3,4,5]) |
| 10 | 193 | 137 | 1.41 | weight-9 (zeros at [0,1,2,3,4,5,7,8,9]) |
| 12 | 249 | 180 | 1.38 | weight-11 (zeros at [0..10]) |

**Consequence: the same-sector `T_reach_max_over_sites` numbers in
`results/exact_addstrong_maxsite.json` and `rank8_maxsite_n<n>.json` are a
LOWER BOUND on the true same-sector `additive_strong`, understating it by
1.38-1.71x at n=8,10,12 -- the max-over-single-zero-sites route does not cover this near-all-zero label family at all, since it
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
<0.5% expected but still small -- consistent with the
rank-8 truncation needing somewhat higher rank for the mixed sector at
larger `n`, the same pattern noted on `random_regular`/`path`/`cycle`.

### n=22 rank-8: over cap

`rank8_maxsite.py 22` (no `timeout` wrapper -- launched directly via
`xargs -P4` alongside n=17..21) ran 27+ minutes (>> the 600s per-run cap)
without finishing either sector; killed and recorded as OVER-CAP, not
retried. `results/rank8_maxsite_n<n>.json` therefore
covers `n = 12, 16, 17, 18, 19, 20, 21` only.

### Figure series

`figures/rank_r_addstrong_cayley.py` re-run (adding `load_tree_dense_exact_
maxsite`/`load_tree_rank_r_points_maxsite`, no seed axis, no bars -- same
schema as the `random_regular` max-over-sites loaders): "tree $d=2$: exact,
max over sites" plots 13 points (n=4..16, every n); "rank 8: tree $d=2$,
max over sites" plots 7 points (n=12, 16 from the cross-check plus
n=17..21 from the campaign; n=22 excluded, over-cap).

## truemax.py: consistency with argmax_check.py

`truemax.py --dense 15 16` and `truemax.py --rank8 17 18 19 20 21` (both
already run, data on disk at `results/truemax.json`, 24 rows: 3 candidates
x 2 sectors x 4 route/n combos + n=15,16 dense). Candidate family per
`candidate_labels(n)`: all-zero, single-zero-at-root (`b=(1<<n)-2`),
single-zero-at-last-site (`b=1`). These names are misleading:
`(1<<n)-2` is single-zero at vertex n-1, a leaf, and `b=1` is a single-ONE label
at that leaf (`single_zero_leaf` and `single_one_leaf` in truemax.py). Re-read against `results/argmax_check.json`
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
| 16 | same   | 330.87 (exact, 3-candidate family, all-zero wins) | 289.64 | 1.14 | all-zero (weight `n`); the single-ONE-at-leaf label (the weight-(n-1) near-all-zero type) is a near-tie at 330.16|
| 16 | mixed  | 545.13 (exact, 3-candidate family, single_zero_leaf wins) | 545.13 | 1.00 | weight-1: single-zero at site 15, a leaf of depth 4 -- matches max-over-sites exactly |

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
   single fixed probe site (the leaf, vertex n-1) rather than the max-over-sites value, the ratio
   is 1.71/1.41/1.38 at n=8/10/12, decreasing -- also not growing. Either
   way, no evidence of divergence through n=16.)

3. **The "132x amplitude" at n=16 same does NOT correspond to a
   large T_reach ratio.** The actual exact T_reach ratio at n=16 same is
   **1.14x** (330.87/289.64, from this run's dense candidate propagation),
   two orders of magnitude below the Method-B amplitude-proxy figure. The
   amplitude proxy (`sum_r c_r(b)*norm_r`) and T_reach (depth to reach
   epsilon under log-scale decay) are different units and do not track
   linearly -- a large amplitude gap gets compressed by the log/threshold
   readout into a modest T_reach gap.

4. **Candidate-family coverage check (Method B independent cross-check):**
   at n=16..21, Method B's amplitude top-5 stays within {all-zero,
   weight-13-ish near-all-zero labels} for `same` and {single-zero sites}
   for `mixed` -- consistent with the 3-label candidate family
   (`truemax.py`) containing the true argmax's *type* even where it isn't
   literally one of the 3 labels at every n (the top-5 same-sector labels
   at n=16 are weight-15/13, not exactly all-zero or single-ONE at a leaf), but
   close neighbors in Hamming weight -- the candidate family is a good but
   not perfect proxy past n=14).

## Dual growth process, QSD, and the amplitude (checked in part by dual_qsd.md)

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

From dual_qsd.md: phi_0 = 1/(2^n+1) exactly (universal), so 1/phi_0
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

### Amplitude as QSD statistics (derivation checked at n=15 only)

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

### Lightcone + hole model, tested on the q sweep (lightcone_model.py)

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

### Biased-walk first passage reproduces T at eps=1e-3 with no constants

front_chain.md: on a path the Pauli-support front is exactly a birth-death walk,
up a = q^2/(q^2+1), down b = 1/(q^2+1).  Quantile at eps of the killed-walk survival
over k = 2h edges (S = e0^T exp(Gt) 1, G rows = source) vs exact T/(n-1):
q=8 union over far leaves: +0.3..3.5% at all n, both probes; q=2 leaf probe, single
far leaf: +3.9, +3.3, +0.1, -0.7, -3.3% at n=7..31; q=2 root: union +2% at n>=23;
q=3,4 in between (1-10%).  The walk's tail rate is (sqrt a - sqrt b)^2 = 1-2p =
path mu (0.2 at q=2) < tree mu (0.336): so this model's eps-slope is too steep at
q=2 below 1e-3; the true eps->0 tail is the QSD slow mode.  Two regimes:
(R2) fixed eps ~ 1e-3, n up to ~100: T = (n-1) * quantile of the walk FPP on the
tree (walk_fpp.py: proper max over leaves with the shared climb);
(R1) eps -> 0 at fixed n: T = (n-1)/mu(q) [ln(1/eps) + ln A], mu(q) = 1 - p - 2p^2
+ 2p^3 - 2.91p^4 (mu_series.md), ln A polynomial from the QSD (fewwall2).

### Weight-profile hypothesis for the same-sign slow mode: refuted

weight_profile.py part 1: fraction of E_pi[f_1^2] explained by Hamming weight
alone is 0.50 (n=7), 0.24 (n=11), falling; the linear Krawtchouk mode alone
0.43, 0.14.  So the same-sign slow mode is a wall mode too (the anatomy's
"close to weight-only" was wrong beyond n=7).  Part 2: the prop:sectorsim
transform between the sectors' slow modes is exact and site-local
(reproduces every mixed single-zero amplitude to 1e-12), but fed the linear
mode it overshoots A by x2-2.5, growing.  Consequence pursued next: the
same-sign amplitudes f_1(0), E|f_1| are QSD moments through that transform,
and those moments are dominated by few-wall hole sets — weak_qsd.py.

### Weak rows: rank-1 amplitude is O(1), the log n is a band (same_slowmode log)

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
at K=6).  mu(2) = 0.3392 from the monotone n=15,31,63 sequence.

### Band analysis (same_band.md) settles the weak rows' structure

Anticoncentration K^T(0,0)/pi(0) - 1 = sum_k lam_k^T f_k(0)^2 exactly; rank-4
reproduces T(1e-3) to 4-5 digits.  The band |gap - mu| <= 0.15 has total weight
W_band ~ 0.84 n - 5 at q=2 (7.5, 10.9, 14.2 at n = 15, 19, 23), i.e. the
amplitude's growth with n is the band's total weight, linear in n, while the
top mode alone is O(1).  Effective amplitude A_eff(anti) ~ 0.146 n + 1.35
(n = 11..31), not the 0.22 n guessed by hand.  Additive weak: rank-1 with
f_1(0) E|f_1| ~ 1.5-1.6 (mode 1 carries 68% of the L1 sum), flat in n.
Strong relative: single-mode regime (eps-slope ln10/mu per decade), amplitude
f_1(b_v)^2 = (A_1/E|f_1^mixed|)^2 ~ q^n poly, measured ln A ~ 1.05 n at n<=24.

### Root mode + leaf band: two-term model validated (rootleaf_tight.md)

eps_anti(t) = f_1(0)^2 e^{-mu t} + W_band e^{-mu_leaf t}, parameters read at
(n,q) = (23,2)/(23,4), W_band scaled by leaf count: predicts T(1e-3) to 0.05-0.12%
at n=31 (q=2) and 0.67% (q=4), errors falling with n as the band fades; K=24 mode
sum exact to <0.01%.  Band: gaps 0.39-0.46 in both sectors, count ~ leaf count,
weight per leaf 0.5-0.9 (q=2), 1.2-1.6 (q=4), drifting.  rootleaf part 3's
"root mode not localised" (0.12% of pi-mass on top-3-level labels at n=31) is a
gauge artefact: pi itself gives such labels ~1e-3 mass; localisation is a
symmetric-gauge statement (mu_anchored: 76-89% at the top level).

### Structural tests of the slow mode, all negative (fraction of E_pi f_1^2 captured)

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

### Perfect-matching template transcribed to the tree

The perfect-matching mixed row: boundary label (weight-1 Pauli) -> power of n from the Koenigs
linearizer (N^{2 alpha}, alpha = ln(1/lambda)/ln m); branching-phase pgf
conjugate to the mean map -> resonance (p_1 = lambda), E[W^{-alpha}] marginal ->
amplitude affine in depth, l1 clock shift ((alpha+1/2)/g) ln n.  Tree
analogue: branching phase = the support front (walk FPP); resonance = duality
(front arrival tail and hole survival share the gap); marginal moment = the
tilted overlap moment m_n / the MGF E[e^{mu tau}].  Scripts: branching_phase.py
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
Remaining for R2: the bath correction to the edge law (front_bath),
which should move the tail rate from 1-2p to mu and hence the eps-slope.

## Outcome of the perfect-matching template

Wins: v*(a,b) (branching-random-walk speed) is the derived n log n coefficient; leaf-probe per-doubling climb+v* = 8.53 vs exact 8.5 (q=2), 4.29 vs 4.5 (q=8). Front-with-bath tail rate 0.32-0.36 vs mu = 0.339 (q=2); width of the bath closes the gap, depth does not (front_bath2_tight.md).
Negatives: no Koenigs resonance (alpha = mu/g < beta by 2x); per-level QSD ratio route unsupported (rho_level_tight.md: k<=4 unresolved at n>=31, n=15 predicts 4.9 vs 3.8); >=3-wall share of m_n grows with n.
Still measured, not derived: mixed deep-tail exponent (~3.8 ln n), anticoncentration band amplitude 0.146n+1.35, additive-weak ln A = 0.42, strong-relative offset.
Next candidate: exact m_n at n = 23, 31 from an Aut-lumped subset chain, to pin the deep-tail exponent.

## Exact rank-1 amplitude

`spectral.py`'s rank-1 numbers (the "~3.8 ln n" ln A exponent quoted above and
in scaling_tight.md) are not reliable: it ranks its 60-step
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

Runs over the 600 s cap: n=24 root Lanczos has an Arnoldi clock bug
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

## What m_n is

mn_anatomy_tight.md: m_n = E_{Q̂⊗Q̂}[q^{-2|S∩T|}] exactly (complement identity), and 63-69% of it comes from S inside one root subtree (+root), T inside the other. So m_n ≈ c·p_n², p_n = Q̂(S⊆L) = 0.0756, 0.01366, 0.001794 (n=7,15,31), c = 15.1, 14.2, 12.8. −2Δln p_n = 3.42, 4.06 vs exact Δln(1/m_n) = 3.49, 4.16.
Candidate (NOT established): p_n ~ exp(−mu·τ_fill) with τ_fill ≈ v*·h, giving Δln(1/m_n) → 2·mu·v* = 4.37 (q=2), 4.38 (q=3), 4.50 (q=4) per doubling; observed 3.49→4.16 (q=2), 4.56→~4.1 (q=3, second value uncertain), 5.02 (q=4, first step). mu·v* is nearly q-independent (2.19-2.25). Obstacle: the path-walk MGF phi(s) diverges at s = (√a−√b)² = 0.2 < mu = 0.339, so E[e^{mu τ}] is not given by the bare walk; needs the bath-dressed front (front_bath2) whose tail rate ≈ mu, i.e. the moment is critical, which would produce slowly-converging increments.

## p_n vs mu·v*

pn_q_tight.md: −Δln p_n per doubling = 1.71, 2.03 (q=2); 2.24, 2.22 (q=3, n=31 from root-probe branch only); 2.48 (q=4, one step) against mu·v* = 2.187, 2.188, 2.248. c_n = m_n/p_n² drifts slowly (15.1→12.8, 18.3→16.7, 22.0→20.6). The q=3 n=31 root/leaf 29% disagreement is a genuinely near-degenerate top eigenspace in the root lumping (each Lanczos run lands on a different member), not round-off; likely the L/R-swap symmetric/antisymmetric pair — to be checked. q=4 n=31 unreliable, excluded.
fill_moment_tight.md: exact last-exit identity p_n = Q_Bc·U·(λ1−T)^{-1}·1 verified to 1e-13, but the resolvent factor (the E[e^{mu τ_exit}] object from a confined start) is flat ≈2 in n; the n-scaling sits in the QSD weight at the confinement boundary, so the mechanism is "cost of getting confined", not "time to escape". Fleming–Viot MC for p_n works at n=15, collapses at n=31; no n=63 point.

## Conjecture: ln A1 = mu × (cutoff time)

Reading A1 as a delay: t_delay := ln A1/mu_n (ring units). q=2 root: 2.6, 8.2, 14.9 (n=7,15,31), increments 5.6, 6.7 vs v* = 6.0 (r=3) .. 6.45 (r=inf). Deepest leaf: 5.0, 13.3, 23.0, increments 8.3, 9.7 vs climb+v* = 8.53. So the picture is cutoff-then-exponential: eps(t) ≈ 1 until the support has covered the tree (t_cut = the R2 walk/branching first-passage time, already derived), then eps ≈ C·exp(−mu (t − t_cut)). Then R1 and R2 are one formula: T = t_cut(n,v;q) + [ln(1/eps) + ln C]/mu, ln C = O(1), and ln(1/m_n) growing by ~2 mu v* per doubling, p_n ~ exp(−mu v* h), Q̂(root∈H) ~ exp(−mu v* h) are all the same statement.
Refinement expected: the right per-level cost is the exponential moment [ln 2 + ln φ(mu)] ≥ mu·v* (mu = 0.339 > s* = 0.185, so the first-moment bound is the relevant branch), with φ the per-level crossing-time MGF of the dressed front whose tail rates are the wall gaps of non-root edges (the 0.39–0.46 band in same_band.md), NOT the bare path walk (tail rate 0.2 < mu, MGF divergent). This would explain observed increments slightly above mu·v* (q=3 leaf: 3.68, 3.80 vs mu(climb+v*) = 3.16).
Near-degenerate top eigenspace at n=31 = walls at the two root edges (sym/antisym under L/R swap), presumably.
Proposed test: t_delay(v,n,q) against the time exact eps(t) leaves 1, all probe depths.

## Cutoff test outcome

cutoff_test_tight.md. Confirmed (33 exact curves): eps(t) = plateau then single exponential at rate mu_n, within e^{0.1..0.3} of A1·λ^t from eps≈0.1 down. On complete trees root/leaf the offset drifts ~0.7 ring units per doubling (≈0.24 in ln A per doubling), consistent in sign/size with "exponential moment > typical time". Refuted: one universal C — incomplete trees / interior probes spread by 6e4 (probably near-degenerate wall modes with cancelling amplitudes; untested). Model-only formula t_0.5^modelB + ln(0.5/eps)/mu: mean err 6.1% at eps=1e-3, worse than plain Model B quantile (3.4%); t_delay − t_0.5^model drifts from <0 (n=7) to +3..+7 (n=31 leaf). So the structure is right but Model B's cutoff time is not accurate enough to carry the tail; next: per-level exponential-moment cost ln 2 + ln φ(mu) with φ from dressed wall-crossing times.

## Stage model

stage_model_tight.md. Sequential-stage model (tau_k = X_k + max of two copies; A1(root) = E[exp(mu·max)]) with stage rates = consecutive gaps of the fully symmetric sector reproduces exact ln A1(root) to 4–11% (q=2,3,4; n=7,15; n=31 q=2 ≈5.1 vs 5.04 by hand). The labelling of those gaps as "child-swap-antisymmetric wall modes at depth d" was wrong: the mu mode is +1 under every swap; the true antisymmetric gaps are ~2x larger and fail. But note 2nd symmetric gap ≈ root-swap-antisymmetric gap at n=15 (0.435/0.426, 0.652/0.651, 0.773/0.773 for q=2,3,4): a sym/antisym pair, presumably the wall one level below the root. Leaf-probe climb construction rejected (cannot reach n=7 value at any rate). Predicted asymptotic per-doubling increment 2.50/2.56/2.73 (q=2,3,4) vs mu·v* 2.19/2.19/2.25; observed 1.87→2.31 (q=2), 2.28, 2.13 (q=3). Status: R1 coefficient s(q) bracketed in [mu·v*, stage-model], not derived; stage rates are read from the exact spectrum, not from a,b.

# Earlier README text (archived)

# Incomplete d-ary trees

**Status:** ensemble, tests, registry cell done. EXACT `additive_strong`
max-over-sites data on disk at `n = 4..31` (every `n`, both sectors), from
`shape_lumped.py`'s orbit route -- superseding the `n <= 16` dense ceiling and
the rank-8 numbers at `n = 17..21`, which it measures to be 0.7-8.4% LOW in the
mixed sector. No asymptotic derivation yet -- `theory.tex`'s result table is
empty -- but the data now supports `T ~ n log n` (see "Scaling" below).

## Definition

Fix a branching factor `d` (default `d = 2`, binary). The **incomplete
`d`-ary tree** on `n` nodes is built by BFS fill, ported from the user's
`graph_convergence.py` (`incomplete_tree(N, d)`):

1. root `0`; a queue of parents, starting with just the root;
2. pop the next parent, give it `min(d, remaining)` children, numbered
   consecutively from the next unused id (`remaining = n - next_id`, so the
   last parent touched may get fewer than `d` children if `n` runs out
   first);
3. push each new child onto the queue so it can later receive its own
   children -- but only while nodes remain to be handed out; once every id
   `0..n-1` has been assigned, no further parent is popped even if the queue
   is nonempty.

Returns the edge list `[(parent, child)]`. Every `n >= 2` is a valid,
constructible instance -- there is no parity or power-of-two restriction, the
first respect in which this family differs from `prism` (even `n` only) and
`hypercube` (powers of two only).

`LAYER_RULE = edge_averaged`: one edge drawn uniformly from the `n-1` edges
per layer, one Haar two-site gate -- same layer rule as every other
`graphs/*` cell.

## Motivation: why this family, on top of what `graphs/` already has

A lightcone argument says the circuit depth needed for `additive_strong`
convergence must be at least enough for information to reach every pair of
sites -- at least the graph's diameter, in `edge_averaged`'s own units (one
random edge per layer). That makes "how small can the lightcone-forcing
depth be while the graph still has an exponentially large lightcone at fixed
depth" a live question, and this family sits at one extreme of it:

- **bounded degree**: max degree `<= d+1 = 3` for the default binary tree,
  a constant that does not grow with `n` -- unlike `star` (degree `n-1`) or
  `complete` (degree `n-1`);
- **small-world diameter**: `~ 2*log2(n)` -- logarithmic in size, unlike
  `path`/`cycle`'s linear diameter, so the lightcone genuinely does reach
  exponentially many sites within a depth that stays small;
- **a point at every `n`**: unlike `prism` (even `n` only) or `hypercube`
  (powers of two only), there is no gap in the constructible range;
- **deterministic**: one specific graph at each `n`, no instance averaging --
  unlike `random_regular`'s seeded rejection-sampled draws.

Where `random_regular` gets bounded degree and small-world diameter by
*random* construction, this family gets both from a single deterministic,
maximally regular combinatorial rule: as local as a graph can be (bounded
degree) while still growing its lightcone exponentially with depth.

## Non-vertex-transitivity: root, internal, leaf sites differ

Unlike `path`/`cycle`/`complete`/`star`/`prism`/`hypercube`/`cayley` (each
vertex-transitive, or close to it), a tree's sites are structurally
different by role: the root has no parent, an internal (non-root, non-leaf)
node has both a parent and up to `d` children, a leaf has a parent and no
children. So which site an `additive_strong` query probe sits on matters
here exactly as it does for `random_regular` -- `exact_addstrong.py`'s
per-site sweep records the site's role (root / internal / leaf) and depth
alongside every `T_reach` (before the 2026-11-08 F-tree-3 fix those annotations named the reversed vertex `n-1-k`; the stored JSONs are regenerated). `argmax_check.py` (Method A, `n = 8, 10, 12`,
both sectors) checked whether the argmax label over the FULL `2^n` label
set is even a single-zero label before trusting a single-zero max-over-sites
sweep as the reporting convention. Verdict: **sector-dependent**. In the
MIXED sector the true argmax over all labels IS a single-zero (weight-1)
label at every `n` checked, including `n=13,14,16` where the scan could
only be pushed to a candidate-family check rather than a full `2^n` sweep
(ratio true/probe 1.00-1.03x at the exhaustive `n=8,10,12`) -- the
max-over-sites route reports this sector correctly. In the SAME sector the
true argmax is NOT single-zero: it is a near-all-zero label, but its exact
weight is not a fixed `n-1` -- at `n=10,12` the argmax is weight `n-1`
(exactly one site left at bit=1/identity), but at `n=8` it is weight `n-2`
(zeros at sites `[0,1,2,3,4,5]`, i.e. **two** sites, 6 and 7, remain
identity), running **1.15-1.38x** larger than the max-over-single-zero-sites
value (`n=8`: 154 vs 133.5, 1.15x; `n=10`: 193 vs 171.9, 1.12x; `n=12`: 249
vs 204.7, 1.22x) and by `n=15,16` the true argmax (checked over a
three-label candidate family: all-zero, single-zero-at-root,
single-zero-at-last-site, since a full `2^n` sweep is no longer affordable; see `auditor_suggestions.md` F-tree-3: those names are historical -- the 'root' label is a leaf and the 'last-site' label is single-ONE)
is the all-zero label itself, still above the max-over-single-zero-sites
value (`n=16`: 330.9 vs 289.6, 1.14x) -- so the same-sector max-over-single-
zero-sites numbers on disk are a LOWER BOUND on the true same-sector
`additive_strong`, not the true max, at every checked `n`. See
`working_notes.md` for the full numbers and the `n=13,14` caveat (those two
runs did not finish an exhaustive scan and their "true max" is a
best-so-far over a small fraction of labels, not a certified maximum).

## The shape-lumped exact route (`shape_lumped.py`)

`exact_addstrong.py` propagates a deviation row over the full `2^n` label
space, which stops at `n = 16` inside the run cap; `rank8_maxsite.py` trades
exactness for reach and gets to `n = 21`. `shape_lumped.py` is EXACT and
reaches `n = 31` (and, in float32, `n = 32`).

WHY IT IS EXACT. The reported query label is `b_v` = all ones with site `v`
cleared. `b_v` is fixed by `Stab(v) <= Aut(tree)`, and the label chain commutes
with `Aut(tree)`, so a row that starts constant on `Stab(v)`-orbits stays
constant on them forever: propagating on the orbit space loses nothing. This
is NOT the full-`Aut` lumping of a symmetric state -- that carries only
trivial-irrep modes, so a single-zero row, which is not `Aut`-invariant, can be
treated there at rank 1 only.

WHY IT FACTORISES. Writing the root-to-`v` path (the SPINE) as
`v_0 = root, ..., v_d = v`,

    Stab(v) = prod_i Aut(subtree hanging off v_i)  x  Aut(subtree rooted at v)

is a DIRECT product acting on disjoint vertex sets, so its orbits on `{0,1}^n`
are exactly products of the factors' orbits and the orbit space is a TENSOR
PRODUCT: the spine bits, the "shape space" of each hanging subtree, and the
shape space of the subtree at `v`. Every tree edge touches at most two of those
factors, so one layer is a handful of small matrix applications rather than a
`2^n` matvec.

SIZES. For the complete binary tree of height `h` the shape count obeys
`A(0) = 2`, `A(h) = A(h-1)(A(h-1)+1)` -> `2, 6, 42, 1806, 3263442`. At `n = 31`
the marked-site state spaces run 3.3M (root) to 29.1M (deepest leaf) against
`2^31 = 2.1e9`. The ceiling is around `n = 35`: BFS-fill asymmetry inflates the
orbit count fast (largest state space 65M at `n = 30`, 29M at `n = 31` because
that tree is COMPLETE, then 260M at `n = 32`, 780M at `n = 34`), and the next
complete tree, `n = 63`, would need `~1e13` orbits.

QUERY FAMILIES. `--query single_zero` (this family's reported max-over-sites
probe), `single_one` and `all_zero`. The last two are exactly the labels
`truemax.py` identified as the SAME sector's argmax over all `2^n` labels, so
the route gives the same-sector true max over that candidate family EXACTLY at
every `n` it reaches, where before it was rank-8 above `n = 16`.

BIT CONVENTION. Bit `v` of a label integer is graph VERTEX `v`, and per-site
results name real vertices. See `auditor_suggestions.md` F-tree-3 for why that
distinction matters here.

VALIDATION. `tests/test_tree_shape_lumped.py`: agreement with an independent
dense `2^n` propagation to 1e-9 (`n = 6, 8, 10`, both sectors, every site, all
three query families); agreement with `results/exact_addstrong_maxsite.json` to
1e-8 at `n = 12, 14, 16`; structural checks on the orbit masses. Separately
cross-checked against `shared/orbits.py`'s brute-force `Stab(b)`-orbit
enumeration -- orbit counts AND the full multiset of orbit sizes match at every
vertex for `n = 8, 10, 12, 14`. float32 runs (used only above `n = 31`) were
calibrated against float64 at `n = 24` with `T ~ 1100`: 4.2e-5 relative.

Two `n = 32` sites are LOG-RECOVERED rather than read out in-process: those runs
passed their `1e-3` crossing and then tripped a float32 mass-conservation guard
that had been scaled against `eps(T)` instead of `eps(0)`, so the guard's ratio
grew as `eps` decayed even though the absolute roundoff did not.  The crossing
is read back off the run log's `(T, eps)` samples by `recover.py`, whose
log-interpolation was calibrated two ways: against 80 finished runs (worst
6.8e-5 relative for the <=50-layer brackets these have, degrading to 9e-3 for
>100-layer brackets), and directly at `n = 32` site 16, which finished after
its own recovery had been computed -- recovered 1295.6116 against 1295.6391
read out in-process, 2.1e-5.  The guard is now scaled against `eps(0)`.  The
`n = 32` MAXIMUM is a completed run, not a recovery.


## Scaling: the exact curve, and what it says

`T_reach(eps = 1e-3)`, EXACT (`shape_lumped.py`, float64 unless marked),
max over the `n` single-zero sites. `additive_strong` is the max over
SECTORS, so the mixed column IS the reported curve -- mixed dominates at every
`n`, by a ratio growing 1.32 (`n = 4`) -> 1.88 (16) -> 2.14 (31).

| n | mixed T | mixed T/n | argmax site (role, depth) | same T | same T/n | same all-zero |
|---|---|---|---|---|---|---|
| 4 | 52.509 | 13.127 | 3 (leaf, 2) | 39.906 | 9.976 | 40.946 |
| 5 | 73.864 | 14.773 | 2 (leaf, 1) | 65.037 | 13.007 | 58.796 |
| 6 | 119.721 | 19.953 | 5 (leaf, 2) | 85.007 | 14.168 | 94.159 |
| 7 | 147.622 | 21.089 | 3 (leaf, 2) | 120.662 | 17.237 | 117.725 |
| 8 | 196.675 | 24.584 | 7 (leaf, 3) | 133.487 | 16.686 | 147.003 |
| 9 | 228.372 | 25.375 | 5 (leaf, 2) | 167.550 | 18.617 | 170.845 |
| 10 | 265.024 | 26.502 | 5 (leaf, 2) | 171.857 | 17.186 | 190.117 |
| 11 | 298.197 | 27.109 | 5 (leaf, 2) | 201.617 | 18.329 | 209.441 |
| 12 | 363.168 | 30.264 | 11 (leaf, 3) | 204.746 | 17.062 | 242.815 |
| 13 | 400.432 | 30.802 | 11 (leaf, 3) | 249.663 | 19.205 | 268.224 |
| 14 | 434.427 | 31.030 | 11 (leaf, 3) | 243.609 | 17.401 | 287.328 |
| 15 | 468.405 | 31.227 | 7 (leaf, 3) | 279.584 | 18.639 | 307.174 |
| 16 | 545.132 | 34.071 | 15 (leaf, 4) | 289.637 | 18.102 | 330.866 |
| 17 | 586.367 | 34.492 | 15 (leaf, 4) | 318.987 | 18.764 | 353.264 |
| 18 | 624.073 | 34.671 | 15 (leaf, 4) | 331.152 | 18.397 | 374.132 |
| 19 | 664.043 | 34.950 | 11 (leaf, 3) | 355.615 | 18.717 | 395.392 |
| 20 | 711.375 | 35.569 | 11 (leaf, 3) | 370.922 | 18.546 | 416.359 |
| 21 | 754.992 | 35.952 | 11 (leaf, 3) | 395.026 | 18.811 | 437.489 |
| 22 | 798.960 | 36.316 | 11 (leaf, 3) | 412.309 | 18.741 | 457.961 |
| 23 | 842.101 | 36.613 | 11 (leaf, 3) | 433.472 | 18.847 | 479.038 |
| 24 | 944.316 | 39.347 | 23 (leaf, 4) | 437.126 | 18.214 | 503.770 |
| 25 | 992.264 | 39.691 | 23 (leaf, 4) | 472.338 | 18.894 | 526.210 |
| 26 | 1034.976 | 39.807 | 23 (leaf, 4) | 479.714 | 18.451 | 545.773 |
| 27 | 1077.175 | 39.895 | 23 (leaf, 4) | 506.066 | 18.743 | 566.245 |
| 28 | 1119.326 | 39.976 | 23 (leaf, 4) | 519.128 | 18.540 | 586.979 |
| 29 | 1161.543 | 40.053 | 23 (leaf, 4) | 545.430 | 18.808 | 607.790 |
| 30 | 1203.661 | 40.122 | 23 (leaf, 4) | 560.979 | 18.699 | 626.929 |
| 31 | 1245.723 | 40.185 | 15 (leaf, 4) | 582.269 | 18.783 | 647.183 |
| 32 | 1371.293 f32, root+leaf orbits | 42.853 | 31 (leaf, 5) | 600.053 (root orbit) | 18.752 | 671.729 |
| 33 | 1424.154 f32, root+leaf orbits | 43.156 | 31 (leaf, 5) | 625.469 (root orbit) | 18.954 | 694.387 |

THE ARGMAX SITE IS ALWAYS A LEAF, at every one of the 27 `n` where the sweep
is complete -- and specifically the most ISOLATED deep leaf: a lone child (an
orbit of size 1) whenever the BFS fill leaves one, which is what produces the
sawtooth. Two examples: at `n = 24` node 11 acquires a single child, node 23,
and `T/n` jumps 36.61 -> 39.35; at `n = 32` node 15 acquires a single child,
node 31, the first depth-5 vertex, and `T/n` jumps 40.19 -> 42.85.

MIXED SECTOR: `T ~ n log n`, and the log lives in the BAND STRUCTURE. Inside
one BFS depth band `T` is very nearly LINEAR in `n` -- fitting `n = 24..31`
gives `T = 42.765 n - 78.57` with a maximum residual of 3.5 layers (0.32%).
The per-band slope grows band to band: 33.12 (`h = 2`), 40.52 (`h = 3`),
48.98 (`h = 4`). Taking the band-END `T/n` values,

    T/n = 8.898 log2(n) - 3.773        max residual 0.239 over n = 7, 15, 31

so `T ~ c n log n` with the log coming from the accumulated band jumps, NOT
from curvature within a band. Extrapolated: `T/n(63) = 49.4`,
`T/n(127) = 58.4`. THREE band-end points, so this is a shape claim, not a
fitted constant to quote.

SPECTRAL EXPLANATION (2026-09-06, `spectral.py`, `scaling_tight.md`; rigorous
bracket added 2026-11-02: `theory.tex` after `eq:treeA`, `0.31541 <= (n-1)(1-lambda_1)`
at `q=2` on complete trees, `n = 127..4095`, from the isoperimetric chain). The
one-layer transfer's gap is `0.335/(n-1)` in both sectors, constant in
gate-per-edge units from `n = 7` to `24`, and four eigenmodes reproduce the
exact mixed `T_reach` to five digits (rank 1 alone is within 3-7% except at
`n = 15` leaf). The `log n` therefore sits in the slow mode's AMPLITUDE,
`ln A ~ 1.8-2.1 per doubling of n + 0.5-0.9 per level of probe depth`, with
per-level increments that shrink slightly with `n` -- so `T ~ n log n`, not
`n log^2 n`. See `scaling_tight.md`.

SAME SECTOR: linear, not `n log n`. `T/n` sits in 18.1-18.9 for every
`n >= 16` with no drift, and the per-band slope has stopped growing -- 26.22
(`h = 2`), 19.52 (`h = 3`), 19.10 (`h = 4`) -- against the mixed sector's
33 -> 40.5 -> 49. Fitting the last band gives `T = 19.10 n - 10.30`. So the
two sectors are in DIFFERENT growth classes, which the old data (exact to 16,
rank-8 to 21) could not resolve, and it is why the mixed/same ratio keeps
growing. Two band transitions is thin evidence; it is a lead, not a result.

SAME-SECTOR TRUE MAX, now exact. `truemax.py` found the same sector's argmax
over all `2^n` labels to be the ALL-ZERO label from `n = 15` up, making the
max-over-single-zero-sites number a lower bound. That is now confirmed exactly
at every `n = 16..31`: all-zero beats max-over-single-zero-sites by a factor
1.105-1.152 (mean 1.115, no trend), and beats the best single-ONE label at
every `n`. The mixed sector is the other way round -- max-over-single-zero
dominates all-zero by ~2.8x -- consistent with the exhaustive `argmax_check`
verdict that the mixed argmax IS a single-zero label.

RANK-8 WAS LOW. Against these exact values the rank-8 numbers on disk
(`n = 17..21`, mixed) are 0.7-8.4% LOW, non-monotonically (worst at
`n = 19`), and rank-8's mixed all-zero values are 9.0-12.6% low. Same-sector
rank-8 is essentially exact (within 0.0007%). So the truncation error is
sector-dependent, and the previously plotted mixed-sector curve above
`n = 16` was an undercount.


## Status

- Ensemble, tests, registry cell: done (`ensemble.py`,
  `tests/test_tree_ensemble.py`, `shared/registry.py` cell
  `('tree', 'edge_averaged')`).
- Exact `additive_strong` max-over-single-zero-sites: `n = 4..31` (every
  `n`), both sectors, EVERY site orbit, on disk
  (`results/shape_lumped_merged.json`, from `shape_lumped.py`; the older
  `dense_2n_maxsite` route's `n = 4..16` is at
  `results/exact_addstrong_maxsite.json` and the two agree to the last digit
  wherever both exist). Results are not committed -- `file_cache`, see repo
  convention.
- Same-sector TRUE max over the `truemax.py` candidate family (all-zero,
  every single-one, every single-zero): exact at `n = 4..31`, both sectors,
  in the same file. The all-zero label wins the same sector at every
  `n >= 16`, by 1.105-1.152x over max-over-single-zero-sites.
- `n = 32`: float32, restricted to the root and leaf site orbits (the argmax
  is a leaf at all 27 complete `n`), so its max is a certified lower bound
  and almost certainly the max: all six root/leaf orbits are done and the winner
  is site 31, the LONE DEPTH-5 LEAF, at `T = 1371.29` -- 4% clear of the best
  depth-4 leaf and 29% clear of the root.
- Argmax check (`argmax_check.py` Method A): exhaustive `2^n` sweep at
  `n = 4..12`, both sectors, done; `n = 13, 14` only partial (scan timed
  out at 25-46% of labels, so their "true max" is best-so-far, not
  certified). Verdict: mixed-sector argmax IS single-zero (max-over-sites
  is correct there); same-sector argmax is a near-all-zero label, NOT
  single-zero (weight `n-1` at `n=10,12`, weight `n-2` at `n=8`) -- the
  same-sector max-over-sites numbers below are a lower bound, 1.1-1.4x
  under the true same-sector max at `n=8,10,12`.
- True-max-over-all-labels, extended past the exhaustive-sweep range
  (`truemax.py`, candidate family {all-zero, single-zero-at-root,
  single-zero-at-last-site} -- historical names, F-tree-3: really single-zero at leaf n-1 and single-ONE at leaf n-1): exact at `n=15,16`, rank-8 at `n=17..21`, on
  disk (`results/truemax.json`). Confirms the mixed-sector argmax stays
  single-zero and the same-sector argmax stays all-zero (or
  near-all-zero) through `n=16`. See "Non-vertex-transitivity" above and
  `working_notes.md`.
- Rank-8 site-selected (`rank8_maxsite.py`): `n = 17..22` (every `n` unless
  recorded over-cap), on disk (`results/rank8_maxsite_n<n>.json`).
  SUPERSEDED by the exact route, and measured against it: 0.7-8.4% low in
  the mixed sector, essentially exact in the same sector. Kept for the
  cross-check, not for the curve.
- Cross-check, rank-8 vs exact: `n = 12, 16` (old), and `n = 17..21` against
  the exact route (see "Rank-8 was low" above).
- Full result table (2026-09-10): `theory.tex` carries all eight rows in the
  house format with figures in `figures/`. Weak rows read the same-sign
  all-zero chain (Aut-lumped, exact to n = 31): additive = measurable weak is
  rank-1 with an O(1) amplitude (linear in n); anticoncentration = relative
  weak from n = 16 with a band amplitude growing ~0.15 n (same_band.md);
  strong relative is single-mode with amplitude ~ q^n poly (n ln q exponent
  derived, offset measured). mu(2) = 0.3392. Constants in `reference/*.json`
  (emitted by `reference_emit.py`); depths per notion in `notions.md`.
- PATTERN run (2026-09-06): done, steps 13-25, `pattern_run.py` ->
  `results/pattern_series.json` (full record) and `pattern_report_tight.md`.
  `theory.tex` result table filled: mixed `T = (n-1)/mu [ln(1/eps) + a log2 n
  + c]`, `mu = 0.336` (measured, no closed form), `a = 2.65`, `c = -6.06`
  (3-point fit on complete trees, residual <= 0.4%; all-n fit +-4% from the
  sawtooth), CONDITIONAL on `mu` having a limit and `ln A` linear in depth.
  Rank needed to reproduce exact `T` at 1e-3: 1-6 modes; the rank-1 handover
  depth exceeds `T_reach(1e-3)`, so the rank-1 form is the `eps -> 0`
  asymptote and the local 1e-3..1e-4 rate (0.309) is below the gap (0.336).
  Open: derivation of `mu`, `a`, `c`; same-sector all-zero amplitude may drift
  slowly with `n`.
- F-tree-3 (`auditor_suggestions.md`), RESOLVED 2026-11-08: `exact_addstrong.py`
  and `rank8_maxsite.py` now attribute role/depth to vertex `n-1-site` and
  record `*_vertex`; stored JSONs relabelled. Corrected: over single-zero
  labels the mixed-sector argmax is always a leaf and the same-sector argmax
  the root (`n >= 5`). Values were never affected.

## File index

- `ensemble.py` -- BFS-fill tree construction, `edges`/`layers`/
  `instance_info`/`routes`.
- `exact_addstrong.py` -- exact `additive_strong` driver, max over
  single-zero sites, writes `results/exact_addstrong_maxsite.json`.
- `rank8_maxsite.py` -- rank-8 route with eigenvector-readout site
  selection among the single-zero labels, writes
  `results/rank8_maxsite_n<n>.json`.
- `truemax.py` -- true max over ALL `2^n` labels (both sectors), extending
  the exhaustive Method-A argmax check past `n=12` via a 3-label candidate
  family (all-zero, single-zero-at-root, single-zero-at-last-site -- historical names; really single-zero at leaf `n-1` and single-ONE at leaf `n-1`, F-tree-3), exact
  at `n=15,16` and rank-8 at `n=17..21`; writes `results/truemax.json`.
- `spectral.py` -- top eigenvalues (ARPACK) and Arnoldi mode amplitudes of the
  exact shape-lumped layer; rank-`k` `T_reach` predictions vs exact; writes
  `results/spectral/spectral_n<n>_<sector>_site<v>.json`.
- `mn_exact.py` -- exact `m_n`/`theta`/`Qhat`/`A1` on the binary (`q=2`)
  tree: Route A (full enumeration, `dual_qsd`/`qsd_markov`) and Route B
  (`--stage lanczos`, Stab(v)-lumped two-pass Lanczos); writes
  `results/mn_exact/*.json`.
- `mn_exact_tight.md` -- the exact `m_n`/`A1` table across `n`, root and
  leaf, complete and incomplete trees.
- `amp_reconcile_tight.md` -- why `mn_exact.py`'s rank-1 amplitude is right
  and `spectral.py`'s is not (unconverged Ritz vectors near the clustered
  top of the spectrum); the corrected `ln A1` table.
- `mn_arity.py` -- extends `mn_exact.py` along branching arity `d` and local
  dimension `q`; writes `results/mn_arity/*.json`.
- `mn_arity_tight.md` -- the arity/dimension sweep, its two bug fixes
  (`shape_lumped.py`'s `<=2`-children hard-wiring; `phi0`'s general form),
  and the q=3 amplitude sequence.
- `scaling_tight.md` -- the `T ~ n log n` argument in one page.
- `heuristic_tight.md` -- the q-dependent heuristic formula in plain language
  (two regimes: walk first passage at eps ~ 1e-3; spectral tail with mu(q)
  series and QSD amplitude as eps -> 0). Supporting files: `front_chain.py`
  (front on a path = biased walk, exact), `walk_fpp.py` (tree first-passage
  quantiles vs exact), `mu_series*.py` (series of mu in p = q/(q^2+1)),
  `dual_qsd.py`, `eigfn_anatomy.py`, `fewwall*.py` (dual QSD and its few-wall
  truncation), `q_sweep.py` (exact data at q = 3, 4, 8), `lightcone_model.py`,
  `front_mc.py` (Monte Carlo of the front).
- `pattern_run.py` -- PATTERN 13-17, 22-25 sweep over `n`, both sectors, both
  query families; writes `results/pattern_series.json` and the cached mode
  decompositions in `results/pattern_spectral/`.
- `pattern_report_tight.md` -- the PATTERN deliverable (formula, rank, cluster
  condition number, handover depth, ablation, box, what each constant absorbs).
- `shape_lumped.py` -- the EXACT orbit route described above; reaches
  `n = 31` (float64) / `n = 32` (float32).
- `run_shape.py` -- its driver: one job per `(n, sector, query)`, one
  propagation per SITE ORBIT (`T_reach` depends only on the site's
  `Aut(tree)`-orbit, so the max over all `n` sites is the max over
  representatives), writing after every site so a killed job keeps its work.
- `theory.tex` -- result statement (currently: definition and status only,
  no derivation).
- `theory_working_notes.tex` -- family-specific theory scratch (nothing yet).
- `working_notes.md` -- long, append-only run log.
- `optimizations.md` -- current-state speed summary.
- `auditor_suggestions.md` -- correctness-auditor findings and their
  disposition (nothing yet).
- `results/` -- generated data, not committed (`file_cache`, per repo
  convention).

## Aliases elsewhere

`d`-ary tree, complete/incomplete `d`-ary tree, binary tree (`d=2`), BFS
tree, breadth-first-filled tree. "Incomplete" here means only the last level
may be partially filled -- levels above the last are always fully populated
by construction, same sense as a binary heap's array layout.
