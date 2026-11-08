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
