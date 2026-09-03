# Incomplete d-ary trees

**Status:** ensemble, tests, registry cell done. Exact `additive_strong`
max-over-sites data on disk at `n = 4..16` (every `n`, both sectors). Rank-8
site-selected data on disk at `n = 17..22` (every `n`, unless recorded
over-cap). No asymptotic derivation yet -- `theory.tex`'s result table is
empty.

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
alongside every `T_reach`. `argmax_check.py` (Method A, `n = 8, 10, 12`,
both sectors) checked whether the argmax label over the FULL `2^n` label
set is even a single-zero label before trusting a single-zero max-over-sites
sweep as the reporting convention. Verdict: **sector-dependent**. In the
MIXED sector the true argmax over all labels IS a single-zero (weight-1)
label at every `n` checked (ratio true/probe 1.00-1.03x) -- the
max-over-sites route reports this sector correctly. In the SAME sector the
true argmax is NOT single-zero: it is a near-all-zero label (weight `n-1`,
every site projected to `0` except one) at every `n` checked, running
**1.38-1.71x** larger than the fixed single-zero probe (`n=8`: 1.71x;
`n=10`: 1.41x; `n=12`: 1.38x) -- so the same-sector max-over-single-zero-
sites numbers on disk are a LOWER BOUND on the true same-sector
`additive_strong`, not the true max. See `working_notes.md` for the full
numbers.

## Status

- Ensemble, tests, registry cell: done (`ensemble.py`,
  `tests/test_tree_ensemble.py`, `shared/registry.py` cell
  `('tree', 'edge_averaged')`).
- Exact `additive_strong` max-over-single-zero-sites
  (`dense_2n_maxsite` route): `n = 4..16` (every `n`), both sectors, on disk
  (`results/exact_addstrong_maxsite.json`, not committed -- results are
  `file_cache`, see repo convention).
- Argmax check (`argmax_check.py` Method A): `n = 8, 10, 12`, both sectors,
  done. Verdict: mixed-sector argmax IS single-zero (max-over-sites is
  correct there); same-sector argmax is a near-all-zero (weight `n-1`)
  label, NOT single-zero -- the same-sector max-over-sites numbers below
  are a lower bound, 1.4-1.7x under the true same-sector max at
  `n=8,10,12`. See "Non-vertex-transitivity" above and `working_notes.md`.
- Rank-8 site-selected (`rank8_maxsite.py`): `n = 17..22` (every `n` unless
  recorded over-cap), on disk (`results/rank8_maxsite_n<n>.json`).
- Cross-check, rank-8 vs exact: `n = 12, 16`, on disk.
- Asymptotic derivation: not started. `theory.tex`'s result table is empty.

## File index

- `ensemble.py` -- BFS-fill tree construction, `edges`/`layers`/
  `instance_info`/`routes`.
- `exact_addstrong.py` -- exact `additive_strong` driver, max over
  single-zero sites, writes `results/exact_addstrong_maxsite.json`.
- `rank8_maxsite.py` -- rank-8 route with eigenvector-readout site
  selection among the single-zero labels, writes
  `results/rank8_maxsite_n<n>.json`.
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
