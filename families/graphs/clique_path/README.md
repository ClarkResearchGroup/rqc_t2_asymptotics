# Row of cliques (`graphs/clique_path`)

**Status:** ensemble + `S_k^m`-lumped exact route (`lumped.py`, direct tensor
contraction on the orbit coordinate) + dense reference (`exact_addstrong.py`)
+ tests. `additive_strong` `T_reach(1e-3)` recorded for every instance in
`routes()` -- see `working_notes.md` for the table.
`shared.registry.load(('clique_path', 'edge_averaged'))` resolves: the cell
is in `GRID` and `ACTIVE`. Spectral gap: exact on the occupancy chain, min-cut
bounds and a `k -> infinity` form, `theory.tex` `sec:cpgap` (2026-11-02). `m = 2` is
`K_{2k}`, so the rows `(2,k)` are `graphs/complete`.

## Definition

Fix `m >= 2` cliques of size `k >= 2` (`n = m*k` qubits). Clique `c` owns
sites `c*k .. c*k+k-1`; consecutive cliques `c`, `c+1` are joined by a
complete bipartite graph. Edges: `m` cliques each complete on `k` sites
(`C(k,2)` each) plus `m-1` bipartite blocks (`k^2` each), total
`m*C(k,2) + (m-1)*k^2`. Degree `2k-1` at the two end cliques, `3k-1` in the
interior. This is the blow-up of the path `P_m` by the clique `K_k`.

`LAYER_RULE = edge_averaged`: one edge drawn uniformly per layer, one Haar
two-site gate, same rule as `complete`/`star`/`path`/`cycle`/`prism`/`lps`/
`hypercube`/`cayley`/`random_regular`/`tree`.

## Why this family

`families/README.md`'s degree x locality 2x2 had three corners filled before
this one: `complete`/`star` (high degree, not local), `path`/`cycle` (low
degree, local), `hypercube`/`lps`/`random_regular` (high degree, not
geometrically local). This is the fourth: **high degree, geometrically
local** -- a 1D chain of `m` mean-field blocks of size `k`. `k -> infinity`
at fixed `m` gives a chain of complete graphs; `m -> infinity` at fixed `k`
gives a path of mean-field patches. It is the high-degree, shallow-lightcone
foil to the low-degree, deep-lightcone question `graphs/tree` studies.

## `n` vs `(m, k)`

Every function takes `n` (project convention), resolving `(m, k)` via
`ensemble.resolve(n, m=None, k=None)`: both given are checked; one given
forces the other; neither given uses the default grid (`k0 = round(sqrt(n))`,
then the divisor of `n` closest to `k0`, ties toward the larger `k`). Two
`(m,k)` pairs can share one `n` (e.g. `(2,4)` and `(4,2)`, both `n=8`) and are
DIFFERENT graphs -- pass `m=`/`k=` explicitly for a specific aspect ratio.

## Symmetry and the exact route

The edge set is invariant under `S_k^m` (independently permute the `k` sites
within each clique) -- `ensemble.sk_generators`. Per lem:equivariance item 3
this lumps the row from a query label `b` onto `Stab_{S_k^m}(b)`'s label
orbits:

  - `b = 0`: orbits are the per-clique weight vectors, `(k+1)^m` states.
  - `b` single-zero in clique `j`: orbits are `(w_c)_{c != j}` times the
    special site's own bit and the weight of clique `j`'s other `k-1` sites,
    `(k+1)^{m-1} * 2k` states.

Both counts are polynomial in `n`. `lumped.py` builds the two chains as
DIRECT TENSOR CONTRACTIONS on this coordinate (no label enumeration), so the
reach is the same at every `(m,k)` in `routes()`, `(7,7)` (`n=49`) included --
`shared.orbits.stab_orbits`/`build_lumped_chain` (label enumeration, `n <~
26`) is used only to validate the direct route, not to run it.

## Files

`ensemble.py` -- graph, layers, `S_k^m` generators, `routes()`. `lumped.py`
-- the direct-tensor-contraction chain build, propagation, and validation
against both the dense route and the generic `shared.orbits` route.
`exact_addstrong.py` -- the dense `2^n` reference (`n <= 20`).
`tests/test_clique_path_ensemble.py` -- structural tests.
