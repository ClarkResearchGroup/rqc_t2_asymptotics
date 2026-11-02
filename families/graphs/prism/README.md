# Prism graph

**Status:** active. `ensemble.py` (`LAYER_RULE`, `edges`/`layers`,
`automorphism_generators`, `routes`) is written and registered at
`shared.registry` cell `('prism', 'edge_averaged')`; `tests/test_prism_ensemble.py`
covers `n in (6, 8, 10, 12, 16)`. Exact `additive_strong` `T_reach` is on disk
for `n = 6..16` (`exact_addstrong.py`, both sectors) and rank-8 Krylov values
for `n = 12, 16, 18, 20` (via `families/graphs/lps/rank_r_sweep_local.py`),
cross-checked against the exact values at `n = 12, 16` — see "Results so far"
below. No theory derivation yet (`theory.tex` is the empty per-family
skeleton).

## Why this family

Bounded degree 3, fixed independent of `n` — the first `graphs/*` cell with a
degree that does not grow, unlike `complete`/`star` (degree scaling with `n`)
and unlike `lps` (degree fixed too, but non-local: an LPS Ramanujan graph's
edges are algebraic, not geometric, so two adjacent vertices need not be
"close" in any embedding). The prism *is* geometrically local — it is
literally a ladder, an `m`-cycle doubled — so alongside `path`/`cycle` (degree
2, local) and `lps` (degree fixed, non-local) it fills in the fourth cell of a
2x2 the family set otherwise leaves implicit: **bounded-degree x local**. That
makes it the control this project wants when asking whether LPS's fast mixing
is really about expansion (non-locality) or just about bounded degree —
`prism` isolates the "bounded degree, still local" case cleanly, at a fixed
degree-3 comparable to LPS's own (`p+1`, `p=3` gives degree 4; `p=5` degree 6)
without LPS's algebraic non-locality.

## Definition

Fix `m >= 3`. The **`m`-prism graph** `Y_m` (also written `CL_m`, the
*circular ladder graph*) is the Cartesian product `C_m [] K_2` of an
`m`-cycle with a single edge:

- **Vertices:** two labelled copies of `Z_m` — call them the outer ring
  `o_0, ..., o_{m-1}` and the inner ring `i_0, ..., i_{m-1}` — `2m` vertices
  total.
- **Edges** (`3m` total, all three types disjoint):
  - outer cycle: `(o_k, o_{k+1 mod m})`
  - inner cycle: `(i_k, i_{k+1 mod m})`
  - rungs: `(o_k, i_k)` for every `k`

Every vertex has degree 3 — **the prism is cubic**, unlike every other
`graphs/*` cell so far (`complete`, `star` have degree scaling with `n`;
`path`, `cycle` are degree 2). It is vertex-transitive: it is the Cayley graph
of the dihedral group `D_{2m}` (order `2m`) on the generators `{x, x^{-1}, y}`,
`x` the ring rotation and `y` an order-2 reflection pairing each outer vertex
with its rung partner. `Aut(Y_m) = D_{2m} x Z_2` for `m != 4` (the extra `Z_2`
swaps the two rings); `m = 4` is the cube graph `Q_3` and its automorphism
group is larger (order 48, not `4m = 16`) — a special case to guard against if
anything here is ever checked at `m = 4`.

**Small-`m` identifications, so they're not mistaken for bugs later:** `m = 3`
is the triangular prism, also the line graph of `K_{2,3}`; `m = 4` is the
3-cube `Q_3`.

**Layer rule:** `edge_averaged` — one of the `3m` edges drawn uniformly at
random each layer, one Haar-random two-site gate applied on it. `s = T`, no
gates-per-layer factor, same convention as `path`/`cycle`.

## `n` means qubit count, resolved

Settled by the user: **`n` always means the number of qubits**, project-wide.
The constructor's own natural parameter need not be `n` itself — here it is
the ring size `m` — but whatever is reported as "`n`" in results and theory
is the qubit count, `n = 2m`. Consequences worth stating up front rather than
discovering later:

- **`n` is even here, and only even `n >= 6` are realizable** (`m >= 3`).
  Every other `graphs/*` cell admits any `n`; this one has a parity gap that a
  sweep over consecutive `n` will hit immediately.
- **`ensemble.py`'s functions take `n` (the qubit count) directly**, not `m` —
  `edges(n)`, `layers(n)`, `automorphism_generators(n)`, mirroring
  `graphs/hypercube`'s `layers(n)` (which internally resolves `m = log2(n)`
  via `m_of(n)`) rather than the scaffold this file replaced, which took `m`
  positionally. That scaffold's choice was wrong for this codebase: two
  pieces of shared tooling call every family's `layers` positionally with
  `n` — `shared.registry`'s interface contract, and
  `families/graphs/lps/rank_r_sweep_local.py`'s `instances()`, which tries
  `mod.layers(n_target)` before falling back to `routes()` — and a `layers(m)`
  silently builds a prism of `2*n_target` qubits instead of failing loudly.
  `m = n // 2` is exposed as `m_of(n)`.
- Any rate/slope asymptotic here is quoted against `n` (qubit count) for
  comparability with `complete`/`star`/`path`/`cycle`, per `PATTERN.md`
  item 9 — not against the ring size `m`.

## Aliases elsewhere

`circular ladder graph` `CL_m`; `Y_m`; the **generalized Petersen graph**
`GP(m,1)` is the same graph (`GP(m,k)` is vertex-transitive iff
`k^2 = +-1 mod m`, which `k=1` satisfies trivially). Literature on this graph
almost always calls the ring size `n` (e.g. `Y_n`, `CL_n`, `GP(n,1)`) — that
`n` is this project's `m`, not this project's qubit-count `n`; translate on
import. **Not** the same as the Möbius ladder `M_m` — the Möbius ladder
replaces the two `m`-cycles with a single `2m`-cycle plus "diameter" rungs
(crossed rather than parallel); same degree-3, same vertex/edge count,
genuinely different graph. Flag this the same way `families/README.md` flags
`brickwork` vs `graphs/path`: sharing degree and vertex count is not sharing a
cell.

## Files

- `ensemble.py` — `LAYER_RULE = 'edge_averaged'`, `m_of(n)`, `edges(n)`,
  `layers(n)`, `automorphism_generators(n)`, `routes()`. The registered
  family module at `shared.registry` cell `('prism', 'edge_averaged')`.
- `exact_addstrong.py` — exact (no truncation) `additive_strong` `T_reach`
  driver for `n = 6, 8, 10, 12, 14, 16`, both sectors, mirroring
  `families/graphs/hypercube/exact_addstrong.py`. Writes
  `results/exact_addstrong.json` (gitignored, `families/**/results/`).
- `theory.tex` — the empty per-family results skeleton; no derivation yet.
- `results/` — gitignored. `exact_addstrong.json` from this folder's own
  script; rank-8 sweeps for `n = 12, 16, 18, 20` live under
  `families/graphs/lps/results/rank_r_sweep_n<n>__graphs_prism.json` (that
  driver is owned by `graphs/lps` and writes all families' sweeps there, not
  moved here).
- `tests/test_prism_ensemble.py` (repo-root `tests/`) — vertex count,
  3-regularity, connectivity, bipartiteness iff `m` even, automorphism
  validity and generated-group order (`4m`, `48` at `n=8`), layer shape.

## Results so far

`additive_strong` `T_reach(eps=1e-3)`, `q=2`, probe row `b=(1<<n)-2`, both
sectors. Exact = `exact_addstrong.py` (no truncation); rank-8 = top-rank
output of `rank_r_sweep_local.py`'s rank-8 Krylov solve at the same `b`.

| n  | sector | T (exact) | T/n (exact) | T (rank-8) | T/n (rank-8) | rel. diff |
|----|--------|-----------|-------------|------------|--------------|-----------|
| 6  | same   | 30.97     | 5.162       | —          | —            | —         |
| 6  | mixed  | 61.32     | 10.220      | —          | —            | —         |
| 8  | same   | 50.65     | 6.331       | —          | —            | —         |
| 8  | mixed  | 91.70     | 11.462      | —          | —            | —         |
| 10 | same   | 70.88     | 7.088       | —          | —            | —         |
| 10 | mixed  | 127.64    | 12.764      | —          | —            | —         |
| 12 | same   | 90.38     | 7.532       | 90.38      | 7.532        | 1e-4      |
| 12 | mixed  | 168.46    | 14.038      | 168.44     | 14.037       | 1e-4      |
| 14 | same   | 109.37    | 7.812       | —          | —            | —         |
| 14 | mixed  | 214.06    | 15.290      | —          | —            | —         |
| 16 | same   | 128.22    | 8.014       | 128.23     | 8.014        | 1e-4      |
| 16 | mixed  | 264.33    | 16.521      | 263.63     | 16.477       | 2.7e-3    |
| 18 | same   | —         | —           | 146.5      | 8.139        | —         |
| 18 | mixed  | —         | —           | 316.6      | 17.588       | —         |
| 20 | same   | —         | —           | 164.7      | 8.235        | —         |
| 20 | mixed  | —         | —           | 370.1      | 18.505       | —         |

Rank-8 tracks exact to `<3e-3` relative at both cross-checked `n`, and the
mixed sector's `T/n` is roughly double the same sector's — both sectors grow
smoothly with `n`, no sign of the parity gap (`n` always even here) showing up
in the trend. `n=20` was run at 1M states x 30 edges/layer.

**`same` above is the probe's parity class, which is odd** (`b` has weight `n-1`).
The same-sector `lambda_1` is the even top and equals the mixed one (`thm:glperron`,
`theory/gap_lower_bound.tex`): `n(1-lambda_1) = 0.788139, 0.786757, 0.785796, 0.785138`
at `n = 12, 16, 20, 24` [exact]. Its limit is bracketed in `[0.5917, 0.9956]` [proved]
and `0.785` is not extrapolated. The odd class's top at `n >= 16` is a momentum doublet
with amplitude `0.018` of its maximum at a single-zero label: small, not zero, and not a
stabiliser effect, since one member is fixed by `Stab(b)`.
