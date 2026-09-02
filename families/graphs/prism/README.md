# Prism graph

**Status:** not started. This is the initial scaffold — construction notes only,
no code, no theory, no reference data. Per `families/README.md`, placed in the
`edge-averaged` column: one edge drawn uniformly per layer, one Haar two-site
gate, same layer rule as `complete`/`star`/`path`/`cycle`.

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
- Code should take `m` (or equivalently `n/2`) as the actual constructor
  argument and expose `n = 2m` as the reported size, rather than trying to
  force a single integer to serve both roles.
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

Nothing yet beyond this README. Per `families/README.md`'s per-family
convention, `theory.tex`, `theory_working_notes.tex`, `optimizations.md`,
`working_notes.md`, `auditor_suggestions.md`, `ensemble.py` and `reference/`
land when this family is picked up.
