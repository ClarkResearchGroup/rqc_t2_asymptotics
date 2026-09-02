# Hypercube graphs

**Status:** scaffold: ensemble + tests, no curves. `ensemble.py` builds `Q_m`
(`m_of`, `edges`, `layers`, `LAYER_RULE='edge_averaged'`, `routes()`,
`automorphism_generators()`, `adjacency_spectrum()`).
`tests/test_hypercube_ensemble.py` checks vertex count, `m`-regularity,
connectivity, bipartiteness, the closed-form adjacency spectrum, and that the
automorphism generators are graph automorphisms generating a group of order
`2^m * m!`, for `n in (4, 8, 16, 32)`. `shared.registry.load(('hypercube',
'edge_averaged'))` resolves: the cell is in `GRID` and `ACTIVE`.

## Definition

Fix `m >= 2`. The `m`-dimensional hypercube `Q_m = Cay(Z_2^m, {e_1, ...,
e_m})`: one vertex per bit string of length `m` (`n = 2^m` qubits), edges
between vertices at Hamming distance 1. `m`-regular, diameter `m`, bipartite
(by bit-parity), `|Aut(Q_m)| = 2^m * m!` (the semidirect product `Z_2^m
\rtimes S_m`: coordinate-flip translations composed with coordinate
permutations).

Per `families/README.md`, placed in the `edge-averaged` column: one edge
drawn uniformly per layer, one Haar two-site gate, same layer rule as
`complete`/`star`/`path`/`cycle`/`prism`/`lps`.

`n = 2` (`m = 1`) is excluded: `Q_1` is a single edge, already `graphs/path`
at `n=2` under a different name. Valid `n`: `4, 8, 16, 32` (`m = 2, 3, 4,
5`).

## `n` vs `m`

Project-wide, `n` is the qubit count. This family's natural parameter is the
cube dimension `m`; `n = 2^m` falls out as the vertex count, exposed as
`m_of(n)` in `ensemble.py`. `n` only takes the discrete values a power of two
produces (excluding `n=2`) -- there is no `Q_m` at an arbitrary qubit count.

## Closed-form adjacency spectrum

`Q_m`'s adjacency matrix is the `m`-fold Cartesian graph product of the
single edge `K_2` (spectrum `{+1, -1}`), and Cartesian-product eigenvalues
add over factors. So the spectrum of `Q_m` is exactly `{m - 2k : k = 0, ...,
m}`, with multiplicity `C(m, k)` (the number of length-`m` sign strings with
`k` minus signs) -- equivalently, in the Walsh-Hadamard character basis
`chi_S(v) = (-1)^{|S cap v|}` for `S subset {1..m}`, the number of subsets of
size `k`. See `ensemble.py`'s module docstring for the full derivation and
`adjacency_spectrum(n)` for the closed form as code.

## Why this family

A smooth small-world Cayley graph on an abelian group (`Z_2^m`), so its own
Fourier/Walsh coordinates diagonalize every coordinate-flip generator at
once, unlike the non-abelian LPS construction. The source paper names it as
worth studying: `theory/sources/belkin_2designs.tex`, around line 514.

## Aliases elsewhere

`hypercube graph`, `n-cube`, `Q_n` (careful: the literature's `n` is this
module's `m`), Cayley graph on `Z_2^m` with the standard basis generating
set, `Boolean hypercube` when the vertex set is read as `{0,1}^m` directly
(exactly the bit-string indexing used here).

## Files

- `ensemble.py` -- the construction (`m_of`, `edges`, `layers`,
  `LAYER_RULE`, `routes()`, `automorphism_generators()`,
  `adjacency_spectrum()`).
- `tests/test_hypercube_ensemble.py` (repo-level `tests/`, not under this
  folder -- see `CONVENTIONS.md`) -- structural, layer-shape, spectral and
  automorphism-group checks for `n in (4, 8, 16, 32)`.
- `theory.tex` -- statement of results; currently a stub, no results yet.
- `theory_working_notes.tex` -- derivations, assumptions, open questions;
  currently a stub.
- `optimizations.md` -- family-specific tricks; currently a stub.
- `working_notes.md` -- the long append-only record; currently a stub.
- `auditor_suggestions.md` -- correctness/speed findings; currently a stub.

Not yet present: `reference/`, `results/`. Per `families/README.md`'s
per-family convention, these are created on first use.
