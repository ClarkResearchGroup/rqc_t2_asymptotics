# Hypercube graphs

**Status (2026-10-21):** ensemble, exact curves, certified argmax and spectra
at `n = 4, 8, 16`; no asymptotic form yet (every `theory.tex` cell is `---`).
`n = 32` dense rows are running on the campus cluster (jobs `hc_z32`,
`hc_p32`); no `n = 32` result file exists yet. `shared.registry.load(('hypercube',
'edge_averaged'))` resolves (cell in `GRID` and `ACTIVE`). Depths are in
layers; `edge_averaged` draws one edge per layer, so 1 layer = 1 gate.

Measured, all **exact dense `2^n`** float64 propagation (no fit, no truncation),
`q = 2`, verified range `n = 4, 8, 16`, `eps in {1e-1, 1e-2, 1e-3, 1e-6}`:

| `n` | same sector, argmax over all labels | mixed sector, argmax over all labels |
|---|---|---|
| 4 | 30.13 / 32.39 (checkerboard) | 31.96 / 39.18 (single-zero) |
| 8 | 70.09 / 78.77 (`b = 0`) | 91.70 / 133.48 (single-zero) |
| 16 | 126.74 / 153.88 (`b = 0`) | 205.04 / 390.14 (single-zero) |

`T_reach(eps = 1e-3)`, layers, L1 (`= 2 TVD`) / rel (`= diag` at the argmax).
"Argmax over all labels" = every label via one representative per `Aut(Q_m)`
orbit (402 / 401 orbits at `n = 16`); the argmax orbit is the same at all four
`eps`.

Top eigenvalue (exact; dense eigendecomposition at `n = 4, 8`, class `eigsh`
and `Stab(b)`-lumped chain at `n = 16`), same for the even-parity class and the
mixed sector: `lambda_1 = 0.782843, 0.901375, 0.9384799196` at `n = 4, 8, 16`
(`n(1 - lambda_1) = 0.869, 0.789, 0.984`); odd-parity class at `n = 16`:
`0.9372807753`. **Caution:** the `n = 16` mixed single-zero row's dense tail
(`T <= 643`) is still pre-asymptotic: its L1 per-step ratio is 0.94007 at
`T = 510` and 0.93959 at `T = 642`, against `lambda_1 = 0.93848`, and its local
rate is flat to `1e-3` only from `T = 2456` (exact `Stab(b)`-lumped route). Do
not fit an exponential to that tail.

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

- `ensemble.py` -- the construction (`m_of`, `edges`, `layers`, `LAYER_RULE`,
  `routes()`, `automorphism_generators()`, `adjacency_spectrum()`).
- `tests/test_hypercube_ensemble.py` (repo-level `tests/`, not under this
  folder -- see `CONVENTIONS.md`) -- structural, layer-shape, spectral and
  automorphism-group checks for `n in (4, 8, 16, 32)`.
- `exact_addstrong.py` -- exact dense `additive_strong` `T_reach(1e-3)` of the
  fixed probe row `b = (1<<n) - 2`, `n = 4, 8, 16`, both sectors (also a cycle
  cross-check). Writes `results/exact_addstrong.json`.
- `argmax_orbits.py` -- modes `rloc` (local decay rate of the deep tails),
  `argmax` / `merge` (certified argmax over all labels by `Aut(Q_m)` orbit
  representatives), `validate` (equivariance gate), `collapse` (Gram-collapse
  check, explicit `K^T`, `n = 4, 8`), `report` (markdown tables). Writes
  `results/argmax_orbits.json`, `results/collapse_check.json`.
- `spectrum.py` -- stages `small`, `lumped`, `fourier`, `arpack`, `summary`:
  per-sector, per-parity spectrum of the one-layer label kernel, with the
  spectral weight of each level at the argmax labels. Writes
  `results/spectrum.json`.
- `lumped_aut.py` -- stages `enum`, `chain`, `spec`, `curve`: exact
  `Aut(Q_m)`-lumped chain for the same-sector `b = 0` row, table-free
  canonicaliser (nothing `2^n`-sized), runs `n = 32` in ~5 min on the laptop.
  Writes `results/lumped_aut_n{16,32}.json`. Test:
  `tests/test_hypercube_lumped_aut.py`.
- Single-row dense curves come from `families/graphs/cycle/exact_dense.py
  --family hypercube` (shared with cycle / path / prism; `--also-rel R` makes a
  non-`zero` row also wait for `rel < R` before stopping). Run lines for the
  `n = 32` rows: `cluster/tasks_graphs/hypercube_dense.txt`, submitted by
  `cluster/tasks_graphs/hypercube_dense_submit.sh`.
- `results/` (gitignored cache): `exact_addstrong.json`, `argmax_check.json`
  (`families/graphs/argmax_check.py`), `argmax_orbits.json`,
  `collapse_check.json`, `spectrum.json`,
  `exact_dense/hypercube_{zero_same,probe_mixed}_n{4,8,16}.json` (`n = 32`
  files land here when the cluster jobs finish).
- `theory.tex` -- statement of results; all table cells `---`.
- `theory_working_notes.tex` -- derivations, assumptions, open questions;
  currently a stub.
- `optimizations.md` -- family-specific tricks.
- `pattern_walk_tight.md` -- the step-by-step PATTERN walk for this family (tight).
- `working_notes.md` -- the long append-only record (tables, audit status).
- `auditor_suggestions.md` -- correctness findings, review rounds 1-2 of
  2026-10-21.

Not yet present: `reference/`; created on first use per `families/README.md`.
