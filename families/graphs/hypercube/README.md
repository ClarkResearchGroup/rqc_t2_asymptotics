# Hypercube graphs

**Status (2026-11-01):** exact dense at `n = 4, 8, 16` (all labels, certified
argmax) and `n = 32` (two labels; the same-sector argmax is certified at finite depth
only among `{0, all-ones, odd weight-1}` and at rank 1 on the even class, F-hc-72).
**The gap limit is a theorem:** `n(1 - lambda_1) = 6/5 - (12/25)/log2 n + O(log^-2 n) < 6/5`
(`theory/gap_lower_bound.tex` thm:glsharp, audited). **The `b = 0` amplitudes are
proved [D]** (`theory_working_notes.tex` sec:hcperron): `c_1(0)/n -> 3/4`,
`A_L1/sqrt(n) -> sqrt(3/(2 pi)) = 0.691`, `K_n`'s constants, with a `1/m` transient
`c_1/n = (3/4)(1 + 0.7331/m)` [D, formal]; the ratio `1.18` to `K_n` at `n = 16, 32`
is that transient. Table entry (`reference/table_entry_draft.json`, `summary_table/`):
gap `r = 6/5`, no star. **Strong relative `1.16 n`: closed two-sided [D]**
(`cor:glstrongrel`), no star; the `n = 32` `theta = 0.888` is a finite-size number
conditional on the odd top (F-hc-13), the limit `theta -> 1` is [D]. **Anticoncentration
`0.83 ln n`:** amplitude and depth lower side [D]; star = upper side, conditional on
(RL_0). **Weak relative `0.83 ln n`, weak additive and measurable `0.42 ln n`:**
amplitude and lower side [D]; star = upper side, conditional on (RL_0) + (ARG)
(`cor:glconditional`; about `b = 0` and the argmax, rank 1 at every label is false,
`prop:glrlfalse`). **Strong additive and measurable `1.282 ln n`, starred:**
[formal] `K_SA = (1 + p_b + q)/r`, `p_b = 0.5307`, `q = 0.0076` from `nu_2 = 2.0307`
(`sec:hctunnel`; upper side of `nu_2` unproved); proved `K_SA >= 0.979` [D]
(`thm:hcsandwich`) and "`K_n` with a `1/m` drift" is false [D]; the walker form on `Q_m`
is [F]; the `n = 32` local exponent `2.05` is finite-size. Conditional shell-0
predictions: `n = 64` `T(1e-3) = 956-959`, `T(1e-6) = 1392-1395`. **Two different offsets
above the slopes.** (i) Formal large-`n` constant, from `R_m = 6/5 - (12/25)/log2 n`: `T/n`
exceeds `(5p/6) ln n` by `0.231 p` gates per site, which does not vanish. (ii) Observed at
`n = 32`: the exact curve exceeds the closed form by `+0.99 / +1.19` gates per site
(`eps = 1e-2 / 1e-3`, anticoncentration); at `eps = 1e-2` about `0.74` of it is the rate
(`n ln(1/lambda_1) = 1.077` against `6/5`) and `0.23` the amplitude (`c_1(0) = 30.66`
against the `K_n` form `24`), the `1/m` transient above. Open: (RL_0), (ARG) on bulk
labels, a lower bound on `lambda_2`, the upper side of `nu_2`, the odd top's identity.
`theory.tex` cells are still `---`.
1 layer = 1 gate. `shared.registry.load(('hypercube', 'edge_averaged'))` resolves.

Measured, all **exact dense `2^n`** float64 propagation (no fit, no truncation),
`q = 2`, verified range `n = 4, 8, 16` (all labels) and `n = 32` (two labels),
`eps in {1e-1, 1e-2, 1e-3, 1e-6}`:

| `n` | same sector, argmax over all labels | mixed sector, argmax over all labels |
|---|---|---|
| 4 | 30.13 / 32.39 (checkerboard) | 31.96 / 39.18 (single-zero) |
| 8 | 70.09 / 78.77 (`b = 0`) | 91.70 / 133.48 (single-zero) |
| 16 | 126.74 / 153.88 (`b = 0`) | 205.04 / 390.14 (single-zero) |
| 32 | 249.23 / 307.15 (`b = 0`; argmax not certified) | 445.26 / 1384.82 (single-zero; argmax not certified) |

`T_reach(eps = 1e-3)`, layers, L1 (`= 2 TVD`) / rel (`= diag` at the argmax).
"Argmax over all labels" = every label via one representative per `Aut(Q_m)`
orbit (402 / 401 orbits at `n = 16`); the argmax orbit is the same at all four
`eps`.

Top eigenvalue (exact; dense eigendecomposition at `n = 4, 8`, class `eigsh`
and `Stab(b)`-lumped chain at `n = 16`, `Aut`-lumped chain at `n = 32`), same for
the even-parity class and the mixed sector: `lambda_1 = 0.782843, 0.901375,
0.9384799196, 0.966917811228` at `n = 4, 8, 16, 32` (`n(1 - lambda_1) = 0.869,
0.789, 0.984, 1.059`; the `n = 32` even value is the class top unconditionally,
prop:hclimit(a)); odd-parity class at `n = 16`: `0.9372807753`. **Caution:** the
`n = 16` mixed single-zero row's dense tail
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
- `gap_theory.py` -- gap upper-bound checks (trials, class tops). `results/gap_theory.json`.
- `gap_lower.py` -- gap lower bound and the `6/5` limit: certified brackets, series,
  143-graph scan (stages: `--help`). `results/gap_lower.json`.
- `degree_scan.py` -- `n(1 - lambda_1)` on arbitrary regular graphs. `results/degree_scan.json`.
- `amplitude_perron.py` -- the `b = 0` amplitudes from the Perron vector of the dual
  biased voter: `N, Q, E`, `c_1(0)`, `A_L1`, `1/m` coefficients, Fleming-Viot to `m = 48`,
  `(RL_0)` / `(ARG)` evidence at `n <= 32`. `results/amplitude_perron.json`.
- `tunnelling.py` -- the shell-0 pair splitting as a sweep of the biased voter (exact
  `n <= 32`, Monte Carlo to `n = 2^24`), mean-field `nu_2`, walker-form checks, shell-0
  predictions, the proved bounds. `results/tunnelling.json`, `results/tunnelling_cache/`.
- `amplitude_theory.py` -- amplitudes at the label, `K_n` analogue; `--stage draft`
  rewrites `reference/table_entry_draft.json` (hand-edited since 2026-10-23: do not
  run). `results/amplitude_theory.json`.
- `ladder_theory.py` -- Walsh-momentum shell ladder at the single-zero label,
  `n = 4, 8, 16`. `results/ladder_theory.json`.
- `landing_n32.py` -- adds `landing_n32` to `amplitude_theory.json` from the `n = 32` dense runs.
- `lumped_stab.py` -- `Stab(v)`-lumped chain (mixed single-zero, same-odd weight-1)
  to `n = 32`, group computer. `results/lumped_stab_n*.json`.
- Single-row dense curves come from `families/graphs/cycle/exact_dense.py
  --family hypercube` (shared with cycle / path / prism; `--also-rel R` makes a
  non-`zero` row also wait for `rel < R` before stopping). Run lines for the
  `n = 32` rows: `cluster/tasks_graphs/hypercube_dense.txt`, submitted by
  `cluster/tasks_graphs/hypercube_dense_submit.sh`.
- `results/` (gitignored cache): `exact_addstrong.json`, `argmax_check.json`
  (`families/graphs/argmax_check.py`), `argmax_orbits.json`,
  `collapse_check.json`, `spectrum.json`,
  `exact_dense/hypercube_{zero_same,probe_mixed}_n{4,8,16,32}.json`.
- `theory.tex` -- statement of results; all table cells `---`.
- `theory_working_notes.tex` -- derivations, assumptions, open questions (gap
  bounds and limit, amplitudes, ladder, table entries).
- `optimizations.md` -- family-specific tricks.
- `pattern_walk_tight.md` -- the step-by-step PATTERN walk for this family (tight).
- `working_notes.md` -- the long append-only record (tables, audit status).
- `auditor_suggestions.md` -- correctness findings (F-hc-N).
- `reference/table_entry_draft.json` -- this family's `summary_table` entry
  (`R_FAMILY`, `GAP_NATIVE`, `UNSURE`, `DATA`), mirrored in
  `summary_table/generate_table.py`.
