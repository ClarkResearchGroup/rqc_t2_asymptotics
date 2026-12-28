# Gap theorems applied to the graph families

`theory/gap_lower_bound.tex` rewrites the one-layer label kernel `K` in the basis
of subset-parity (Walsh) functions. There its non-unit block `W_T` is
non-negative, so `lambda_1` is a Perron root and can be bounded from both sides.
This note records what that gives for the families in this folder, including the
Cayley towers (the symmetric-group families `sym_*` in `cayley/`). Numbers come
from `walsh_consequences.py`. `R = n(1-lambda_1)`, `q = 2` unless stated.
**[D]** proved; *exact*: float64 on the exact operator, no fit; *formal*: order
by order; *numerical*: stable but unproved.

All 77 small-`n` cases agree with the theorems (48 against the dense kernel, 29
through the Walsh blocks alone), as do the larger runs.

## Every family

[D] at every `n` and `q` for connected graphs with single-edge Haar layers.
`kappa` is the minimum cut as a fraction of the edges, `eta = q/(q^2+1)`, `J` the
one-dimensional chain built from the graph's edge-boundary profile, and
`diag_b = K^T(b,b)/pi_b - 1` the return excess of label `b` (one bit per site).

- `lambda_1` belongs to the even parity class, is invariant under the graph's
  automorphisms, and is the slowest sector. So reducing by `Aut` is exact for it
  (`thm:glperron`). Checked: dense `K` in both sectors at `n <= 10` to `1e-14`;
  mixed top `9e-13`; `Aut`-reduced top `3e-14`.
- `(1-2 eta) kappa <= 1-lambda_1 <= kappa` and `lambda_1 <= rho(J)`.
- The Haar part of `K` has rank 2, one per closed class:
  `spec K = {1,1} + spec W_T` with `rho(W_T) < 1`. Checked at `n <= 10`.
- The row of the all-zero label is signed at every depth, and
  `diag_b <= C_b diag_0` (`cor:glsigneddepth`, `prop:glsuper`,
  `prop:glargweight`). Checked at every label, both classes, all depths with
  `diag_0 >= 1e-9`, 32 cases: worst ratio to the bound of `prop:glargweight`
  `0.60`; `prop:glsuper` holds to round-off.
- Strong relative error: `T <= ln(1/(pi_min eps)) / ln(1/lambda_1)`. A matching
  lower side needs the hypotheses of `thm:glamp`. The summary-table values for
  cycle, path and star equal this upper side.

The asymptotic amplitude theorems (`thm:glamp` and its corollaries) need a
vertex-transitive graph, degree `d -> infinity` and an expansion condition (E).
Among these families only `sym_star` and `sym_bubble` qualify.

## By family

| Family | Result | Checked on |
|---|---|---|
| `random_regular` | `R` exact per instance; `R <= 0.9956, 1.055, 1.088` at `d = 3, 4, 5` for large `n`, so `6/5` is not its limit. `R <= 0.56` at minimum cut 2, `>= 0.69` at cut 3. At even `n` a single-0 label lies in the odd class, whose top is below `lambda_1` on every instance (`n = 14`: `0.942016` against `0.944928`) | `n = 10..22`, 14 instances |
| `lps` | `0.4 <= R <= 1.1089` (up to `3n 2^-n`) on every `X^{5,r}`; `R = 1.0858`, lower bound `R_J = 1.0511` at `n = 24`. `lambda_2` is the odd class's top; `lambda_3` is odd, with an even partner `0.942590` | `X^{5,3}`, both classes, reduced by `Aut` and by a label's stabiliser |
| `cayley` | `R = 0.879156` (`sym_tc`, `sym_bubble`), `0.908420` (`sym_star`) at `n = 24`. `sym_star` and `sym_bubble` satisfy (E) [D], so `R -> 6/5` and `thm:glamp`, `cor:glstrongrel` apply as `m -> infinity`; limits untested. `sym_tc` at `n = 6` is the prism `Y_3`, and at `n = 24` equals `sym_bubble` | `n = 6, 24`; adjacency gap to `m = 7`; (E) inputs on all `2^24` subsets |
| `prism` | `R` exact to `n = 24` (`0.785138`); limit in `[0.5917, 0.9956]` [D]. The top mode is symmetric under swapping the rings. A single-0 label lies in the odd class, where the top mode from `n = 16` has weight `0.018` of its maximum on the label | `n = 6..24` |
| `star` | `(n-1)(1-lambda_1) -> 1-q^-2` [D], and `<= 1-q^-2 + O(n^2 q^-n)` at every `n` (`prop:stargap`). The symmetry-reduced top is the full top | `n <= 12` dense; chain to `65536`; certificate to `2048` |
| `tree` | With `mu_n = (n-1)(1-lambda_1)`: `mu_n >= 1-2 eta` at every `n`. Rigorous bounds for complete trees: `mu_n >= 0.31541, 0.54287, 0.66748, 0.84927` at `q = 2,3,4,8`, `n = 127..4095`, within `6.6%` to `0.05%` of the numerical limit. The two parity classes have different spectra | `n <= 22` exact; edge profiles to `4095` |
| `clique_path` | Minimum cut `2k-1` [D]; `m = 2` is `K_{2k}`; formal form as `k -> infinity`, with `R -> 0.9` as `m -> infinity` | 24 instances to `(7,7)`, `(3,64)` |
| `cycle` | Whole spectrum [D] at all `n`, `q`. The odd class's top is a doublet in closed form, which vanishes on single-0 rows at even `n` [D] | `n <= 12`, `q = 2,3,5`, to `4e-14`; the doublet to `n = 16` |
| `path` | Whole spectrum [D] at all `n`, `q`. The two classes have identical blocks, so even multiplicities. The bound of `prop:glsigned` is attained at `10...01` | same |

On the cycle and path `W_T` is triangular in the number of domain walls and its
diagonal blocks are free fermions. On the path, site 0's bit is conserved at fixed
wall number, which is why the two classes coincide.

## Limits

The top of the odd parity class is identified only on the cycle and path. The
tree bound is rigorous only at the computed `n`. The Cayley tower limits are
untested, since `m = 4` has degree 3.
