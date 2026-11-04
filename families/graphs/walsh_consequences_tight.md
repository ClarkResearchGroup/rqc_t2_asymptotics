# Walsh Perron results on the graph families

Status by family after `theory/gap_lower_bound.tex`. Numbers: `walsh_consequences.py`
(`results/walsh_consequences.json`). `R = n(1-lambda_1)`, `q = 2` unless stated.
Tags: **[D]** proved, *exact* float64 on the exact operator with no fit, *formal* order by
order, *numerical* stable but unproved.

**No family value contradicts a theorem.** All 77 small-`n` rows pass, 48 against dense `K`
and 29 by Walsh blocks alone, and so do the larger runs. Five notes statements were wrong
(below).

## Every family

Proved at every `n`, `q` for connected graphs with single-edge Haar layers.

- `lambda_1` is the even class's top, `Aut`-invariant, and the worst sector, so `Aut`
  lumping is exact for it (`thm:glperron`). Checked: dense `K` in both sectors at `n <= 10`,
  `1e-14`; mixed top `9e-13`; `Aut`-lumped top `3e-14`.
- `(1-2 eta) kappa <= 1-lambda_1 <= kappa` and `lambda_1 <= rho(J)`.
- Rank `K_Haar` = 2 (A7): `spec K = {1,1} + spec W_T`, `rho(W_T) < 1`. Checked `n <= 10`.
- The row of `0` is signed at every depth, and `diag_b <= C_b diag_0` (`cor:glsigneddepth`,
  `prop:glsuper`, `prop:glargweight`). Checked at every label, both classes, all depths
  with `diag_0 >= 1e-9`, 32 cases: worst ratio to `prop:glargweight`'s bound `0.60`;
  `prop:glsuper` holds to round-off.
- Strong relative, upper side: `T <= ln(1/(pi_min eps)) / ln(1/lambda_1)`. Lower side only
  under `thm:glamp`'s hypotheses.

`sec:glamp`'s asymptotic theorems need vertex-transitive, `d -> infinity` and (E). Among these
families only `sym_star` and `sym_bubble` qualify.

## By family

| Family | New status | Label removed | Notes corrected | Checked on |
|---|---|---|---|---|
| `random_regular` | `R` exact per instance; `R <= 0.9956, 1.055, 1.088` at `d = 3, 4, 5`, so `6/5` is not its limit. Scatter follows the min cut: `R <= 0.56` at cut 2, `>= 0.69` at cut 3 | none stated | "entirely an amplitude effect"; "`0.972049`" | `n = 10..22`, 14 instances |
| `lps` | `0.4 <= R <= 1.1089` on every `X^{5,r}`; `R_J = 1.0511` at `n = 24` | [GUARD] on `lambda_2` (it is the odd top); trivial-isotypic risk for `lambda_1` | `lambda_3` is odd, partner `0.942590` | `X^{5,3}`, both classes, `Aut` and `Stab` lumps |
| `cayley` | First `lambda_1`: `R = 0.879156` (`sym_tc`, `sym_bubble`), `0.908420` (`sym_star`), `n = 24`. **`sym_star`, `sym_bubble` satisfy (E) [D]**: `R -> 6/5`, `thm:glamp`, `cor:glstrongrel` as `m -> infinity`, limits untested | none stated | `sym_tc` = `Y_3` at `n=6`, = `sym_bubble` at `n=24` | `n = 6, 24`; `d - a_2` to `m = 7`; (E) inputs on all `2^24` subsets |
| `prism` | `R` exact to `n = 24` (`0.785138`); limit in `[0.5917, 0.9956]` [D] | SWAP `+1` of `u_1`, `m` tested to all `m` [D] | "same" column is the odd class; doublet mechanism | `n = 6..24` |
| `star` | **`N(1-lambda_1) -> 1-q^-2` proved two-sided**, `prop:stargap`; `<= 1-q^-2 + O(n^2 q^-n)` | smoothness ansatz, for this limit only; lumped top = full top, `n <= 13` to all `n` | none | `n <= 12` dense; chain to `65536`; certificate to `2048` |
| `tree` | `mu_n >= 1-2p` at every `n`. **`mu_n >= 0.31541, 0.54287, 0.66748, 0.84927`** at `q = 2,3,4,8`, complete trees `n = 127..4095`; within `6.6%`..`0.05%` of `mu`. Limit numerical | "no rigorous lower bound" | "parity blocks share one spectrum" | `n <= 22` exact; profiles to `4095` |
| `clique_path` | First `lambda_1`; min cut `2k-1` [D]; `m = 2` is `K_{2k}`; `k -> infinity` form, formal, `R -> 0.9` as `m -> infinity` | none stated | none | 24 points to `(7,7)`, `(3,64)` |
| `cycle` | **Whole spectrum proved** all `n`, `q`; odd top is a doublet, closed form; **F105 is a theorem**: it vanishes on single-zero rows, even `n` | `[V]` on the free-fermion proposition | none | `n <= 12`, `q = 2,3,5`, `4e-14`; F105 to `n = 16` |
| `path` | **Whole spectrum proved** all `n`, `q`; blocks isospectral; even multiplicities; `prop:glsigned` attained at `10...01` | `[V]` on `prop:ff`; isospectrality "to `n = 12`" | none | same |

Cycle and path: `W_T` is triangular in wall number and its diagonal blocks are free fermions.
On the path, site 0's bit is conserved at fixed wall number, so the blocks of the two classes
coincide.

## Notes statements that were wrong

Each is corrected in place, numbers unchanged.

1. `tree/eigfn_anatomy.md`, "the parity blocks share one spectrum": false. `n = 7`: parity-0
   `lam_2 = 0.887779`, parity-1 `lam_1 = 0.942319`. The latter is the mixed `lam_2`.
2. `tree/theory.tex`, "No rigorous lower bound is known".
3. `prism` tables, "same": the probe has odd weight, so this is the odd class. The same-sector
   `lambda_1` is the "mixed" row. `a_same` fits the odd singlet.
4. `prism`, doublet "carries no amplitude ... not fixed by the stabiliser": one member is
   fixed, and its amplitude is `0.018` of its maximum. Small, not zero.
5. `random_regular/working_notes.md`, sectors differ "entirely" by amplitude: the fixed
   probe reads the odd block. Its top is lower on every instance (`n = 14`: `0.942016`
   against `0.944928`). At `n = 20` seed 0, `0.972049` is that top, not an even mode.

Two statements outside the family notes are also overtaken; see below.

## Proposed summary-table changes (not applied)

No number changes. Provenance only.

| Cell | Proposed text |
|---|---|
| `graphs/cycle` gap | [D] all `n`, `q`: `prop:gleq`, and the wall-grading proof |
| `graphs/path` gap | same |
| `graphs/star` gap | `r = 3/4` proved two-sided, `prop:stargap` |
| `graphs/tree` gap | `r = 0.3378` stays numerical; add the bracket `[0.3154, 0.3378]`, lower side rigorous at each `n` to `4095` |
| strong relative, all | `n ln 4 / r` is a proved upper side everywhere. Cycle, path, star sit on it; the tree's `2.05 n` is half of it, consistent |

`prism`, `lps`, `cayley`, `random_regular`, `clique_path` have no column. If added, the gap
cell would be a proved bracket plus the largest exact `R`.

## Other proposed edits (not applied)

- `CONDITIONALITY.md` A7, "Proved nowhere" and "never tested": now [D] for every connected
  single-edge family.
- `PATTERN 7`, "Odd-weight labels decay strictly faster": false on the path, exactly, at
  every `n`, `q`. Should read "no slower".
- `theory/gap_lower_bound.tex` coverage table: add the two Cayley towers to `thm:gluniv`
  and `thm:glamp`; link this file. The brief's "only complete and hypercube meet
  `thm:gluniv`" holds among the table's columns, not among all registered instances.
- `cycle/auditor_suggestions.md` F105: auditor to close.
- `clique_path/ensemble.py`: says `m = 1` is `graphs/complete`, and `m = 2` is too (`K_{2k}`).

## Limits of this round

Odd-class tops stay open except on cycle and path. The tree bound is rigorous only at computed
`n`. The Cayley tower limits are untested, since `m = 4` has `d = 3`. Stage `rr` ran `659 s`
over four parallel stages, past the `600 s` cap; `n = 22` alone took `336 s`, and the stage now
stops before it would pass.
