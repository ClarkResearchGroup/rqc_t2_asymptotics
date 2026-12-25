# Shared theory

Theory that does not belong to a single circuit family. Results about one family
are in that family's `theory.tex` under `families/`.

Build any document with `tectonic <file>.tex`.

## Reading order

1. [`../summary_table/TABLE.md`](../summary_table/TABLE.md): the results, one
   entry per circuit family and error measure.
   [`STATUS.md`](../summary_table/STATUS.md) says what each entry rests on.
2. `convergence_notions.tex`: definitions of the error measures, symbols, and
   the relations between the measures.
3. `gap_upper_bound.tex`: variational upper bounds on the spectral gap of
   single-edge layers.
4. `gap_lower_bound.tex`: lower bounds on the gap from a subset-parity basis
   (the main theorems), and amplitudes at the all-zero label.
5. `lightcone_lower_bound_tight.tex`, then `lightcone.tex`: depth lower bounds
   from causality; the second refines the first for randomly drawn edges.
6. The family `theory.tex` files under `families/`.

For reference, read as needed:

- `approximations.tex`: the dominant-eigenvector and dominant-label
  approximations, and the error each incurs.
- `convergence_reductions.tex`: the reduced forms that the code evaluates, and
  the assumptions A1 to A7 that license them.
- `numerics.tex`: how to evaluate those forms stably in floating point.
- `epsilon_scaling.tex`: how the strong additive depth of the perfect-matching
  family depends on the target error.
- `belkin_2designs_summary.md`: what is used from Belkin, Allen and Clark
  (arXiv:2510.23726).
- `mele_strong_summary.md`: what is used from Parella-Dilme et al.
  (arXiv:2608.13491).

## Eigenvalue indexing

`1 = lambda_0 > lambda_1 >= lambda_2 >= ...` within one ergodic class of one
sector: `lambda_0` is the Haar mode and `lambda_1` the largest non-unit
eigenvalue. The usual Markov-chain convention calls that number `lambda_2`.
Depth counts layers, not brickwork cycles.

## Status tags

| Tag | Meaning |
|---|---|
| [DERIVED] or [D] | proved from stated assumptions; "formal" means a remainder is not bounded |
| [VERIFIED] or [V] | checked numerically, over the range stated |
| [FITTED] or [F] | functional form with constants taken from numerical data |
| [CONJECTURED] or [I] | believed, not established |
| [IMPORTED] | quoted from another source, not re-derived there |
| [GUARD] | recorded, not evidence (for a check: it cannot fail for the claim in question) |

## What is proved and what is not

- **Gaps.** `gap_lower_bound.tex` gives closed forms on the cycle and path, the
  exact reduction to a weight chain on the complete graph, and the limit
  `n(1 - lambda_1) -> 2(q^2-1)/(q^2+1)` on regular graphs of growing degree with
  mild expansion, the hypercube included (at `q = 2` in both parity classes).
- **Depth lower bounds** from the light cone are proved.
- **Depth formulas.** For vertex-transitive families of growing degree, the
  upper bounds on anticoncentration depth that match the proved lower bounds
  rest on an assumption about the amplitude, (RL_0), and those on weak additive
  and weak relative depth also on a second, (ARG); neither is proved
  (`gap_lower_bound.tex`, amplitude section). Entries of the summary table range
  from proved to estimates: read `summary_table/STATUS.md` before quoting one.
- **Relations between measures** in `convergence_notions.tex` are imported, with
  proof sketches.
