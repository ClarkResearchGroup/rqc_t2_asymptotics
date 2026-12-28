# Spiral staircase (`spiral_staircase`)

A star graph (hub 0, leaves `1..n-1`) whose spokes are swept in a fixed cyclic
order: layer `t` applies one independent Haar two-site gate on the spoke
`(0, 1 + t mod (n-1))`. One layer is one gate, and the schedule has period
`n-1`. Sites have local dimension `q` (`q = 2` below). It is the
[random star](../graphs/star/) with the randomness in gate placement removed.
The depth-`T` moment operator is an ordered product, not a matrix power.

Two exact identities are used. The spiral equals a staircase of gates on a ring
up to a relabelling of output sites, and in a co-rotating frame each step is one
fixed operator.

## Results

Leading depth to reach error `eps`, in gates per site at `q = 2`. Full formulas
are in [`theory.tex`](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | rate `r = 2 ln(3/2) = 0.81` per gate per site | derived, exact at every `n` (free fermions) |
| anticoncentration | `2.47 ln n` | leading term derived, constant numerical |
| weak additive, measurable | `1.23 ln n` | power derived, constant numerical |
| weak relative | `2.47 ln n` | equals anticoncentration at rank one |
| strong additive, measurable | `0.27 n` | front speeds derived, checked by Monte Carlo; the step from cover time to error is argued |
| strong relative | `1.71 n` | leading term derived, with one norm bound checked only numerically; the `ln n` correction is heuristic |

"Derived" means an asymptotic argument, not a proof. In the strong additive row
an `n^(3/2)` fluctuation term in the total gate count is as large as the leading
term for `n <= 30`.

## Assumptions and range

- Exact dense data for all measures: `n <= 12`. Exact single-row propagation:
  `n <= 30` at `q = 2`, `n = 13..24` at `q = 3`.
- Amplitudes come from exact eigenvectors, `n <= 20` (`q = 2`) and `n <= 18`
  (`q = 3`). The rank-one form, with exact amplitude and eigenvalue, matches the
  exact depth to within 0.35 gates for `n = 10..20` (`q = 2`, anticoncentration
  and weak additive).
- Worst labels are identified numerically (all labels to `n = 16`, the main
  contenders to `n = 20`) and assumed beyond. For the weak measures the margin
  over the runner-up shrinks with `n`.
- The amplitude `a = (q-1)/(q+1)` is found numerically, not derived.
- Strong relative: the upper side of the leading term uses a norm bound checked for
  `n <= 14` (`q = 2`) and `n <= 12` (`q = 3`). The correction `-(2/r) ln n` holds for
  large `n` at fixed `eps`; for `eps -> 0` at fixed `n` the fitted term is `-(4/r) ln n`.

## Prior work

The closest published study of gate-ordering effects is Bensa and Znidaric,
arXiv:2211.13565.

## Files

- `theory.tex`: summary formulas, the two identities, the gap and the derivations.
- `pattern_walk_tight.md`: step-by-step record of what is checked, with ranges.
- `ensemble.py`: definition of the circuit and of the two identities.
- `notions_all.py`: exact dense data for all measures.
- `row_exact.py`: exact propagation of a single row.
- `free_fermion.py`: free-fermion check and the exact gap root.
- `spectrum.py`: top eigenvalues of the one-step operator.
- `column_tm.py`: infinite-`n` anticoncentration amplitude.
- `s5_amplitudes.py`: left and right eigenvectors at the worst labels.
- `labels_s3.py`: worst-label search.
- `front_speed.py`, `cover_time.py`: Monte Carlo for the strong additive error.
- `permuted_avg.py`, `sweep_permuted.py`: variants with randomly ordered spokes.
- `figures/`: plotting scripts.
- `reference/notions_all.json`: recorded exact data.
- `theory_working_notes.tex`, `working_notes.md`, `optimizations.md`: notes.

## Running

From the repository root. Outputs go to `results/`, which is not tracked.

```
python families/spiral_staircase/free_fermion.py
python families/spiral_staircase/column_tm.py 14 4
python families/spiral_staircase/row_exact.py --n 20 --row zero
python -m pytest tests/test_spiral_staircase_ensemble.py
```
