# Prism graphs

**Ensemble.** `n = 2m` qubits (`m >= 3`) sit on the prism, or circular ladder,
`Y_m = C_m x K_2`: two `m`-cycles joined rung by rung. It has `3m` edges, every
vertex has degree 3, and `Y_4` is the cube. One step (layer) draws a single edge
uniformly at random and applies one Haar-random two-site gate, so a step is one
gate and `T` steps are `T/n` gates per site. The family is a geometrically local
graph of bounded degree, between `path`/`cycle` and the expanders.

## Results

No asymptotic depth formula is given for this family. What exists:

**Spectral gap**, `q = 2`, exact: `n(1 - lambda_1) = 0.788139, 0.786757,
0.785796, 0.785138` at `n = 12, 16, 20, 24`. The limit is proved to lie in
`[0.5917, 0.9956]`; no value is extrapolated and no closed form is known.

**Strong additive depth** at `eps = 1e-3`, `q = 2`, for one fixed label with a
single 0 bit (a *label* is one bit per site, indexing the second-moment chain).
"Rank 8" keeps the 8 leading eigenvectors.

| `n` | method | same-sign | mixed | mixed / n |
|---|---|---|---|---|
| 6 | exact | 30.97 | 61.32 | 10.220 |
| 8 | exact | 50.65 | 91.70 | 11.462 |
| 10 | exact | 70.88 | 127.64 | 12.764 |
| 12 | exact | 90.38 | 168.46 | 14.038 |
| 14 | exact | 109.37 | 214.06 | 15.290 |
| 16 | exact | 128.22 | 264.33 | 16.521 |
| 18 | rank 8 | 146.5 | 316.6 | 17.588 |
| 20 | rank 8 | 164.7 | 370.1 | 18.505 |

Rank 8 agrees with the exact depths within `3e-3` (relative) at `n = 12, 16`.

## Assumptions and range

- `n` is even. Exact data run to `n = 16`, rank-8 data to `n = 20`, gap values
  to `n = 24`.
- In the mixed sector the fixed label is the slowest label at `n = 8, 10, 12`
  (exhaustive check), and has the largest leading amplitude at `n = 16`.
- In the same-sign sector it is **not** the slowest: at `n = 8` the all-zero
  label takes 71 layers against 51. The label has odd weight for even `n`, so
  its rate is set by the odd parity class, not by `lambda_1`, which belongs to
  the even class.
- The odd class has a level crossing between `n = 12` and `n = 16`; above it the
  top odd mode has very small weight (0.018 of its maximum) on the fixed label.

## Files

- `ensemble.py`: the graph, layers, automorphism generators.
- `exact_addstrong.py`: exact strong additive depths, `n = 6` to `16`.
- `asymptotics.py`: fits of the rate and amplitude.
- `theory.tex`: status note.
- `theory_working_notes.tex`: the fits and why no closed form is claimed.
- `theory_transfer_matrix.tex`: an attempted closed form for `lambda_1`; it fails.
- `working_notes.md`: chronological record.
- `families/graphs/lps/rank_r_sweep_local.py`: the rank-8 values.
- `families/graphs/walsh_consequences.py` (stages `core`, `prism`): the gap values.

## Running

From the repository root:

```
python -m pytest tests/test_prism_ensemble.py
python families/graphs/prism/exact_addstrong.py
python families/graphs/prism/asymptotics.py    # needs the two data sets above
```

Output goes to `results/` folders, which are not tracked.
