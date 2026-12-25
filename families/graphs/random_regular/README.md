# Random regular graphs

**Ensemble.** A `d`-regular graph on `n` vertices (one qubit each) is drawn with
`networkx.random_regular_graph` and accepted if it is connected and every
non-trivial adjacency eigenvalue has `|lambda| <= 2 sqrt(d-1)` (the Ramanujan
bound); otherwise it is redrawn. The default is `d = 3` (`n` even). One step
(layer) draws a single edge uniformly at random and applies one Haar-random
two-site gate, so a step is one gate and `T` steps are `T/n` gates per site.

The family is a distribution over graphs. An instance is labelled `(n, d, seed)`,
and results are quoted per seed or as statistics over seeds.

## Results

No asymptotic depth formula is given for this family. What exists:

**Strong additive depth per site**, `T/n` at `eps = 1e-3`, `q = 2`, maximised
over both sectors and over the `n` labels with a single 0 bit (a *label* is one
bit per site, indexing the second-moment chain). Mean over seeds.

| `n` | `d = 3` (seeds) | `d = 4` (4 seeds) | `d = 5` (4 seeds) |
|---|---|---|---|
| 6 | 10.149 (8) | 9.229 | 8.804 |
| 8 | 12.909 (8) | 10.720 | 10.155 |
| 10 | 13.658 (8) | 12.114 | 10.873 |
| 12 | 15.028 (8) | 12.402 | 11.533 |
| 14 | 16.759 (8) | 13.237 | 12.102 |
| 16 | 17.535 (8) | 13.752 | 12.524 |
| 18 | 18.193 (8) | | |
| 20 | 19.235 (6) | | |
| 22 | 18.40 (3) | | |

Values to `n = 16` are exact; `n >= 18` keeps 8 eigenvectors. For `d = 3`,
`n <= 20`, a fit `a + b ln n` is slightly preferred to `a + b sqrt(n)`
(difference in AIC 1.89), so the growth law is not determined.

**Spectral gap**, `q = 2`, `d = 3`, exact, `R = n(1 - lambda_1)`:

| `n`, seed | 12, 1 | 12, 2 | 14, 0 | 16, 0 | 18, 0 | 20, 0 | 20, 1 | 20, 2 | 22, 0 |
|---|---|---|---|---|---|---|---|---|---|
| minimum cut | 2 | 2 | 3 | 3 | 3 | 2 | 3 | 2 | 3 |
| `R` | 0.549 | 0.514 | 0.771 | 0.810 | 0.760 | 0.559 | 0.729 | 0.559 | 0.840 |

The scatter follows the minimum cut of the instance. For every instance
`R <= 6/5 - 12/(25d) - 2/(5d^2) + 3n 2^-n`, which at large `n` is `0.9956, 1.055,
1.088` for `d = 3, 4, 5`: the value `6/5` of the growing-degree families is not
reached at fixed `d`.

## Assumptions and range

- Random regular graphs are not vertex-transitive, so the slowest site depends
  on the instance. At `n <= 12` one fixed site underestimates the depth by up to
  2.4%.
- The maximum is over single-0 labels in both sectors. In the mixed sector the
  slowest of all labels is, with rare exceptions, one of these; in the
  same-sign sector it is the all-zero label, which the table does not include.
- Seeds reproduce a graph only for a fixed `networkx` version, since its sampling
  order is not a stable interface. A test pins one edge list.

## Files

- `ensemble.py`: the sampler, layers, instance information.
- `exact_addstrong.py`: exact depths (`--maxsite` maximises over sites).
- `rank8_maxsite.py`: 8-eigenvector depths with site selection.
- `run_seeds.py`: runs many `(n, seed)` jobs in parallel.
- `theory.tex`: status note. `theory_working_notes.tex`: empty.
- `optimizations.md`: performance notes. `working_notes.md`: chronological record.

## Running

From the repository root:

```
python -m pytest tests/test_random_regular_ensemble.py
python families/graphs/random_regular/exact_addstrong.py --maxsite --n 6 8 10 --seed 0
```

Output goes to `results/`, which is not tracked.
