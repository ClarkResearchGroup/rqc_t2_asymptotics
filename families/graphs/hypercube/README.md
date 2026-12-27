# Hypercube graphs

**Ensemble.** `n = 2^m` qubits sit on the vertices of the hypercube `Q_m`: one
vertex per bit string of length `m`, with an edge between strings at Hamming
distance 1 (`mn/2` edges). One step (layer) draws a single edge uniformly at
random and applies one Haar-random two-site gate to it, so a step is one gate
and `T` steps are `T/n` gates per site. `n` takes the values 4, 8, 16, 32, ...
(`Q_1` is a single edge, the two-site path).

## Results

Leading depth in gates per site at `q = 2`, fixed `eps`, `n -> infinity`.
Formulas, conditions and accuracy: [theory.tex](theory.tex).

| measure | depth / n | status |
|---|---|---|
| spectral gap, `n(1 - lambda_1) -> r` | `r = 6/5` | proved |
| anticoncentration | `0.83 ln n` | derived; lower side proved, upper side assumes (RL_0) |
| weak additive and measurable | `0.42 ln n` | derived; lower side proved, upper side assumes (RL_0) and (ARG) |
| weak relative | `0.83 ln n` | derived; lower side proved, upper side assumes (RL_0) and (ARG) |
| strong additive and measurable | `1.282 ln n` | estimate; at least `0.979 ln n` proved |
| strong relative | `1.16 n` | proved, two-sided |

The gap is `n(1 - lambda_1) = 6/5 - (12/25)/log2 n + O(log^-2 n)`, approached
slowly. A *label* is a bit string, one bit per site, indexing a state of the
second-moment Markov chain.

- **(RL_0)**: at the all-zero label the leading mode alone sets the depth.
- **(ARG)**: no other label is worse than the all-zero one by more than a
  constant factor. Neither is proved.

## Assumptions and range

- Exact data: `n = 4, 8, 16` over all labels; `n = 32` for selected labels. At
  `n = 32` the slowest label is not certified: in the same-sign sector only the
  all-zero, all-one and odd weight-one labels are compared at finite depth.
- The exact `n = 32` depths lie above the large-`n` forms (by 10 to 12% for
  anticoncentration, weak additive and strong relative at `eps = 1e-3`), mostly
  because the gap converges as `1/log2 n`.
- The constant `1.282` rests on a mean-field estimate and is not tested at
  reachable `n`. It applies to depths well below the tunnelling time between the
  even and odd sectors.

Exact dense results, depth at `eps = 1e-3`, in layers, as `L1 (= 2 TVD) / relative`:

| `n` | same-sign sector | mixed sector |
|---|---|---|
| 4 | 30.13 / 32.39 | 31.96 / 39.18 |
| 8 | 70.09 / 78.77 | 91.70 / 133.48 |
| 16 | 126.74 / 153.88 | 205.04 / 390.14 |
| 32 | 249.23 / 307.15 | 445.26 / 1384.82 |

## Files

- `ensemble.py`: the graph, layers, automorphism generators, adjacency spectrum.
- `exact_addstrong.py`: exact dense strong additive depth for `n = 4, 8, 16`.
- `argmax_orbits.py`, `spectrum.py`: slowest label; one-layer spectrum by sector.
- `lumped_aut.py`, `lumped_stab.py`: exact symmetry-reduced chains up to `n = 32`.
- `gap_theory.py`, `gap_lower.py`, `degree_scan.py`: checks of the gap bounds.
- `amplitude_perron.py`, `amplitude_theory.py`: leading-mode amplitudes.
- `tunnelling.py`: the even/odd splitting behind the strong additive estimate.
- `ladder_theory.py`, `landing_n32.py`: single-zero modes; `n = 32` comparison.
- `reference/table_entry_draft.json`: summary-table entry, edited by hand
  (`amplitude_theory.py --stage draft` would overwrite it).
- `theory.tex`: results. `theory_working_notes.tex`: derivations.
- `strong_additive_lower_bound_sketch.md`: unreviewed sketch of a proof that the
  strong additive coefficient is at least 1.2756, above the complete graph's 1.25.
- `pattern_walk_tight.md`: checklist of the analysis. `optimizations.md`: numerical methods.
- `working_notes.md`: chronological record.

Scripts write to `results/` (not tracked). General theorems: `theory/gap_lower_bound.tex`.

## Running

```
# from the repository root
python -m pytest tests/test_hypercube_ensemble.py
python families/graphs/hypercube/exact_addstrong.py
python families/graphs/hypercube/lumped_aut.py --n 16 --stage enum   # then chain, spec, curve
```

Single-row dense curves come from `families/graphs/cycle/exact_dense.py --family hypercube`.
The `n = 32` runs need hours and tens of GB.
