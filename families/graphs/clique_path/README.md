# Row of cliques

**Ensemble.** `n = m k` qubits form `m` cliques of size `k` (`m, k >= 2`);
consecutive cliques are joined by a complete bipartite graph. This is the path
`P_m` with each vertex blown up into the clique `K_k`: `m C(k,2) + (m-1) k^2`
edges, degree `2k-1` in the two end cliques and `3k-1` inside. One step (layer)
draws a single edge uniformly at random and applies one Haar-random two-site
gate, so a step is one gate and `T` steps are `T/n` gates per site.

The family has high degree but one-dimensional geometry. `k -> infinity` at fixed
`m` gives a chain of complete graphs, `m -> infinity` at fixed `k` a path of
all-to-all patches. `m = 2` is the complete graph `K_2k`.

## Results

No asymptotic depth formula is given for this family. What exists:

**Spectral gap**, exact for finite `(m,k)`, with a formal `k -> infinity` form
`R = n(1 - lambda_1) -> m lambda_min(B) / (3m/2 - 1)`; see [theory.tex](theory.tex).
For example `(3,64)` has `R = 1.11812` against the limit `1.12294`.

**Strong additive depth per site**, `T/n` at `eps = 1e-3`, `q = 2`, exact. A
*label* is one bit per site, indexing the second-moment chain: `b = 0` in the
same-sign sector, a single 0 bit in an end or an interior clique in the mixed
sector.

| `(m,k)` | `n` | same, `b = 0` | mixed, end | mixed, interior |
|---|---|---|---|---|
| (2,2) | 4 | 5.919 | 6.948 | |
| (3,3) | 9 | 7.889 | 11.073 | 10.479 |
| (4,4) | 16 | 8.008 | 13.292 | 12.274 |
| (5,5) | 25 | 8.171 | 15.124 | 13.226 |
| (6,6) | 36 | 8.363 | 16.688 | 14.399 |
| (7,7) | 49 | 8.522 | 18.082 | not computed |
| (2,4) | 8 | 7.316 | 9.639 | |
| (4,2) | 8 | 10.177 | 13.663 | 12.601 |
| (3,5) | 15 | 7.379 | 11.646 | 11.055 |
| (5,3) | 15 | 9.147 | 15.563 | 13.497 |
| (2,8) | 16 | 6.822 | 10.810 | |
| (8,2) | 16 | 13.906 | 24.407 | 19.644 |

The mixed end value is the largest in every row. The depth depends on the aspect
ratio `(m,k)`, not only on `n`.

## Assumptions and range

- Exact data: `(m,k)` up to `(7,7)`, `n = 49`.
- The labels are chosen: exhaustive searches at `(3,3)` and `(2,4)` confirm that
  the slowest labels are `b = 0` (same-sign) and a single 0 bit in an end clique
  (mixed). Larger sizes assume it.

## Files

- `ensemble.py`: the graph, layers, symmetry generators, the list of `(m,k)`.
  Two pairs can share `n`; pass `m=` and `k=` to choose.
- `lumped.py`: exact chain reduced by the symmetry `S_k^m`; `(k+1)^m` states for
  `b = 0`, `2k (k+1)^(m-1)` for a single-0 label.
- `exact_addstrong.py`: dense `2^n` reference, `n <= 20`.
- `theory.tex`: spectral gap. `theory_working_notes.tex`: symmetry and construction.
- `optimizations.md`: numerical methods. `working_notes.md`: chronological record.

## Running

From the repository root:

```
python -m pytest tests/test_clique_path_ensemble.py
python families/graphs/clique_path/lumped.py one 3 3     # one instance (m, k)
python families/graphs/clique_path/lumped.py battery     # all instances; long
```

The `(7,7)` curves take minutes each. Output goes to `results/`, which is not
tracked.
