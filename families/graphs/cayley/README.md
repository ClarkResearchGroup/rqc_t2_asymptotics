# Cayley graphs of symmetric groups

**Ensemble.** `ensemble.py` builds the Cayley graph `Cay(G, S)` of a permutation
group `G` with a symmetric generating set `S`: one qubit per group element
(`n = |G|`), and edges `g ~ g s` for `s` in `S` (right multiplication). One step
(layer) draws a single edge uniformly at random and applies one Haar-random
two-site gate, so a step is one gate and `T` steps are `T/n` gates per site.

Three instances are provided, all on `G = S_m` with `n = m!`:

| instance | generating set `S` | degree | adjacency spectrum |
|---|---|---|---|
| `sym_tc` (default) | a transposition, the `m`-cycle and its inverse | 3 | gap shrinks from `n = 6` to `n = 24`; not Ramanujan |
| `sym_star` | star transpositions `(0 i)` | `m-1` | degree grows |
| `sym_bubble` | adjacent transpositions `(i i+1)` | `m-1` | degree grows |

`sym_tc` is a constant-degree graph that is not a lattice in any fixed dimension.

## Results

No asymptotic depth formula is given for this family. What exists:

**Spectral gap**, `q = 2`, `R = n(1 - lambda_1)`, exact:

| instance | `n` | degree | `R` | rigorous lower bound |
|---|---|---|---|---|
| `sym_tc` | 6 | 3 | 0.781124 | 0.698980 |
| `sym_tc` | 24 | 3 | 0.879156 | 0.745676 |
| `sym_bubble` | 24 | 3 | 0.879156 | 0.745676 |
| `sym_star` | 24 | 3 | 0.908420 | 0.849237 |

`sym_tc` at `n = 6` is the triangular prism. At `n = 24`, `sym_tc` and
`sym_bubble` are the same graph (the truncated octahedron). Every degree-3
instance has `0.4 <= R <= 0.9956 + 3n 2^-n`.

As `m -> infinity`, `sym_star` and `sym_bubble` satisfy the hypotheses of the
growing-degree theorems of `theory/gap_lower_bound.tex` (given the known
adjacency gaps of the two generating sets), so `R -> 6/5` and the leading-mode
weight at the all-zero label has `c_1/n -> 3/4`. These limits are not tested:
`m = 4` has degree 3 and is far from them.

**Strong additive depth** of `sym_tc` at `eps = 1e-3`, for one fixed label with a
single 0 bit (a *label* is one bit per site, indexing the second-moment chain):

| `n` | same-sign sector | mixed sector |
|---|---|---|
| 6 | 31 | 62 |
| 24 | 196.13 | not computed |

This fixed label is not the slowest one in the same-sign sector: at `n = 6` the
all-zero label takes 51 layers. In the mixed sector it is the slowest at `n = 6`.

## Assumptions and range

- Exact dense computations only, `n = 6` and `n = 24`. The next size, `n = 120`,
  needs a symmetry-reduced method that is not implemented.
- The large-`m` statements are proofs from imported spectral facts, not
  numerics.

## Files

- `ensemble.py`: the three instances, layers, automorphism generators.
- `exact_addstrong.py`: exact strong additive depth of one label.
- `theory.tex`: status note. `theory_working_notes.tex`: empty.
- `optimizations.md`: implementation notes. `working_notes.md`: chronological record.
- `families/graphs/walsh_consequences.py` (stages `core`, `big`): the gap values.

## Running

From the repository root:

```
python -m pytest tests/test_cayley_ensemble.py
python families/graphs/cayley/exact_addstrong.py --instance sym_tc --n 6 --sector mixed
```

The `n = 24` run takes about 20 minutes per sector. Output goes to `results/`,
which is not tracked.
