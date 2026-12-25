# Light-cone cover times

A study across graph families, not a family of its own.

**Process.** With one uniformly random edge per step (layer), information from a
site spreads as an SI epidemic: an edge passes it on when it is drawn.
`lightcone_cover.py` samples this classical process by Monte Carlo. The *cover
time* `C(s)` is the layer at which the epidemic from `s` has reached every site,
and the *worst-site cover* is `max_s E[C(s)]`. The question is how far this one
quantity predicts the strong additive depth of the quantum circuit.

## Results

All statements here are numerical fits to Monte Carlo data, mostly for `n <= 128`.

**Growth of worst-site cover / n** (best of `ln n`, `sqrt n`, `n` by `R^2`):

| families | best fit | `R^2` |
|---|---|---|
| cycle, prism | `n` | 1.000 |
| hypercube, complete | `ln n` | 0.999, 0.998 |
| star, binary tree | `ln n` | 0.995 |
| random 3-regular | `ln n` | 0.989 |
| row of cliques | `ln n` (weak fit) | 0.850 |

The split follows geometry, not degree: prism and random 3-regular graphs are
both cubic. Where `ln n` wins, a small power `n^p`, `p <~ 0.1`, is not excluded.

**Measured depth / cover time.** The ratio of the exact strong additive depth
(at `eps = 1e-3`) to the worst-site cover time is **not constant**: it falls with
`n` in every family.

| family | `n` range | ratio |
|---|---|---|
| cycle | 8 to 16 | 4.91 to 3.90 |
| prism | 6 to 16 | 4.92 to 3.60 |
| star | 6 to 24 | 4.63 to 3.36 |
| random 3-regular | 6 to 20 | 4.74 to 3.12 |
| row of cliques | 4 to 49 | 5.06 to 2.79 (scattered) |
| complete | 64 to 128 | 2.75 to 2.54 |

**Two-constant fit.** `T/n = A cover/n + B` fits each family with `R^2 >= 0.94`,
except the row of cliques (0.73). `A` is not universal (1.2 to 3.0). `B` times
the mean degree lies between 13 and 20 for the bounded-degree families and is
about 895 for the complete graph.

**Degree or expansion?** Across families the two are confounded (`|r| <~ 0.7`
for either). Within random
regular graphs at `d = 3, 4, 5`, `B d = 17.8, 20.3, 24.3`: the depth per site
falls with `d`, but `B d` is not constant.

## Assumptions and range

- The cover time is classical; comparing it with the depth is empirical.
- Grids: `n = 6` to `64`, to `128` for cycle, prism, star, complete, tree and
  random regular; hypercube `n = 4` to `64`; row of cliques to `n = 100`.
- Where sites are inequivalent the maximum is over selected sources: all of them
  for random regular graphs and for trees up to `n = 64`.
- The exact depths used for prism and cycle stop at `n = 16`.

## Files

- `lightcone_cover.py`: the Monte Carlo; an optional argument restricts to one family.
- `analyze.py`: growth fits and ratios to measured depths.
- `mixing_factor.py`: the degree and two-constant fits.
- `working_notes.md`: chronological record, including the full discussion.
- `theory/lightcone*.tex`: the light-cone lower bounds, separate from this study.

## Running

```
# from the repository root
python families/graphs/lightcone/lightcone_cover.py           # about two minutes
python families/graphs/lightcone/analyze.py
python figures/lightcone_vs_measured.py
python families/graphs/lightcone/mixing_factor.py
```

The last three need exact depths in each family's `results/` folder, which is not
tracked: run the family scripts first.
