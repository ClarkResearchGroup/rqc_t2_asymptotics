# LPS (Lubotzky-Phillips-Sarnak) graphs

**Ensemble.** `X^{p,r}` is a `(p+1)`-regular Ramanujan Cayley graph, with one
qubit per vertex (Lubotzky, Phillips and Sarnak, "Ramanujan graphs",
*Combinatorica*, 1988). One step (layer) draws a single edge uniformly at random
and applies one Haar-random two-site gate, so a step is one gate and `T` steps
are `T/n` gates per site.

**Notation.** The literature writes `X^{p,q}`. Here the second prime is `r`,
because `q` is the local dimension everywhere in this repository.

**Construction.** `p` and `r` are distinct odd primes with `p = 1 mod 4`.

1. Take the `p+1` integer solutions of `p = a0^2 + a1^2 + a2^2 + a3^2` with `a0`
   odd and positive and `a1, a2, a3` even.
2. Map each to a 2x2 matrix mod `r`. This gives a symmetric generating set `S`.
   For `r = 1 mod 4` the map uses `sqrt(-1) mod r`, as in the original paper; for
   `r = 3 mod 4` the code uses a pair `(x, y)` with `x^2 + y^2 + 1 = 0 mod r`.
3. If `p` is a square mod `r`, the graph is `Cay(PSL(2,r), S)` on
   `n = r(r^2-1)/2` vertices; otherwise it is the bipartite graph
   `Cay(PGL(2,r), S)` on `n = r(r^2-1)` vertices.

Every non-trivial adjacency eigenvalue has `|lambda| <= 2 sqrt(p)`. If the group
is too small to hold `p+1` distinct neighbours, `ensemble.py` raises an error.

## Results

No asymptotic depth formula is given. The only computed member is `X^{5,3}`
(6-regular, bipartite, `n = 24`), at `q = 2`:

| quantity | value | status |
|---|---|---|
| spectral gap | `lambda_1 = 0.9547579`, `n(1 - lambda_1) = 1.0858` | exact |
| odd parity class | `lambda_2 = 0.954750` | exact |
| anticoncentration, weak relative | slowest label `b = 0` | among 28 sampled labels |
| strong additive | slowest is a label with a single 0 bit, mixed sector | among 28 sampled labels |

A *label* `b` is one bit per site, indexing a state of the second-moment chain.
For every `X^{5,r}`, `0.4 <= n(1 - lambda_1) <= 1.1089 + 3n 2^-n`.
Amplitudes and errors at fixed depth are in [theory.tex](theory.tex).

## Assumptions and range

- One size only. The next member with `p = 5` is `X^{5,13}` (`n = 2184`), which
  is out of reach, so no `n`-dependence can be fitted.
- The maximum over all `2^24` labels is not searched.
- The gap needs no sampling: it is attained by a function invariant under the
  full automorphism group (order 1152), so the reduced chain gives it exactly.

## Files

- `ensemble.py`: the construction, layers.
- `autgroup.py`: the automorphism group as site permutations.
- `lumped.py`: exact symmetry-reduced propagation of one label.
- `eig_lumped.py`: eigenvalues of the reduced chains.
- `sweep.py`: the 28-label sweep.
- `evec_shape.py`: shape of the leading eigenvector.
- `rank_r_sweep_local.py`: truncated-eigenvector depths for several families.
- `theory.tex`: partial results. `theory_working_notes.tex`: assumption checks.
- `optimizations.md`: performance notes. `working_notes.md`: chronological record.

## Running

From the repository root:

```
python -m pytest tests/test_lps_ensemble.py
python -m families.graphs.lps.autgroup
python -m families.graphs.lps.eig_lumped
```

The `n = 24` chains have up to 383,360 states. Output goes to `results/`, which
is not tracked.
