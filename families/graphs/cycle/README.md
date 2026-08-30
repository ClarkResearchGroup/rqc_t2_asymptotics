# Cycle graph

**Status:** Phase 0 + 0b passed; Phase 1 exact to `n = 12` (dense) and `n = 20`
(single row); **the same-sign spectrum is solved in closed form**.
**Aliases elsewhere:** `circle`

## Definition

Interaction graph is a cycle — a closed ring of nearest-neighbour couplings.
One layer draws a **single edge uniformly from the `n` ring edges** and applies
one Haar two-site gate (`LAYER_RULE = edge_averaged`). Same caveat as `path`:
distinguished from periodic brickwork by scheduling, not by the graph.

**One layer is one gate here**, so the circuit-size variable `s` and the layer
count `T` coincide (`PATTERN.md` §0.7). Depths are therefore `Theta(n log n)`,
and the natural reporting variable is **gates per site, `T/n`**.

## The headline result

Every one of the `2^n` same-sign eigenvalues is
`lambda(W) = 1 - sum_{k in W} eps_k` with `|W|` **even** and
`eps_k = [1 + 2c cos(theta_k)]/n`, `c = q/(q^2+1)` — the momenta periodic for
one parity block and antiperiodic for the other. **The cycle is two
free-fermion rings.** Verified eigenvalue by eigenvalue against the dense route
at `n = 4..12`, `q = 2, 3`, worst deviation `7.1e-15`. Hence

```
lambda_1(n,q) = 1 - 2[1 - 2c cos(pi/n)]/n
```

and, by the sector similarity, the same number in both sectors. **The
eigensolver is retired on this family.** See `theory.tex`.

## Files

- `theory.tex` — the formulas, their status tags and verified ranges, the
  assumptions, the open questions, and the **refuted** list.
- `ensemble.py` — what one layer is, and what it is not.
- `phase0.py` — Phase 0 and 0b: the gate against the independent construction,
  and three deliberate corruptions with their margins.
- `spectrum.py` — the closed-form spectrum, gated against the dense `2^n`
  route, with its own teeth.
- `curve.py` — Phase 1.1/1.2/2.1: the exact depth curve over all `2^n` labels,
  the argmax table with tie counts, floor-and-plateau.
- `amplitude.py` — 2.5/2.7: the momentum selection rule, and `A(n)` by
  single-row propagation with closed-form contamination rates.
- `reference/*.json` — the artifacts each of the above writes. The JSON is the
  result; the printout is a view.
- `optimizations.md` — what the code does cleverly, and why.
- `working_notes.md` — the long append-only record.
- `auditor_suggestions.md` — correctness and speed findings.

## Two things to know before extending this

**There is no per-row symmetry reduction.** `Stab(b)` is trivial for generic `b`
on a ring, so states per row stay `2^n` — measured orbit count at `n = 6` is
64 of 64. The only saving is in the *number* of distinct rows. `complete` and
`star` do reduce; this family does not.

**Rank 1 is sufficient here and asymptotically vacuous, and both halves have to
be quoted.** `g_out(1) ~ 8 pi^2 c/n^3` decays, so there is no legal rank by
`PATTERN.md` §0.3's spectral test — yet the exact curve is a single exponential
to `8e-4` at `n = 10`, because a momentum selection rule makes `c_2` at the
dominant label **exactly zero**. The plateau spread grows with `n`
(`1.00003` at `n=6` to `1.011` at `n=18`) and the handover depth is `Theta(n^4)`
against a depth-to-reach of `Theta(n log n)`, crossing over near `n = 12`.

## Notes

Upstream calls this family `circle`; the alias is translated on import by
`shared.registry.translate` and never appears in code or filenames here.
