# Complete graph (`graphs/complete`)

The interaction graph is the complete graph on `n` sites. One layer draws a
single edge uniformly from the `n(n-1)/2` edges and applies one independent Haar
two-site gate to it, so one layer is one gate. Layers are independent, and the
depth-`T` moment operator is the `T`-th power of one layer. Sites have local
dimension `q` (`q = 2` below). Unlike
[`perfect_matching`](../../perfect_matching/), which uses the same graph, gates
are not applied in parallel.

## Results

Leading depth to reach error `eps`, in gates per site at `q = 2`. Full formulas
are in [`theory.tex`](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `1 - lambda_1 = 18/(5(3n+2))`; rate `r = 6/5` | `r = 6/5` proved ([gap_lower_bound.tex](../../../theory/gap_lower_bound.tex)); finite-`n` form derived |
| anticoncentration | `0.83 ln n` | leading term proved (Dalzell et al.); constant derived |
| weak additive, measurable | `0.42 ln n` | derived |
| weak relative | `0.83 ln n` | derived; agrees with anticoncentration at leading order |
| strong additive, measurable | `1.25 ln n` | formal (non-rigorous) derivation, checked numerically |
| strong relative | `1.16 n` | proved at `q = 2` ([gap_lower_bound.tex](../../../theory/gap_lower_bound.tex), `cor:glstrongrel`) |

"Derived" means an asymptotic argument with no fitted leading constant, not a
proof. The measurable error equals the additive error exactly (second moments
only).

## Assumptions and range

The layer commutes with site permutations, so every quantity reduces exactly to
a chain on Hamming-weight classes; no `2^n` array is needed. The formulas rest
on the leading one or two eigenmodes and on a worst-case label found
numerically.

- Spectral gap: `n = 32..8192`.
- Eigenvectors: `n = 32..1024` (same-sign sector), `n = 32..256` (mixed),
  `q = 2..5`.
- Strong additive: `n = 64..4096`, `q = 2..5`, `eps` in `{0.1, 0.01, 0.001}`.
  `K(q) = 1.25` is matched to 0.3% by successive doubling. The `O(1)` term in
  gates per site depends on `eps` and is not included above.
- Strong relative: amplitude checked for `n = 12..256`, `q = 2..5`.
- Open: the `O(1)` term of the weak amplitude at general `q`, and a proof of the
  strong additive depth law.

## Prior work

The leading anticoncentration depth `(5/6) n ln n` gates agrees with Dalzell,
Hunter-Jones and Brandao, "Random quantum circuits anti-concentrate in log
depth" (arXiv:2011.12277). The spectral gap `6/(5n)` agrees with Brown and Viola
(arXiv:0910.0913).

## Files

- `theory.tex`: the formulas, their derivations and their accuracy.
- `theory_working_notes.tex`, `working_notes.md`: longer derivations and the research log.
- `optimizations.md`: how the exact computations are made fast.
- `ensemble.py`: definition of the layer.
- `chains.py`: the exact reduced chains. `gate.py`, `phase0.py`: their checks
  against the full `2^n` and independent computations.
- `spectral.py`: spectral gaps. `eigenvector.py`, `mixed_eigenvector.py`:
  closed-form eigenvectors in the two sectors.
- `phase1.py`: exact depth curves and worst labels. `amplitude.py`: the composed
  anticoncentration formula.
- `additive.py`, `additive_strong.py`: additive errors and the strong depth law.
- `relative_strong.py`: the strong relative error.
- `readouts.py`, `reach.py`, `margin_point.py`, `rank_ablation.py`: consistency,
  numerical-range and truncation checks.
- `reference/*.json`: recorded results. `figures/`: the figures in `theory.tex`.

## Running

From the repository root. Scripts rewrite files in `reference/` or `results/`.

```
python families/graphs/complete/phase0.py
python families/graphs/complete/gate.py
python families/graphs/complete/spectral.py
python families/graphs/complete/phase1.py 4 6 8 12 16 20 24 32 40 48 64
python families/graphs/complete/eigenvector.py
python families/graphs/complete/additive_strong.py
python figures/form_complete.py
```
