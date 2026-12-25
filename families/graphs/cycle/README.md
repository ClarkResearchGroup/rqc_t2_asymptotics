# Cycle graph (`graphs/cycle`)

`n` sites of local dimension `q` on a ring with nearest-neighbour couplings.
One step draws one of the `n` ring edges uniformly at random and applies a
Haar-random two-site gate to it, so one step is one gate and `T` steps are
`T/n` gates per site. This is not the periodic brickwork circuit, which has the
same graph and a fixed gate schedule. We study how fast the second moment of the
ensemble converges to that of a global Haar unitary.

The second moment reduces to a Markov chain on labels in `{0,1}^n` (one of two
local commutant elements per site), in two sectors: *weak* measures use the
*same-sign* sector alone, *strong* measures the worse of that and the *mixed*
sector (`theory/convergence_notions.tex`). A generic label has no symmetry, so
one exact row still costs `2^n` states.

## Results

Leading depth in gates per site at `q = 2`, as `n -> infinity` at fixed error
`eps`. "Derived" means obtained by an argument that is not a rigorous proof.
Full formulas are in [theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `1 - lambda_1 = (2/5)/n` | proved, exact form at every `n`, `q` |
| anticoncentration, weak relative | `5 ln n` | derived (dominant eigenvector only) |
| weak additive, measurable | `2.5 ln n` | derived; one constant in the logarithm evaluated numerically |
| strong additive, measurable | `0.83 n` | leading term derived, assuming the worst label |
| strong relative | `3.47 n` | derived (dominant eigenvector only), assuming the worst label |

The strong additive value is for `n` large at fixed `eps`. In the other order of
limits, `ln(1/eps) >> n`, it is `1.73 n`.

## Assumptions and range

- The whole same-sign spectrum and both dominant eigenvectors (same-sign and
  mixed) have exact closed forms. No constant on this family is fitted.
- Anticoncentration and weak relative error are the same quantity here: the
  worst label is all-zeros from depth `3n` on, checked for `q = 2`, `n = 7..10`.
- All rows but strong additive keep only the dominant eigenvector. No spectral-gap
  separation justifies this at large `n`; a selection rule suppresses the next
  mode, and accuracy is checked at small `n` only.
- Weak additive: at `q = 2`, `n = 14`, the large-`n` form differs from the exact
  depth by 4.4 steps.
- Strong additive: the worst label (a single zero) is checked over all labels up
  to `n = 16`. Dense exact data reach `n = 32`, a reduced walk `n = 384`, and
  `T/n^2` approaches `5/6` with an `n^(-1/2)` correction.
- Strong relative: exact depth data for `n = 8..16` only. At `eps = 1e-3`,
  `n = 8..14`, the formula is short by 1.1 to 10.0 steps; the shortfall shrinks
  as `eps` decreases.
- The `ln(1/eps) >> n` form of strong additive contains an expectation with no
  closed form; it is summed exactly to `n = 18` and sampled beyond.

## Files

- `theory.tex`: statement of the asymptotic formulas, `q = 2` table and general `q`.
- `theory_working_notes.tex`: derivations, the spectrum proof, open questions.
- `working_notes.md`, `optimizations.md`, `../../../notes/audits/cycle.md`: research log, methods, review findings.
- `reference/`: stored script output.
- `ensemble.py`: definition of one step; `phase0.py`: check against an independent construction.
- `spectrum.py`: closed-form spectrum, checked against dense diagonalisation.
- `eigenvector.py`, `mixed_eigenvector.py`: the dominant eigenvectors.
- `curve.py`, `amplitude.py`: exact depth curves and amplitudes.
- `additive.py`: weak additive error.
- `relative_strong.py`, `mixed_strong.py`: the strong measures.
- `wall_front.py`: the fixed-`eps` strong additive walk.
- `exact_dense.py`, `argmax_orbits.py`: long exact runs for larger `n`.

## Running

From the repository root, with the environment of `environment.yml`. Each script
rewrites its file in `reference/`; the longest takes about two minutes.

```sh
python families/graphs/cycle/phase0.py
python families/graphs/cycle/spectrum.py
python families/graphs/cycle/eigenvector.py
python families/graphs/cycle/mixed_eigenvector.py
python families/graphs/cycle/relative_strong.py
python -m pytest tests/test_cycle_forms.py
```
