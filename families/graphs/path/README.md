# Path graph (`graphs/path`)

`n` sites of local dimension `q` on an open chain with nearest-neighbour
couplings. One step draws one of the `n-1` edges uniformly at random and applies
a Haar-random two-site gate to it, so one step is one gate and `T` steps are
`T/n` gates per site. This is not the open brickwork circuit, which has the same
graph and a fixed gate schedule. We study how fast the second moment of the
ensemble converges to that of a global Haar unitary.

The second moment reduces to a Markov chain on labels in `{0,1}^n` (one of two
local commutant elements per site), in two sectors: *weak* measures use the
*same-sign* sector alone, *strong* measures the worse of that and the *mixed*
sector (`theory/convergence_notions.tex`).

## Results

Leading depth in gates per site at `q = 2`, as `n -> infinity` at fixed error
`eps`. "Derived" means obtained by an argument that is not a rigorous proof.
Full formulas are in [theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `1 - lambda_1 = (1/5)/(n-1)` | proved, exact form at every `n`, `q` |
| anticoncentration | `5 ln n` | derived (dominant eigenvector only) |
| weak additive, measurable | `2.5 ln n` | derived (dominant eigenvector only) |
| weak relative | `5 ln n` | derived (dominant eigenvector only) |
| strong additive, measurable | `1.67 n` | leading term derived, assuming the worst label |
| strong relative | `6.93 n` | derived from the top two eigenvectors, as `eps -> 0` at fixed `n` |

The strong additive value is for `n` large at fixed `eps`. In the other order of
limits, `ln(1/eps) >> n`, it is `3.47 n`. Anticoncentration and weak relative
depths differ by only `O(1/n)` steps.

## Assumptions and range

- The spectrum and the dominant eigenvectors of both sectors are exact closed
  forms at every `n`. No constant on this family is fitted.
- The amplitude formulas are checked for `q = 2,3,5,7`: weak measures for
  `n = 32..512`, strong for `n = 32..192` (`n = 160` at `q = 7`).
- Keeping only the leading eigenvectors underestimates the amplitude. At `q = 2`
  the effect on depth is about 3% for the weak measures and below 0.4% for the
  strong ones. The amplitude deficit saturates near 34% (weak) and grows like
  `n` (strong). These estimates are not compared with exact data above `n = 14`.
- The next eigenvector is invisible at small `n` by reflection symmetry, so
  agreement at `n <= 12` does not test the truncation at large `n`.
- Strong additive: the worst label (a single zero at one end) is checked over
  all labels at `n = 8`. The exact one-wall walk reaches `n = 768`, and `T/n^2`
  approaches `5/3` with an `n^(-1/2)` correction.
- Strong relative: exact data for `n = 4, 6, 8` only; at fixed `eps` it rests
  on the two-eigenvector truncation.

## Files

- `theory.tex`: statement of the asymptotic formulas, `q = 2` table and general `q`.
- `theory_working_notes.tex`: derivations, the spectrum proof, open questions.
- `working_notes.md`, `optimizations.md`, `../../../notes/audits/path.md`: research log, methods, review findings.
- `reference/`: stored script output.
- `ensemble.py`: definition of one step; `phase0.py`: check against an independent construction.
- `spectrum.py`: closed-form spectrum; `eigenvector.py`: dense eigensolve used as a check.
- `wall_form.py`, `mixed_form.py`: exact eigenvectors, same-sign and mixed.
- `asymptotics.py`: large-`n` amplitudes and the constants of `theory.tex`.
- `phase1.py`, `additive.py`, `deliverables.py`: exact curves and depth formulas.
- `wall_front.py`: the fixed-`eps` strong additive walk.
- `rank_r_ablation.py`, `exact_addstrong_check.py`: truncation checks.

## Running

From the repository root, with the environment of `environment.yml`. Output goes
to the untracked `results/`; `phase0.py` and `asymptotics.py` also rewrite
`reference/`.

```sh
mkdir -p families/graphs/path/results         # not created by every script
python families/graphs/path/phase0.py         # check against an independent construction
python families/graphs/path/spectrum.py       # closed-form spectrum
python families/graphs/path/wall_form.py      # same-sign eigenvector
python families/graphs/path/mixed_form.py     # mixed-sector eigenvector
python families/graphs/path/asymptotics.py    # large-n amplitudes, about 12 s
python -m pytest tests/test_path_asymptotics.py
```
