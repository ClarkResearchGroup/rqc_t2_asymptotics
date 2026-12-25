# Star graph (`graphs/star`)

`n` sites of local dimension `q`: a hub (site 0) joined to `n-1` leaves, with
no leaf-leaf couplings. One step draws one of the `n-1` spokes uniformly at
random and applies a Haar-random two-site gate to it, so one step is one gate
and `T` steps are `T/n` gates per site. We study how fast the second moment of
this ensemble converges to that of a global Haar unitary.

The second moment reduces to a Markov chain on labels `a` in `{0,1}^n`, in two
sectors: *weak* measures use the *same-sign* sector alone, *strong* measures the
worse of that and the *mixed* sector (`theory/convergence_notions.tex`).
Sweeping the spokes in a fixed cyclic order is a separate family,
`families/spiral_staircase`.

## Results

Leading depth in gates per site at `q = 2`, as `n -> infinity` at fixed error
`eps`. "Derived" means obtained by an argument that is not a rigorous proof.
Full formulas, with the constants inside the logarithms, are in
[theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `1 - lambda_1 = (3/4)/n` | leading constant proved |
| anticoncentration | `(4/3) ln n` | derived |
| weak additive, measurable | `(2/3) ln n` | derived; worst label checked numerically |
| weak relative | `(4/3) ln n` | derived; worst label found numerically |
| strong additive, measurable | `1.00 ln n` | derived form with two fitted constants inside the logarithm; worst label found numerically |
| strong relative | `1.85 n` | derived (dominant eigenvector only); exact data still approaching it |

Anticoncentration and weak relative error share the leading term but differ by
about 2.2 gates per site, from the constant inside the logarithm.

## Assumptions and range

- The dominant same-sign eigenvector has a closed form at large `n` with no
  fitted constant (checked for `q = 2,3,4,5`, `n = 16..448`); anticoncentration
  and the weak rows follow from it.
- Worst label, weak relative: measured at `q = 2`, `eps = 1e-2`, over all labels
  for `n = 12..60` and a subset up to `n = 448`.
- Weak additive: label checked for `q = 2,3,4`, `n = 8..24` (there is an exception
  at `q = 4`, `n = 6`); depth checked at `q = 2` up to `n = 448`.
- Strong additive: label checked for `q = 2,3,4`, `n = 6..40`. The two constants
  are fitted over a finite window up to `n = 256`. At `q = 2`, `eps = 1e-2`,
  with the exact gap, formula over exact depth is `1.0115, 1.0025, 1.0002,
  0.9991` at `n = 16, 24, 32, 40`.
- Strong relative: exact data for `q = 2`, `n = 6..40`; measured over predicted
  depth rises from `0.854` to `0.924`.

## Prior work

The leading spectral gap, `(1 - q^-2)/n`, agrees with the semiclassical value of
Mittal and Hunter-Jones (arXiv:2310.19355). Convergence on the star is also
studied by Belkin, Allen and Clark (arXiv:2510.23726).

## Files

- `theory.tex`: statement of the asymptotic formulas, `q = 2` table and general `q`.
- `theory_working_notes.tex`: derivations, the gap proof, open questions.
- `working_notes.md`, `optimizations.md`, `../../../notes/audits/star.md`: research log, methods, review findings.
- `reference/`, `figures/`: pinned exact values; plots of exact data against the formulas.
- `reduced.py`, `gate_reduced.py`: the symmetry-reduced chain and its check against the dense `2^n` calculation.
- `spectrum.py`, `eigenvector.py`, `amplitude.py`, `qdep.py`: gap, eigenvector, amplitudes, `q` dependence.
- `phase0.py`, `phase1.py`, `notions_all.py`: correctness check, exact depth curves, all measures.
- `additive.py`, `additive_strong.py`: the weak and strong additive formulas.
- `strong_reach.py`, `additive_strong_reach.py`, `cluster_reach.py`: exact depths at larger `n`;
  `quenched.py`, `quenched_cover.py`: variant with one fixed random spoke sequence.

## Running

From the repository root, with the environment of `environment.yml`. Output goes
to the untracked `results/`; some scripts also rewrite files in `reference/`.

```sh
python families/graphs/star/phase0.py            # check against an independent construction
python families/graphs/star/eigenvector.py       # closed-form eigenvector and checks
python families/graphs/star/notions_all.py 40    # all measures up to n = 40
python families/graphs/star/additive_strong.py   # strong additive; needs the line above
python -m pytest tests/test_star_additive_strong.py
```
