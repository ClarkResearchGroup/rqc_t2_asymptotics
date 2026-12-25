# Brickwork, periodic boundary

`n` qudits of local dimension `q` on a ring, `n` even. Layers of independent
Haar two-site gates alternate between two perfect matchings:

    (0,1) (2,3) ... (n-2,n-1)   then   (1,2) (3,4) ... (n-1,0)

One step is one layer of `n/2` gates, so a depth in gates per site is half the
depth in layers. The layer order is deterministic, so the depth-`T` circuit is an
ordered product and not a power of one operator. Odd `n` (and `n = 2`) is
rejected. The graph family `graphs/cycle` has the same connectivity but draws one
random bond per step.

## Results

Leading depth in gates per site at `q = 2`, to reach error `eps`. The error
measures are defined in `theory/convergence_notions.tex`. The full formulas,
including the dependence on `eps` and the derivations, are in
[theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | decay rate `ln(625/256) = 0.893`; `lambda_1 = (256/625) cos^4(pi/n)` per period | proved (Deneris et al.) |
| anticoncentration | `2.24 ln n` | leading term proved (Dalzell et al.); constant derived |
| weak relative | `2.24 ln n` | derived |
| weak additive, weak measurable | `1.12 ln n` | derived |
| strong additive, strong measurable | `0.42 n` | derived |
| strong relative | `1.55 n` | derived |

"Derived": an asymptotic calculation checked numerically, not a rigorous proof.

## Assumptions and range

- `n` even. A one-site rotation maps one layer onto the other, so the rows hold
  at both depth parities.
- Every row except the gap and anticoncentration uses a worst-case input label
  that was found numerically and is not proved, checked to `n = 40`.
- The `ln n` rows hold along paths with `ln(1/eps) = o(n^2)`. Strong additive is
  quoted at fixed `eps`; for `ln(1/eps) >> n` its coefficient of `n` changes.
- Weak additive uses a chi-squared closure whose finite-`n` error is measured,
  not derived. The `O(1)` offset in strong additive is also numerical.
- Exact data used for the checks reach `n = 40`, with single-label runs at
  `n = 44, 48, 52` in `../exact_results/compressed/`.

## Prior work

- The anticoncentration depth `ln n / ln(5/4)` layers agrees with Dalzell,
  Hunter-Jones and Brandao (arXiv:2011.12277), who prove it for the ring.
- The spectral gap is from Deneris, Bermejo, Braccia, Cincio and Cerezo
  (arXiv:2408.11201). The closed-chain gap is the square of the open-chain one.

## Files

- `theory.tex`: formulas, derivations and accuracy checks.
- `wall_pair.py`: the two-domain-wall formulas; checks them against the exact
  data and rewrites `reference/asymptotics.json`.
- `ensemble.py`: layer cycle, even-`n` guard, assumption predicates and the
  closed-form gap.
- `phase0.py`: checks the propagator against an independent construction, and
  the rotation symmetry.
- `phase1.py`: exact depth curves for small `n`.
- `forms.py`: measured amplitude ratios between error measures.
- `tn_phase.py`: matrix-product-state depth curves up to `n = 40`. The bond
  dimension grows with `n` on a ring, unlike on the open chain.
- `tn_leader.py`: maximum over all labels for small `n`, by the same route.
- `reference/`: the stored values the documents use.
- `theory_working_notes.tex`, `working_notes.md`, `optimizations.md`: working
  record and implementation notes.
Shared code is one level up: [../README.md](../README.md).

## Running

From the repository root:

    python families/brickwork/periodic_boundary/wall_pair.py
    python families/brickwork/periodic_boundary/phase0.py      # about 55 s
    python families/brickwork/periodic_boundary/phase1.py      # n = 4..12, about 45 s
    python families/brickwork/periodic_boundary/tn_phase.py    # n = 4..40, about 50 s
    python families/brickwork/periodic_boundary/tn_leader.py   # about 60 s
    python families/brickwork/periodic_boundary/forms.py       # about 30 s
