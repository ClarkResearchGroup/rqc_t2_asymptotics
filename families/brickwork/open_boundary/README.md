# Brickwork, open boundary

`n` qudits of local dimension `q` on an open chain. Layers of independent Haar
two-site gates alternate between two sets of bonds:

    (0,1) (2,3) (4,5) ...   then   (1,2) (3,4) (5,6) ...

One step is one layer, `(n-1)/2` gates on average, so a depth in gates per site
is about half the depth in layers. The layer order is deterministic. The family
`graphs/path` has the same connectivity but draws one random bond per step.

## Results

Leading depth in gates per site at `q = 2`. The error measures are defined in
`theory/convergence_notions.tex`; full formulas, with the dependence on the
target error `eps`, are in [theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | decay rate `ln(25/16) = 0.446`; `lambda_1 = (16/25) cos^2(pi/n)` per period | proved (Deneris et al.) |
| anticoncentration | `2.24 ln n` | derived |
| weak relative | `2.24 ln n` | derived |
| weak additive, weak measurable | `1.12 ln n` | derived |
| strong additive, strong measurable | `0.833 n` | derived |
| strong relative | `3.11 n` | derived |

"Derived": an asymptotic calculation checked numerically, not a rigorous proof.

## Assumptions and range

- `n` even, and odd depth in layers. At even depth the ensemble is not invariant
  under reversing the circuit, and the strong-measure reduction does not apply.
- Every row except the gap and anticoncentration uses a worst-case input label
  that was found numerically and is not proved: checked to `n = 36` for the weak
  measures and `n = 34` for the strong ones.
- The `ln n` rows hold along paths with `ln(1/eps) = o(n^2)`. Strong additive is
  quoted at fixed `eps`; for `ln(1/eps) >> n` its coefficient of `n` changes.
- Weak additive uses a Gaussian closure whose `O(1/n)` error is measured, not
  derived. The `O(1)` offset in strong additive is also numerical.
- The anticoncentration sum over modes is compared with matrix-product-state
  depths up to `n = 1536` (`q = 2`) and `n = 256` (`q = 3`).

## Prior work

- The anticoncentration depth `ln n / ln(5/4)` layers agrees with Dalzell,
  Hunter-Jones and Brandao (arXiv:2011.12277), who prove it for the ring.
- The spectral gap is from Deneris, Bermejo, Braccia, Cincio and Cerezo
  (arXiv:2408.11201).
- Thabet, Teng, Puig, Holmes and Angrisani (arXiv:2612.34759) prove an
  `O(log(n/eps))` upper bound for the open chain, about twice the leading term
  here.
- Belkin, Allen and Clark (arXiv:2510.23726) give a semi-empirical
  `f(n,q,eps)`. It equals the `eps -> 0` limit at fixed `n` of the mode sum here.
  At large `n` with `ln(1/eps) = o(n^2)` we find a depth larger by
  `ln(pi^2/8)/ln((q^2+1)/(2q))` layers, 0.94 at `q = 2`; see
  [wall_band_notes.md](wall_band_notes.md).

## Files

- `theory.tex`: formulas, derivations and accuracy checks.
- `wall_band.py`: the mode sums and closed forms; checks them against the exact
  data and rewrites `reference/asymptotics.json`.
- `wall_band_notes.md`: the one-domain-wall calculation behind `wall_band.py`.
- `ensemble.py`: layer cycle, assumption predicates and the closed-form gap.
- `phase0.py`, `phase1.py`: check the propagator; exact curves for small `n`.
- `spectrum.py`: checks the product form of the period spectrum, `n = 4..12`.
- `forms.py`: measured amplitude ratios between error measures.
- `tn_phase.py`, `tn_leader.py`: matrix-product-state curves up to `n = 256`;
  maximum over all labels at small `n`.
- `reference/`: the stored values the documents use.
- `theory_working_notes.tex`, `working_notes.md`, `optimizations.md`: working
  record and implementation notes.
Shared code is one level up: [../README.md](../README.md).

## Running

From the repository root:

    python families/brickwork/open_boundary/wall_band.py
    python families/brickwork/open_boundary/phase0.py      # about 40 s
    python families/brickwork/open_boundary/phase1.py      # n = 4..12, about 80 s
    python families/brickwork/open_boundary/spectrum.py    # about 40 s
    python families/brickwork/open_boundary/tn_phase.py    # n = 4..256, about 70 s
    python families/brickwork/open_boundary/tn_leader.py   # about 100 s
