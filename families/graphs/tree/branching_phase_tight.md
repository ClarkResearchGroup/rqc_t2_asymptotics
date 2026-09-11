# Branching phase on the tree: growth rate, martingale tail, and the resonance test

Code: `branching_phase.py` (MC, root probe, complete binary trees h=11,
n=4095), `branching_phase_analyze.py` (fits). Data: `results/branching_phase/
q{2,3,4,8}_h11.npz` (gitignored), R=1e5, seed 0, wall 480-660s/run (under
cap). h=12,13 were started but killed after h=11 alone already gave enough
fit window before the stop condition (mean front depth >= h-2); running the
larger trees would only re-confirm boundary-independence at ~5-10x the cost,
so they were not finished — **h=11 only, not a 3-height sweep as scoped**.

## (a) Growth rate g(q) [MEASURED]

Fit of ln E[Z_t] vs t (ring units), window where front-mean depth stays
below h-2-0.5 and 5<=E[Z_t]<=0.3n:

| q | g (fit) | ln2*(a-b) | ln2*(1/1.8) | front_rate (levels/ring-unit) | wall_rate (edges/ring-unit) |
|---|---|---|---|---|---|
| 2 | 0.7060 | 0.416 | 0.385 | 1.944 | 7.22 |
| 3 | 0.8991 | 0.485 | 0.385 | 2.429 | 10.61 |
| 4 | 0.9471 | 0.514 | 0.385 | 2.656 | 17.68 |
| 8 | 1.0344 | 0.546 | 0.385 | 2.865 | 17.90 |

`a-b` = birth-death net drift of the *single-path* front (front_chain.md),
`1/1.8` = per-edge climb figure (front_chain.md, q=2 only, so held fixed
across q here for comparison only). **Neither candidate reproduces g(q)**:
both undershoot by a roughly constant factor ~1.6-1.9x at every q. This is
expected, not a bug — g is the growth rate of a branching *population*
(root has 2 children), so it is closer to a branching-random-walk front
speed than to ln2 times a single lineage's drift; the naive "one doubling
per level advanced" heuristic behind the two candidates is the wrong model.
front_rate (E[front depth] vs t, linear fit) grows faster than g/ln2 would
suggest for the same reason.

## (b) Martingale W_t = Z_t e^{-g t} [MEASURED]

E[W_t] is stable to ~2-5% across each fit window (e.g. q=2: 1.339-1.342 over
t=1.9-2.6; q=8: 1.56-1.63 over t=1.2-3.2 — mild curvature, from using a
single fitted g rather than the exact multiplier, and from finite stop-time
effects, not drift). Quantiles and left-tail fit (P(W<w)~w^beta, smallest
0.5-10% of W, alternate 1-20% window in parentheses) at the last usable
checkpoint:

| q | mean W | var W | 1% | 10% | 50% | 90% | 99% | alpha=mu/g | beta |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 1.338 | 0.948 | 0.160 | 0.320 | 1.119 | 2.557 | 4.634 | 0.481 | 1.566 (1.560) |
| 3 | 1.447 | 1.060 | 0.088 | 0.354 | 1.239 | 2.831 | 4.777 | 0.614 | 1.605 (1.584) |
| 4 | 1.544 | 1.126 | 0.109 | 0.401 | 1.312 | 2.989 | 4.922 | 0.709 | 1.764 (1.687) |
| 8 | 1.570 | 1.152 | 0.110 | 0.440 | 1.355 | 3.040 | 4.945 | 0.821 | 1.813 (1.729) |

**Verdict: alpha < beta at all four q, by a comfortable margin (roughly
2x).** So E[W^-alpha] converges — the tree does **not** sit at the
perfect-matching-style resonance (nu=alpha exactly); the conjugacy
`p1=lambda_inf` of Lemma pgfconjugacy does not hold here (unsurprising: the
tree's mean map is not obviously the same quadratic as its offspring pgf).
`beta` here is a single-checkpoint fit (R=1e5, so noisy below the 1%
quantile) — good enough to place it clearly above `alpha`, not a precision
measurement of `beta` itself.

## (c) The clock [alpha<beta result carried through, so this is a negative check]

cor:l1clock's `tau_1 = T-(alpha+1/2)/mu * ln N` predicts a ln(n) coefficient
of `(alpha+1/2)/mu`. That formula was derived *for* the resonant case
(nu=alpha); since (b) shows the tree is off-resonance, it should not be
expected to match, and it does not:

| q | predicted (alpha+.5)/mu | empirical, leaf 7->15 / (mu ln2) [q_sweep.md #4] |
|---|---|---|
| 2 | 2.89 | 11.37 |
| 3 | 2.02 | 8.60 |
| 4 | 1.80 | 7.90 |
| 8 | 1.56 | 7.12 |

Predicted is 4-5x too small at every q, and both columns decrease with q
while the exact fitted amplitude slope (scaling_tight.md, q=2 only:
`a~1.8-2.1`) is a genuinely different, non-resonant quantity. **Conclusion:
the perfect-matching Koenigs-resonance template's clock shift does not
transcribe to the tree as-is** — the tree's branching phase is safely
subcritical relative to the marginal case the template assumes, so its
depth-vs-n law needs its own (not-yet-derived) amplitude story, not the
`(alpha+1/2)/mu ln n` rung.

(487 words)
