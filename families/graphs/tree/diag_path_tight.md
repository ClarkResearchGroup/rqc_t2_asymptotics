# Depth along the path eps = e^{-y h}: derived law, and the one open factor

Root probe, complete binary tree of height h (n = 2^{h+1} - 1), time t in
ring units (gates/(n-1)). Labels: **D** derived, **E** exact,
**MC** Monte Carlo of the true support chain, **M** model, **H** heuristic.
Code: `diag_path.py`, `cover_mc.py`; data in `results/diag_path/`,
`results/cover_mc/` (gitignored).

## 1. Formula (D, given the window chain)

The front's descent is a binary branching random walk whose per-edge
crossing time is the window-chain Markov-additive process of
`prediction_s.py`, with L(θ) = ln ρ(θ). Upper deviations of a BRW maximum
are set by the first moment, so along eps = e^{-y h}:

    T/(n-1) = h c(y) + O(ln h),   sup_θ [θ c − L(θ)] − ln 2 = y,

with local decay rate θ*(y), the maximiser. y -> 0 gives the BRW speed v*.
The formula holds while θ* < μ; this needs y < 3.8 (q=4) or y < 4.3 (q=3).
At q=2 the window tail rate is below μ for w >= 5, so there is no edge at
finite y. c(y) is converged in the window size w at q=3,4, and creeps up by
0.1% per window site at q=2.

| q | v* | s* | c(0.5) | c(1) | c(2) | θ*(1) |
|---|---|---|---|---|---|---|
| 2 | 5.563 | 0.258 | 7.41 | 9.16 | 12.52 | 0.291 |
| 3 | 3.703 | 0.423 | 4.82 | 5.846 | 7.794 | 0.497 |
| 4 | 3.218 | 0.501 | 4.15 | 5.014 | 6.628 | 0.597 |

## 2. Cover time of the true dynamics follows c(y) (MC)

tau = the first time every leaf has been in the support. MC to h = 11
(n = 4095). The secant slopes of t_y(h) rise toward c(y) from below. At
h = 9-11 they are 2-4% under it, and the gap is still closing roughly
like 1/h. Fitting t = c h + a + b ln h over h >= 4 recovers c(y) to 1-3%
at y = 0.5 and 0.75 (q = 2,3,4), and to 1-6% at y = 1. The window-chain
model's finite-h increments match the MC increments to 1-3%.

## 3. Exact eps follows θ*(y) in rate, not yet c(y) in level (E)

- **Rate.** At fixed y the exact local decay rate falls monotonically to
  within about 1% of θ*(y) at h = 4, at q = 2,3,4 and y >= 0.5 (worst
  case: q = 2, y = 2, 4% high).
- **Level.** The exact per-level increment at h = 4 is 5-12% below c(y).
- **Cover tail vs eps.** P(tau > t) exceeds eps/2 by a ratio R that grows
  with h. At y = 1, R is 2.9/3.1/3.4 (q=2), 2.0/2.5/2.9 (q=3) and
  1.5/1.9/2.3 (q=4) at h = 2/3/4.
- **Link to θ (H).** ln R grows by 0.04-0.26 per level. The amplitude
  factor θ (`ttn_dmrg_tight.md`) has ln(1/θ) growing by 0.13-0.26 per
  doubling over the same trees; the two sizes match.

## 4. The open factor is a sqrt(N) hiding effect (H, supported by MC)

Under π each leaf is identity w.p. 1/q^2, independently. So a deviation
made of a few unreached leaves, at unknown positions among N ~ 2^h, is
hidden in binomial noise. TV then scales like (expected number of
unreached leaves)/sqrt(N), not like P(cover > t). Along the path this
replaces c(y) by c(y - ln2/2): the depth is reached when about sqrt(N)
leaves remain, not none.

Test (`count_tv.py`, MC of the true chain, h <= 10). The TV of the
identity-leaf count K is a rigorous lower bound on eps. At h = 2-4 it
captures 0.91-1.00 of the exact eps at q = 3, 4, but only 0.99/0.85/0.75
at q = 2. Results at h = 8-10:

| q | y | TV_K increment (MC) | c(y - 0.347) (M) | c(y) (M) |
|---|---|---|---|---|
| 2 | 0.25 | 5.05 +- 0.02 | 5.18 | 6.51 |
| 3 | 0.25 | 3.40 +- 0.01 | 3.47 | 4.27 |
| 4 | 0.25 | 2.96 +- 0.01 | 3.02 | 3.70 |
| 2 | 0.5 | 5.9 +- 0.4 | 6.15 | 7.41 |

- The increments sit within 3% below c(y - ln2/2), still rising.
- They are 20-25% below c(y).
- ln[P(cover > t)/TV_K] grows by 0.24-0.33 per level, against the
  predicted 0.347, and is still rising.
- The gap t_cover - t_TV grows at 80-90% of c(y) - c(y - ln2/2).

## 5. Status

Working law along eps = e^{-y h}: T/(n-1) = h c(y - ln2/2) + O(ln h),
with c from the window chain and no fitted constants. Support: the MC
lower bound approaches it from below to 3% at h = 10. Open:
- a proof of the sqrt(N) step;
- the q=2 capture fraction of the leaf-count statistic;
- the same factor predicts θ ∝ n^{-1/2} at large n, i.e. ln2/2 off s(q)
  in the eps -> 0 regime. Untested; the frozen prediction is unchanged.
