# Depth along the path eps = e^{-y h}

Root probe (error from the query label that is non-identity only at the root), complete binary tree of height h (n = 2^{h+1} - 1), time t in
gates/(n-1). Labels: **D** derived, **E** exact, **MC** Monte Carlo of the
true support chain, **M** model, **H** heuristic. Code: `diag_path.py`,
`cover_mc.py`, `count_tv.py`, `count_tv2.py`, `duality_check.py`.

## 1. First-moment law (D, given the window chain)

The front's descent is a binary branching random walk (BRW) whose per-edge
crossing time is the window-chain Markov-additive process of
`prediction_s.py`, with L(θ) = ln ρ(θ). BRW upper deviations are set by the
first moment, so along eps = e^{-y h}:

    T/(n-1) = h c(y) - O(ln h),   sup_θ [θ c − L(θ)] − ln 2 = y,

with maximiser θ*(y), the local decay rate; y -> 0 gives the BRW speed v*.
It holds while θ* < μ: y < 3.8 (q=4), y < 4.3 (q=3). At q=2 the window
tail rate is below μ for w >= 5, so there is no edge at finite y. c(y) is
converged in window size w: to 5 digits at q=4 by w=5; at q=2 the w=6
values are 0.014-0.026% below the w -> infinity limit (w <= 10,
`cw_*.py`). Bath depth D matters at q=2 only (`cw_depth.py`): c is
not monotone in D (6.507, 6.421, 6.453 at D=1,2,3, y=0.25), and an
additive extrapolation gives c(0.25) = 6.47 ± 0.01 and c(0.5) = 7.31 ±
0.01, i.e. 0.5-1.4% below D=1. At q=4, D moves c by <= 0.05%. So the q=2
c values carry about 1% model uncertainty.
The tables below are at D=1, w=6; `theory.tex` quotes q=2 at D=4.

| q | v* | s* | c(0.5) | c(1) | c(2) | θ*(1) |
|---|---|---|---|---|---|---|
| 2 | 5.563 | 0.258 | 7.41 | 9.16 | 12.52 | 0.291 |
| 3 | 3.702 | 0.423 | 4.82 | 5.846 | 7.794 | 0.497 |
| 4 | 3.218 | 0.501 | 4.15 | 5.014 | 6.628 | 0.597 |

## 2. Cover time follows c(y) (MC)

tau = first time every leaf is in the support. MC to h = 11 (n = 4095).
Secant slopes of t_y(h) rise toward c(y) from below; at h = 9-11 they are
2-4% under it, the gap closing roughly like 1/h. Fitting
t = c h + a + b ln h over h >= 4 recovers c(y) to 1-3% at y = 0.5 and 0.75
(q = 2,3,4), and to 1-6% at y = 1. Window-chain finite-h increments match
MC increments to 1-3%.

## 3. Exact local rate follows θ*(y); the level approaches c(y) slowly (E)

- **Rate.** The exact local decay rate falls monotonically to within about
  1% of θ*(y) at h = 4, for q = 2,3,4 and y >= 0.5 (worst: q = 2, y = 2,
  4% high).
- **Level.** The exact per-level increment at h = 4 is 5-12% below c(y).
- **Cover tail vs eps.** P(tau > t) exceeds eps/2 by a ratio R growing with
  h. At y = 1, R is 2.9/3.1/3.4 (q=2), 2.0/2.5/2.9 (q=3), 1.5/1.9/2.3
  (q=4) at h = 2/3/4.
- **Link to θ (H).** ln R grows by 0.04-0.26 per level; ln(1/θ), with θ the
  amplitude factor (`ttn_dmrg_tight.md`), grows by 0.13-0.26 per doubling.

## 4. Exact duality expansion (D, `duality_check.py`, verified at n=7, q=2,3,4)

g_t = h_t - 1 = sum_{A nonempty} c_t(A) chi_A, with chi_v = q^2 1{b_v id} - 1
and c_t(A) = q^2/(q^2-1) P(A subset I_t) >= 0. I_t is a Markov chain on
subsets, the dual uncovered set started from V minus the probe. The chi_A
are orthogonal under π, so eps = E_π|g_t| is a sum of local mean-zero
terms: it counts local patterns, not just P(cover > t).

## 5. Leaf hiding at intermediate h; unreached subtrees restore c(y)

**Leaf hiding (H, supported by MC).** Under π each leaf is identity w.p.
1/q^2, independently. A few unreached leaves among N ~ 2^h, at unknown
positions, hide in binomial noise: TV scales like (expected number of
unreached leaves)/sqrt(N). Were leaves the only signal, c(y) would become
c(y - ln2/2), the depth being reached when about sqrt(N) leaves remain.

`count_tv.py` (MC, h <= 10): the TV of the identity-leaf count K is a
rigorous lower bound on eps, capturing 0.91-1.00 of exact eps at h = 2-4
for q = 3, 4 but 0.99/0.85/0.75 at q = 2. At h = 8-10:

| q | y | TV_K increment (MC) | c(y - 0.347) (M) | c(y) (M) |
|---|---|---|---|---|
| 2 | 0.25 | 5.05 +- 0.02 | 5.18 | 6.51 |
| 3 | 0.25 | 3.40 +- 0.01 | 3.47 | 4.27 |
| 4 | 0.25 | 2.96 +- 0.01 | 3.02 | 3.70 |
| 2 | 0.5 | 5.9 +- 0.4 | 6.15 | 7.41 |

- Increments are within 3% below c(y - ln2/2), still rising, and 20-25%
  below c(y).
- ln[P(cover > t)/TV_K] grows by 0.24-0.33 per level (predicted 0.347),
  still rising.
- t_cover - t_TV grows at 80-90% of c(y) - c(y - ln2/2).

**Unreached subtrees (H, MC-confirmed).** A whole unreached subtree of
height k (m = 2^{k+1}-1 sites) is rare under π once N_k q^{-2m} << 1, with
N_k = 2^{h-k}, and is then detectable without sqrt(N) suppression. Its
first moment is E[#unreached leaves] e^{-k(ln2 + L(θ*))}, so the dominant
cluster height grows like log2 h and suppression relative to the cover tail
is only poly(h). The c(y - ln2/2) behaviour is a finite-h regime; the
asymptotic level is c(y).

`count_tv2.py` (MC) adds counts C1, C2 of fully identity cherries and
7-site subtrees:
- **Capture.** With K: 0.97-1.00 of exact eps at h <= 4, q = 2,3,4 (K
  alone: 0.71-0.75 at q=2, h=4).
- **Overtaking.** Clusters overtake leaves at h = 3/6/7 for q = 2/3/4; at
  q=2, C2 overtakes C1 near h = 11.
- **Ratio growth.** ln[P(cover > t)/TV] grows by only 0.07-0.16 per level.
- **Increments.** Secant slopes at h = 9-11, y = 0.25: 5.57/3.59/3.36
  (q = 2/3/4), between c(y - ln2/2) = 5.18/3.47/3.02 and c(y) =
  6.51/4.27/3.70, drifting upward.

## 6. Deepest-leaf probe (D given the window chain; MC)

Climbing and descending edges give the same window chain. From a deepest
leaf, the farthest 2^{h-1} leaves (2h edges away) dominate the first moment,
and the climb is shared by all of them:

    c_leaf(y) = v* + c(y − ln2)   (y < ln2),    2 c((y − ln2)/2)   (y >= ln2).

| q | c_leaf(0) | c_leaf(0.25) | c_leaf(0.5) | c_leaf(1) | c_leaf(2) |
|---|---|---|---|---|---|
| 2 | 7.32 | 9.25 | 10.36 | 12.29 | 15.91 |
| 3 | 4.99 | 6.24 | 6.93 | 8.11 | 10.28 |
| 4 | 4.37 | 5.45 | 6.04 | 7.03 | 8.85 |

- **Cover time (MC, h <= 11).** Secant slopes are 4-7% under c_leaf and
  rising.
- **TV (MC).** TV_best slopes are 9-14% under at y = 0.25.
- **Exact (E, h = 2->3).** Increments are 69-93% of c_leaf. The local
  rates sit 0-10% above the predicted tilt.
- **Leaf vs root.** The leaf exceeds the root at every y and q.
- **Capture.** The global count statistics capture 0.82-0.94 of the exact
  leaf eps at h = 2, 3.

Code: `leaf_theory.py`, `leaf_mc.py`, `leaf_analyze.py`.

## 7. Log corrections (MC, root, h <= 13)

- **Cover time.** Fixing c = c(y) and fitting t = c h − b ln h + a over
  h = 5-13 gives b = 1.3-1.55x the Bahadur-Rao value 1/(2θ*) (q=2,
  y=0.25: 2.82 vs 1.84; q=4: 1.44 vs 0.93). b is degenerate with c: a 1%
  change in c moves b by about 0.5. With b fixed at 1/(2θ*), the fitted c
  is 0.7-1.8% below c(y). Window size is ruled out (b stays 1.3-1.5x with c at w ->
  infinity). Bath depth explains it at q=2, y=0.5 (b/b_BR = 1.0 with the
  D -> infinity c), and about half of it at y=0.25. It does not explain
  q=4 (b/b_BR = 1.3-1.56), so pre-asymptotic corrections remain there.
- **TV lag.** At q=2, ln[P(cover > t)/TV] is better fit by β ln h
  (β = 1.2-1.3) than by κ h (ΔAIC +4 to +12). That is the poly(h) form,
  with β below the crude heuristic (~2). At q=4 t_TV is not smooth in h,
  likely from the lower-bound statistic, so the test is inconclusive.

## 8. Summary

    T/(n-1) = c(y) log2 n - O(ln log n),   eps = n^{-y/ln2},

with c(y) from the window chain, no fitted constants.
- **Cover time:** MC on the true dynamics confirms it to 1-3% (h <= 11).
- **Error eps:** same leading order via the duality, with a larger log
  correction from sqrt(N) hiding; at h = 11 TV-based increments are still
  9-14% below c(y), and rising.

Open: the exponent of the log correction (heuristic: e^{-k* γ}, k* ~
log2 h, γ = ln2 + L(θ*)); a proof of the cluster argument; whether θ's
n-dependence as eps -> 0 follows the same poly(h) law.
