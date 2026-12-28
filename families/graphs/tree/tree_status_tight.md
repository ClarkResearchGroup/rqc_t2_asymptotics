# Tree strong additive error: plain-language summary

The statements and tables are those of `theory.tex` (eq:treeaddstrongR3 and
\S4); more detail is in `diag_path_tight.md` and `ttn_dmrg_tight.md`.

**Model.** Second moments reduce to a Markov chain on Pauli supports. A
gate on an edge with at least one non-identity end resamples the pair:
(non,non) w.p. (q²−1)/(q²+1), each one-sided pattern w.p. 1/(q²+1). eps(t)
is the TV distance of the support's law from stationarity, from a weight-1
Pauli. Stationarity is the product measure in which each site is identity
w.p. 1/q². Time is gates/(n−1).

1. **Gap (numerical, from an exact series).** The per-edge gap converges to a finite μ(q): 0.33777,
   0.55231, 0.67173 at q = 2, 3, 4, known to 1e-9. The slow mode is a small
   uncovered region that stays stuck.
2. **Mechanism (derived given a model; MC-confirmed).** The support spreads
   as a front with retreats. Its descent is a branching random walk, whose
   per-edge crossing law is the window chain, converged in window size.
3. **Exact structure of eps (checked at n=7).** The density deviation is
   Σ_A c_t(A) χ_A, a sum of independent mean-zero local patterns. Each
   coefficient is the probability that A is still uncovered, under a dual
   Markov chain. eps counts local unreached patterns, not P(cover > t).
4. **Depth law.** Along eps = n^{−y/ln2}:

       T/(n−1) = c(y) log2 n − O(log log n),

   where sup_θ[θc − L(θ)] − ln2 = y and L is the window chain's per-edge
   cumulant generating function. No fitted constants. The window chain keeps
   the w sites behind the front, each with its off-path subtree cut at depth D
   (the bath depth).

   | q | c(0) = v* | c(0.5) | c(1) | c(2) |
   |---|---|---|---|---|
   | 2 | 5.577 | 7.301 | 8.885 | 12.52 |
   | 3 | 3.70 | 4.82 | 5.85 | 7.79 |
   | 4 | 3.22 | 4.15 | 5.01 | 6.63 |

   q = 2 uses D = 4, except c(2), which is D = 1 and about 1.5% high; q = 3, 4
   use D = 1.

   - y -> 0 (fixed eps): T/(n−1) ≈ v* log2 n.
   - Large y: the ln(1/eps)-slope rises toward 1/μ, joining item 6.
   - Cover time follows this law to 1-3% (MC of the true dynamics,
     n <= 4095). eps reaches the same leading order, slowly.
5. **Slow convergence.** A single unreached leaf is nearly invisible to
   eps, since leaves are identity w.p. 1/q² anyway. So at moderate n, eps
   behaves like c(y − ln2/2). Whole unreached subtrees cannot hide and
   restore c(y) as n grows, with a poly(log n) penalty. The crossover is at
   height ~3 (q=2) and 6-7 (q=3,4). At n ≈ 4000, increments are still
   9-14% below c(y).
6. **Fixed n, eps -> 0.**
   T = (n−1)/μ [ln(1/eps) + ln A1(n)], with μ exact.
   - ln A1 ≈ s log2 n is measured only to n = 31: s ≈ 2.1-2.3 at q = 2-4.
   - s -> ln(2/p) as q -> ∞ (derived).
   - Guess: the factor θ in A1 is the same leaf-hiding effect, so it has
     poly(n) dependence. Untested; the depth law does not need s.

**Confidence.**
- High: items 1-3, and the cover-time part of item 4.
- Medium-high: eps shares the leading law c(y). The argument is
  heuristic; MC shows the right drift but has not converged.
- Low: the log-correction exponent, and the θ guess in item 6.

**Deepest leaf (the max over sites).** The same law holds with
c_leaf(y) = v* + c(y − ln2) for y < ln2, and 2 c((y − ln2)/2) for
y >= ln2. The farthest 2^{h−1} leaves are 2h edges away, and the climb is
shared by all of them.
- c_leaf(0) = v* + m, with m the mean crossing time per edge. At q = 2,
  extrapolated in D, it is 5.580 + 1.800 = 7.380(2), so at fixed eps
  T/(n−1) = 7.380 log2 n = 10.65 ln n: the summary-table entry. The log
  correction is subleading and does not change this coefficient.
- c_leaf(0.5) = 10.42/6.93/6.04 at q = 2/3/4.
- Leaf cover time (MC, h <= 11) is 4-7% under it and rising; TV-based
  increments are 9-14% under.
- The leaf exceeds the root at every y and q checked.

**Model uncertainty.** At q=2, c(y) depends on the bath depth at the percent
level: c(0.25) = 6.507, 6.421, 6.453, 6.464, 6.466 for D = 1..5, tending to
6.468 ± 0.003. At q >= 3 the dependence is at most 0.05%. The Monte Carlo
comparisons above are with D = 1.

**Strong relative error at fixed eps** (theory.tex, sec:relstrong). For complete
trees, n = 2^k − 1, the best guess is T/n = (2 ln q/ν2) n = 3.41 n at q = 2,
between a lower bound of 3.412 n and an upper bound of 4.104 n. At other n a
slower mode sits where the last level stops. The same lower bound, evaluated
numerically there, gives 3.41 at n = 7 mod 8 and up to 3.67 at n = 1 mod 8, so
the coefficient depends on n. The upper bound holds for all n.

**Open.** The log-correction exponent (cover-time coefficient matches
Bahadur-Rao at q=2 once D is extrapolated, but is 1.3-1.5x at q=4), and a proof of the cluster
argument.
