# mu(q): exact small-p series to p^16

mu(q) = lim_n (n-1)(1-lambda_1) = sum c_k p^k, p = q/(q^2+1). A *wall* is an
edge whose end labels differ (`theory.tex` defines the wall operator). Code `mu_series_exact.py` (series), `mu_series_exact_check.py` (checks), `mu_series_exact_collect.py` (tables); output (not tracked) `results/museries/`; the coefficients are stored in `reference/mu_series.json`.

**Result [EXACT, rational arithmetic].**

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| c_k | 1 | -1 | -2 | 2 | -3 | 3/2 | -1/12 | -325/72 | -19/144 | 36575/2592 |

c10..c16 = -1638053/25920, 118120147/1166400, -4897836553/46656000, -1094880259153/8398080000, 109508788183159/235146240000, -1032634808656181749/1481421312000000, -203232407616765770029/207398983680000000 (about -63.2, 101.3, -105.0, -130.4, 465.7, -697.1, -979.9). The fits to tensor-network (TTN) values (c6 = -0.085(5), c7 = -4.5(1)) agree.

**Method.** Perturbation theory in Fractions for the LEFT eigenvector of the wall operator, states related by tree automorphisms merged ("lumped"). A left vector spreads only by flipping a vertex next to an existing wall, so its order-m correction lives exactly within m such flips; nothing is truncated. On a tree without leaves the only reachable single-wall state is the root-edge orbit, so the problem is nondegenerate. Finite h uses degenerate Bloch PT. K=16 needs 7.1e5 orbits, 330 s.

**Saturation in height** (h = leaf depth, n = 2^(h+1)-1). c_k(h) equals the infinite-tree value exactly once h >= floor(k/2)+1. Shown for every k <= 11 over h = 2..11, and for c12, c13 over h = 6..8; c14..c16 are infinite-tree values only. (Plausibly Wigner's 2n+1 rule: leaves are h flips from the root, and c_k needs eigenvectors only to order ~k/2.) Example: c6(h=2,3,4,5) = -36, -3/4, -1/12, -1/12.

**Checks.** h=3 series vs ARPACK on the full n=15 space: residual <= 1.3e-14 at q = 16..128 (machine precision). Infinite-tree series vs TTN n->inf mu: within 2.3e-13 for q >= 14. Reproduces the exact n=7 series.

**Structure.**
- No sign pattern. Denominators contain only primes up to k/2; prime l first appears at k = 2l (5 at k=10, 7 at k=14). This fits energy denominators |S|-1 <= k/2.
- 1/mu = 1 + p + 3p^2 + 3p^3 + 10p^4 + (23/2)p^5 + ... has all coefficients positive through p^16. The ratio a_k/a_(k-2) climbs toward 4 (3.9 at k=16), which points to singularities at p = ±1/2 (q = ±1). Padé on mu also has a complex pole pair near -0.35±0.37i. Radius of convergence is about 1/2 (inferred, not proven).
- Series in x = 1/q, or of log mu, look no simpler.

## Search for a closed form

Guess-and-check searches, and the hierarchy below.

**No closed form found.**
- **Continued fractions.** The S-, J- and Thiele fractions of μ, 1/μ and their
  transforms show no pattern; the S-fraction of 1/μ is regular for 8 levels,
  then breaks. About 24M level-dependent tree continued fractions do not match.
- **Algebraic relations.** None up to degree 4 in μ.
- **Differential and functional equations.** No Riccati, first-order algebraic
  or constant-coefficient second-order ODE, and no relation μ(p) ~ μ(c p^m).
  All tests were overdetermined by at least 3 equations; the code was validated
  on a known Riccati.
- **Denominators.** The exponent of each prime grows by about one per order
  after its first appearance (at k = 2ℓ). This is perturbation structure, not
  exp/log.

**Why (E = exact, D = derived).**
- The nearest singularity in p is a pair of square-root branch points at
  p = −0.287 ± 0.343i. There the slow 1-wall level collides with the 2-wall
  level (exceptional point; truncated infinite-tree operator, m ≤ 10 flips).
- At q -> 1, μ ≈ 0.515 u, with u = (q−1)/(q+1) (exponent 0.99 ± 0.03).
- In v = 2/(q+1) the coefficients are small:
  μ = 1 − v/2 − 3v²/4 − v³/4 + 3v⁴/16 + 15v⁵/64 + …

**Exact hierarchy (D).** Keep states with ≤ r flipped vertices. The lowest
eigenvalue μ_r is exact through p^{2r+1}, and converges monotonically from
above, geometrically in r.
- r = 1: μ_1 = [(3−p) − sqrt((1+p)² + 8p²)]/2.
- r = 2: exact, but a 9×9 determinant with two square-root walker roots; no
  low-degree root.
- The branch points of μ_r converge to the exceptional point by r = 4-5.

| q | μ_1 | μ_3 | μ_6 | Aitken(4,5,6) |
|---|---|---|---|---|
| 1.5 | 0.67 | 0.12 | 1.3e-2 | −8e-5 |
| 2 | 0.18 | 1.5e-2 | 3.4e-4 | −1.6e-5 |
| 3 | 3.9e-2 | 8.3e-4 | 1.9e-6 | −8.7e-8 |

(relative errors; μ_6 needs about 350k orbits)

**Finite height.** The leading correction from height h is
2^{h−1}/((h−3)(h−1)!(h−2)!), exact for h = 4-8.

**Practical formula.** [8/8] Padé of the exact p-series: 6e-5 at q = 2,
1e-7 at q = 3, 5e-3 at q = 1.5. For q <= 1.5 use the v-series.
