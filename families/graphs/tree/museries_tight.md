# mu(q): exact small-p series to p^16

mu(q) = lim_n (n-1)(1-lambda_1) = sum c_k p^k, p = q/(q^2+1). Code `mu_series_exact.py` (series), `mu_series_exact_check.py` (checks), `mu_series_exact_collect.py` (tables); output `results/museries/coeffs.json`.

**Result [EXACT, rational arithmetic].**

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| c_k | 1 | -1 | -2 | 2 | -3 | 3/2 | -1/12 | -325/72 | -19/144 | 36575/2592 |

c10..c16 = -1638053/25920, 118120147/1166400, -4897836553/46656000, -1094880259153/8398080000, 109508788183159/235146240000, -1032634808656181749/1481421312000000, -203232407616765770029/207398983680000000 (about -63.2, 101.3, -105.0, -130.4, 465.7, -697.1, -979.9). The TTN fits (c6 = -0.085(5), c7 = -4.5(1)) agree.

**Method.** Perturbation theory in Fractions for the LEFT eigenvector of the wall operator, lumped by tree automorphisms. A left vector spreads only by flipping a vertex next to an existing wall, so its order-m correction lives exactly within m such flips; nothing is truncated. On a tree without leaves the only reachable single-wall state is the root-edge orbit, so the problem is nondegenerate. Finite h uses degenerate Bloch PT. K=16 needs 7.1e5 orbits, 330 s.

**Saturation in height** (h = leaf depth, n = 2^(h+1)-1). c_k(h) equals the infinite-tree value exactly once h >= floor(k/2)+1. Shown for every k <= 11 over h = 2..11, and for c12, c13 over h = 6..8; c14..c16 are infinite-tree values only. (Plausibly Wigner's 2n+1 rule: leaves are h flips from the root, and c_k needs eigenvectors only to order ~k/2.) Example: c6(h=2,3,4,5) = -36, -3/4, -1/12, -1/12.

**Checks.** h=3 series vs ARPACK on the full n=15 space: residual <= 1.3e-14 at q = 16..128 (machine precision). Infinite-tree series vs TTN n->inf mu: within 2.3e-13 for q >= 14. Reproduces the exact n=7 series.

**Structure.**
- No sign pattern. Denominators contain only primes up to k/2; prime l first appears at k = 2l (5 at k=10, 7 at k=14). This fits energy denominators |S|-1 <= k/2.
- 1/mu = 1 + p + 3p^2 + 3p^3 + 10p^4 + (23/2)p^5 + ... has all coefficients positive through p^16. The ratio a_k/a_(k-2) climbs toward 4 (3.9 at k=16), which points to singularities at p = ±1/2 (q = ±1). Padé on mu also has a complex pole pair near -0.35±0.37i. Radius of convergence is about 1/2 (inferred, not proven).
- Series in x = 1/q, or of log mu, look no simpler.

Word count: 346 (prose; table excluded)
