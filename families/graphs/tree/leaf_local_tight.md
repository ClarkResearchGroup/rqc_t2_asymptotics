# Leaf-local solver: ν₂(q) and the per-cherry weight ω

Code: `leaf_local.py` (solver), `leaf_local_run.py` (driver), `leaf_local_analyze.py`, `leaf_local_l1.py`, `leaf_local_walsh_check.py`. Data: `results/leaf_local/`.

**Operator.** The same-sign edge kernel resamples (b_i, b_j) from π given whether they agree, with π = product Bernoulli(θ), θ/(1−θ) = √((1−2p)/(1+2p)). So H = Σ_e(1 − Π_e), with Π_e an orthogonal projection. In the Walsh basis ψ_A = (−1)^{|A|}χ_A, H is a local, symmetric matrix on finite vertex sets ("particles") with nonpositive off-diagonals. The all-zero query is f(0) = Σ_A f_A x^{|A|}, with x = √(θ/(1−θ)). The full-cube check reproduces weak_anatomy at n = 7 and 15 (gap, w, E|f|) to 4 digits.

**Geometry.** Leaves at level 0, parents going up forever (the canopy tree), or a root at level d+1. States are lumped by automorphisms. Every orbit inside a 15-vertex subtree is kept (1764 orbits), and higher levels are Dijkstra cost-truncated. The truncated matrix is a principal submatrix of a symmetric operator, so its lowest eigenvalue is a **rigorous upper bound** on the canopy band bottom. ν₂ is that bottom. Identifying it with lim_n of the band gap is [NUMERICAL]: holo ED approaches it geometrically, and n = 63, 127 converge to it.

| q | ν₂ ≤ (Temple est.) | ω(2) | ω(3) | ω(4) | ω(5) | ω(∞) |
|-|-|-|-|-|-|-|
| 1.5 | 0.20866 (0.2049) | 0.32 | – | – | – | ≈1.7, ≥1.64 |
| 2 | 0.4061385 (0.4061277) | 1.023 | 2.252 | 2.39* | 2.342* | 2.35 ± 0.02 |
| 3 | 0.6497015 | 2.067 | 3.073 | 3.002* | – | 2.997 |
| 4 | 0.7728875 | 2.481 | 2.985 | 2.951* | – | 2.950 |
| 8 | 0.9317226 | 2.742 | 2.814 | 2.812 | 2.812 | 2.812 |

ω(2) is exact (full cube). ω(3) matches anatomy (2.2536 / 2.8142). Entries marked * did not resolve the root mode; at q = 2, d = 4 this may bias ω up by ≤ 0.05.

**Findings.**
- **ν₂(2) = 0.40614, not 0.4039.** The n = 31 band mode sits 2.2·10⁻³ low because of the root, and the d = 5 tree recovers 0.406137. At q = 8 the value matches holo ED to 10⁻⁹. At q = 3 and 4 it is within the holo Padé scatter.
- **ω converges with depth.** The approach is non-monotone (q = 3 overshoots at d = 3), and d = 2 is far off. Split f(0) by the level of the particles' common ancestor, c_L. Above level 2, c_{L+1}/c_L ≈ 0.23 (q = 2), 0.17, 0.14 and 0.07 (q = 8), and the ratio keeps falling with L. So there is no constant local factor, but the sum converges faster than geometrically.
- **Band L1/L2 → √(2/π).** Canopy mode, q = 2: 0.800, 0.802, 0.799 ± 0.0035 at n = 63, 127, 255; kurtosis 3.04, 2.97, 3.01.

**Verdict.** W_B = ω(∞)·(n+1)/4, so weak_tight's ω̄ = ω(∞)/4. That gives κ = 1 for anticoncentration and κ = ½ for additive weak, now resting only on the canopy = n → ∞ identification.

Word count: 323 words of prose (table, formulas and code names excluded).
