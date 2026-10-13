# Weak rows: root + cherry-band asymptotics

Same sector, all-zero query row. That row is the argmax of the candidate family for n ≥ 16; at n ≤ 10 an exhaustive search finds labels at most 4% slower. t = T/(n−1). Code: `weak_anatomy.py`, `weak_model.py`, `weak_asym.py`. Data: `results/weak/`.

## 1. Anatomy [EXACT, Aut-lumped, n = 7–31]

A mode is located by splitting its gap over edges: gap_k = Σ_e ⟨f_k,(1−P_e)f_k⟩_π.

| q | μ | ν₂ | w_R = f₁(0)², n = 7/15/31 | ω per cherry, top at depth 2/3 |
|-|-|-|-|-|
| 2 | 0.3377 | 0.4039 | 1.40/3.45/2.44 | 1.03/2.25 |
| 3 | 0.5523 | 0.6494 | 2.35/2.86/2.53 (n=23) | 2.07/3.07 |
| 4 | 0.6717 | 0.7728 | 2.74/2.49/2.35 (n=23) | 2.48/2.99 |
| 8 | 0.8497 | 0.9317 | 2.84/2.20/2.17 | 2.74/2.81 |

- **R, root bound state.** Gap μ. The two root edges supply 75% (q = 2) to 98% (q = 8) of it. Weight O(1).
- **B, single-wall band.** The lowest band mode is the cherry mode. Its gap is the degree-3 tree gap, and its energy sits on the leaf pair and the edge above. The weight is a sum over cherries, and each cherry's share depends only on its local environment. Cherries at the same depth have the same ω in different trees, to ≤1% at q ≥ 3 and ≤6% at q = 2. Bulk walls and upper cherry partners add ≤1.3 per edge. Modes that span many cherries are close to Gaussian: E f⁴ = 2.4–3.4, and at n = 31 the band's L1/L2 = 0.788 against √(2/π) = 0.798.
- **M, multi-wall modes.** Gap ≥ 2μ. They change T by ≤1.5% at ε = 0.1.

**The concern.** The band decays at ν₂, not near μ. Rank 1 works at n ≤ 23 and ε = 10⁻³ only because e^{−(ν₂−μ)t} ≈ 0.2 at t ≈ 25 cancels most of the band's 3–4× larger weight. At n = 31, rank 1 is 10% low.

## 2. Two-class model [TESTED]

AC = w_R λ_R^T + W_B λ_B^T and L1 = [a_R² λ_R^{2T} + (2/π) W_B λ_B^{2T}]^{1/2}. Here λ = 1 − g/(n−1) with g the n = ∞ value of μ or ν₂, W_B is the total band weight, and a_R = f₁(0) E|f₁|.

Over n = 11–31, q ∈ {2, 3, 4, 8} and ε = 10⁻¹…10⁻⁶, the model's T is within ±1.7% of exact for anticoncentration. For additive weak it is within +2.7% at ε = 0.1 and ±1.4% for ε ≤ 10⁻². The references are exact crossings for ε ≥ 10⁻³ and q ≤ 4, and validated mode sums otherwise.

## 3. Large-n forms [conditional on W_B = ω̄n(1+o(1))]

Along ε = n^{−γ}, up to o(1):

| row | γ < γ* | γ > γ* | γ* |
|-|-|-|-|
| anticoncentration | (1/ν₂) ln(n/ε) + (1/ν₂) ln ω̄ | (1/μ) ln(w_R/ε) | μ/(ν₂−μ) |
| additive weak | (1/ν₂) ln(√n/ε) + (1/2ν₂) ln(2ω̄/π) | (1/μ) ln(a_R/ε) | μ/(2(ν₂−μ)) |

γ* is 5.1, 5.7, 6.6 and 10.4 for anticoncentration at q = 2, 3, 4, 8, and 2.6, 2.8, 3.3 and 5.2 for additive weak. Fixed ε is γ = 0, so C = 1/ν₂. κ = 1 for anticoncentration and ½ for additive weak. The ½ holds from both sides: L1 ≤ L2 above, and Hölder with bounded kurtosis below.

The crossover comes late. At q = 2 and ε = 10⁻³ it is at n* ≈ 22 for anticoncentration and n* ≈ 115 for additive weak. So in the n ≤ 31 data, additive weak is still root-dominated, which is why its fitted amplitude looked flat. Anticoncentration is mid-crossover, which is why its amplitude looked roughly linear in n.

## 4. Status

- **A priori.** μ (`mu_gap.py`). ν₂: exact series, good to 10⁻⁴ at q ≥ 3; at q = 2 it is 0.404 ± 0.002, from diagonalisation only. κ.
- **Assumed.** ω converges as the cherry gets deeper. Only depths 2 → 3 were reachable: +2.6% at q = 8, ×2.2 at q = 2. If ω kept growing geometrically with depth, κ would be larger. Convergence is likely: the contribution of each successive level to ln w_R shrinks by a factor of about −0.2 at q = 2 and 0.03 at q = 8.
- **Measured.** w_R, a_R and ω̄. They set only the O(1) terms and n*.

Word count: 365 words of prose (622 wc tokens with numbers and symbols; tables and code names excluded).
