# Root-local solver: w_R and a_R at n → ∞

Code: `root_local.py` (solver), `root_local_run.py` (driver), `root_local_mc.py` (E|f₁|), `root_local_analyze.py`, `root_local_check.py`, `root_local_asym.py`. Data: `results/root_local/` (`summary.json`, `asym_apriori.json`).

**The root mode is not local in the Walsh basis.** On the infinite leafless tree, the lowest Aut-invariant Walsh state sits at gap 1.18 (q = 2), far above μ. At n = 15 the root mode lives on 5–8-particle sets: it carries the parity τ₂ = Π_{v∈sub(2)}(1−2b_v) of a whole child subtree. Write f₁ = τ₂·G. Multiplying by τ₂ is unitary and changes only the root-edge term of H, so G is the lowest state of a local particle problem that includes the empty set. Root-swap symmetry becomes S = (1−2b₁)∘swap. On the even class τ₂τ₃ = 1−2b₁, so w_R = G(0)² and E|f₁| = E_π|G|, with Σ G̃² = 1.

| q | μ found (ref) | w_R(∞) | E\|f₁\|(∞) | a_R(∞) | w_R at n = 7 / 15 / 31 / 63 / 127 |
|-|-|-|-|-|-|
| 2 | 0.33777405 (0.33777405) | 2.102 ± 0.004 | 0.8853 ± 0.0002 | 1.284 ± 0.001 | 1.398 / 3.451 / 2.403† / 2.136 / 2.104 |
| 3 | 0.55230701 (0.55230701) | 2.1884 ± 0.0004 | 0.8493 ± 0.0002 | 1.2564 ± 0.0003 | 2.354 / 2.857 / 2.221 / 2.191 / 2.188 |
| 4 | 0.67173073 (0.67173073) | 2.2045 ± 0.0001 | 0.8260 ± 0.0002 | 1.2264 ± 0.0003 | 2.739 / 2.489 / 2.213 / 2.205 / 2.204 |
| 8 | 0.84970774 (0.849707) | 2.16538 | 0.7789 ± 0.0002 | 1.1462 ± 0.0002 | 2.844 / 2.197 / 2.16577 / 2.16539 / 2.16538 |

**Validation.** n = 7, 15: the full lumped Walsh space reproduces weak_anatomy's gap and w to 10⁻¹³, after the even-class factor π(even). n = 31: the sector solver gives gap and w to 6 digits at q = 8, and E|f₁| = 0.7789 against the exact 0.77888. At q = 2 it gives the gap to 10⁻⁶, E|f₁| to 2·10⁻⁴, and w = 2.403 (†, still rising; exact 2.436). Leaf-row states converge slowly within the 600 s cap.

**Errors.** w_R [NUMERICAL]: the lower end is the computed value; the upper end extends the converged depth rows geometrically. E|f₁| [MC, 10⁶ samples]: the error is the larger of 2 s.e. and the drift between the last two truncations. States deeper than 4 levels move it by < 10⁻⁴.

**Finite n.** The swing (1.40, 3.45, 2.44 at q = 2) is a leaf effect. From n = 63 on, w_R is within 2% of its limit.

**A-priori model** (n = 11–31, ε = 10⁻¹…10⁻⁶; old model in brackets):

| row | max | mean | max, ε ≤ 10⁻³ |
|-|-|-|-|
| anticoncentration | 15.0% [16.5%] | 1.68% [2.05%] | 3.5% [4.5%] |
| additive weak | 8.3% [9.6%] | 1.21% [1.31%] | 3.5% [1.4%] |

The maxima are at q = 2, n = 11, ε = 0.1 (band side). The worst small-ε case is q = 2, n = 15, where the exact w_R is 1.6 × w_R(∞).

Word count: ≈290 words of prose (312 wc tokens with inline formulas; tables and code names excluded).
