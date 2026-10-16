# ttnlev: exact hanging subtrees through a level-by-level tensor network

Code: `ttnlev_lib.py`, `ttnlev_ladder.py`, `ttnlev_summary.py`, `ttnlev_fetch.sh`. Data: `results/ttnlev_*.jsonl`.

**Method.** A height-L block is a complete subtree in the swap-symmetric sector V_L ⊂ C²⊗Sym²(V_{L−1}). V_0..V_3 are exact (1806 states at height 3). The canopy cut at LCA level ≤ L is solved on C²⊗Sym²(child); L = 4 uses the full V_3. The child's reduced density matrix gives its k dominant states, whose symmetric products form the next candidate (to L = 10). The root uses the same ladder with bottom potential 2(1 − a₂), the twisted edge and no symmetry. Each λ_L is a Ritz value, hence an upper bound. L ≤ 3 reproduces `engine.py` to 1e-11.

**Findings.** (1) The jumps disappear: at q = 2, k = 32, ω increments shrink by 0.15 per level, λ decrements by 0.01–0.03. (2) Density-matrix weights alone fail for ω, which is not variational: ω₅ keeps rising with k at discarded weights of 1e-15. Adding the correction vector (H − λ)⁻¹(g − ψ⟨ψ|g⟩) to the density matrix fixes this (k = 16, 24, 32: 2.34078, 2.34085, 2.34086), but only for L ≤ 5. The root needs no correction vector.

**Verdict.** ω∞(2) = 2.34086(2), bar below 1e-4. One thread, q = 2: 890 s for 1e-4 and 1040 s for 1e-5 (the L = 4 solves take 780 s), against 2e-3 at 300 s for `constants.py`. ν₂ and μ are no better at equal time (ν₂(2): 6e-9 at 1180 s, 4e-9 at 2140 s; 1.8e-8 at 300 s, 4e-9 at 940 s there). w_R matches.

| q | ν₂ ≤ | ω∞ | μ ≤ | w_R |
|-|-|-|-|-|
| 2 | 0.4061384075 | 2.34086(2) | 0.337774047631 | 2.09954(2) |
| 3 | 0.64970152078 | 2.99704(1) | 0.552307007656 | 2.18806(1) |
| 4 | 0.772887537483 | 2.94969(1) | 0.671730727437 | 2.20437(1) |
| 8 | 0.931722629114 | 2.812058(1) | 0.849707744421 | 2.165377(1) |

All agree with the README within 2σ.

Word count: 249 words of prose (tables and file list excluded).
