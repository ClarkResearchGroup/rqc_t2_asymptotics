# fast/: the five a-priori tree constants, optimised for accuracy per second

Code: `engine.py` (numba explorer), `solve.py`, `trace.py`, `analyze.py`, `constants.py` (all five constants at one q), `mc_aR.py`, `compare.py`, `validate.py` (matches leaf_local and root_local state for state). Data: `results/`.

**Values.** Ritz values are rigorous upper bounds. Other errors are extrapolation estimates [HEURISTIC], or 2σ Monte Carlo for a_R = |f1(0)| E_π|f1|.

| q | μ | ν2 | ω∞ | w_R | a_R |
|-|-|-|-|-|-|
| 2 | 0.3377740476307(1) | 0.406138403(3); ≤ 0.4061384068 | 2.3408(8) | 2.09948(3) | 1.2826(3) |
| 3 | 0.552307007656444 | 0.6497015207634(1) | 2.99704(1) | 2.1880612(3) | 1.2565(4) |
| 4 | 0.671730727437111 | 0.772887537480051 | 2.9496901(1) | 2.2043662 | 1.2264(4) |
| 8 | 0.849707744421496 | 0.93172262911358 | 2.8120586482 | 2.1653772026 | 1.1460(3) |

**Error at q = 2 after 30 s / 300 s**, one thread, one machine. Old: documented production runs (wall time). New: CPU time after compiling.

| | old | new |
|-|-|-|
| μ | root_local 2e-6 / 9e-9; mu_gap 5e-6 / 6e-7 | 3e-11 / ≤ 2e-13 |
| ν2 | leaf_local 5e-6 / 1.4e-7; nu2_gap 3e-4 / 1e-4 | 3e-7 / 1.8e-8 |
| w_R | 3e-2 / 4e-3 | 5e-4 / 8e-5 |
| ω∞ | 2e-2 / 6e-3 | 5e-3 / 2e-3 |
| a_R | 1e-3, set by w_R | 4e-4 after 700 s, set by the Monte Carlo |

**Changes.**
- Per state, the code is 3–5× faster, eigensolves included.
- The main gain is the truncation order. The old root solver gave every orbit near the root near-zero cost, so Dijkstra treated all their neighbours as cheap and the error fell in steps. Without forced states, and with hop cost log((diag_B − E0)/|Ls_AB|) (the first-order amplitude ratio, multiplicities included), the μ error falls smoothly as N^-2.
- The canopy needs its forced region. With particles confined to LCA level ≤ 1, 2, 3, λ(q=2) is exactly 0.4904, 0.4262, 0.4086. A wall at level L is a product over the 2^(L+1) − 1 sites below it. That is a sum over every particle set of the subtree, which no perturbative cost reaches. Each level arrives as a separate wave: the irregular convergence. Level-4 walls look negligible: forcing every LCA-4 set with ≤ 12 particles only wastes budget. Re-costing the forced states by their amplitudes (`two_phase`) cuts the error tenfold at 30 s, though not at 300 s.
- f(0) converges as N^-0.7, against N^-2 for λ, because it is first order in the eigenvector error. In the root sector it is carried by 3–8-particle states at depth 5–8, whose number outgrows their amplitude. It is extrapolated in the cost cutoff.

**No rigorous lower bounds.** In the Walsh form, the twisted root edge hops with sign +a2, so the operator is not stoquastic. Large clusters cost almost nothing per particle, so no product-form supersolution exists. In the wall form, the right Perron vector does not decay along detached flipped clusters. A supersolution would need core × cluster product structure.

**Revisions.** w_R(2) and ω(2) sit at the lower edges of the old bars (2.102 ± 0.004, 2.35 ± 0.02), so a_R(2) drops from 1.284 to 1.2826.

Word count: 343 words of prose (tables and the file list excluded; wc).
