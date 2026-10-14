# nu2_gap: the cherry-band rate ν2(q) as a principal eigenvalue

**Construction (theory.tex eq:treenu2char).** This is the wall operator of mu_gap.py,
(A u)(S) = |S| u(S) − p Σ_v |S∩∂v| u(S △ ∂v), on the canopy tree, started
from a single leaf-edge wall. The canopy tree has leaves at level 0 and goes
up forever; every non-leaf vertex has two children and one parent.
- Leaves absorb walls, so a lone wall can climb: flip a leaf pair's parent,
  then the other leaf. The sector is a band.
- ν2 = lim_k λ_k = inf_k λ_k, where λ_k is the Perron eigenvalue on the
  k-flip ball, lumped by automorphisms fixing the start.
- The same quantity is the degree-3 Cayley tree's gap and the weak rows' rate.

**Proven.** Each truncation's λ is an upper bound, by the Perron–Frobenius
argument of mu_gap.py. `certify` takes the best Collatz–Wielandt bound over
several support floors; the single-floor version degraded above about 3e4
orbits.

**Numerical** (references: leaf_local.py Walsh-basis upper bounds; nu2_gap
cost truncation, ≤ 250 s per q):

| q | Walsh value | certified upper bound | extrapolated estimate | orbits |
|---|---|---|---|---|
| 2 | 0.4061385 | 0.4062249 | 0.40616 (not converged) | 680k |
| 3 | 0.6497015 | 0.6497035 | 0.649691 | 866k |
| 4 | 0.7728875 | 0.7728882 | 0.7728877 | 40k |
| 8 | 0.9317226291 | 0.9317226409 | 0.9317226288 | 18k |

- **Agreement.** The two independent constructions agree to 1e-4, 2e-6,
  7e-7 and 1e-8 at q = 2, 3, 4, 8. The Walsh value is the tighter upper bound
  at q = 2, 3, because its operator is symmetric.
- **Identification.** That the limit equals the n -> ∞ band bottom is
  numerical (exact diagonalization of Cayley trees, holo_tight.md).
- **Convergence.** The state count grows about 2.66 per flip. The error falls
  irregularly, by factors of 0.25-0.6 per flip, so the exponent is noisy.
  Cost truncation beats the plain flip ball at equal size (1.7e-4 vs 9e-4 at
  q = 2 with 9e4 orbits).

**Small p.** λ_11 approaches the Cayley-tree p-series (exact through p^18)
from above, closing with k: 3e-11 at p = 0.05 and 1.5e-9 at p = 0.08
(results/nu2_gap/smallp.txt).

Word count (prose): 240
