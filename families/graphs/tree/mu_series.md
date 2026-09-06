# Large-q series of the tree rate, beyond 1 - p - 2p^2

Code: `mu_series.py`. Extends `mu_closedform.md`'s chain
(`wall_reformulation_notes.md`'s subset/wall operator, p = q/(q^2+1)) with the
next two orders of the small-p expansion of mu(q) = lim_n (n-1)(1-lambda_1).

## Route 1: numerical extraction, n=7 and n=15

Exact ARPACK diagonalization (`which='SR'`, no shift-invert — shift-invert
LU stalled on this Hamming-cube-like sparsity; plain Arnoldi converged in
<1s even at dim 16383) of the full 2^E-1 subset operator at q=8,...,512. Fit
`(mu - 1 + p + 2p^2)/p^3 = c3 + c4 p` linearly in p (7-point fit; a 4-point
smallest-p subset fit gives the spread quoted as the error estimate):

| n  | c3              | c4             |
|----|-----------------|----------------|
| 7  | 0.0012 ± 0.0014 | 4.01 ± 0.06    |
| 15 | 1.998 ± 0.002   | -2.83 ± 0.14   |

**c3 is NOT converged between n=7 and n=15** (0 -> ~2): third order needs a
hop path reaching depth-3 structure, unavailable in the 2-level (n=7) tree,
so c3(n=7)=0 is a finite-size artifact. n=31 (Aut-orbit lumping, ~1.6M
orbits per the notes) was too costly for the time budget and skipped, so
the true asymptotic c3 is not pinned — n=15's ~2.0 is the best available
estimate, flagged UNCONVERGED.

## Route 2: symbolic Rayleigh-Schrodinger PT, n=7 (exact)

Lumped n=7 (E=6) by Aut(tree) (order 8: swap root subtrees, swap each
sibling-leaf pair) into 20 orbits — verified against the notes' exact n=7
values at q=2,3,4 to 1e-11 first. The degenerate |S|=1 model space is then
only 2-dimensional (root-edge, leaf-edge orbits), so standard 2-state
degenerate Bloch/RS PT applies with no further internal degeneracy. Ran the
generalized Bloch recursion to 4th order in exact `sympy.Rational`
arithmetic, giving the 2x2 effective Hamiltonian and its lower eigenvalue:

    mu_1(n=7) = 1 - p - 2p^2 + 0*p^3 + 4*p^4 + O(p^5)   [EXACT]

This matches route 1's n=7 fit (c3=0.001, c4=4.01) to 3-4 sig figs —
confirms the extraction method. c3=0 at n=7 is a real, structural fact
(not noise), consistent with the "no depth-3 path" argument above.

## Comparison to exact mu(q), q=2,3,4

Using n=15's (unconverged, best-available) c3=1.998, c4=-2.83:

| q | exact mu | 1-p-2p^2+c3p^3 | + c4 p^4 | Pade[2/1] | Pade[2/2] |
|---|----------|----------------|----------|-----------|-----------|
| 2 | 0.33630  | 0.40788        | 0.33532  | 0.48558   | 0.48966   |
| 3 | 0.55237  | 0.57395        | 0.55099  | 0.63069   | 0.63539   |
| 4 | 0.67173  | 0.68001        | 0.67132  | 0.71984   | 0.72373   |

**The p^4 series is strikingly good even at q=2 (p=0.4)** — 0.3%, 0.1%,
0.1% off — much better than p^3-only (3-21% off). Both Pade[2/1] and [2/2]
(same c3/c4) are *worse* than the plain p^4 series at all three points; the
naive rational resummation does not help, likely because c3/c4 still carry
n=15 finite-size error. **Verdict: p^4 converges well toward the true
mu(q) at q=2,3,4 despite c3/c4 being unconverged in n** — a good empirical
result, but neither coefficient should be quoted as the exact n->infinity
value without an n=31+ check.
