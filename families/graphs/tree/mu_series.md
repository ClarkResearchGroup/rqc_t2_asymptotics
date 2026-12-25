# Large-q series of the tree rate, beyond 1 - p - 2p^2

Numerical extraction of c3 and c4. The exact series of `museries_tight.md`
(c3 = 2, c4 = -3) replaces the fitted values here.

Code: `mu_series.py`. Extends the chain of `exploration/mu_closedform.md`
(the subset/wall operator of `exploration/wall_reformulation_notes.md`, p = q/(q^2+1)) with the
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
orbits) was too costly and skipped, so
the true asymptotic c3 is not pinned — n=15's ~2.0 is the best available
estimate, flagged UNCONVERGED.

## Route 2: symbolic Rayleigh-Schrodinger PT, n=7 (exact)

Lumped n=7 (E=6) by Aut(tree) (order 8: swap root subtrees, swap each
sibling-leaf pair) into 20 orbits — verified against the exact n=7
values of those notes at q=2,3,4 to 1e-11 first. The degenerate |S|=1 model space is then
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

## Route 3: wall-count truncation, n=31 and n=63

`mu_series_bign.py`. Full 2^E-1 space is out of reach at n=31,63, so keep
only edge-subsets S with |S| ("walls") <= K, dropping matrix elements that
hop out of the truncated set. At q=16: n=31 converges to 1e-8 by K=6 (dim
768211); n=63's K=4 (dim 597618) is only converged to 1.4e-5, but its
K-truncation error, computed on n=31 (K4 vs converged K6, essentially
n-independent — confirmed by matching to 6 sig figs), corrects it to the
same precision (K=5 exact was infeasible: ~9.6M states).

| n  | c3            | c4           |
|----|---------------|--------------|
| 31 | 1.999 ± 0.001 | -2.91 ± 0.07 |
| 63 | 1.999 ± 0.001 | -2.91 ± 0.07 |

n=31 and 63 agree to 4 sig figs — **n-convergence is saturated by n=31**;
c3, c4 (n=7,15: 0,4 and 2.0,-2.83) are still drifting from n=15 but settle
by n=31. Using n=63's values, the p^4 series at q=2,3,4 gives 0.33358,
0.55045, 0.67112 vs exact 0.3363, 0.55237, 0.67173 (0.8%, 0.35%, 0.09%
off) — worse than n=15's fortuitous 0.3%/0.1%/0.1%, since c4 keeps
drifting more negative with n; n=15's near-cancellation there was not yet
the converged value.

## The limit at q = 2

The q=2 value 0.3363 used above is an Aitken extrapolation of the non-monotone
n=7,15,31 triple. The wall-truncated route at n=15,31,63 is monotone
(0.3331, 0.3381, 0.3390) and extrapolates to **mu(2) = 0.3392 +- 0.001**. Against
that, the p^4 series (0.3353 with the n=63 coefficients) is 1.2% low at q=2;
q=3, 4 unchanged (0.35%, 0.09%); see
`exploration/mu_algebraic.md`. The tensor-network value is mu(2) = 0.33777
(`theory.tex`).
