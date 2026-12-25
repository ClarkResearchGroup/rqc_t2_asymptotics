# Does a first-passage exponential moment reproduce p_n = Qhat(S⊆L)?

Code: `fill_moment.py`. p_n known exact (repo): 0.0756, 0.01366, 0.001794 at
n=7,15,31 (q=2).

## Exact identity (derived, verified to 1e-13, n=7,11,15)

Split the dual growth chain's transient states into C = {nonempty S⊆L} and
Bc = everything else. Since Q is the QSD (QP_T = λ1Q), the balance equation
restricted to C gives, exactly:

    p_n = Qhat(C) = Q_Bc · U · (λ1 I − T)^{-1} · 1

T = P restricted to C×C (sub-stochastic: loses mass to ∅ and to Bc), U = the
one-step flux from Bc into C. (λ1I−T)^{-1}·1 is (an affine transform of) the
confinement generating function G(z)(x)=E_x[z^{τ_exit}], z=1/λ1 — exactly
the task's "E_L[e^{mu τ}]" object.

## It does not reproduce the scaling — exact, negative result

G(z) at x=L, x=L∪root, or at the physically-correct re-entry distribution
(Q_Bc·U, "return-weighted") is all ≈2.0, **flat in n** (n=7,11,15, both
z=1/λ1 and z=exp(mu/(n−1))), while p_n itself drops by ~5–8x per doubling.
None of the task's candidates — point-started or return-weighted moments
from a fully-confined configuration — carry any of p_n's n-dependence:
starting at S=L is a purely local, O(1)-ring-time quantity (self-loop-heavy
dynamics at the single L–root boundary edge). The identity is exact but
tautological: nearly all of p_n's scaling sits in Q_Bc(L∪root) itself,
comparable in size to p_n — a recursive relation, not an independent
reduction.

## Monte Carlo (Fleming–Viot)

Validated at n=15 (N=4000, 400k layers, 50% burn): 0.0140 vs exact 0.01366
(2% error). At n=31, three configurations (N=6k/1.9M layers, N=20k/600k,
N=15k/1M) gave 8.8e-4, 3.7e-3, 0 — non-converging, *worse* with more layers:
population collapse (genetic drift), N too small for a 2^31-state chain at
this rarity. No reliable n=63 value.

## Bottom line

Exact per-doubling increments of ln(1/p_n): 1.71, 2.03 (approaching but
below mu·v*=2.19). No validated mechanism-derived formula for n>31; a
purely heuristic geometric extrapolation of the increment gap toward mu·v*
gives p_63≈2e-4, p_127≈2e-5 — unvalidated, model-only.

Word count: 323
