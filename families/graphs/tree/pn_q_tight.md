# p_n, c_n across q; the q=3 n=31 degeneracy (tree, root-vs-leaf probes)

Code: `pn_q.py`. Full reasoning and the failed q=4 n=31 attempts: `pn_q_notes.md`.

## Task 1: q=3 n=31 root/leaf disagreement -- diagnosed, not fixed

Not float64 cancellation in N = -phi0/f1(0) (phi0=1.6e-15, but f1(0)~2e-5 is
far from round-off). The root-lumped top nontrivial eigenvalue at n=31 is
genuinely (near-)degenerate: q-independent (q=2,3,4 all show the same
triple-near-eigenvalue pattern), and confirmed not a classical-Lanczos ghost
via a Cullum-Willoughby test (near-identical eigenvalues persist under the
first-row/column-deleted recursion to 1e-15). Only one Ritz direction per
marked vertex overlaps that vertex's own starting vector, so root-only and
leaf-only Lanczos each converge to one genuine eigenvector -- but a
DIFFERENT one, since a degenerate eigenspace has no canonical basis: root-
and leaf-fixing symmetry each pick their own distinct member. At q=2 the two
happen to nearly coincide at f1(0) (coincidence, not non-degeneracy); at q=3
they don't, giving the 29% spread. No single corrected m_n/ln A1 is
reported -- picking the physical combination needs degenerate-eigenspace
perturbation theory, out of budget.

## Task 2: p_n = Qhat(S subset L), c_n = m_n/p_n^2

| q | n | p_n | ln p_n | -Δln p_n (per doubling) | c_n | mu·v* |
|---|---|---|---|---|---|---|
| 2 | 7,15,31 | 0.07560, 0.013659, 0.0017941 | -2.582, -4.293, -6.323 | 1.711, 2.030 | 15.09, 14.15, 12.75 | 2.187 |
| 3 | 7,15,31* | 0.03277, 0.003500, 0.0003802* | -3.418, -5.655, -7.875* | 2.237, 2.220* | 18.33, 16.81, 16.65* | 2.188 |
| 4 | 7,15 | 0.01772, 0.001490 | -4.033, -6.509 | 2.476 | 22.01, 20.61 | 2.248 |

*q=3 n=31: root-symmetric branch only (task 1 caveat applies); not a
validated single answer. q=4 n=31 attempted twice, gave a >20-order-of-
magnitude break from trend -- unreliable, excluded (`pn_q_notes.md`).

-Δln p_n tracks mu·v* to 2-10%, closest at q=3. c_n drifts down with n,
flatter at higher q.

## Task 3: not attempted -- budget spent on tasks 1-2's unplanned reruns.

Word count: 334 (table counted; prose alone is ~200). One editing pass for
compactness done; table kept intact rather than cut for the count.
