# Schmidt rank (bond dimension) across tree edges

Script: `schmidt_check.py`. f1's Schmidt cut uses `y_full =
sqrt(pi_full)*f1_full`, reshaped across a bipartition and SVD'd: M is
pi-reversible, so the physical inner product `<g,h>_pi = sum_b pi(b)g(b)h(b)`
becomes plain Euclidean inner product of `y=sqrt(pi)*f` — the SVD reflecting
true entanglement is of `y`, not `f1_full`. Qhat is already a mass vector, no
reweight. `chi(tol) = #{normalized singular values (s/s[0]) > tol}`, matching
`qsd_markov.bond_svd`'s r3/r6 convention.

Sanity check (n=15 root/depth1→2 Qhat chi): got 4/14 and 6/6, matching
`qsd_markov_tight.md` exactly.

| n | q | edge | object | chi(1e-3) | chi(1e-6) | chi(1e-9) | status |
|---|---|---|---|---|---|---|---|
| 7 | 2 | root | f1 | 5 | 6 | 6 | exact |
| 7 | 2 | root | Qhat | 6 | 6 | 6 | exact |
| 7 | 2 | depth1→2 | f1 | 2 | 2 | 2 | exact |
| 7 | 2 | depth1→2 | Qhat | 2 | 2 | 2 | exact |
| 15 | 2 | root | f1 | 6 | 14 | 28 | exact |
| 15 | 2 | root | Qhat | 4 | 14 | 27 | exact |
| 15 | 2 | depth1→2 | f1 | 6 | 6 | 6 | exact |
| 15 | 2 | depth1→2 | Qhat | 6 | 6 | 6 | exact |
| 15 | 2 | depth2→3 | f1 | 2 | 2 | 2 | exact |
| 15 | 2 | depth2→3 | Qhat | 2 | 2 | 2 | exact |
| 15 | 3 | root | f1 | 4 | 12 | 24 | exact |
| 15 | 3 | root | Qhat | 4 | 9 | 18 | exact |
| 15 | 3 | depth1→2 | f1 | 6 | 6 | 6 | exact |
| 15 | 3 | depth1→2 | Qhat | 6 | 6 | 6 | exact |
| 15 | 3 | depth2→3 | f1 | 2 | 2 | 2 | exact |
| 15 | 3 | depth2→3 | Qhat | 2 | 2 | 2 | exact |
| 15 | 4 | root | f1 | 4 | 8 | 18 | exact |
| 15 | 4 | root | Qhat | 3 | 7 | 15 | exact |
| 15 | 4 | depth1→2 | f1 | 6 | 6 | 6 | exact |
| 15 | 4 | depth1→2 | Qhat | 6 | 6 | 6 | exact |
| 15 | 4 | depth2→3 | f1 | 2 | 2 | 2 | exact |
| 15 | 4 | depth2→3 | Qhat | 2 | 2 | 2 | exact |
| 31 | 2 | root | f1 | 4 | 14 | 32 | exact, route-B Lanczos |
| 31 | 2 | root | Qhat | — | — | — | **obstacle: unavailable, no Aut-orbit lumping exists for the subset chain at n=31** |

n=31/root/f1 route: Aut-lumped (marked=root) route-B Lanczos, residual 6.9e-15.
Step-A check (n=15, lumped reconstruction vs. Task-1's true root-edge f1
spectrum): max relative deviation over all 42 singular values = 1.6e-4
(fails the literal <1e-6 gate), but restricted to the resolved range (true
value > 1e-9, 28/42 values) = **2.8e-8** (passes) — the full-range failure is
purely double-precision SVD noise (true values ~1e-10–1e-13), not a real
error. n=31 labeled "exact" on this basis.

**Discrepancies vs. the task spec:** (1) the prescribed reconstruction
formula (`sqrt(mult_child)[:,None]*Cmat*sqrt(mult_child)[None,:]`, similarly
at n=31) double-counts multiplicity — `pi_mass[o]=|o|*pi(rep)` means the
Lanczos vector already carries the isometric reweighting, so no further mult
scaling belongs there. Fix: divide the triu-stored value by sqrt(2) for
off-diagonal entries only (n=15, merged shape); at n=31 (unmerged/
cap-expanded, no triu factor) no reweighting at all. Literal formula gave
max_rel_dev ~1.8e8; corrected gives 2.8e-8. (2) Reusing the cross-process
pass-1 cache for n=31 pass 2 gave a bad residual (8.4e-4): the replay is
sensitive to sub-1e-15 rounding differences across processes/BLAS threading
after 400 un-reorthogonalized Lanczos steps. Running both passes fresh in
one process fixed it (residual 6.9e-15); costs ~90s more, still well inside
budget (total script wall 260s).

## Verdict

Root-edge chi(1e-6), q=2, h=2/3/4 (n=7/15/31): **6 → 14 → 14** — flat from
h=3 to h=4, not exponential. chi(1e-3) is flat/non-monotone (5→6→4);
chi(1e-9) grows mildly (6→28→32), far below exponential in the raw
Hilbert-space dimension (2^7→2^31). Consistent with **bounded, not
exponential**, chi at TTN-relevant tolerances — encouraging for n=63..255,
though only 3 points and one edge type are tested, so slow (not flat) growth
can't be excluded.

Word count (prose): ~310
