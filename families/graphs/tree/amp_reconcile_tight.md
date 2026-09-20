# Rank-1 amplitude reconciliation: `mn_exact.py` is right, `spectral.py`'s rank-1 numbers are not

**Law.** `eps(T) -> A1(v)*lambda1^T`, exactly, no 1/2. Reversibility gives `u_T(x) = sum_k c_k
lambda_k^T pi(x) f_k(x)` with `c_k=f_k(v)` (unit-pi-norm eigenfunctions), so the k=1 term is
`|f_1(v)|*E_pi|f_1|*lambda1^T = A1(v)*lambda1^T`. Verified at n=15 by exact iteration to T=600:
`eps(T)/(A1*lambda1^T) -> 1` monotonically (0.40 at T=64, 1.05 at T=600); `0.5*A1*lambda1^T`
diverges to ~2 and is ruled out.

**Cause of the disagreement.** `spectral.py` ranks its 60-step Arnoldi/ARPACK eigenvalues by raw
magnitude and calls the top one "rank 1," with no check that its *eigenvector* converged. Near
the spectrum's top, subtree symmetry packs eigenvalues into tight clusters (root: an exact
near-degenerate pair; n=23 site 11: four eigenvalues with gap 0.335-0.459) that 60 Krylov vectors
cannot resolve. Two failures result: at n=31 root, Arnoldi returns a spurious complex-conjugate
"mode 0" (arpack_diff 7.6e-4 — not converged) instead of ARPACK's real top eigenvalue; at n=23
site 11, the eigenvalue is correct but the Ritz vector is contaminated by neighbors 20-30x its
amplitude, undershooting the truth by that factor. `mn_exact.py` avoids both: Route A diagonalizes
exactly (`eigsh`, `which='LA'`, no ghosts); Route B's two-pass Lanczos converges one eigenvector
deliberately, checked to 1e-9 against Route A.

**Corrected ln A1**, complete trees:

| n | root | leaf | doubling (root) | doubling (leaf) |
|---|---|---|---|---|
| 7 | 0.869 | 1.735 | | |
| 15 | 2.736 | 4.423 | 1.866 | 2.688 |
| 31 | 5.044 | 7.784 | 2.309 | 3.362 |

Word count: 247.
