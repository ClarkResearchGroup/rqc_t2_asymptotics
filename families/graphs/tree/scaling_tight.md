# Tree `additive_strong`: `T ~ n log n`, from one slow mode with a depth-dependent amplitude

**Claim.** For the BFS-filled binary tree, `edge_averaged` layers, `q = 2`,
`eps = 1e-3`, the mixed-sector depth is

    T(n) = (n-1)/mu * [ ln(1/eps) + ln A(n) ] * (1 + small),    mu = 0.339 (limit; 0.335 at n=24),

where `mu/(n-1)` is the spectral gap of the one-layer transfer (the SAME
constant in both sectors, and the same as the wall-operator gap in
`wall_reformulation_notes.md`), and `ln A(n)` is the log-amplitude of the slow
mode in the initial deviation row. `ln A` grows by a roughly constant amount per
tree level, so `T/n` is linear in `log n`. The evidence is against `log^2 n`:
the per-level increments of `ln A` shrink slightly with `n`; a `log^2` law needs
them to grow.

**Evidence** (`spectral.py`, exact orbit operator, Arnoldi + ARPACK,
`results/spectral/`).

1. Gap is `n`-independent in gate-per-edge units. `(n-1)(1 - lambda_1)`:
   0.3443 (n=7), 0.3384 (11), 0.3331 (15), 0.3365 (23), 0.3345 (24), 0.330 (31, root). Identical
   top eigenvalue in the mixed and same sectors to 6 digits.
2. A few modes are exact. Truncating the mode expansion of `eps(T)` to the top
   `k` modes reproduces the exact `T_reach`:

   | n, site | exact | rank 1 | rank 2 | rank 4 |
   |---|---|---|---|---|
   | 11, leaf 5 | 298.20 | 318.4 | 300.5 | 298.20 |
   | 15, root | 395.22 | 400.5 | 373.5 | 395.22 |
   | 15, leaf 14 | 468.40 | 242.8 | 475.9 | 458.5 (rank 8: 468.41) |
   | 23, leaf 11 | 842.10 | 868.5 | 854.1 | 842.10 |
   | 24, leaf 23 | 944.32 | 991.7 | 966.4 | 944.33 |
   | 31, root | 1008.46 | 943.8 | 1011.0 | 1010.9 |

   Rank 1 is within 3-7% except at `n=15` leaf, where a second eigenvalue
   (gap 0.317) sits above the 0.333 mode with near-zero amplitude and rank 2
   fixes it. Subleading modes come in cancelling pairs with amplitudes 20-50x
   the leading one, so the expansion is non-normal and rank 1 is a guide, not
   a bound.

   The rank-1/2/4 columns come from `spectral.py`'s 60-step Arnoldi/ARPACK
   Ritz vectors, unconverged near the clustered top of the spectrum
   (`amp_reconcile_tight.md`) -- a truncation guide, not the amplitude
   itself. The exact rank-1 amplitude `ln A1(root, leaf)` is 0.869, 1.735
   (n=7); 2.736, 4.423 (n=15); 5.044, 7.784 (n=31), from exact enumeration
   (n<=15) and a converged lumped Lanczos (n=31)
   (`mn_exact_tight.md`, `amp_reconcile_tight.md`).
3. The `log` is in the amplitude, not the gap. Effective log-amplitude
   `ln A = mu T/(n-1) - ln(1/eps)` from the exact `T`, complete trees:

   | depth of probe | n=7 | n=15 | n=31 |
   |---|---|---|---|
   | 0 (root) | 0.44 | 2.55 | 4.35 |
   | 1 | 0.88 | 3.09 | 4.92 |
   | 2 | 1.33 | 3.83 | 5.80 |
   | 3 | | 4.30 | 6.53 |
   | 4 | | | 7.00 |

   Root increments per doubling: 2.1, 1.8. Deepest-leaf increments: 3.0, 2.7.
   Per level of probe depth at fixed `n=31`: 0.57, 0.88, 0.73, 0.47. So
   `ln A ~ a h + b depth(v) + c` with `a ~ 1.8-2.1`, `b ~ 0.5-0.9`; the
   deepest leaf wins because `b > 0`, and a lone deep leaf wins by more
   (n=24 site 23: 6.85 vs 6.06 for the depth-4 orbit of size 8).
4. Same sector: `ln A ~ 0` at every `n`, so `T/n = ln(1/eps)/mu = 19` flat,
   which is the stored curve (18.1-18.9).

**What is settled and what is not.** Settled: a dominant-eigenvector model
with the correct gap is the right large-`n` model, and `T ~ n log n` follows
if `ln A` is linear in `h`. Not settled: a derivation of `a` and `b`. The
lightcone first-passage bound gives `T/(n-1) >~ 16.5, 21, 26` at `n = 7, 15,
31` against exact 24.6, 33.5, 41.5, a ratio 1.5-1.6 with no trend, which is
independent support for `n log n`. Only three complete trees are reachable
exactly (`n=63` needs `1e13` orbits; the `n=31` deepest-leaf eigenproblem, 29M orbits, did not converge inside the 600 s cap), so the shape claim rests on two
doublings plus the per-depth structure inside each tree.

Word count: 737.


**Update 2026-09-10.** mu(2) = 0.3392 from the monotone n = 15, 31, 63 sequence (mu_algebraic.md); the 0.336 used above is the n <= 31 plateau. The weak rows and the strong-relative row are now in theory.tex (band picture: same_band.md).
