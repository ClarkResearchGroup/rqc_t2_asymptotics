# Same-sign top-24 band (same_band.py)

Same operator as same_slowmode.py (Aut(tree)-lumped, all-zero query,
same-sign, sqrt(pi)-symmetrized), eigsh which='LA', k=24; trivial eigenvalue
dropped, 23 modes retained per run. Per-mode gap_k=(n-1)(1-lam_k), f_k
sign-fixed (f_k(0)>=0) and normalized E_pi[f_k^2]=1, w_k=f_k(0)^2,
L1_k=E_pi|f_k|*|f_k(0)|. Raw: results/same_band/same_band_n{n}_q{q}.json.
Wall: 0.1/2.1/11.0 s (n=15/19/23, q=2), 0.1/13.0 s (n=15/23, q=4).

## (a) Band: |gap_k - mu| <= 0.15, mu=gap_1

|n|q|mu|N_band|W_band|W_band/n|N_band/(n/2)|gaps of first 6 modes|
|-|-|-|-|-|-|-|-|
|15|2|0.333|2|7.54|0.503|0.27|0.333,0.435,0.769,0.789,0.954,1.098|
|19|2|0.334|5|10.92|0.575|0.53|0.334,0.407,0.425,0.432,0.456,0.707|
|23|2|0.335|4|14.21|0.618|0.35|0.335,0.404,0.432,0.453,0.701,0.773|
|15|4|0.672|2|12.42|0.828|0.27|0.672,0.773,0.928,1.495,1.514,1.599|
|23|4|0.672|4|21.05|0.915|0.35|0.672,0.773,0.773,0.792,0.928,0.929|

The spectrum is clustered: a band at gap 0.33-0.46 (q=2), then a second
cluster near 0.70-0.78, then denser levels from ~0.85 up. N_band under the
0.15 window is small (2-5) and jumpy in n; the second cluster is excluded.

## (b) Rank-K reconstruction of anticoncentration T(1e-3)

Solve sum_{k<=K} lam_k^T w_k = 1e-3 (brentq). Exact T from
results/notions/task2_same_sign_extra.json (all 5 (n,q) present, including
n=19,q=2).

|n|q|exact|K=1|K=2|K=4|K=8|K=16|K=24|
|-|-|-|-|-|-|-|-|-|
|15|2|341.95|338.34|341.94|341.95|341.95|341.95|341.95|
|19|2|447.35|435.61|442.31|447.28|447.35|447.35|447.35|
|23|2|550.65|520.06|548.12|550.63|550.65|550.65|550.65|
|15|4|173.91|159.06|173.77|173.91|173.91|173.91|173.91|
|23|4|286.02|250.33|265.44|285.78|286.02|286.02|286.02|

Rank-1 underestimates T by 1% (n=15) to 12% (n=23,q=4); rank-2 is within
0.5% at q=2; rank-4 reproduces exact T to 4-5 digits; K>=8 is exact to
all printed digits. The mode expansion is confirmed as an identity for
this functional, and only the top ~4 modes matter at eps=1e-3.

## (c) Scaling of the band with n

W_band (q=2): 7.54, 10.92, 14.21 at n=15,19,23 — increments 3.4, 3.3 per
+4 in n, i.e. W_band ≈ 0.84n - 5, so W_band/n rises (0.50→0.62) only via
the negative intercept; the slope is consistent with leaf-count (n/2)
scaling times ~1.7. N_band/(n/2) is 0.27/0.53/0.35: too noisy (3-5 discrete
modes, window-edge sensitive) to call a trend. q=4: W_band 12.42→21.05
(slope 1.08/n, W_band/n 0.83→0.92), N_band identical to q=2 at n=15,23.
Three n values is too few to distinguish "∝ n/2" from "∝ n" cleanly;
linear-in-n growth of W_band is the safe statement.

## (d) Additive-weak terms, n=23, q=2 (T_add exact = 479.0)

Top |terms| lam_k^T L1_k (mode index k, f_k(0)):

|T|sum of all 23 terms|k=1 (1.72)|k=2 (2.99)|k=3 (1.44)|k=4 (0.50)|k=5 (3.98)|
|-|-|-|-|-|-|-|
|300|2.87e-2|1.51e-2|9.53e-3|2.89e-3|7.96e-4|1.70e-4|
|400|5.27e-3|3.26e-3|1.50e-3|3.99e-4|9.92e-5|6.68e-6|
|479|1.42e-3|9.69e-4|3.47e-4|8.34e-5|1.92e-5|5.17e-7|
|550|4.44e-4|3.26e-4|9.31e-5|2.04e-5|4.37e-6|5.18e-8|

Mode 1 dominates the L1 sum (68% at T=479, mode 2 24%), whereas for
anticoncentration mode 2 carries 3x mode 1's weight (w=8.95 vs 2.94) and
mode 5 carries 5.4x (w=15.8) — f_k(0)^2 amplifies large-f_k(0) band modes,
f_k(0)*E|f_k| (E|f_k| ≈ 0.7-0.9 for all k) does not. This alone explains a
flatter additive-weak effective amplitude without invoking cancellation.

Sign caveat: every f_k(0) here is >=0 by the same_slowmode.py sign-fix, so
these terms are magnitudes and the table is a triangle-inequality bound on
2*TVD, not a signed sum; the data cannot show cancellation. The bound at
the measured crossing T=479 is 1.42e-3 vs the 1e-3 target (if the notion's
normalization matches this sum), so any cancellation is at most ~30%.
