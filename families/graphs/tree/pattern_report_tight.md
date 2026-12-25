# Tree: rank-r truncation of the mode expansion, strong measures (q = 2)

A row is "gated" when some mode needed by a diagnostic is unmatched (below).
Full record (not tracked): `results/pattern_series.json` (params: k=16, m=64, cluster tol=0.12, amp floor=1e-06*eps(0), eta=0.01).


## Formulas

**mixed@argmax**: `T=(n-1)/mu*[ln(1/eps)+a*log2n+c]`, mu=0.3359, 3pt(7,15,31): a=2.6479 c=-6.0565 (resid 0.37% max); all-n(8-31): a=2.5772 c=-5.3899 (resid 4.16% max).

**same@root**: `T=(n-1)/mu*[ln(1/eps)+c']`, mu=0.3361, c'=-0.3526 (n>=12; resid 6.27% max).

**same/all_zero (true argmax)**: same form, mu=0.3368, c'=0.4682 (n>=12; resid 2.02% max, systematically negative -- open gap).


## Per-series data (n = 7,11,15,19,23,24,27, where reached)


**mixed/single_zero** (1/24 rows gated)

| n | gap | r_need | D | kappaC | s(1) | T_exact | T_rank | T_fit |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.3443 | 2 | 1.0145 | 1.00 | 13281 | 147.6 | 147.6 | 156.3 |
| 11 | 0.3385 | 4 | 1.0726 | 4.94 | 51176 | 298.2 | 298.2 | 310.6 |
| 15 | 0.3261 | 6 | 1.3486 | 96.26 | 17673 | 468.4 | 468.4 | 482.9 |
| 19 | 0.3340 | 4 | 0.4326 | 10.24 | 1658 | 664.0 | 664.3 | 668.0 |
| 23 | 0.3353 | 4 | 1.0704 | 1.00 | 2140 | 842.1 | 842.1 | 862.9 |
| 24 | 0.3348 | 4 | 0.6311 | 1.23 | 3037 | 944.3 | 944.3 | 913.0 |
| 27 | 0.3359 | 4 | 0.4894 | 28.32 | 2625 | 1077.2 | 1077.1 | 1066.0 |

**mixed/all_zero** (2/25 rows gated)

| n | gap | r_need | D | kappaC | s(1) | T_exact | T_rank |
|---|---|---|---|---|---|---|---|
| 7 | 0.3443 | 2 | 1.2864 | 1.57 | 97 | 81.0 | 80.9 |
| 11 | 0.3385 | 6 | 1.4113 | 1.09 | 40614 | 136.6 | 136.6 |
| 15 | 0.3331 | 4 | 1.4302 | 1.00 | 1071 | 191.4 | 191.4 |
| 19 | 0.3346 | 6 | 1.8437 | 7.20 | 1599 | 253.1 | 253.1 |
| 23 | 0.3382 | 4 | 1.3198 | 1.24 | 2963 | 316.7 | 316.4 |
| 24 | 0.3634 | 4 | 0.7755 | 1.89 | 2845 | 342.9 | 342.8 |
| 27 | 0.3945 | 3 | 0.9615 | 3.57 | 5129 | 381.2 | 380.9 |

**same/single_zero** (0/25 rows gated)

| n | gap | r_need | D | kappaC | s(1) | T_exact | T_rank | T_fit |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.3443 | 1 | 1.2864 | 1.00 | 54 | 120.7 | 120.7 | 117.0 |
| 11 | 0.3385 | 1 | 0.2605 | 1.00 | 438 | 201.6 | 201.8 | 195.0 |
| 15 | 0.3331 | 2 | 1.3467 | 546.75 | 628 | 279.6 | 279.6 | 273.0 |
| 19 | 0.3340 | 1 | 0.2391 | 1.00 | 1046 | 355.6 | 355.5 | 351.0 |
| 23 | 0.3355 | 2 | 0.3334 | 1.00 | 1556 | 433.5 | 433.2 | 429.0 |
| 24 | 0.3363 | 3 | 0.9401 | 1.77 | 1862 | 437.1 | 437.1 | 448.5 |
| 27 | 0.3345 | 3 | 1.2686 | 8.25 | 1768 | 506.1 | 506.1 | 507.0 |

**same/all_zero** (0/25 rows gated)

| n | gap | r_need | D | kappaC | s(1) | T_exact | T_rank | T_fit |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.3443 | 1 | 1.2864 | 1.00 | 53 | 117.7 | 117.7 | 131.4 |
| 11 | 0.3385 | 2 | 1.1368 | 6.66 | 482 | 209.4 | 209.4 | 219.0 |
| 15 | 0.3331 | 1 | 0.3123 | 1.00 | 605 | 307.2 | 307.5 | 306.6 |
| 19 | 0.3339 | 1 | 0.2201 | 1.00 | 1080 | 395.4 | 395.6 | 394.2 |
| 23 | 0.3353 | 2 | 0.3004 | 1.00 | 1614 | 479.0 | 479.2 | 481.8 |
| 24 | 0.3351 | 3 | 0.4696 | 2.80 | 1784 | 503.8 | 503.8 | 503.7 |
| 27 | 0.3362 | 2 | 0.2893 | 3.14 | 1942 | 566.2 | 566.0 | 569.4 |

Gating: D/kappa_C/s at rank r use only Ritz modes independently matched to ARPACK (diff<0.004); 3/99 rows have r_needed past the matched prefix, marked "unres." (T_exact/T_rank unaffected -- verified via the full-mode reconstruction).


## Higher-res reruns (k=24, m=96): n_matched before->after

n=15 mixed/single_zero: 8->13, n=27 same/single_zero: 5->7, n=22 mixed/single_zero: 5->10 (resolved).

n=22, a gated row, resolves. n=27 same/root, a larger 12-14-member multiplet, only partly resolves -- needs more k/m.


## Ablation

In mixed/single_zero, s(1) exceeds T_reach(1e-3) from n=5 onward -- nearly every n. Rank-1 alone is never the operative truncation at eps=1e-3 here; r_needed (the rank-r cluster that reproduces T_reach to 0.1%) is.

The fitted (n-1)/mu*ln(1/eps) slope uses mu = gap_mu_n (the eps->0 asymptotic rate). The local rate actually measured between the stored eps=1e-3 and eps~1e-4 points (0.309/edge at n=27, vs. gap 0.336/edge, if available) can differ -- the fit is only certified over n at FIXED eps=1e-3, not as an eps-dependence claim between 1e-3 and 1e-4.


## Range checked

Verified: n in [4, 31], eps in [0.0001, 0.001]. n first at fixed eps=1e-3; eps -> 0 at fixed n is NOT explored beyond eps~1e-4 (the T_final/eps_final ablation column)


## Constants and gaps

- mu: shared one-layer gap (n-1)(1-lambda_1). mixed a: growth of ln A(n) per depth h=log2(n). c/c': ln A(n) offset, near 0 for single_zero-root, nonzero+trending for all_zero (open gap, shrinking 43%->2.5% over n=4-31, not fully explained).

- n=29-31 exceed the 600s cap in every series. mu drift not fully settled: 0.322-0.336 over n=12..28, still rising slightly.
