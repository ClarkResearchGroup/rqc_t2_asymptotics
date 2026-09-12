# Per-level ratio rho_j of the one-wall subtree hole family

Script: `rho_level.py`. Q^(H) := Q(V\H); H_j = complete subtree of height j
(j=0 deepest leaf). rho_j = Q^(H_{j+1})/Q^(H_j). Exact via `fewwall.exact_chain_perron`
(full 2^n chain), truncated via `fewwall.enumerate_states`/`build_trunc_matrix`/
`top_left_eigvec` (<=k walls).

## 1. Exact, q=2 (n=7,11,15) and q=3 (n=7,11)

| q | n | Q^(H_0) | Q^(H_1) | Q^(H_2) | rho_0 | rho_1 |
|---|---|---|---|---|---|---|
| 2 | 7  | 0.1058 | 0.1169 | — | 1.104 | — |
| 2 | 11 | 0.0305 | 0.0878 | 0.0900 | 2.879 | 1.025 |
| 2 | 15 | 0.0517 | 0.0463 | 0.0218 | 0.897 | 0.471 |
| 3 | 7  | 0.1508 | 0.0862 | — | 0.572 | — |
| 3 | 11 | 0.0150 | 0.1400 | 0.0787 | 9.336 | 0.562 |

rho_j is **not** monotone or stable at n=7,11: it swings above and below 1
(even >9 at q=3,n=11). Only at n=15 (q=2) does it settle into the
monotone-decreasing pattern the task's hypothesis assumes. n=7/11 are too
small — finite-size noise, not the asymptotic regime.

**m_n decomposition** (exact, full double sum vs. wall<=1/wall<=2 subsets):
wall<=1 pairs give 59-79% of m_n; wall<=2 give 89-99% (q=2: 59%/89% at
n=15, 68%/99% at n=7; q=3: 79-99%). One- and two-wall sets do dominate, but
a nontrivial 10-40% tail comes from >=3-wall sets, growing (not shrinking)
with n — the "near-half-tree, few-wall" picture is directionally right but
not a clean >90% story at n=15.

## 2. Truncated Q_k

n=15 vs exact (q=2): k=3 rho=(0.958, 0.623) — rho_1 off by 32% (fails the
10% bar). k=4 rho=(0.902, 0.487) — off by 0.6%/3.4%, inside 10%; no need
for k=5/6.

n=31, 63 (k=3 vs 4, q=2): rho_0 shifts 0.781→0.886 (n=31) and →0.816
(n=63) between k=3 and k=4 — a 10-13% k-dependence that does not shrink
with n. rho_1, rho_2 are worse: k=3 gives 0.066/0.0002 at n=31 vs k=4's
0.364/1.87 — order-of-magnitude disagreement, and several deep-j entries
underflow to ~1e-300 (garbage, not signal). The leaf marginal Q(v in H)
swings from ~0.5 (k=3, n=31) to 0.148 (k=4, n=31), non-monotone against
the n=7→15 exact trend (0.166→0.042). **k=3,4 do not resolve n=31/63**;
n=127 and q=3,4 truncated runs were not reached (killed for run-cap
reasons after this became clear at n<=63).

## 3. Exponent comparison

Best-converged data point: n=15 exact, rho≈rho_1=0.471. delta (leaf
marginal Q(v in H) vs #leaves, exact n=7→15) = 0.755.
Exponent = 2(1+log2(1/rho)) + delta = 2(1+1.089) + 0.755 = **4.93**,
vs. measured 3.8 (30% high). Using the (less trustworthy) k=4,n=31 rho_1
= 0.364 instead gives 5.67 — moving *away* from 3.8, not toward it.

**Verdict: the single-rho hypothesis is not supported** by the data
affordable here — rho itself doesn't converge cleanly by n=31/63 at k<=4,
and the one point where it's trustworthy (n=15) overshoots the measured
exponent by 30%. No q=3,4 predictions are offered given q=2 didn't
converge.
