# PATTERN walk -- graphs/hypercube (tight)

`graphs/hypercube` (Q_m, n=2^m in {4,8,16,32}, `edge_averaged`: one uniform
random edge per layer, so T counts gates), q=2; status 2026-10-31. eps: L1 =
sum_a|w_T(a)| = 2 TVD; rel and diag in ratio units. Single-zero: b=(1<<n)-2.
Routes: **exact dense** = float64 2^n deviation propagation
(`families/graphs/cycle/exact_dense.py --family hypercube`); **exact lumped** =
orbit chain under Aut(Q_m) (b=0) or Stab(b) (single-zero). Data: `results/`.
F-hc-N: findings in `auditor_suggestions.md`.

## The method

1. **done.** Each row: `T = ln(A(n)/eps)/ln(1/lambda_1(n))` plus corrections,
   lambda_1 and A guessed in n.
2. **done (intent).** Table row: n first at fixed eps=1e-3 (four n only). Second
   form: eps->0 at fixed n, toward C log(n/eps)+O(1).
3. **partial.** Mixed even/odd tops differ by 1.3e-3 (n=16), 7.6e-8 (n=32)
   [exact lumped]: eps-first resolves them only at absurd eps; n-first sees one
   mode. Next: name the order on every mixed row.
4. **n.a.** No self-consistency in use.

## Set up

5. **done.** Kernel from `shared.kernels.apply_layer`; rows carry probability;
   Weingarten oracle n=4: 5.6e-16. Strong = mixed at every n: single-zero
   T_L1(1e-3) = 31.96, 91.70, 205.04 vs same-sector argmax 30.13, 70.09, 126.74
   [exact dense].
6. **done.** pi_b = `haar_row` of b's class: its parity block (same) or the
   complement of all-ones (mixed). Class tops n=4,8,16 [exact]: even 0.782843,
   0.901375, 0.9384799196; odd 0.7, 0.862030, 0.9372807753. Mixed spectrum =
   even plus odd (prop:mixedparity [DERIVED]; n<=16 to 1.1e-14).
7. **done.** Same sector: odd is faster, so max(even,odd) = even. Pair max =
   diagonal max at every T, n=4,8 [GUARD; forced by lem:gramcollapse]; rel T =
   diag T at the argmax in every cell.
8. **done.** A1-A5, A1'', A6 (detailed balance <= 2e-19), A7 (rank K_Haar = 2;
   exact when the edge support is connected); lem:equivariance gate 1e-15.

## Get exact data

9. **done.** Dense: n<=16 all labels, laptop. n=32 (campus): hc_z32 (b=0 same)
   8.1 h; hc_p32 (single-zero mixed) 27.4 h; both match the item-10 lumped
   curves to 8e-13 (rel/diag), 1e-9 to 1e-11 (L1).
10. **done.** Orbits (Burnside-checked) n=4,8,16. n=32: `lumped_aut.py` (1.23M
    orbits, 5 min laptop; b=0 T_L1(1e-3) = 249.2273, T_rel = 307.1548, lambda_1
    = 0.966917811228); `lumped_stab.py` (mixed single-zero 37.3M orbits, 1.3 h,
    25 GB, group computer; same-odd 18.7M).
11. **done, n<=16 and n=32 b=0.** Local L1 rate flat to 1e-3 against the exact
    lambda_1: b=0 from T=4, 24, 166, 231 (n=4..32); single-zero mixed from T=14,
    142 (n=4, 8), at n=16 only from T=2456, beyond any dense run (even/odd pair,
    F-hc-1).
12. **done.** Deviation gauge: n=16 dense tails reach 1e-13 to 1e-15 (raw floor
    1.4e-11); match lumped to 6.5e-13.

## Build the formula

13. **partial.** Eigenspace step done per class (dense n=4,8; momentum blocks
    n=16). Label step: b=0 sees only translation-invariant (k=0) levels;
    single-zero mixed sees each of the top 11 levels. Only derived eigenvalue:
    1-2/n, top of the k=m shell (F-hc-6).
14. **done (measured).** Argmax over all orbits, n<=16, eps in {1e-1, 1e-2,
    1e-3, 1e-6} [exact]: mixed = single-zero (tie n); same = b=0 (tie 1) at
    n=8,16, checkerboard (tie 2) at n=4. The n=16 odd-class margin tends to
    +0.217 layers as eps->0, a near-tie (F-hc-7). Open: n=32 argmax (no
    closed-form eigenvector).
15. **partial.** b=0, r=1: D = 5.24, 1.38, 0.514, 0.814 (n=4..32), legal.
    Single-zero mixed, r=1: D = 0.457, 0.430, 0.020, 2.3e-6, illegal from n=16
    (even/odd pair); pair as one cluster D_pair = 0.44, 0.25, 0.169 (n=8, 16,
    32) [exact]. Visible levels = Walsh-weight shells k=0..m, each an even/odd
    pair; n(1-lambda_k) <= 6/5 + 4k/(5m) [D], exact at k=m; shell weight at the
    label C(m,k)/n [D]. The ladder sets diag (strong relative) but enters L1
    only at second order [D]: <= 0.05 gates at n<=32. For L1 the relevant D is
    shell 0's, i.e. the b=0 values.
16. **partial.** b=0 cuts fall between non-degenerate levels. Mixed: never split
    the pair; inside exact multiplets kappa_C is basis-dependent.
17. **partial.** Mixed shell-0 pair (n=16): A_L1 = +2829/-3093, kappa_C = 22.4,
    so one rate fails on L1; the pair gives K_n's tunnelling shape lambda^T
    b(n)(T-T0) [F on Q_m]. b=0: kappa_C = 1.
18. **done (limit proved).** n(1-lambda_1) = 0.869, 0.789, 0.984, 1.059
    (n=4..32) [exact; n=32 even = class top, prop:hclimit(a)]; odd 1.200, 1.104,
    1.0035, 1.059 (n=4 odd class top is 1.2, not the Aut-invariant 2.0: F-hc-19;
    n=32 odd is the Aut-invariant value; class top conditional, F-hc-13). **lim
    n(1-lambda_1) = 6/5 [D]** (`theory/gap_lower_bound.tex` thm:glsharp,
    audited; all classes and sectors). With m = log2 n, R_m = 6/5 - c1/m -
    c2/m^2 - c3/m^3: **c1 = 12/25 [D]**, c2 = 464/625 [D, formal], c3 ~ 1.189
    [approximate]. R_m < 6/5 for the even class (odd can exceed it). Perron
    brackets [rigorous up to float]. m x deficit = 1.233, 0.863, 0.707 (m=3..5)
    falls toward 0.48: not a trend to fit.
19. **partial.** No closed form for u_1 (Aut orbits, not a product set).
    Amplitudes from exact eigenvectors (theory_working_notes sec:hcamp): b=0
    c_1/n = 0.16, 0.45, 1.09, 0.96 and A_L1/sqrt(n) = 0.386, 0.512, 0.787, 0.775
    (n=4..32), 1.18 and 1.10 x K_n's at n=32; no convergence to K_n visible.
    Bare |a| is not the eigenvector, even on K_n. Strong relative: A_mix =
    theta(n)/(n pi_b) [D, prop:hcsim], theta = 0.79, 0.80, 0.89 (n=8,16,32;
    theta(32) conditional on the odd top only, F-hc-13). Rank-1/rank-2 spectral
    T match exact T to <= 0.1%.
20. **open.** No linearizer named. Q_m = Q_{m-1} x K_2 is the natural recursion;
    b=0 is an extreme label, so a boundary power of n is possible.
21. **n.a.** L1 is read exactly; no closure. Diag rows have a one-sided bound: T
    >= ln(c_1/eps)/ln(1/lambda_1) [D, prop:hcposlb]; with r = 6/5 [D], 5p/6 (5
    ln4/6, strong relative) is a true lower bound on the coefficient, given the amplitude's power (and theta).

## Reconcile and deliver

22. **partial.** Mixed-row discrepancies at n=16: the even/odd pair (items 11,
    17).
23. **open.** Nothing fitted. Next: with a rate form, ablate r=1 vs r=2 at the
    mixed label against the dense curves.
24. **partial.** Mixed n=16 one-mode cut: s = 3672 at eta=0.01, R=1.095. Next:
    s(1) for b=0, n=4..32.
25. **partial.** Box: n<=16 exact dense, all labels, argmax at eps 1e-1 to 1e-6;
    n=32 exact dense (b=0, single-zero) and b=0 lumped. Draft
    `reference/table_entry_draft.json`: gap r = 6/5 [D], no star. Starred cells
    UNSURE for the amplitude only (p = 1, 1/2, theta = e^{-o(n)}):
    anticoncentration, weak relative 5/6 ln n; weak additive 5/12 ln n; strong
    relative 1.16 n (n=32 T_rel(1e-3) predicted 1384.76, exact 1384.82).
    **Strong additive, measurable: partial.** hc_p32 T_L1(1e-3) = 445.26 vs
    K_n-transport 424.5: +20.8 gates, F-hc-37 threshold 15; the miss lies in
    shell 0. Coefficient (1+p_b+q)/r, p_b [GUARD] = power of n in the pair slope
    b(n): 1/2 on K_n [D], local ~2 on Q_m (b_Q/sqrt n = 0.005, 0.75, 2.15); q in
    [0, 0.14] the ladder's power. Bracket 1.25-2.54 ln n: unresolved. **Two
    offsets above the slopes.** (i) Formal large-n [D, formal]: T/n = (5p/6) ln
    n + 0.231 p + O(1/log2 n), 0.231 = (12/25) ln2/(6/5)^2, not vanishing;
    strong relative adds 0.462 n/log2 n. (ii) Observed, n=32, eps 1e-2/1e-3,
    exact minus closed form, gates per site: +0.99/+1.19 (anticoncentration,
    weak relative), +0.67/+0.90 (weak additive), +4.15/+4.37 (strong relative).
    Anticoncentration at 1e-2 [rank-1 arithmetic]: 0.74 rate (n ln(1/lambda_1) =
    1.077 vs 6/5) + 0.23 amplitude (c_1(0) = 30.66 vs K_n form 24; not the
    formal constant). The amplitude part vanishes only if the amplitude
    approaches the K_n form: unproved.

## Next actions

1. **Next:** strong additive, b(n) of the shell-0 even/odd pair (tunnelling
   slope, splitting 7.6e-8 at n=32). Lead, untested: the pair is L +/- Z L, with
   Z the parity involution. n=64 unreachable.
2. Certify the n=32 same-sector argmax (b=0 vs checkerboard, all-ones).
