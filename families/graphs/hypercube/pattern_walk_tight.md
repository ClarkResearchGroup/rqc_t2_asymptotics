# PATTERN walk -- graphs/hypercube (tight)

`graphs/hypercube` (Q_m, n=2^m in {4,8,16,32}, `edge_averaged`: one uniform
random edge per layer, so T counts gates), q=2, 2026-10-22. eps: L1 =
sum_a|w_T(a)| = 2 TVD; rel and diag in ratio units. Single-zero: b=(1<<n)-2.
Routes: **exact dense** = float64 2^n deviation propagation
(`families/graphs/cycle/exact_dense.py --family hypercube`); **exact lumped** =
orbit chain under Aut(Q_m) (b=0) or Stab(b) (single-zero). Data:
`results/{exact_dense/,argmax_orbits.json,collapse_check.json,spectrum.json}`.
F-hc-N: findings in `auditor_suggestions.md`.

## The method

1. **done.** Each row will be `T = ln(A(n)/eps)/ln(1/lambda_1(n))` plus
   corrections, with lambda_1 and A guessed in n.
2. **done (intent).** Table row: n first at fixed eps=1e-3 (four n only).
   Second form: eps->0 at fixed n, toward C log(n/eps)+O(1).
3. **partial.** Mixed even/odd tops differ by 1.3e-3 (n=16), 7.6e-8 (n=32)
   [exact lumped]: eps-first resolves them only at absurd eps; n-first sees one
   mode. Next: name the order on every mixed row.
4. **n.a.** No self-consistency in use.

## Set up

5. **done.** Kernel from `shared.kernels.apply_layer`; rows carry probability.
   Matches a two-replica Weingarten oracle at n=4 to 5.6e-16. Strong = mixed at
   every n: single-zero T_L1(1e-3) = 31.96, 91.70, 205.04 vs same-sector argmax
   30.13, 70.09, 126.74 [exact dense].
6. **done.** pi_b = `haar_row` of b's class: its parity block (same) or the
   complement of all-ones (mixed; all-ones row = delta, excluded). Class tops at
   n=4,8,16 [exact]: even 0.782843, 0.901375, 0.9384799196; odd 0.7, 0.862030,
   0.9372807753. Mixed spectrum = even plus odd (prop:mixedparity [DERIVED];
   full multiset checked n<=16 to 1.1e-14).
7. **done.** Same sector: odd is faster (odd argmax T_L1(1e-3) 19.37, 51.12,
   115.60), so max(even,odd) = even. Mixed has no parity blocks. Pair max =
   diagonal max at every T, n=4,8 [GUARD; forced by lem:gramcollapse]; rel T =
   diag T at the argmax in every cell.
8. **done.** A1-A5 (depth-2 Markov check 1.4e-15); A1'' (convex mix of PSD
   projectors); A6 (detailed balance <= 2e-19); A7 (rank K_Haar = 2; holds
   exactly when the edge support is connected). lem:equivariance's
   Aut(Q_m)-invariant layer: gate passed to 1e-15.

## Get exact data

9. **done.** Dense: n<=16 all labels, ~1 s per row, laptop. n=32 (campus, 32
   cores, 32 GiB per vector): hc_z32 (b=0 same) 8.1 h; hc_p32 (single-zero
   mixed) 27.4 h. Both match the item-10 lumped curves: 8e-13 (rel/diag), 1e-9
   to 1e-11 (L1).
10. **done.** Orbits (Burnside-checked) n=4,8,16: Aut 6/22/402, Stab(vertex)
    12/80/3984. n=32: `lumped_aut.py` (Aut(Q_5), 1.23M orbits, 5 min laptop;
    b=0 T_L1(1e-3) = 249.2273, T_rel = 307.1548, lambda_1 = 0.966917811228)
    and `lumped_stab.py` (Stab(v); mixed single-zero 37.3M orbits, 1.3 h,
    25 GB, group computer; same-odd weight-1 18.7M orbits).
11. **done, n<=16 and n=32 b=0.** Local L1 rate flat to 1e-3 against the exact
    lambda_1: b=0 from T=4, 24, 166, 231 (n=4..32); single-zero mixed from
    T=14, 142 (n=4, 8), and at n=16 only from T=2456 (E~1e-64), beyond any
    dense run, because of the even/odd pair (F-hc-1). Compare a local rate to
    the eigenvalue, not to the curve.
12. **done.** Deviation gauge: n=16 dense tails reach 1e-13 to 1e-15, below the
    raw floor 1.4e-11, and match lumped to 6.5e-13.

## Build the formula

13. **partial.** Eigenspace step done per class (dense n=4,8; Z_2^4 momentum
    blocks n=16). Label step: b=0 sees only translation-invariant (k=0) levels;
    single-zero mixed sees each of the top 11 levels. Only derived eigenvalue:
    1-2/n, top of the k=m shell (F-hc-6).
14. **done (measured).** Argmax over all orbits, n<=16, eps in {1e-1, 1e-2,
    1e-3, 1e-6} [exact]: mixed = single-zero (tie n); same = b=0 (tie 1) at
    n=8,16, checkerboard (tie 2) at n=4. The n=16 odd-class margin tends to
    +0.217 layers as eps->0, a near-tie (F-hc-7). Open: n=32 argmax; no
    closed-form eigenvector to derive it.
15. **partial.** b=0, r=1: D = 5.24, 1.38, 0.514, 0.814 (n=4..32), legal.
    Single-zero mixed, r=1: D = 0.457, 0.430, 0.020, 2.3e-6 (n=4..32), illegal from n=16 (even/odd
    pair). Pair as one cluster: D_pair = 0.44, 0.25, 0.169 (n=8, 16, 32)
    [exact]. Visible levels = Walsh-weight shells k=0..m, each an even/odd pair
    (n=16, 32; n=8 interleaves), n(1-lambda_k) <= 6/5 + 4k/(5m) [D, per-shell
    trial], exact at k=m; shell weight at the label exactly C(m,k)/n [D]. The
    ladder sets diag (strong relative) but enters L1 only at second order
    (shells k>=1 cancel on translation orbits [D]): <= 0.05 gates at n<=32. For
    L1 the relevant D is shell 0's: 1.38, 0.51, 0.81 (n=8..32).
16. **partial.** b=0 cuts fall between non-degenerate levels. Mixed: never split
    the pair; inside exact multiplets (e.g. 0.923274 x4) kappa_C is
    basis-dependent.
17. **partial.** Mixed shell-0 pair (n=16): A_L1 = +2829/-3093, kappa_C = 22.4,
    so one rate fails on L1; the pair gives K_n's tunnelling shape
    lambda^T b(n)(T-T0) [F on Q_m]. b=0: kappa_C = 1.
18. **partial.** Rate: n(1-lambda_1) = 0.869, 0.789, 0.984, 1.059
    (n=4..32) [exact; n=32 is the Aut-symmetric top, the class top only if
    Aut-symmetric, as for the even class at n<=16 -- not the n=4 odd class
    (Aut top 0.5, class top 0.7; F-hc-19)]; odd: 1.200, 1.104, 1.0035, 1.059.
    Bounds [D, F-hc-16/18]: trial f = |a| gives n(1-lambda_1) <= 6/5 for the
    even class (n>=3), hence the mixed sector and lambda_1 (odd can exceed
    it); `graphs/complete` saturates it. Degree-2 trials: deficit 6/5 -
    n(1-lambda_1) >= (12/25)/m (1+O(1/m)), so any approach to 6/5 is
    Omega(1/log2 n). Exact m x deficit 1.233, 0.863, 0.707 (m=3,4,5); the
    degree-3 trial bound already gives 0.695 at m=5. Conjecture [GUARD]: r =
    6/5 with deficit c/m, c >= 12/25. b=0 amplitude A_L1 = 0.771, 1.448, 3.147,
    4.38 (n=4..32) [exact spectral / exact lumped]. Next: closed-form trial
    bounds in m to degree 3; a lower bound.
19. **partial.** No closed form for u_1 (Aut orbits, not a product set).
    Amplitudes read from exact eigenvectors (`amplitude_theory.py`,
    theory_working_notes sec:hcamp): b=0 c_1/n = 0.16, 0.45, 1.09, 0.96 and
    A_L1/sqrt(n) = 0.386, 0.512, 0.787, 0.775 (n=4..32), 1.18 and 1.10 x K_n's
    at n=32; no convergence to K_n visible. The bare |a| mode is not the
    eigenvector even on K_n (tilt 3/2 at b=0). Strong relative: A_mix =
    theta(n)/(n pi_b) [D, prop:hcsim, sector similarity], theta = 0.79, 0.80,
    0.89 (n=8,16,32). Rank-1/rank-2 spectral T match exact T to <= 0.1%.
20. **open.** No linearizer named. Q_m = Q_{m-1} x K_2 is the natural recursion;
    b=0 is an extreme label, so a boundary power of n is possible.
21. **n.a.** L1 is read exactly; no closure. Diag rows have a one-sided bound:
    T >= ln(c_1/eps)/ln(1/lambda_1) [D, prop:hcposlb].

## Reconcile and deliver

22. **partial.** Mixed-row discrepancies at n=16 trace to the even/odd pair (items 11, 17).
23. **open.** Nothing fitted. Next: with a rate form, ablate r=1 vs r=2 at the
    mixed label against the dense curves.
24. **partial.** Mixed n=16 one-mode cut: s = 3672 at eta=0.01, R=1.095. Next:
    s(1) for b=0, n=4..32.
25. **partial.** Box: n<=16 exact dense, all labels, argmax at eps 1e-1 to 1e-6;
    n=32 exact dense (b=0, single-zero) and b=0 lumped. Draft
    `reference/table_entry_draft.json`; starred cells UNSURE (r = 6/5 [GUARD]):
    anticoncentration and weak relative 5/6 ln n, weak additive 5/12 ln n,
    strong relative 1.16 n (n=32 T_rel(1e-3) predicted 1384.76, exact 1384.82).
    **Strong additive and measurable: partial.** hc_p32 T_L1(1e-3) = 445.26 (1e-6:
    668.93) vs the K_n-transport 424.5 (646.6): +20.8 (+22.3) gates, F-hc-37
    threshold 15. The miss lies wholly in shell 0 (ladder <= 0.05 gates).
    Coefficient (1+p_b+q)/r [GUARD], p_b = power of n in the pair slope b(n):
    1/2 on K_n [D], local ~2 on Q_m (b_Q/sqrt n = 0.005, 0.75, 2.15); q in
    [0, 0.14] the ladder's power. Bracket 1.25-2.54 ln n: unresolved.

## Next actions

1. Done 2026-10-23: hc_z32 gated, hc_p32 tested, n=32 Stab chains run (items 9, 10, 25).
2. Strong additive: b(n) of the shell-0 even/odd pair (tunnelling slope and
   splitting, 7.6e-8 at n=32) in theory; n=64 is out of numerical reach.
3. A lower bound on the gap (r = 6/5 is the load-bearing conjecture).
4. Certify the n=32 same-sector argmax (b=0 vs checkerboard, all-ones).
