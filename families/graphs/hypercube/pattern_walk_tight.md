# PATTERN walk -- graphs/hypercube (tight)

`graphs/hypercube` (Q_m, n=2^m in {4,8,16,32}, `edge_averaged`: one random edge
per layer, T counts gates), q=2; status 2026-11-01. eps: L1 = 2 TVD; rel and diag
in ratio units. Single-zero: b=(1<<n)-2. **exact dense** = float64 2^n deviation
propagation (`families/graphs/cycle/exact_dense.py --family hypercube`); **exact
lumped** = orbit chain under Aut(Q_m) (b=0) or Stab(b). Data: `results/`. F-hc-N:
`auditor_suggestions.md`. Theory: `theory_working_notes.tex` sec:hcperron,
sec:hctunnel; `theory/gap_lower_bound.tex`.

## The method

1. **done.** Each row: `T = ln(A(n)/eps)/ln(1/lambda_1(n))` plus corrections.
2. **done (intent).** n first at fixed eps=1e-3 (four n only); second form eps->0
   at fixed n.
3. **partial.** Mixed even/odd tops differ by 1.3e-3 (n=16), 7.6e-8 (n=32)
   [exact lumped]: eps-first resolves them only at absurd eps. Next: name the
   order on every mixed row.
4. **n.a.** No self-consistency in use.

## Set up

5. **done.** Weingarten oracle n=4: 5.6e-16. Strong = mixed at every n: single-zero
   T_L1(1e-3) = 31.96, 91.70, 205.04 vs same-sector argmax 30.13, 70.09, 126.74
   [exact dense].
6. **done.** pi_b = `haar_row` of b's class. Mixed spectrum = even plus odd
   (prop:mixedparity [DERIVED]).
7. **done.** Same sector: odd is faster, so max(even,odd) = even. Pair max =
   diagonal max, n=4,8 [GUARD; lem:gramcollapse].
8. **done.** A1-A5, A1'', A6, A7; equivariance gate 1e-15.

## Get exact data

9. **done.** Dense: n<=16 all labels, laptop. n=32 (campus): b=0 same 8.1 h;
   single-zero mixed 27.4 h; both match the lumped curves to 8e-13.
10. **done.** Orbits n=4,8,16. n=32: `lumped_aut.py` (1.23M orbits, 5 min; b=0
    T_L1(1e-3) = 249.2273, T_rel = 307.1548); `lumped_stab.py` (37.3M orbits, 1.3 h,
    25 GB, group computer).
11. **done, n<=16 and n=32 b=0.** Local L1 rate flat to 1e-3 from T=4, 24, 166, 231
    (b=0, n=4..32); single-zero mixed n=16 only from T=2456, beyond any dense run
    (even/odd pair, F-hc-1).
12. **done.** Deviation gauge: n=16 tails reach 1e-13 to 1e-15.

## Build the formula

13. **partial.** Eigenspace step done per class. b=0 sees only translation-
    invariant levels; single-zero mixed sees each of the top 11.
14. **done (measured).** Argmax over all orbits, n<=16, eps 1e-1..1e-6 [exact]:
    mixed = single-zero; same = b=0 at n=8,16, checkerboard at n=4. n=32: finite
    depth among {0, all-ones, odd weight-1} only, rank 1 on the even class (F-hc-72).
15. **partial.** b=0, r=1: D = 5.24, 1.38, 0.514, 0.814 (n=4..32) [exact].
    **D = Theta(1) is not the legal test**: with c_2 ~ c_1^2/2 (a K_n fact; on Q_5
    the He_2 weight is a band of modes, sum_{j=2}^{14} c_j/c_1^2 = 4.20) the residual
    at c_1 lambda_1^T = eps is c_1^{1-D} eps^D, so uniform legality needs D >= 1 -
    O(1/m). Formally D -> 1 (R_2 -> 12/5), but no lower bound on R_2 exists.
    Rank 1 at b=0 is therefore (RL_0), unproved; evidence S(0.1) =
    diag_0/(c_1 lambda_1^T) = 1.077, 1.131 (n=16, 32) [exact], K_n 1.092, 1.088. Single-zero mixed, r=1: D = 0.457, 0.430, 0.020, 2.3e-6, illegal from n=16
    (even/odd pair); pair as one cluster D_pair = 0.44, 0.25, 0.169 (n=8, 16, 32)
    [exact]. Levels = Walsh shells k=0..m, n(1-lambda_k) <= 6/5 + 4k/(5m) [D]; the
    ladder moves L1 by <= 0.05 gates at n<=32 [D].
16. **partial.** b=0 cuts fall between non-degenerate levels; never split the pair.
17. **partial.** Mixed shell-0 pair (n=16): A_L1 = +2829/-3093, kappa_C = 22.4, so
    one rate fails on L1. b=0:
    kappa_C = 1 (all c_j >= 0, A6), but the level to cut is He_2, a band at n=32
    (modes 2, 4 carry 0.52, 0.21 of the overlap with He_2(|a|)): no single c_j
    equals the level total.
18. **done (limit and b=0 amplitude proved).** n(1-lambda_1) = 0.869, 0.789, 0.984,
    1.059 (n=4..32) [exact]. **lim n(1-lambda_1) = 6/5 [D]** (thm:glsharp, audited),
    R_m = 6/5 - (12/25)/m + O(m^-2) < 6/5 (even class). **Amplitude at b=0 [D]:**
    c_1(0)/n -> 3/4, A_L1/sqrt(n) -> sqrt(3/2pi) = 0.691, Corr^2(|a|, f_1) -> 1: K_n's
    constants, pointwise at the label (prop:hcperron).
19. **done at b=0 [D]; partial elsewhere.** No closed form for u_1 (Aut orbits, not
    a product set). The pointwise route is positivity: f_1(0) = sum_A y_A(1-m_A) over
    the Perron law y of the dual biased voter (lem:gldual), so c_1(0) =
    nN^2/(3Q^2(1+E)); N, Q from the law of |A|, E = O(m^{-1+delta}) the variance
    ratio of degree >= 2 to degree 1 (numerator pointwise, denominator class-wide).
    Exact c_1/n = 0.16, 0.45, 1.09, 0.96, A_L1/sqrt n = 0.386, 0.512, 0.787, 0.775
    (n=4..32). First order c_1/n = (3/4)(1 + 0.7331/m) [D, formal]: the 1.18 ratio
    to K_n at n=16, 32 is that 1/m transient, not a trend to fit. Strong relative: A_mix = theta(n)/(n pi_b) [D, prop:hcsim],
    theta -> 1 [D, window of prop:glmirror], theta = 0.79, 0.80, 0.89 (n=8,16,32);
    theta(32) is a finite-size number conditional on the odd top (F-hc-13).
20. **partial.** No linearizer; the dual biased voter on sets plays its role. b=0
    is the extreme label, power n^1 [D] (boundary reading, no resonance). The
    shell-0 pair: splitting = voter sweep time, delta 2^n >= c n^{1.0307}/sqrt(m)
    [D], p_b = 0.5307 [formal].
21. **n.a. for data (L1 exact).** L1 upper bounds use ||.||_1 <= sqrt(diag(2T)), a
    declared inequality. Lower side
    T >= ln(c_1/eps)/ln(1/lambda_1) [D, prop:hcposlb]: with r=6/5 and c_1 ~ (3/4)n,
    anticoncentration, weak relative T/n >= (5/6) ln n + O(1) [D]; weak additive
    (5/12) ln n [D, cor:glwilson]. Strong relative two-sided [D] (cor:glstrongrel;
    A1'', A4, A6): (5/6) ln4 = 1.155 of n, correction +0.462 n/log2 n [D, formal].

## Reconcile and deliver

22. **partial.** Mixed-row discrepancies at n=16: the even/odd pair (items 11, 17).
23. **open.** Nothing fitted. Next: ablate r=1 vs r=2 at the mixed label.
24. **partial.** Mixed n=16 one-mode cut: s = 3672 at eta=0.01.
25. **partial.** Box: n<=16 exact dense, all labels; n=32 dense (b=0, single-zero);
    delta past n=32 Monte Carlo to 2^24 [approximate].
    **Strong relative 1.16 n: [D] two-sided, no star** (n=32 T_rel(1e-3) predicted
    1384.76, exact 1384.82). **Anticoncentration 0.83 ln n\*:** amplitude and lower
    side [D]; star = upper side, conditional on (RL_0). **Weak relative 0.83 ln n\*,
    weak additive and measurable 0.42 ln n\*:** amplitude, lower side [D]; star =
    (RL_0) + (ARG) (cor:glconditional), about b=0 and the argmax; rank 1 at every
    label is false (prop:glrlfalse). **Strong additive and measurable 1.282
    ln n\*:** [formal] (1+p_b+q)/r, p_b = 0.5307, q = 0.0076, from nu_2 = 2.0307
    (upper side unproved); K_SA >= 0.979 [D]; "K_n with a 1/m drift" false [D]; walker
    form on Q_m [F]. hc_p32 T_L1(1e-3) = 445.26 vs K_n transport 424.5 (F-hc-37
    fired); the n=32 local exponent 2.05 is finite-size. Shell-0 [conditional]: n=64
    T(1e-3) = 956-959, T(1e-6) = 1392-1395. **Two offsets above
    the slopes.** (i) [D, formal] T/n = (5p/6) ln n + 0.231 p + O(1/log2 n). (ii)
    Observed n=32, eps 1e-2/1e-3, exact minus form, gates per site: +0.99/+1.19
    (anticoncentration, weak relative), +0.67/+0.90 (weak additive), +4.15/+4.37
    (strong relative); anticoncentration at 1e-2: 0.74 rate + 0.23 amplitude (1/m
    transient, item 19).

**Open:** (RL_0) at b=0; (ARG) on bulk labels ([D] at bounded weight); a lower bound
on R_2; the upper side of nu_2 and A_mem; the identity of the odd top (F-hc-13); the
n=32 same-sector argmax beyond {0, all-ones, odd weight-1} (F-hc-72).

**PATTERN defects found this round:**
- PATTERN 15: D = Theta(1) is not sufficient for uniform rank-1 legality; needs D >=
  1 - O(1/m) when c_2 ~ c_1^2/2 (lem:truncexp's reading needs c_next/c_1 bounded).
- PATTERN 14/19: no route when there is no closed eigenvector but the dual chain has
  a Perron law; positivity fixes the b=0 row, not the argmax over labels.
- PATTERN 25: no slot for "lower side [D], upper side conditional".

## Next actions

1. (RL_0): control the voter with killing from bulk sets (|A| ~ n/3), or bound R_2
   below.
2. (ARG) on bulk labels: lead is the Gram bound diag_b(2s+t) <= E_x diag_x(t).
3. Strong additive: upper side of nu_2 and A_mem; test the n=64 shell-0 predictions
   if a route reaches n=64.
4. Certify the n=32 argmax beyond three labels; identify the odd top.
