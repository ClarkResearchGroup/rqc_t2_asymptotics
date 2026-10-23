# PATTERN walk -- graphs/hypercube (tight)

`graphs/hypercube` (Q_m, n=2^m in {4,8,16,32}, `edge_averaged`: one uniform
random edge per layer, so T counts gates), q=2, 2026-10-21. eps: L1 =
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
3. **partial.** The mixed-sector even/odd tops differ by 1.3e-3 (n=16) and
   7.6e-8 (n=32) [exact lumped]: eps-first resolves them at n=32 only near
   eps~1e-190000; n-first sees one mode. Next: name the order on every mixed row.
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
   115.60), so max(even,odd) = even. Mixed has no parity blocks (one gate moves
   0.6 of row mass across parity). Pair max = diagonal max at every T, n=4,8
   [GUARD: forced by lem:gramcollapse]; rel T = diag T at the argmax in all 12
   cells x 4 eps, but not off it (b=0, n=4: 29.41 vs 26.44).
8. **done.** A1, A2, A3, A4, A5 (depth-2 Markov check 1.4e-15); A1'' at every
   depth (convex mix of PSD projectors; lambda_min(layer) >= -1.7e-16); A6
   (detailed balance <= 2e-19); A7 (rank K_Haar=2: oracle n=4, lim K^T n=8; two
   unit eigenvalues per sector, n<=16). lem:equivariance also needs an
   Aut(Q_m)-invariant layer: gate passed to 1e-15. Labels missing from
   `argmax_orbits.py` meta (F-hc-5).

## Get exact data

9. **partial.** Dense: n<=16, ~1 s per row, laptop. n=32 dense running on the
   campus cluster (hc_z32 11719320: b=0 same; hc_p32 11719321: single-zero
   mixed); wall = memory, 32 GiB per vector. Next: gate hc_z32 against item 10
   to <=1e-8 (F-hc-9); quote only T_reach from hc_p32.
10. **partial.** Orbits (Burnside-checked) at n=4,8,16: Aut 6/22/402,
    Stab(vertex) 12/80/3984. n=32 b=0: `lumped_aut.py`, an Aut(Q_5) chain
    (616126 even + 612032 odd orbits, table-free canonicaliser, 5 min laptop):
    T_L1(1e-3) = 249.2273, T_rel = T_diag = 307.1548, lambda_1 =
    0.966917811228083 [exact lumped; matches an independent scratch build to
    1e-13]. Mixed n=32 Stab chain: ~3.6e7 orbits, ~46 GB. Next: Stab chain on
    the group computer.
11. **done, n<=16 and n=32 b=0.** Local rate flat to 1e-3 against the exact
    lambda_1, L1: b=0 from T=4, 24, 166, 231 (n=32 lumped); single-zero mixed
    from T=14, 142, and at n=16 not within the dense run (T<=643), only from
    T=2456 (E~1e-64) [exact lumped]. There the per-step ratio at T~510
    (0.940075) and rel/L1 (3.79e4) are pre-asymptotic; asymptotes 0.9384799196
    and 1.214e4 (F-hc-1). Compare a local rate to the eigenvalue, not the curve.
12. **done.** n=16 dense tails reach 1.7e-13 (same), 2.7e-15 (mixed L1), below
    the raw floor 1.4e-11, and match lumped to 6.5e-13. The collapse check needs
    per-step row re-projection (without it, spurious 1e-5 to 7e-3).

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
    Single-zero mixed, r=1: D = 0.457, 0.430, 0.020, illegal at n=16 (even/odd
    pair); D=2.3e-6 within the pair at n=32. Next: pair as one cluster, D at r=2
    for n=16, 32.
16. **partial.** b=0 cuts fall between non-degenerate levels. Mixed: never split
    the pair; inside exact multiplets (e.g. 0.923274 x4) kappa_C is
    basis-dependent.
17. **partial.** Mixed n=16 pair: A_L1 = +2829/-3093, kappa_C = 22.4, so one rate
    fails on L1, as observed. b=0: kappa_C = 1.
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
19. **open.** No closed form for u_1. The even top is Aut-symmetric, so it lives on the
    Aut orbits (6, 22, 222, 616126 even), not a product set; sec:labelsum does
    not apply as is. Next: try f affine in orbit invariants, test
    c_1(b) = f(b)^2/E_pi[f^2] on the lumped eigenvector.
20. **open.** No linearizer named. Q_m = Q_{m-1} x K_2 is the natural recursion;
    b=0 is an extreme label, so a boundary power of n is possible. After 19.
21. **n.a.** L1 is read exactly; no closure.

## Reconcile and deliver

22. **partial.** 0.940075 traced to the unresolved even/odd pair (items 11, 17).
23. **open.** Nothing fitted. Next: with a rate form, ablate r=1 vs r=2 at the
    mixed label against the dense curves.
24. **partial.** Mixed n=16 one-mode cut: s = 3672 at eta=0.01, R=1.095. Next:
    s(1) for b=0, n=4..32.
25. **open.** Box: n<=16 exact dense, all labels; n=32 b=0 exact lumped; argmax
    at eps 1e-1 to 1e-6; tails to E~1e-64. Next: series JSON.

## Next actions

1. Gate hc_z32 against the n=32 lumped values (item 10); hc_p32: T_reach only.
2. Run the n=32 mixed Stab(vertex) chain on the group computer.
3. Mixed label at r=2: D and s at n=16, 32.
4. Closed-form trial bounds on the gap in m (degree <= 3); then A_L1(n) at b=0.
5. Certify the n=32 same-sector argmax (b=0 vs checkerboard, all-ones).
