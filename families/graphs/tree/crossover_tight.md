# Fixed-eps vs eps -> 0: which growth law the tree deliverable needs

Labels: **E** exact (cached curves, `results/cutoff_test/`), **M** model
output, **D** derived, **H** heuristic.

## 1. Claim

The additive-strong depth at fixed eps and n -> infinity is set by the
branching-random-walk (BRW) speed of the front, not by the growth s(q) of
ln A1. s(q) governs the small-eps regime, eps <~ n^(-kappa'). The headline
target is that regime (2026-10-03): T/(n-1) = (1/mu)[ln(1/eps) +
s log2 n] + O(1), with mu exact and s the one missing constant. This note
records why the fixed-eps law differs and by how much.

Reason (H, first-moment picture). eps(t) ~ sum over far leaves of a
single-path survival, ln eps ~ -h J(t/h) with J convex, J(v*) = 0,
J'(v*) = s* (BRW critical tilt), and J linear with slope mu at large
argument (the resonant tail). R1, T = [ln(1/eps) + ln A1]/mu, is the
extension of that linear branch, so R1 >= truth, with equality only once
ln(1/eps) grows in proportion to h. At fixed eps the local decay rate -d ln eps/dt therefore
falls from mu toward s* as n grows, and T/(n-1) ~ v* log2 n.

## 2. Evidence: local decay rate at fixed eps (E)

rate/mu at the point where eps(t) = eps, root probe, complete trees:

| q | n | 0.5 | 0.1 | 1e-2 | 1e-3 |
|---|---|---|---|---|---|
| 2 | 7 | 1.085 | 1.037 | 1.030 | 1.030 |
| 2 | 15 | 0.851 | 0.925 | 0.961 | 0.982 |
| 2 | 31 | 0.731 | 0.846 | 0.899 | 0.930 |
| 3 | 7 | 0.953 | 1.068 | 1.057 | 1.050 |
| 3 | 15 | 0.806 | 0.924 | 0.964 | 0.980 |
| 3 | 31 | 0.719 | 0.858 | 0.918 | 0.944 |
| 4 | 7 | 0.955 | 1.060 | 1.069 | 1.064 |
| 4 | 15 | 0.790 | 0.895 | 0.962 | 0.984 |
| 4 | 31 | 0.692 | 0.837 | 0.910 | 0.943 |

At fixed eps the rate drops below mu, and the deficit grows with n
(q=2, eps=1e-3: +3%, -2%, -7%). Deepest-leaf probes at n=15 show the same
(0.967, 0.920, 0.898 at q=2,3,4). The exact curves approach their rank-1
asymptote from below in rate, more slowly as n grows.

R1 against exact T(1e-3)/(n-1), using exact ln A1 (E): root 1.03, 1.03,
1.05 (q=2, n=7/15/31), 1.05-1.06 (q=3,4); leaf 1.02-1.07 at n<=15. R1 is
an upper bound everywhere it was checked, by 2-7%.

## 3. The fixed-eps increment matches v*, not the amplitude growth

Per-doubling increments of T(1e-3)/(n-1), root probe:

| q | exact 7->15, 15->31 (E) | R1 with exact ln A1, 15->31 (E) | window-chain v* (D) | union model, h=9 (M) | Model B r=3, h>=4 (M) |
|---|---|---|---|---|---|
| 2 | 6.29, 5.39 | 6.83 | 5.563 | 5.56 | 5.69 |
| 3 | 3.77, 3.49 | 3.86 | 3.703 | 3.71 | 3.77 |
| 4 | 3.31, 3.04 | 3.27 | 3.218 | 3.23 | 3.31 |

The exact increment is falling: above v* at 7->15, 3-6% below it at
15->31. At q=2 the 15->31 value is 21% below what the amplitude growth
implies; at q=4 the two candidates differ by only 2% and the data cannot
separate them. Two
different front models (`union_window.py`: leaf-sum with the window-chain
edge law, w=4; `crossover_modelB.py`: walk recursion, r=3) give the same
large-h increment to 2%, equal to the window-chain v* of
`prediction_tight.md`. v*(2)=6.45 in `theory.tex` is the r=infinity bare
walk, whose tail is wrong; 5.56 is the better value.

Absolute T is less good: the window-chain leaf sum overshoots exact T by
3-8% at the root and 5-21% at the deepest leaf (q=2 worst), versus
+1.3/+3.9/+3.3% for the bare leaf sum (q=2/3/4). Its local rate is ~0.15
too high at eps=0.5 and 3-5% too high at 1e-3 (n=31). Model B shows the
same falling-rate trend but sits ~0.12 low (its tail rate is 0.93 mu).

## 4. Consequences

- Secondary (fixed-eps) result: T/(n-1) = v* log2 n + O(1) at the root,
  v* = 5.56/3.70/3.22 (q=2/3/4) from the window chain, no fitted
  constants. The leaf adds a climb term, still to be checked the same way.
- The q=2 increments rule out s/mu as the fixed-eps slope; the two slopes
  differ by 2-20%. The headline (small eps) still needs s(q).
- Open for the fixed-eps row: the O(1) offset (Bramson log and climb),
  the leaf probe, where both front models overshoot, and whether the exact
  increment levels off at v* or keeps falling (two increments only).

## 5. Corrections to existing notes

- `front_bath2_tight.md`, "eps-slope": the 6-9x discrepancy compares a
  slope (1/mu = 2.95 per unit ln eps) with a rate (0.309). In matching
  units the measured n=31 rate is 0.91-0.93 mu, as in §2.
- `theory.tex` §R2/R1 crossover: "R1 overshoots exact T by 20% at n=31"
  does not reproduce with the exact ln A1 (root 5%, deepest leaf ~5-6%
  using ln A1 = 7.78-7.92 against exact T/(n-1) = 41.5). It likely
  predates the exact amplitude.
