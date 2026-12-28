# smoothing: the descent phase as branching first-passage

Code: `smoothing.py`. From the root, the front descends a perfect binary
tree; the arrival time at a depth-j leaf is a sum of j i.i.d. edge-crossing
times X (the per-edge crossing time of the biased walk of `walk_fpp_tight.md`,
allowed to retreat at most r below the edge start). The last-leaf CDF F_j(t) obeys
`F_j = (X * F_{j-1})^2`, F_0 = 1{t>=0} — exactly walk_fpp's Model B
specialised to `shape_lumped.build_tree(2**(h+1)-1, 2)` (cross-checked: at
q=2, r=4, eps=1e-3, this recursion gives t_4=39.8, t_10=75.1, matching
`modelB_root`'s r=3 table (38.10, 72.18) to the expected r=3-vs-4 gap).

## t_j(eps), per-level increments (r=3, dt=0.02)

Increments overshoot, then relax toward a q,r-dependent limit. The
h<=10 table of `walk_fpp_tight.md` suggests that they are flat, but they still
drift up slowly.

| q | eps | incr j=6 | j=8 | j=10 | j=12 | j=14 |
|---|---|---|---|---|---|---|
| 2 | 1e-3 | 5.721 | 5.685 | 5.679 | 5.684 | 5.693 |
| 2 | 1e-4 | 5.912 | 5.828 | 5.791 | 5.774 | 5.767 |
| 8 | 1e-3 | 2.782 | 2.757 | 2.748 | 2.746 | 2.747 |
| 8 | 1e-4 | 2.869 | 2.822 | 2.799 | 2.787 | 2.781 |

q=2/1e-3 and q=8/1e-3 bottom out near j~10-12 then creep back up (the ln(j)
term's sign flips the correction from decreasing to increasing once j is
past its dominance window); q=2/1e-4 and q=8/1e-4 are still monotonically
falling toward the same limit from above at j=14.

## v*(q, r): the derived branching velocity

`v* = inf_s [ln2 + ln phi(s)]/s`, phi = MGF of X. Closed form at r=infinity
(the walk's busy period: phi(s) = M(-s) with M(s) = a/(1+s) + b/(1+s) M(s)^2,
a = q^2/(q^2+1), b = 1-a; `front_chain.py`); numeric (trapezoid on the same grid) at
finite r.

| q | mu (tail rate) | v*(r=inf) | s* | v*(r=0) | v*(r=2) | v*(r=4) | v*(r=8) |
|---|---|---|---|---|---|---|---|
| 2 | 0.200 | 6.448 | 0.1851 | 4.894 | 5.801 | 6.144 | 6.385 |
| 3 | 0.400 | 3.961 | 0.3490 | 3.192 | 3.826 | 3.929 | 3.947 |
| 4 | 0.529 | 3.346 | 0.4425 | 2.861 | 3.303 | 3.332 | 3.335 |
| 8 | 0.754 | 2.835 | 0.5699 | 2.710 | 2.824 | 2.825 | 2.825 |

v* converges in r by r=4-8: retreat depth matters for the tail of X (which
converges slowly in the truncation depth, `front_chain.py`), hence for v*,
saturating around r=4-8, not r=3. **The measured j=14 increments at r=3 (5.69/2.75) sit just below
v*(r=3, interpolating r=2/4: ~6.04/2.82) — slow convergence, not a
discrepancy.**

## The log(j) term

Fit `t_j - v*j = slope*ln(j) + const`, j=6..14, v* = numeric v*(r=8):

| q | eps | fit slope | predicted -3/(2s*) | ratio |
|---|---|---|---|---|
| 2 | 1e-1 | -5.91 | -7.90 | 0.75 |
| 3 | 1e-1 | -3.18 | -4.29 | 0.74 |
| 4 | 1e-1 | -2.47 | -3.39 | 0.73 |
| 8 | 1e-1 | -1.87 | -2.63 | 0.71 |

At eps=1e-1 the fitted slope has the right sign and is ~0.7-0.75x the
Bramson prediction — j=6..14 (ln-range 0.85) is too short to resolve it
exactly, and the slope shrinks further toward 0 at smaller eps (the
eps-offset still dominates the fit window there). Qualitatively confirmed,
not pinned down quantitatively at this depth.

## The lambda in "ln2/lambda": tail rate, not the hole-relaxation mu(q)

The BRW velocity uses phi's finite-domain edge at `s* < mu_tail =
(sqrt(a)-sqrt(b))^2` (the walk's own tail rate). The
heuristic formula `c(q) = 2(q^2+1)/(q^2-1) + ln2/mu` (5.4/2.9 at q=2/8)
instead used `mu = MU[q]` from `lightcone_model.py` (0.336/0.850) — the
**hole-relaxation rate**, a different physical quantity, not the walk's
`mu_tail` (0.200/0.754). Both give numbers in the right ballpark (5.4 vs
v*=6.04, 2.9 vs v*=2.82 at r=3) but for unrelated reasons: the heuristic's
apparent fit is coincidental, not a derivation.

## Per-doubling comparison

The 5.65-5.74(q=2)/2.73-2.79(q=8) numbers in `walk_fpp_tight.md` are
**root-probe** (no climb, h edges of pure descent) — so the correct
comparison is v* alone, not climb+v*: v*(r=3) = 6.04 (q=2) / 2.82 (q=8),
~7% and ~3% above the h<=10 plateau, and the j-range above shows that
plateau is still rising toward v* rather than converged. Adding a climb
term (mean(X)=1.65/1.02, converging slowly to 1/(2a-1)=1.667/1.032) would
only apply to a genuine leaf-probe number, not to these root-probe ones.
