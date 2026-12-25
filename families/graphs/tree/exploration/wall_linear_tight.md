# Wall-linear ansatz test (wall_linear.py)

Tests f_1(b) ~ c_0 + sum_e a_e [e in W(b)], a_e depending only on edge depth
d, via the pi-weighted L2 projection onto span{1, N_1, .., N_h}
(N_d = wall count at depth d). Exact full-enumeration at n=7,11,15
(weight_profile.exact_same/exact_mixed); Aut-lumped orbit chain at n=23,31
(N_d is Aut-orbit-invariant, so one representative label per orbit suffices,
per region_profile.py's orbit machinery).

## Fraction captured, same-sign f_1

|n|route|frac_full (span 1,N_1..N_h)|frac_total (span 1, total walls)|
|-|-|-|-|
|7|exact|0.559|0.474|
|11|exact|0.212|0.175|
|15|exact|0.055|0.041|
|23|lumped|0.0153|0.0072|
|31|lumped|0.0000295|0.0000197|

The captured fraction falls by roughly a factor of ~3-4 per doubling of n,
and is heading to zero, not to a plateau. **WALL-LINEAR is decisively
rejected** for f_1: not merely below the 0.8 trigger, but collapsing.

## Other modes

|mode, n|frac_full|frac_total|note|
|-|-|-|-|
|mixed f_1, n=15|0.00012|0.0000056|essentially no wall-linear content at all|
|band (gap 0.435), n=15|0.392|0.249|highest of any mode tested|
|band (gap 0.404), n=23|0.217|0.088|same downward trend as f_1|

## Coefficient profile a_d (full-h fit, span 1,N_1..N_h)

|n|a_1|a_2|a_3|a_4|
|-|-|-|-|-|
|7 (same)|-0.061|-0.631|-|-|
|11 (same)|-0.093|-0.379|-0.107|-|
|15 (same)|-0.029|-0.019|-0.152|-|
|23 (same)|-0.015|-0.009|-0.081|0.011|
|31 (same)|-0.0001|-0.0004|-0.0003|-0.0025|

The deepest-depth coefficient dominates at every n (consistent with
wall_reformulation_notes.md's finding that 95% of the L2 weight sits on
deepest-level walls), but a_d/a_deepest is NOT n-independent: it does not
even hold a consistent sign pattern across depths (a_2 flips sign in
magnitude relative to a_3 between n=11 and n=15/23), and all coefficients
shrink toward 0 with n at roughly the same rate the fraction does. There is
no stable depth profile to report — the whole linear fit is vanishing, not
just re-scaling.

## Step 2 (predictions) — NOT ATTEMPTED

Step 2's trigger (frac > 0.8, stable in n) is not met at any n, so f_1(0)
and E_pi|f_1| were not predicted from this ansatz; comparing 1.18/1.55/1.86/
1.72/1.56 and 0.88 against a near-zero-content linear fit would not be
informative.

## Step 3 — degree-2 wall-pair terms

Added adjacent, sibling, and ancestor wall-pair counts, grouped by
(unordered) depth-pair for Aut-invariance (e.g. at n=15: 3 adjacent-depth
pairs, 3 sibling-depth pairs, 3 ancestor-depth pairs = 8 extra terms).

|n, mode|frac_full (deg 1)|frac_deg2 (deg 1+2)|
|-|-|-|
|7, same|0.559|0.802|
|11, same|0.212|0.402|
|15, same|0.055|0.102|
|23, same|0.015|0.035|
|31, same|0.0000295|0.0000541|
|15, band|0.392|0.632|
|23, band|0.217|0.342|
|15, mixed|0.00012|0.0017|

Degree-2 roughly doubles the fraction at every n but the absolute level
still decays with n at the same rate as degree 1 (n=31 same-sign: 5.4e-5).
**No fixed low degree suffices** — the pattern (halving-or-worse fraction
per size increase, for both degree 1 and degree 2) says the true dependence
of f_1 on the wall set is not a bounded-degree polynomial in wall
indicators at all, consistent with wall_reformulation_notes.md's earlier,
independent finding that even a log-additive product-over-walls ansatz
gives R^2=0.26 at n=15. The wall coordinates capture *which* edges disagree
but f_1's actual dependence on the wall configuration is high-order/
non-polynomial (plausibly the tree-tensor-network / cavity-recursion
structure that file's singular-value analysis points to), not a low-degree
function of per-depth wall counts.

Code: `wall_linear.py`. Results: `results/wall_linear/wall_linear.json`.
Total wall time 101s (n=31 same-sign lumped dominates at 90s).
