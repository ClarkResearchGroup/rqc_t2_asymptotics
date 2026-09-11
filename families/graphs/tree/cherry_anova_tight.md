# Cherry-block ANOVA of the same-sign slow mode (cherry_anova.py)

Block partition (VERIFIED in code, correcting the hand-guessed one in the
task brief): B_0 = deepest-level vertex + its children where it has any
("cherry", always size 3 for n in this task, including n=11 — BFS fill
packs children into the *first* parents at a level, so some deepest-level
parents are childless "lone_leaf_singleton" blocks, e.g. 4 at n=23);
remaining vertices grouped by parent, level by level, root a final
singleton. Wall: full run 7.2s (n=23 band-mode step is the slow piece, 5.8s).

PARITY CAVEAT (once): `same`-sector pi is a per-site product measure
conditioned on total-weight parity, not unconditional, so block-ANOVA
orthogonality is exact only up to an O(1/n)-ish cross-block term — see n=7
below for how bad this gets small.

## Step 1 — ANOVA fractions (EXACT, full 2^n)

a = sum frac_i (cherries only), b = sum frac_i (all blocks), c = sum pure
pairwise, d = 1-b-c ("rest": higher order + orthogonality violation).

|n, sector|K blocks|N_cherry|a|b|c|d|site deg-1 sum|
|-|-|-|-|-|-|-|-|
|7, same|3|2|1.455|1.471|-0.022|**-0.450**|0.466|
|11, same|6|2|0.080|0.289|0.616|0.095|0.233|
|15, same|6|4|0.121|0.122|0.577|0.301|0.036|
|15, mixed|6|4|0.061|0.061|0.289|0.650|0.018|

n=7 has d<0 — parity breaks Hoeffding orthogonality badly at this size (only
3 blocks, no slack); n>=11 is well-behaved (b+c+d=1, all >=0). n=15 mixed
site-deg-1 sum (0.018) matches eigfn_anatomy.md's Walsh degree-1 fraction
(0.018) almost exactly — cross-check between two code paths.

**Trigger check (a or b > 0.7 at n=15): NOT MET** (a=0.121, b=0.122). Pairwise
interaction (c=0.577) dominates over single-cherry main effects. The
h-extraction below still ran, per the task's instructions, as a diagnostic —
read as exploratory, not as validating an additive-cherry regime.

## Step 2 — h(b), additive model (n=15 EXACT, full 2^15; convention:
bit0=parent, bit1=child_a, bit2=child_b, order = build order)

|b|000|100|010|110|001|101|011|111|
|-|-|-|-|-|-|-|-|-|
|h(b)|0.174|-0.147|-0.215|0.080|-0.215|0.080|0.073|-0.200|
|pi(b)|0.422|0.141|0.141|0.047|0.141|0.047|0.047|0.016|

(column header = bits low-to-high, e.g. "110"=b0=0,b1=1,b2=1.) Child-swap
symmetric (h(010)=h(001), h(110)=h(101)), as required. Second cherry (verts
[4,9,10]) matches h to 1e-9 — Aut symmetry confirmed. E_pi[h^2]=0.03025.
n=11's cherry is ALSO 3-bit (not 2-bit as guessed): h(000)=0.201, Eh2=0.0400
— h(000)/sqrt(Eh2) = 1.003 at n=11 vs 0.999 at n=15, strikingly stable
despite h(000), Eh2 shifting ~15-30% individually.

**Cross-check (EXACT, independent route):** shape_lumped `query='single_zero'`
marked at one cherry leaf reproduces n=15's lam1 and cherry frac to
9-10 digits against the full-2^15 route (0.976209922 vs 0.976209922;
0.03024624 vs 0.03024624) — validates that construction. NOT usable at
n=23/31: eigsh ran >16 CPU-minutes without converging (large Stab(v)-orbit
space, clustered spectrum) — killed, abandoned. The all-zero-orbit-
representative "proxy" (test1/test3's machinery) is fast but WRONG for a
single cherry: cross-checked at n=15, frac=0.0015 vs true 0.0302 (20x low)
— NOT used for f1's h-table.

|n|route|f1(0) pred|f1(0) exact|E\|f1\| pred (exact enum / CLT)|E\|f1\| exact|anti_amp pred/exact|add_amp pred/exact|
|-|-|-|-|-|-|-|-|
|15|additive, EXTRACTED h|1.998|1.858|0.811 / 0.798|0.884|3.99/3.45|1.62/1.64|
|11|additive, EXTRACTED h|1.419|1.553|0.797/0.798|-|2.01/2.41|1.13/-|
|23|IMPLIED (inverted from known exact f1(0), N=4)|-|1.716|-|0.885|-/2.94|-/1.52|
|31|IMPLIED (inverted from known exact f1(0), N=8)|-|1.561|-|0.886|-/2.44|-/1.38|

Implied h(000)/sqrt(Eh2): n=23: 0.858, n=31: 0.552 (down from ~1.00 at
n=11/15) — genuine h shrinkage, growing additivity violation, or both;
can't distinguish from an implied number.

## Step 3 — cherry-only fraction (a), band mode (gap in [0.39,0.46])

Orbit-rep PROXY (same machinery as test3) — **flagged unreliable**: this
proxy under-reported f1's cherry fraction by 20x in the step-2 cross-check,
so these numbers are qualitative/order-of-magnitude only.

|n|gap|N_cherry|sum(frac_i)|mean (min-max)|
|-|-|-|-|-|
|15|0.435|4|1.088|0.272 (0.180-0.404)|
|23|0.404|4|0.747|0.187 (0.046-0.549)|

## Step 4 — additivity verdict

Cherry-additivity FAILS at n=15: main effects (a=0.121) are dwarfed by
pairwise cross-block terms (c=0.577) — most of f_1's variance is in
correlations between blocks, not single-cherry identity. If it held with an
n-independent h, anticoncentration ~ N_cherry\*h(000)^2/E[h^2],
additive-weak ~ N_cherry\*h(000)\*E|h|/norm, N_cherry~n/3; deriving h itself
needs a local eigenproblem on one cherry with mean-field coupling to the
rest of the tree — not attempted.
