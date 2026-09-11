# Region profile of the slow/band eigenfunctions (region_profile.py)

Var_explained(region) = E_pi[(E[f|region])^2] / E_pi[f^2] (E_pi f ~ 0 to
1e-14 throughout, checked). Wall: n<=15 exact <1s; n=23,31 root mode 2.9s /
77.8s (Aut-lumped); n=15,23 band mode 0.1s / 9.2s. Total 91s.

## Test 1 — root mode (same sign, q=2), region = top-L levels

EXACT (n=7,11,15, full 2^n) / Aut-LUMPED EXACT (n=23,31, shape_lumped.py's
all-zero-query orbit chain — not a truncation, same construction as
same_slowmode.py). Region = Aut-orbit of the label restricted to levels
0..L-1 (shape_lumped.shapes_for/canon on a depth-truncated children list,
swap-decisions from the full tree's iso classes).

|n|L=1|L=2|L=3|L=4|
|-|-|-|-|-|
|7 (exact)|0.017|0.120|1.000\*|-|
|11 (exact)|0.005|0.052|0.969|1.000\*|
|15 (exact)|0.0001|0.0010|0.0145|1.000\*|
|23 (lumped)|0.00003|0.0004|0.0074|0.9998|
|31 (lumped)|~0|~0|~0|0.00004|

\*L = tree depth+1: the region is the whole tree, so 1.000 is a trivial
identity, not evidence of concentration.

f1(0) [all-zero label] vs the region-only prediction E[f1|region](all-zero):
region always UNDER-predicts (e.g. n=15: pred 0.007/0.036/0.231 at L=1/2/3
vs exact 1.858); E_pi|f1| (0.88-0.89 at every n) vs E_pi|E[f1|region]|
tracks the same fraction shortfall (n=15, L=3: 0.089 vs 0.884).

VERDICT: no fixed L works. Fraction jumps from ~0 to ~1 only once L reaches
(trivial) full coverage, and at n=31 -- the first COMPLETE depth-4 tree in
this range -- even L=4 (top 4 of 5 levels) misses almost everything (4e-5),
because the deepest level alone holds half the tree's vertices and the
root mode's variance is concentrated there, not near the root.

## Test 2 — mixed-sector slow mode, exact, n=7/11/15

RAW bit-pattern regions (no orbit quotient: this mode is NOT Aut(tree)-
invariant -- its single-zero amplitude depends on site depth, per
eigfn_anatomy.py -- so raw and orbit-quotiented regions differ here).

|n|top-L: L=1|L=2|L=3|ball: r=1|r=2|r=3|
|-|-|-|-|-|-|-|
|7|0.008|0.062|1.000\*|0.107|0.480|0.516|
|11|0.003|0.026|0.488|0.006|0.027|0.057|
|15|0.0001|0.0005|0.0073|0.004|0.021|0.046|

\*L=3=full tree at n=7. VERDICT: no fixed region works, and it gets WORSE
with n at every fixed L or r (e.g. ball r=1: 0.11 -> 0.006 -> 0.004) --
this mode's mass concentrates ever more thinly across depth-dependent
single-zero sites as n grows.

## Test 3 — leading same-sign band mode (gap in [0.39,0.46]), n=15,23

Aut-lumped EXACT eigenpair (same chain as test 1: every point already an
Aut-orbit, so no extra multiplet projection is needed); n=15 gap=0.435,
f(0)^2=4.09 (1 mode in range); n=23 gap=0.404, f(0)^2=8.95 (3 modes in
range, largest-w picked, matches same_band.md's independently-computed
f_k(0)=2.99 for this mode). Region = radius-r ball around each of the 8
deepest leaves, applied to the orbit's representative label (a documented
PROXY for a true ball-orbit quotient -- see the module docstring) and
averaged; min/max show the leaf-to-leaf spread from that proxy.

|n|r=1 mean (min-max)|r=2|r=3|
|-|-|-|-|
|15|0.137 (0.006-0.387)|0.305 (0.183-0.411)|0.330 (0.199-0.452)|
|23|0.091 (0.002-0.496)|0.223 (0.067-0.585)|0.236 (0.080-0.602)|

VERDICT: partial capture (~0.3 at r=2-3), roughly n-independent over this
range but wide leaf-to-leaf spread -- not a clean fixed-region story either,
though closer than tests 1-2.

## Test 4 — fixed-size-region trigger

NOT TRIGGERED. No L is both >90% and n-stable: L=4 is >99.99% at n=11,15,23
but collapses to 4e-5 at n=31 (the complete-tree threshold effect above).
No L/r in tests 1-3 clears the bar. No region-only large-n prediction is
computed.
