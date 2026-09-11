# Root mode + leaf band: hypothesis test (rootleaf.py)

Tests: root mode (gap mu=0.335, q=2) plus an n-growing band of leaf-localised
excitations at gap ~0.4-0.46, weight ~O(1)/leaf. Code: `rootleaf.py`,
reusing `same_slowmode.py`'s operator and `shape_lumped.py`'s orbit reps.
Wall: part1+2 <1s, part3 0.1s (n=15) / 7.5s (n=23) / 487s (n=31, q=2 only).

## 1. Band clustering [EXACT eigenpairs, band membership by |gap-mu|<=0.15]

|n|q|mu|N_leaf|gap range|mu_leaf|W_leaf|n_leaf=(n+1)/2|W/leaf|
|-|-|-|-|-|-|-|-|-|
|15|2|0.333|1|0.435|0.435|4.09|8|0.511|
|19|2|0.334|4|0.407-0.456|0.421|7.43|10|0.743|
|23|2|0.335|3|0.404-0.453|0.410|11.26|12|0.939|
|15|4|0.672|1|0.773|0.773|9.93|8|1.241|
|23|4|0.672|3|0.773-0.792|0.775|18.70|12|1.558|

Mixed-sector spectral files (n=15,23,24) show the same 0.39-0.46 cluster
(2-3 modes each, e.g. n=23 site11: 0.412,0.419,0.459), confirming the band
is not an artifact of the same-sign lumping. W/leaf rises ~0.5->0.94 (q=2)
and ~1.2->1.56 (q=4) over n=15->23: same order of magnitude but not flat,
so "O(1) per leaf, n-independent" holds only loosely (factor <2 drift).
mu_anchored's open-boundary leaf energy at p=0.4/q=2 is L=3: 0.460, L=4:
0.422 -- brackets the measured band centre (0.41-0.46) numerically, but
mu_anchored's own verdict is that `open` does not converge with L, so this
is a coincidence at these L, not evidence of a true n-independent leaf mode.

## 2. Two-term model, t=T/(n-1) [approximate: 2 effective modes vs exact]

Calibrated per-q from n=23 (mu, mu_leaf, w1 above; W_leaf(n)=W/leaf x
(n+1)/2). Exact T from `reference/notions.json`; K=24 from `same_band` JSON
(only at n=15,19,23 q=2 and n=15,23 q=4).

|q|n|exact|2-term|err%|K24 err%|
|-|-|-|-|-|-|
|2|11|228.77|246.16|+7.60|-|
|2|15|341.95|347.58|+1.65|-0.00|
|2|19|447.35|450.34|+0.67|-0.00|
|2|23|550.65|554.30|+0.66|-0.00|
|2|27|659.02|659.33|+0.05|-|
|2|31|764.43|765.33|+0.12|-|
|4|7|67.66|74.29|+9.81|-|
|4|15|173.91|180.12|+3.57|-0.00|
|4|23|286.02|290.67|+1.62|-0.00|
|4|31|401.78|404.48|+0.67|-|

K=24 reproduces exact to <0.01% everywhere it's available (same as
`same_band.md`). The 2-term model's error shrinks with n in both q
families (7.6%->0.1%, 9.8%->0.7%): it captures the decreasing
per-doubling increment qualitatively, though the shrink is not perfectly
monotone (27->31 ticks up 0.05->0.12%, within noise of the leaf-count
extrapolation).

## 3. Root/band-mode locality by deepest-wall level [EXACT, q=2 only]

Orbit reps read out from `shape_lumped`'s `Shape.rep`; depth = standard
graph depth from root; "top L" = walls confined to depth < L; "bottom L"
= walls confined to depth >= H-L+1 (near leaves). Band mode picked as the
largest-weight mode with gap in (mu, mu+0.15] (skips the near-degenerate
root-swap partner noted in `same_slowmode.md` at n=31).

|n|H|root top1/2/3 %|band top1/2/3 %|band bottom1/2/3 %|
|-|-|-|-|-|
|15|3|9.2/9.6/15.0|10.9/12.8/17.4|23.0/58.2/82.6|
|23|4|0.79/0.82/1.37|2.39/2.85/4.96|5.27/22.68/53.12|
|31|4|0.065/0.068/0.12|0.48/0.58/0.95|3.11/21.72/52.66|

**Root mode is NOT height-bounded**: top-3-level mass falls 15%->1.4%->
0.12% as n grows (H fixed at 4 for n=23,31), i.e. it keeps shrinking, not
saturating -- this independently reproduces `mu_anchored.md`'s finding
that the slow mode's wall support scales with distance to the root, not
with a fixed height. The band mode's *near-leaf* (bottom-L) mass is
roughly stable across n=23->31 at fixed H=4 (22.7%->21.7% at L=2, 53.1%->
52.7% at L=3), weakly consistent with leaf-localisation, but it caps out
below 55%: most of the band mode's mass still lies away from the leaves
too. Both modes are therefore less localized than the two-term
hypothesis assumes; the model's numerical success (Part 2) is not
explained by strict spatial locality of either eigenfunction.
