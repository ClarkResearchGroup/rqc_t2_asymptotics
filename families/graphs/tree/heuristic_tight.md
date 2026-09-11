# Tree additive-strong: a derived, q-dependent heuristic (plain language)

Replaces the old fit `T = (n-1)/mu [ln(1/eps) + a log2 n + c]` with `a, c`
fitted to three data points. The new statement has no fitted constants; every
number in it is derived from the model. It comes in two regimes because the
answer depends on whether you send eps to zero first or n to infinity first.

## R2: the regime we actually report (n up to ~100, eps ~ 1e-3)

Picture the operator error as tracked by the spread of a Pauli operator's
support outward from a probe site. On any single root-to-leaf path, we can
prove (not just observe) that the leading edge of that support does a simple
biased random walk: it steps outward at rate `a = q^2/(q^2+1)` and inward at
rate `b = 1 - a`, and — this is the nontrivial fact — it does this *regardless*
of what the support looks like behind it. That's a clean, exact reduction on
a path (`front_chain.md`).

The tree isn't a single path, but a probe site's error is dominated by
whichever leaf is slowest to be reached, and each leaf sits at the end of
its own path back to the probe. So we model the threshold-crossing time as
the time for this same biased walk to reach the tree's farthest leaves,
maximized appropriately over all of them (a leaf-by-leaf recursion, not a
crude leaf-by-leaf sum). This reproduces the exact numerical answer to a few
percent across q = 2 to 8 and n = 7 to 31, using nothing but the walk's two
rates — no fitted amplitude or offset.

At large depth h = log2((n+1)/2), the descent is a binary branching random
walk in the per-edge crossing time X, and its velocity is derived, not
fitted: `v* = inf_{s>0} [ln2 + ln phi(s)]/s`, phi the MGF of X (closed form
at r=infinity, front_chain.md's busy-period MGF). This gives v*(2) = 6.45,
v*(8) = 2.84, using only (a,b). The walk recursion itself, at finite depth
(r=3, j<=14), converges up to v* from below -- 5.69/2.75 at j=14, with a
slow Bramson -3/(2s*) ln j correction -- and that is a root-probe number.
The tree sizes we can check exactly are leaf-probe (they include a climb
term): 8.5 at q=2, 4.5 at q=8 for n up to 31, matching climb+v*(r=3) =
8.53/4.29 to a few percent and still decreasing toward it. So `T ~ v*(q) n
log2 n` for a root probe, plus a climb term for a leaf probe. The earlier
candidate `c(q) = 2(q^2+1)/(q^2-1) + ln2/mu(q)` (5.4/2.9) used the
hole-relaxation rate mu(q) in place of the walk's own tail rate -- its
apparent fit was coincidental, not a derivation (smoothing_tight.md).

## R1: the true eps -> 0 tail (fixed n)

If instead you fix n and ask what happens as eps really goes to zero, a
different rate controls the answer: not the walk's own tail, but the true
slow decay rate `mu(q)` of the underlying Markov chain. This is a genuinely
different, slower rate than the walk's (0.339 vs 0.2 at q=2 — see the
crossover note below).

`mu(q)` is not fitted either: it comes from a small-parameter expansion in
`p = q/(q^2+1)`, computed exactly to second order by degenerate perturbation
theory (and to fourth order exactly at n=7) and extended numerically to
fourth order, converging in tree size by n=31. It matches the exact rate to under 1% at q = 2, 3, 4.

The other ingredient, the amplitude `A(n,v;q)` sitting inside `ln A`, comes
from a "dual" process: instead of tracking where the error support is, track
a quasi-stationary distribution over which set of sites the operator has
left untouched (the "holes"). The amplitude is a specific ratio of statistics of that
distribution (checked to match the exact value at one data point, n=15,
q=2: 82 vs 83). What's still missing is a closed-form rate at which this
ratio grows with tree depth. The natural attempt is to keep only hole sets
with few boundary edges. That was tried (`fewwall.md`): keeping only configurations with up to
four boundary edges reproduces the exact amplitude at n = 7 and 15, but fails
beyond, because the normalization is carried by mid-size hole sets with many
boundary edges, exactly the configurations the truncation drops. So the
amplitude's growth exponent stays a measurement: ln A grows like 3.8 ln n at
q=2 (exact slow-mode amplitudes at n = 7 to 24), not a derivation.

## Why two regimes, and which one governs at accessible n

The walk model (R2) has a decay rate that's too fast (`1 - 2p`, not `mu(q)`)
to be the true long-run tail — it's a good approximation only until eps gets
small enough that the true slow spectral mode takes over. At the eps ~ 1e-3
we actually use, and at n <= 31, R2 is still the right regime: the R1
(spectral) formula, if you use it anyway, already overshoots the exact
answer by 5% at n=24 and 20% at n=31, because it's extrapolating the true
asymptotic tail into a regime where the walk's finite-eps behavior still
dominates.

Everything above concerns the mixed-sector, deepest-leaf argmax; the
same-sector row is unaffected and unchanged.


**Update 2026-09-10.** mu(2) = 0.3392 from the monotone n = 15, 31, 63 sequence (mu_algebraic.md); the 0.336 used above is the n <= 31 plateau. The weak rows and the strong-relative row are now in theory.tex (band picture: same_band.md).
