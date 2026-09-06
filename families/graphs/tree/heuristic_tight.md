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

At large depth h = log2((n+1)/2), the time needed per extra doubling of n
settles to `2/(a-b) = 2(q^2+1)/(q^2-1)`, so `T` grows like `n log n` with a
coefficient you can write down from q alone. At the tree sizes we can check
directly, the *effective* per-doubling cost is still noticeably higher than
this limit (e.g. 8.5 vs the asymptotic 3.3 at q=2) — it's converging down
toward the limit, slowly.

## R1: the true eps -> 0 tail (fixed n)

If instead you fix n and ask what happens as eps really goes to zero, a
different rate controls the answer: not the walk's own tail, but the true
slow decay rate `mu(q)` of the underlying Markov chain. This is a genuinely
different, slower rate than the walk's (0.336 vs 0.2 at q=2 — see the
crossover note below).

`mu(q)` is not fitted either: it comes from a small-parameter expansion in
`p = q/(q^2+1)`, computed exactly to third order by degenerate perturbation
theory and extended numerically to fourth order, converging in tree size by
n=31. It matches the exact rate to under 1% at q = 2, 3, 4.

The other ingredient, the amplitude `A(n,v;q)` sitting inside `ln A`, comes
from a "dual" process: instead of tracking where the error support is, track
a quasi-stationary distribution over which subsets of edges have been
"crossed." The amplitude is a specific ratio of statistics of that
distribution (checked to match the exact value at one data point, n=15,
q=2: 82 vs 83). What's still missing is a closed-form rate at which this
ratio grows with tree depth — that requires characterizing how the
quasi-stationary distribution behaves on subsets with only a few crossed
edges. That piece was still running at the time of writing.

**[PENDING fewwall.md]** — the amplitude's growth exponent (a per-level ratio
we call rho(q)) is not yet derived; slot left open above and in `theory.tex`
until that analysis lands.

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
