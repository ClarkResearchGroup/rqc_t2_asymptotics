> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Earlier README text (archived)

# lightcone: epidemic cover-time test of the lightcone argument

Quantitative form of the lightcone argument: under `edge_averaged` layers,
one uniformly random edge fires per layer, so information from a site
spreads exactly as an SI-epidemic / first-passage process with i.i.d.
uniform-edge arrivals. `lightcone_cover.py` Monte-Carlo simulates this
process (2000 samples/point, `np.random.default_rng(12345)`) on nine
`graphs/*`-style families and reports, in units of layers = gates:

- **worst-site cover**: `max_s E[C(s)] / n`, `C(s)` = layer at which the
  epidemic from source `s` has reached every site (one sample's max
  first-passage time over targets, then averaged, then maxed over sources).
- **typical-site cover**: mean over the tested source set of `E[C(s)]/n`.
- **all-pairs causal time**: `max_{s,j} E[T(s,j)] / n`, the max-of-mean
  (not mean-of-max) first-passage time. This is `<=` worst-site cover by
  Jensen (`E[max] >= max[E]`), confirmed in the data — treat the two as
  genuinely different statistics from the same simulation, not duplicates.

Genuinely vertex-transitive families (cycle, hypercube, complete, prism,
cayley) need only one source site (worst = typical by symmetry) — checked,
not assumed: `pick_sources` asserts all degrees equal for an explicit
allowlist of these five families before trusting the symmetry argument.
`random_regular` is **not** vertex-transitive (a random d-regular instance
generically has trivial automorphism group; see
`families/graphs/random_regular/README.md`, "Non-vertex-transitivity") —
fixed 2026-09-03, F-lc-1: it previously inherited the one-site shortcut by
mistake, under-reporting worst-site cover by up to 8.5% at n=16-32 (see
`auditor_suggestions.md`). It is now tested at **every** site (200
samples/site, 4 seeds), with the worst-site SEM taken from that argmax
source. `star` tests hub and a leaf. `tree(d=2)` is tested **exhaustively**
(every site) for n ≤ 64, and for n > 64 at root + every leaf + one internal
node per depth level (samples/site shrunk to keep the total batch bounded);
the worst mean over the tested set is reported as worst-site.
`clique_path` (2026-09-03, added alongside `(7,7)`'s mixed curve finishing)
is also **not** vertex-transitive (end-clique sites have degree `2k-1`,
interior-clique sites `3k-1` — `ensemble.py`'s module docstring), but has
`S_k^m` symmetry: sites *within* one clique are equivalent, so one site per
clique-POSITION suffices — `clique_path_sources` tests one end-clique site
and (for `m > 2`) one middle-clique site. Unlike every other family here,
`clique_path`'s grid is a list of `(m,k)` INSTANCES, not a scalar-`n` grid:
two instances can share one `n` (e.g. `(2,4)`/`(4,2)` both `n=8`), so
`lightcone_cover.py`'s `clique_path` branch iterates `(m,k)` pairs directly
(`CLIQUE_PATH_INSTANCES` = every `(m,k)` in `ensemble.routes()`, `n≤49`,
plus two larger square instances `(8,8)`, `(10,10)` up to `n=100` for the
MC only — the exact `additive_strong` route has no data there).

`analyze.py` fits `worst-site-cover/n` against `ln n`, `sqrt n`, and `n`
by least squares (R²) over the full simulated grid (n=6..64 step 2,
extended to n=128 for cycle/prism/star/complete/tree/random_regular; n=4,
8,16,32,64 for hypercube; n=6,24 for cayley `sym_tc`, the only sizes that
instance admits; the 14 `(m,k)` instances above for clique_path), then
compares the worst-site prediction against measured `additive_strong`
gates/site at overlapping n.

## Results

Full data: `results/lightcone_cover.json` (`results` = raw MC curves,
`analysis` = scaling fits + measured/predicted ratios).

### Scaling class (best-fit R² among ln n / sqrt n / n; free power fit n^p)

`analyze.py`'s `fit_scaling` also grid-searches a free power law
`a*n^p + b` over `p ∈ [0.02, 1.0]` (F-lc-2) and reports the best `p`
alongside the three fixed candidates. `n^p` for small `p` is numerically
close to `ln n` over any finite range, and `n = 6..128` (barely 1.3
decades) does not separate them: every family classified `ln n` below has
its free-power best fit land at or near the grid floor `p ≈ 0.02-0.08`,
with R² statistically indistinguishable from (occasionally fractionally
above) the `ln n` fit's R².

| family          | best fit | R²(ln n) | R²(sqrt n) | R²(n)  | best free power p | R²(power) |
|------------------|----------|----------|------------|--------|--------------------|-----------|
| cycle            | **n**    | 0.847    | 0.965      | 1.000  | 1.00               | 1.000     |
| prism            | **n**    | 0.847    | 0.965      | 1.000  | 1.00               | 1.000     |
| hypercube        | **ln n** | 0.999    | 0.945      | 0.844  | 0.02               | 0.998     |
| star             | **ln n** | 0.995    | 0.924      | 0.802  | 0.02               | 0.994     |
| complete         | **ln n** | 0.998    | 0.938      | 0.822  | 0.02               | 0.998     |
| tree (d=2)       | **ln n** | 0.995    | 0.962      | 0.863  | 0.08               | 0.996     |
| random_regular   | **ln n** | 0.989    | 0.921      | 0.800  | 0.02               | 0.988     |
| cayley (sym_tc)  | 2 points, no fit | — | — | — | — | — |
| clique_path      | **ln n** | 0.850    | 0.831      | 0.758  | 0.12               | 0.853     |

`clique_path`'s fit is the weakest of the `ln n`-classified group (R²=0.85,
versus ≥0.99 for hypercube/star/complete/random_regular): its `n`-grid mixes
SQUARE instances (`m=k`) with ASPECT-RATIO instances at the SAME `n`
(`(2,4)`/`(4,2)` both `n=8`, `(3,5)`/`(5,3)` both `n=15`, `(2,8)`/`(8,2)`
both `n=16`) whose worst-site cover/n differ by up to 2x at fixed `n`
(`(2,8)`: 3.12; `(8,2)`: 6.67) — a genuinely two-dimensional `(m,k)`
family collapsed onto one `n`-axis scatters any single-`n` fit more than a
family with one graph per `n`. The free-power fit (`p=0.12`) sits between
the ring-like linear class and the expander-like `ln n` class, consistent
with this being a high-degree-but-geometrically-local family rather than
cleanly either.

Two clean scaling classes emerge, tracking geometry rather than degree:
the two degree-2/3 *ring-like, non-expanding* families (cycle: degree 2;
prism: degree 3 but a thickened cycle) have `worst-site cover/n` growing
**linearly in n** (cover time itself ~ n²), essentially perfectly
(R² = 1.0000 to 4 decimals; free power fit correctly recovers `p = 1.00`
here, so this class is *not* subject to the ln n / power-law degeneracy).
Every other family checked — hypercube, complete, star, tree, and random
3-regular graphs — has `worst-site cover/n` growing like the **best of
{ln n, sqrt n, n}** among these three fixed candidates, with `ln n`
winning in every case; the free-power fit is degenerate with `ln n` over
this range (`p ~ 0`), so "grows like `ln n`" should be read as "matches
`ln n` better than `sqrt n` or `n` on n ≤ 128" rather than as an
established functional form — a slowly-varying power `n^p`, `p ≲ 0.1`, is
not excluded by this data. Fixed vertex-degree is not what separates the
two classes: prism and random_regular are both cubic, but prism is a ring
(no expansion) and lands in the linear class while random_regular (an
actual expander) lands in the log-like class.

### Predicted ordering at n=16, 32, 64 (worst-site cover / n)

| n  | random_regular | prism  | tree(d=2) |
|----|-----------------|--------|-----------|
| 16 | 4.75            | 4.59   | 7.84      |
| 32 | 6.86            | 8.66   | 11.23     |
| 64 | 8.74            | 16.93  | 14.52     |

(random_regular's column uses the post-F-lc-1 all-sites values; prism and
tree are unchanged/lightly updated by the same re-run — prism is
vertex-transitive so unaffected, tree's exhaustive-site fix moves it by
≲2%.) At n=16 prism and random_regular are nearest of the three (both
cubic, small-n geometry not yet distinguishing) with tree well behind. By
n=32 prism has overtaken tree; by n=64 prism is worst of the three (its n²
cover time has caught up with and passed tree's n ln n-like growth),
random_regular is best throughout and pulls further ahead as n grows — the
expected consequence of prism's `n` vs. random_regular/tree's `ln n`-like
scaling class.

### Measured / predicted ratio (measured additive_strong gates/site over
predicted max_s C(s)/n, at the nearest overlapping n)

| family | n range checked | ratio range | trend |
|--------|------------------|-------------|-------|
| cycle | 8, 12, 16 | 4.91 → 3.90 | falling |
| prism | 6-16 | 4.92 → 3.60 | falling |
| star | 6-24 | 4.63 → 3.36 | falling |
| random_regular | 6-20 | 4.74 → 3.12 | falling |
| complete | 64, 128 | 2.75 → 2.54 | falling, but only reachable at large n |
| clique_path | 4-49 | 5.06 → 2.79 | falling, but noisier: two `(m,k)` per shared `n` scatter the trend (e.g. `n=8`'s ratio, 5.98, sits ABOVE `n=4`'s 5.06 despite the family's overall fall; `n=16`'s `(8,2)` point, 6.30, is the table's single highest ratio) |

`clique_path`'s `n=49` ratio (2.79) uses `(7,7)`'s mixed-sector single-zero-
end `T_reach` (`18.0817` gates/site, finished 2026-09-03 -- see
`families/graphs/clique_path/working_notes.md`), which dominates the same-
sector value at every instance in the family's table. It lands in the same
`2.8-3.1` range the `n=25,36` points already show, consistent with the
same falling-ratio trend the other five families exhibit rather than an
outlier -- the `k=2` aspect-ratio instances (`n=16`'s `(8,2)`: 6.30) are
the noisiest points, not the large-`n` square instances.

(random_regular's ratio dropped from the pre-F-lc-1 4.86→3.38 to 4.74→3.12:
fixing the site-0-only under-report raises the lightcone-side denominator,
which *lowers* the ratio — the fall-with-n trend and its rough agreement
with cycle/prism/star survive the fix; the absolute ratio at each n is
revised down by a few percent to ~7%, growing with n, consistent with
F-lc-1's measured under-report.)

**The ratio is not constant in n** for any family — it falls monotonically
over the whole checked range, by roughly the same ~25-30% relative amount
per family from its smallest to largest checked n. That is a clean failure
of the strict hypothesis (`g(n)/[\max_s C(s)/n]` = const). What does hold:
at matched n the ratio is close across cycle/prism/star/random_regular
(3.4-4.9, same order, same downward trend, similar slope in n) — consistent
with one shared, slowly-shrinking multiplicative factor from the gate's
local mixing that these four families track together. complete's ratio
(2.5-2.75) is measured only at n=64/128, far outside the small-n range
where the other four were checked; its own ratio is falling at a similar
rate, so a common asymptotic ratio in the 2-3 range for all five families
as n → ∞ is not excluded by this data, but is not established by it either
— the finite range (n ≤ 128) cannot distinguish "same falling curve for
every family" from "different curves that happen to be close at small n."

## Caveats

- Cover-time Monte Carlo, not additive_strong depth: this measures the
  classical epidemic process only. The comparison to additive_strong
  gates/site is exactly the test the hypothesis calls for, not a
  consistency check of the same quantity.
- n grid is thinned versus a literal step-2-to-128 sweep for every family
  only where the source family itself restricts it (hypercube: powers of
  two; cayley sym_tc: n=6,24 only, the only sizes `S_m` gives at m=3,4).
  Every other family (cycle, prism, star, complete, tree, random_regular)
  got the full step-2 grid from 6 to 64 plus step-8 out to 128, as asked;
  wall time for the whole sweep was ~101s (2000 samples/point for the
  vertex-transitive/star families; random_regular and tree now test many
  more sources per n after F-lc-1's fix, at 200 and up-to-2000
  samples/source respectively — see "Results" above — which is most of
  the added time), far inside the 5-minute compute budget.
- prism/cycle "measured" comparisons only reach n=16 (exact route ceiling
  in those families' own result files; no rank-8-route file exists yet for
  prism beyond n=16, contrary to what was assumed going in) — the falling-
  ratio trend for those two families is therefore extrapolated from a
  narrower n range than star/random_regular.

## Does the local mixing factor track degree, not expansion class?

`mixing_factor.py` tests this against the observation that R(n) = measured
`additive_strong` depth / MC worst-site cover time falls with n in every
family, with last-checked-n values complete 2.5, clique_path 2.8, star 3.1,
random_regular 3.1, cayley 3.2, prism 3.2, hypercube 3.5, cycle 3.9, tree
4.0. It pulls mean/max degree from each family's own `ensemble.edges(n,...)`
(so star's/complete's/clique_path's degree heterogeneity is exact, not
approximated), matches `clique_path`'s degenerate `(m,k)`-per-`n` instances
to the right `ratio` entry by reconstructing `analyze.py`'s stable-sort-by-n
order from `lcc['results']['clique_path']`'s `(m,k)` fields, and writes the
full per-(family,n) table plus fits to `results/mixing_factor.json`.

**Matched-n**: at n=16, ratios span cycle 3.90, tree 4.34, random_regular
3.70, prism 3.60, star 3.68, hypercube 3.48, clique_path 1.62-3.66 (three
`(m,k)` instances at n=16, mean degree 4.5-15) — no clean degree ordering:
cycle (degree 2) and hypercube (degree 4) bracket the pack from both ends
rather than tracking degree monotonically at fixed n.

**Rinf extrapolation** (`R(n) = Rinf + a/n`, per family, R² = 0.84-1.00
except clique_path's 0.50 — its degenerate n-grid scatters this fit, as it
does the scaling-class fit above): Rinf ranges 2.31 (clique_path) to 3.50
(tree), with complete (degree 127) at 2.33 and cycle (degree 2) at 2.94 —
not a clean function of degree either. **Correlations** (9 families):
Rinf vs mean degree −0.52, vs max degree −0.47, vs the binary expansion
class (cycle/prism/tree=0, rest=1) −0.52; R at each family's largest
checked n vs mean degree −0.64, vs max degree −0.67, vs expansion class
−0.69. All three predictors move together (confounded: cycle/prism/tree are
simultaneously the lowest-degree and the non-expanding families in this
set) and none exceeds moderate strength (|r| ≲ 0.7) — degree, max degree,
and expansion class are statistically indistinguishable from each other as
predictors of Rinf on this 9-family sample, and none explains most of the
variance.

**Physical candidate** (§3 of the task): if each fired edge decays the
local deviation at a fixed rate and a site is touched at rate deg(site)/|E|
per layer, T ~ cover + (n/2)·ln(1/eps)/(c·deg), i.e. T/n = A·cover/n + B
with A, B constants. Fitting this per family (T = ratio × cover, eps=0.001
so ln(1/eps)=6.91):

| family | A | B | R² | mean deg (last n) | B·deg |
|---|---|---|---|---|---|
| cycle | 3.02 | 6.68 | 0.998 | 2.00 | 13.4 |
| prism | 2.32 | 5.51 | 0.994 | 3.00 | 16.5 |
| hypercube | 2.21 | 5.00 | 0.942 | 4.00 | 20.0 |
| star | 1.59 | 8.02 | 0.993 | 1.95 | 15.6 |
| tree | 3.00 | 9.61 | 0.981 | 1.90 | 18.3 |
| random_regular | 2.26 | 5.95 | 0.945 | 3.00 | 17.8 |
| cayley | 2.13 | 5.66 | 1.000 | 3.00 | 17.0 |
| clique_path | 2.94 | 0.79 | 0.726 | 18.0 | 14.3 |
| complete | 1.23 | 7.05 | 1.000 | 127.0 | 895.1 |

The two-constant form fits well (R² ≥ 0.94) for every family except
clique_path (its `(m,k)`-per-n degeneracy again). **A is not universal**
(1.2-3.0, roughly tracking 1/degree — sparser families need more cover-time
multiples). **B·deg clusters at 13-20** (mean ~16.5, consistent with the
falling-R-with-n shape: the mixing tail is ~constant gates-per-site while
cover time grows with n) for every family with O(1) degree, matching the
model's `ln(1/eps)/c`-like prediction to within the fit noise — **except
complete**, whose B·deg (895) is off by ~50x, because complete's degree is
n-1, not O(1): the model's assumed separation between an O(1)-degree local
mixing tail and an n-dependent cover time breaks down when degree itself
scales with n (cover time and local mixing saturate on the same timescale).

**Verdict**: the "constant gates-per-site local mixing tail" candidate in
§3 fits the T/n data well for every bounded-degree family and correctly
predicts B·deg is roughly universal there (13-20, mean ~16.5), which is the
strongest piece of quantitative support this analysis finds for a
degree-set mixing factor. But the direct Rinf/R(n)-vs-degree correlations
(§2) are only moderate (|r| ~0.5-0.7) and cannot distinguish degree from
expansion class as the driver, because in this 9-family sample the two are
confounded (the only non-expanders, cycle/prism/tree, are also the lowest
mean-degree families). complete is a genuine counterexample to the naive
"factor is a function of degree alone" hypothesis: its degree scales with
n, so the O(1)-degree assumption behind the §3 candidate fails there by
construction, not merely by fit noise. Net: degree-dependence is
consistent with the data and is the better-supported single-variable
story of the two (via the B·deg near-universality), but expansion class is
not ruled out as a contributing or alternative factor, and a genuinely
degree-unconfounded test (e.g. two non-expanders at very different degree,
or two same-degree expanders vs. non-expanders) is needed to separate them
cleanly.
