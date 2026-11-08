# Random regular graphs

**Status:** exact `additive_strong` data on disk at `n = 6, 8, 10, 12, 14,
16` (`d=3`, seeds `0, 1, 2, 3`, both sectors) plus a site-choice sweep at
`n <= 12`; a rank-8 route explored separately (see
`families/graphs/random_regular/working_notes.md`). No asymptotic derivation
yet -- `theory.tex`'s result table is empty.

## Definition

Fix a degree `d` and a seed. An **instance** is a `d`-regular graph on `n`
vertices, drawn by rejection sampling (`ensemble.py`'s `_build`, ported from
the user's `graph_convergence.py`'s `random_ramanujan`):

1. draw `G = networkx.random_regular_graph(d, n, seed=...)` (Steger-Wormald);
2. require `G` connected -- retry on failure, never assert (a disconnected
   draw is an ordinary outcome of the sampler, not a bug);
3. compute the adjacency eigenvalues; the eigenvalue `+d` (always present,
   the Perron mode) and `-d` (present iff `G` is bipartite) are *trivial*,
   every other eigenvalue is *nontrivial*;
4. accept iff every nontrivial eigenvalue satisfies the Ramanujan bound
   `|lambda| <= 2*sqrt(d-1)` (the Alon-Boppana asymptotic optimum for
   `d`-regular graphs); otherwise retry, up to `MAX_ATTEMPTS = 10000`.

The accepted graph's sorted edge list is cached and reused -- calling
`edges`/`layers`/`instance_info` twice on the same key never re-samples.

Default `d = 3` (needs `n` even, since a `d`-regular graph on `n` vertices
needs `n*d` even). `LAYER_RULE = edge_averaged`: one edge drawn uniformly per
layer, one Haar two-site gate -- same layer rule as `complete`, `star`,
`path`, `cycle`, `prism`, `lps`, `hypercube`, `cayley`.

## Instance key: `(n, d, seed)`, not a canonical graph

Every other `graphs/*` cell (`path`, `cycle`, `complete`, `star`, `prism`,
`hypercube`, `lps`, `cayley`) names one specific graph at each `n`. This
family cannot: "a random `d`-regular Ramanujan graph on `n` vertices" is a
*distribution*, not a graph. The instance key is `(d, seed)` on top of `n`,
and every result row this family produces records its own `seed` -- a number
from this family is not reproducible without it. `edges`/`layers`/
`instance_info` all take `d=None, seed=None`, resolved at call time to
`DEFAULT_D=3`/`DEFAULT_SEED=0` (looked up inside the function body, not bound
at `def` time, so an external driver with no other way to plumb a seed
through can select an instance by assigning to the module attribute before
calling).

Consequence: curves from this family are reported per seed, and as
mean/min/max over seeds -- never as a single instance standing in for "the"
graph at that `n`.

## Non-vertex-transitivity: the site-choice spread

Unlike every other `graphs/*` cell but `lps`'s general instances, a random
regular instance is **not vertex-transitive** in general -- different
vertices are not related by any automorphism, so which vertex the query
probe sits on can matter. `exact_addstrong.py`'s default probe is the fixed
site `b = (1<<n) - 2` (bit 0 clear); it also sweeps every single-zero label
`b_site(k) = ((1<<n)-1) ^ (1<<k)` for all `k`, at `n <= 12`.

Measured result (`results/exact_addstrong.json['site_sweep']`, `n=8`, all
four seeds, both sectors): `T_reach_max_over_sites - T_reach_site0` is at
most **1.8%** of `T_reach` in every case checked (same-sector `T_reach ~
50-52`, spread `<= 0.90`; mixed-sector `T_reach ~ 96-99`, spread `<= 1.53`).
The fixed site-0 probe is never observed to be the max over sites in this
sample, but stays close to it -- the non-vertex-transitivity effect is real
but small at `n=8`, and grows to a few percent by `n=16-20` (see below).

**Consequence -- reporting convention (2026-09-02).** `argmax_check.py`
found that on this family the mixed-sector argmax label over the FULL `2^n`
label set is (with rare exceptions) a single-zero (weight-1 Pauli) label,
but the SITE that label sits on varies by instance and is not the fixed
probe `b = (1<<n) - 2`; the fixed probe underestimates `T_reach` by
`0-2.4%` at `n <= 12` and the top-label amplitude by up to `1.9x` at `n=16`
(`results/argmax_check.json`). From this pass on, `additive_strong` for
`random_regular` is reported as the MAX OVER SINGLE-ZERO SITES, not the
fixed site-0 probe: `exact_addstrong.py --maxsite` (batched exact
propagation of all `n` single-zero rows, `results/
exact_addstrong_maxsite.json`, `n <= 16`) and `rank8_maxsite.py`
(eigenvector-readout site selection + rank-8 evaluation, `results/
rank8_maxsite_n<n>_seed<seed>.json`, `n` up to `20`) agree with each other
at `n=16` to within the routes' own rank-8-vs-exact tolerance (`<1%`), and
both show the max-over-sites `T/n` running `0.1-6%` above the old fixed-site
number, growing (noisily, seed-dependent) with `n`. In the mixed sector the argmax
vertex lies on a triangle (local girth 3) in 41/49 exact-route instances
(`n=10..16`, base rate 45% of vertices) and 15/18 rank-8 instances
(`n=16..22`, base rate 29%); in the same sector it is on a triangle less
often than the base rate (12/49). Eccentricity shows no pattern. A site
label is a BIT index `k`; the vertex is `n-1-k` (F-tree-3, fixed
2026-11-07; earlier tables used the bit index as the vertex and reported no
correlation) -- see `working_notes.md`. The same-sector TRUE argmax (over all `2^n` labels, not
just single-zero) is the all-zero label, not a single-zero one, and is out
of scope for `--maxsite`, which only ever compares the `n` single-zero
labels against each other.

## Spectral gap (2026-11-02)

Every statement of `theory/gap_lower_bound.tex` for fixed degree applies to each
instance; `thm:gluniv` and `sec:glamp`'s theorems do not (fixed `d`, not
vertex-transitive). Exact, `q = 2`, folded Walsh blocks with no lumping
(`families/graphs/walsh_consequences.py`, stages `core`, `rr`):

| `n`, seed | min cut | `R = n(1-lambda_1)` | `R_odd` | `R_J` (rigorous) |
|---|---|---|---|---|
| 12, 1 | 2 | `0.54885` | `0.55383` | `0.44065` |
| 12, 2 | 2 | `0.51369` | `0.51673` | `0.41922` |
| 14, 0 | 3 | `0.77101` | `0.81178` | `0.59290` |
| 16, 0 | 3 | `0.81047` | `0.83074` | `0.59272` |
| 18, 0 | 3 | `0.76034` | `0.76583` | `0.54477` |
| 20, 0 | 2 | `0.55890` | `0.55903` | `0.41852` |
| 20, 1 | 3 | `0.72885` | `0.74122` | `0.51155` |
| 20, 2 | 2 | `0.55902` | `0.55912` | `0.43531` |
| 22, 0 | 3 | `0.83989` | `0.84099` | `0.62240` |

`lambda_1` is the even class's top, and the worst sector, on every instance
(`thm:glperron`). The scatter in `n` is the instance's minimum cut: the Ramanujan filter
admits 2-edge cuts at these sizes, and `R <= 0.56` on all five such instances here against
`R >= 0.69` on all seven with cut 3. `thm:glupper` gives `R <= 6/5 - 12/(25d) - 2/(5d^2)
+ 3n 2^-n`: `0.9956, 1.055, 1.088` at `d = 3, 4, 5` as `n` grows, so `6/5` is not this family's
limit. A fixed-probe same-sector curve reads the odd class at even `n`; see
`working_notes.md`, 2026-11-02.

## Determinism caveat (networkx)

`ensemble.py` passes an explicit `seed=random.Random(seed)` to
`nx.random_regular_graph` (rather than relying on stdlib `random`'s global
state) so a call is reentrant and self-contained. This was verified, by
hand, to reproduce the *same* edge lists as the prior global-seed approach
for every `(n, d, seed)` triple already on disk in
`results/exact_addstrong.json` (24 combos, all matching bit-for-bit) --
see `auditor_suggestions.md`, finding F-rr-1.

The determinism claim still rests on an *undocumented* networkx
implementation detail: the exact sequence of RNG draws the Steger-Wormald
algorithm makes is not a stable public contract, so a future networkx
version bump could in principle change which graph a given `(d, seed)` draws
-- this would be silent unless caught. Mitigations in place: `networkx` is
pinned in `environment.yml` (floored at the installed `3.6.1`, with this
hazard stated inline); `networkx.__version__` is recorded in every
`instance_info()` row and in `exact_addstrong.py`'s output metadata; and
`tests/test_random_regular_ensemble.py` pins a fingerprint edge list for
`n=8, d=3, seed=0` so a version-driven change is caught by the test suite
rather than only suspected.

## Status

- Ensemble, tests, registry cell: done (`ensemble.py`,
  `tests/test_random_regular_ensemble.py`, `shared/registry.py` cell
  `('random_regular', 'edge_averaged')`).
- Exact `additive_strong` (`dense_2n_deviation` route): `n = 6..16` (even),
  `d=3`, seeds `0..3`, both sectors, on disk
  (`results/exact_addstrong.json`, not committed -- see repo convention on
  result data). `routes()['dense_2n']['valid_n']` names the *constructible*
  range (`6..22`, spot-checked by instance construction alone);
  `valid_n_exact_run` names what has actually been run (`6..16`) --
  see `auditor_suggestions.md` F-rr-4.
- Rank-8 route: explored separately, see `working_notes.md`.
- Max-over-single-zero-sites route: exact (`exact_addstrong.py --maxsite`,
  `n=6..16`, seeds `0..3`, both sectors) and rank-8-with-site-selection
  (`rank8_maxsite.py`, `n=16,18,20`, seeds `0..2`) both on disk; this is now
  the reporting convention for this family's `additive_strong` -- see
  "Non-vertex-transitivity" above.
- Asymptotic derivation: not started. `theory.tex`'s result table is empty.
- Degree-vs-expansion-class test (d=4, d=5): exact max-over-sites
  (`exact_addstrong.py --maxsite-job --d 4/5`, `n=6..16`, seeds `0..3`, both
  sectors) and lightcone MC (`lightcone_cover.py random_regular_d4/_d5`,
  all sites as sources, `n=6..64`), on disk in `results/exact_maxsite_d4/`,
  `_d5/`, summarized in `results/summary_maxsite_d4.json`, `_d5.json`
  (mean/SEM/min/max T/n per n, k=4 seeds), separate from and never touching
  the shared d=3 files. Holding expansion class fixed (same
  Ramanujan-conditioned ensemble) and varying only d isolates the "does the
  local mixing factor track degree" question from the class confound noted
  in `families/graphs/lightcone/README.md`: fitting `T/n = A*cover/n + B`
  per degree gives `B*d = 17.8, 20.3, 24.3` at d=3,4,5 -- degree-driven
  (T/n drops monotonically with d at fixed n, as expected), but `B*d`
  itself rises with d rather than staying flat, so the "one shared
  ln(1/eps)/c-like constant" reading of the cross-family `B*mean_degree`
  clustering does not survive within one fixed expander class; see
  `working_notes.md`'s 2026-09-03 entry for the full table and fit.

## File index

- `ensemble.py` -- instance sampler, `edges`/`layers`/`instance_info`/
  `routes`.
- `exact_addstrong.py` -- exact `additive_strong` driver (fixed probe +
  site sweep), writes `results/exact_addstrong.json`; `--maxsite` mode
  (batched max-over-single-zero-sites propagation) writes
  `results/exact_addstrong_maxsite.json`.
- `rank8_maxsite.py` -- rank-8 route with eigenvector-readout site
  selection among the single-zero labels, writes
  `results/rank8_maxsite_n<n>_seed<seed>.json`.
- `theory.tex` -- result statement (currently: definition and status only,
  no derivation).
- `working_notes.md` -- rank-8 route notes (owned by another agent; not
  edited from this file's changes).
- `auditor_suggestions.md` -- correctness-auditor findings and their
  disposition.
- `results/` -- generated data, not committed (`file_cache`, per repo
  convention).

## Aliases elsewhere

Random `d`-regular graph, Ramanujan graph (when the bound is achieved
asymptotically -- this family conditions each *finite* instance on
satisfying it, which is stronger than the asymptotic guarantee, hence "the
Ramanujan bound" rather than "a Ramanujan graph" in the code), random
`d`-regular expander, uniform random regular graph (the unconditioned
distribution before rejection).
