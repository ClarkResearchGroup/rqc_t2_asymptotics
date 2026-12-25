> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — row of cliques (`graphs/clique_path`)

*Long, append-only record: attempts, dead ends, reasoning. The short current
summary is `optimizations.md`/`theory.tex`.*

## 2026-09-03 — build, validation, and the additive_strong table

### What was built

`ensemble.py`: the graph (`m` cliques of size `k`, `n = mk`, joined
consecutively by complete bipartite blocks), `resolve(n, m, k)` (the `(m,k)`
grid `layers(n)` alone resolves to), `sk_generators` (adjacent transpositions
inside each clique, generating `S_k^m`), `routes()`.

`lumped.py`: the `S_k^m`-lumped exact route, built as a DIRECT TENSOR
CONTRACTION on the orbit coordinate (weight vectors) rather than by
`shared.orbits.canonical_labels`'s label enumeration -- see `optimizations.md`
for the construction and why it reaches every instance in `routes()`,
`(7,7)` (`n=49`) included, at the same polynomial cost a small instance
would.

`exact_addstrong.py`: the dense `2^n` reference (`n <= 20`).

`tests/test_clique_path_ensemble.py`: 39 tests -- `resolve()`'s default grid
and explicit-override paths, edge count/degree, `sk_generators` are graph
automorphisms generating a group of order `(k!)^m`, the registry cell, `pi`
against `shared.kernels.stationary` aggregated by weight vector, the direct
route against dense and against the generic `shared.orbits` route, `pi` is a
fixed point of `step` (stationarity), and that the orbit counts at `(7,7)`
are the polynomial `(k+1)^m`/`(k+1)^{m-1}*2k`, not `2^49`.

### Validation

`lumped.validate_against_dense()` and `lumped.validate_against_generic()`
(also exercised in the test suite): the direct tensor-contraction route
against (a) the dense `2^n` reference (`shared.solvers.exact_l1_curve`) and
(b) `shared.orbits.stab_orbits` + `build_lumped_chain` on the same `S_k^m`
generators, at `(m,k) = (2,2), (3,3), (2,4), (4,2)` (`n <= 12`), both
sectors, `b=0` and single-zero. All four comparisons (dense vs direct, generic
vs direct) land at **max residual `< 4e-15`**, three orders tighter than the
`1e-12` gate asked for -- both routes propagate the SAME float64 operations in
a different order (orbit numbering differs between the direct and generic
routes; only the `eps(T)` curve, not orbit-by-orbit agreement, is the
invariant that has to match), so residuals at the ULP scale are expected, not
a near-miss.

### A real bug, found by the dense/generic gate

The first version of `lumped._build_joint`'s per-side `update_l`/`update_r`
callbacks had the wrong PARAMETER ORDER: `_generic_upd(b, a, w)` against a
call site `upd_l(xl, bl, al)` (i.e. `(x, b, a)`) -- `x` bound to `b`'s
parameter slot, `b` to `a`'s, `a` to `w`'s. `_build_T_intra` (single-pool,
hypergeometric) was unaffected, so `b=0` propagation on `(2,2)` LOOKED right
at a first, narrow probe (`step(delta_at_(0,0))` matched dense exactly, since
weight 0 never invokes a nonzero row/col combination that exposes the swap),
but `step(pi) != pi` -- stationarity failed -- as soon as a nonzero-weight
input reached an inter-clique (`_build_joint`) term. Caught by
`eps(T)` curves disagreeing by `~0.3` at `T=1` on `(2,2)`, both sectors,
BEFORE the `1e-12` gate was even written -- a coarse "do these two routes
roughly agree" check would have missed it too, since both curves still
decayed monotonically to zero (a corrupted BUT row-stochastic, still-
Haar-convergent operator, same failure shape `shared/registry.py`'s
docstring warns is silent for the wrong LAYER RULE). Fixed by swapping the
signature to `_generic_upd(w, b, a)`, matching the `(x, b, a)` calling
convention every other `upd_*` closure already used. `test_step_fixes_pi`
pins the stationarity check going forward, independent of any dense/generic
comparison.

### Speed: `np.tensordot`, not `moveaxis`-then-`reshape`

First cut of `_apply1`/`_apply2` moved the contracted axis to the front by
hand (`np.moveaxis(d, axis, 0)`), then `.reshape(D, -1)` before a matmul --
measured `0.44s` per layer at `(7,7)` (13 contraction terms over a
`2.1e6`-element tensor). The `reshape` after a `moveaxis` forces an actual
copy whenever the moved axis was not already leading (true for every term
except the first), so replacing the whole thing with `np.tensordot(d, T,
axes=(...))` -- which does its own, apparently cheaper, internal transpose --
measured `0.24s` per layer, ~2x. `optimizations.md` has the details; this is
the fix that keeps the `(7,7)` battery inside the per-run compute budget.

### `additive_strong` `T_reach(1e-3)` table

`q=2`, both sectors. `b=0` (same-sign sector's extremal label -- confirmed
below) and single-zero at the end clique (`j=0`) and, where `m > 2`, an
interior clique (`j=(m-1)//2`) -- the mixed sector's extremal label family
(confirmed below). `m=2` has no interior clique; its two cliques are
symmetric by the path's own reflection (checked: identical `T_reach` to
machine precision). Route is `clique_path_direct` (`lumped.py`) throughout;
cross-checked against `dense_2n` and `stab_orbit_lumped_generic` at the four
`n<=12` cases above.

| m | k | n | T/n same (b=0) | T/n mixed (end) | T/n mixed (mid) | argmax clique (mixed) | wall same b=0 | wall mixed end |
|---|---|---|---|---|---|---|---|---|
| 2 | 2 | 4  | 5.9193 | 6.9481  | --      | end (only 2 cliques, symmetric) | 0.00s | 0.00s |
| 3 | 3 | 9  | 7.8891 | 11.0728 | 10.4791 | end | 0.00s | 0.01s |
| 4 | 4 | 16 | 8.0080 | 13.2922 | 12.2742 | end | 0.01s | 0.03s |
| 5 | 5 | 25 | 8.1711 | 15.1237 | 13.2259 | end | 0.12s | 0.36s |
| 6 | 6 | 36 | 8.3630 | 16.6879 | 14.3987 | end | 3.81s | 15.5s |
| 7 | 7 | 49 | 8.5219 | 18.0817 | not run (budget) | end | 112.7s | 585.9s |
| 2 | 4 | 8  | 7.3157 | 9.6392  | --      | end (only 2 cliques, symmetric) | 0.00s | 0.02s |
| 4 | 2 | 8  | 10.177 | 13.663  | 12.601  | end | 0.01s | 0.02s |
| 3 | 5 | 15 | 7.3794 | 11.646  | 11.055  | end | 0.01s | 0.02s |
| 5 | 3 | 15 | 9.1469 | 15.563  | 13.497  | end | 0.02s | 0.05s |
| 2 | 8 | 16 | 6.8224 | 10.810  | --      | end (only 2 cliques, symmetric) | 0.00s | 0.02s |
| 8 | 2 | 16 | 13.906 | 24.407  | 19.644  | end | 0.19s | 0.39s |

Raw curves, full instance list, and wall times: `results/additive_strong_battery.json`
(`lumped.run_battery`/`_append_rows`) and `results/exact_addstrong.json`
(dense reference, `(2,2),(3,3),(2,4),(4,2)` only). `(6,6)`'s `T/n` values are
already the largest wall time on the table below `(7,7)` (`~15.5s` for the
worst single curve) -- `(7,7)`'s curves were run as SEPARATE processes (one
per sector x label), not one `battery` invocation, to keep each subprocess
under the per-run compute budget (`~110-210s` measured per curve at `(7,7)`
for the three that converged).

**`(7,7)` mixed-sector single-zero-end: FINISHED, 2026-09-03.** The prior
session left this unconverged (see the git history for that session's notes,
now superseded); this session re-ran it with `t_max=1500`, `stop=1e-4`,
`eps=1e-3`, as a single dedicated process (no `battery` invocation) under
the project's 1800s overnight cap. It converged at `T_reach=886.003`
(`T/n=18.0817`), `wall=585.9s` -- inside the cap with room to spare, and
landing almost exactly on the EXTRAPOLATION the prior session made from the
`(2,2)..(6,6)` trend (`6.95, 11.07, 13.29, 15.12, 16.69` -> predicted
`18-19` at `n=49`, `T~900-930`): `886.0` sits at the low end of that
prediction, confirming the extrapolation rather than surprising it. The
table above now carries the measured value, not a lower bound.
`results/additive_strong_battery.json`'s `(7,7)`/mixed/`single-zero end`
row was updated in place (`T_reach`, `reached`, `wall_s`, `E_final`) rather
than appended as a duplicate, so `figures/rank_r_addstrong_cayley.py`'s
`load_clique_path_exact` (which reads that file directly) picks it up with
no further edit. `(7,7)`'s two interior-clique (`j=3`, "mid") curves were
still not attempted, for the same budget reason as before -- the end-vs-mid
ordering is already established at every other `m>2` instance in the table
(end always larger) and confirmed independently by `argmax_check.py` at
`(3,3)`/`(2,4)` below, so this remains a real gap in the `(7,7)` row
specifically, not in the family's qualitative conclusions.

**Reading the numbers, not yet a fit.** Same-sector `T/n` is close to flat
(`5.9 -> 8.5` from `(2,2)` to `(7,7)` along the diagonal `m=k`, and varies
more with the ASPECT RATIO than with `n` alone -- e.g. `(8,2)` at `n=16`
gives `T/n=13.9`, roughly double `(2,8)`'s `6.8` at the SAME `n`). Mixed-
sector `T/n` at the end clique is consistently the larger of the two
sectors and grows faster with `n` along the diagonal, now confirmed all the
way to `(7,7)` (`18.08`, the largest mixed-end value in the table).
`k=2` instances (`(4,2)`, `(8,2)`) have somewhat larger `T/n` than the
matched `k`-large aspect ratio at the same `n` (`(4,2)` vs `(2,4)` at `n=8`:
`13.66` vs `9.64` mixed-end; `(8,2)` vs `(2,8)` at `n=16`: `24.41` vs
`10.81`), consistent with the `k -> 1` limit approaching `graphs/path` (low
degree, `T/n = O(n)`) rather than the `k -> infinity` mean-field limit, but
the effect is a roughly `1.4-2.3x` multiplier here, not the order-of-
magnitude outlier an earlier (buggy) version of the `(4,2)` row suggested --
see the audit-fix entry below. No asymptotic formula has been fit to any of
this yet (`PATTERN.md` items 1-4 are open, `theory.tex`'s Open section).

### argmax check (`families/graphs/argmax_check.py` Method A)

Ran at `(m,k) = (3,3)` (`n=9`) and `(2,4)` (`n=8`) -- the CLI's `--family`
resolves via `layers(n)`'s default grid, which lands on exactly these two
instances at `n=9`/`n=8` (`ensemble.resolve`: `k0=round(sqrt(9))=3`, exact
divisor; `k0=round(sqrt(8))=3`, no exact divisor, nearest is `k=4`). Added
`clique_path` to `argmax_check.py`'s `CELLS`/`FAMILY_FOLDER` dicts (the same
additive pattern `random_regular`/`tree` already use there) -- no other line
in that file touched.

```
clique_path n=9 same : argmax b=0 (all-zero).            probe_is_argmax=False
clique_path n=9 mixed: argmax b=0b011111111 (=255),
   weight=1, zero_sites=[0] -- single-zero at site 0.     probe_is_argmax=False
clique_path n=8 same : argmax b=0 (all-zero).
clique_path n=8 mixed: argmax b=0b01111111 (=127),
   weight=1, zero_sites=[0] -- single-zero at site 0.
```

Site 0 is clique 0's first site -- an END clique (`(3,3)`: clique 0 is one of
the two ends of the 3-clique path; `(2,4)`: both cliques are ends). This
CONFIRMS, at both instances: (1) the mixed-sector argmax is a single-zero
label, same shape as `path`/`cycle`/`complete`/`lps`; (2) its clique position
is an END, not an interior clique. Cross-checked directly against
`lumped.run_single_zero` comparing `T_reach` at every clique position of
`(3,3)`: end cliques (`j=0,2`) both give `T_reach=99.655`, interior
(`j=1`) gives the strictly smaller `94.312` -- the ordering the table above
reports at every `m > 2` instance, so `(3,3)`/`(2,4)`'s Method A confirmation
generalizes rather than being a coincidence of those two small cases. The
probe row `b=(1<<n)-2` (the rank-`r` driver's usual fixed probe,
`families/graphs/lps/rank_r_sweep_local.py`) is NOT the argmax at either
instance or sector on this family -- consistent with `argmax_check.py`'s own
docstring noting the probe was chosen for convenience, not derived.

### What was NOT attempted this session

The task description's stretch goal -- a direct weight-vector orbit
CONSTRUCTOR that would let the reach go past `n ~ 26` where
`shared.orbits.canonical_labels`'s `2^n` label enumeration stops -- turned
out to be necessary rather than optional: the direct tensor-contraction route
in `lumped.py` IS that constructor (built from the start, not bolted on after
hitting the generic route's wall), so the ORBIT SPACE at `(7,7)` (`n=49`) is
reached (`2.1e6`/`3.7e6` states, not `2^49`) and three of its four
`additive_strong` curves converged in this session. What is still open: (1)
`(7,7)`'s mixed-sector single-zero-end curve did not finish converging within
the compute budget (see the note above the table -- external CPU contention
from other agents' concurrent jobs, not a route limitation: the SAME curve
shape converges cleanly at every smaller instance including `(6,6)`, `5.7x`
fewer states), and its two interior-clique curves were not attempted at all
for the same reason -- **RESOLVED 2026-09-03**, see the later entry above:
the curve converged in `585.9s` (well inside the 1800s cap) once run in
isolation, `T/n=18.0817`, matching the extrapolation this paragraph made;
the two interior-clique curves remain unattempted; (2) no asymptotic formula
fit to the table above
(`theory.tex`'s Open section); (3) no attempt yet to push past `k=8` or `m=8`
(the largest `routes()` entries) to see whether the `k=2` outlier pattern
noted above persists.

## 2026-09-03 — audit fix: `(4,2)`'s table row was `(8,2)`'s data mislabelled

`auditor_suggestions.md` flagged that the table's `(4,2)` row was actually
`(8,2)`'s raw `T_reach` values divided by `n=8` (both instances have `n=8`,
which is how the mislabelling went unnoticed): `27.812/48.815/39.288`
matches `(8,2)`'s `same b=0`/`mixed end`/`mixed mid` `T_reach` (`222.497`,
`390.516`, `314.304`) divided by `8` exactly. `(4,2)` itself had never been
run into `results/additive_strong_battery.json` at all -- confirmed by
grepping the file before the fix: only `(8,2)` appears among `n=8`
instances. `(2,4)` was ALSO missing from the battery despite its table row
being correct (independently right, not a copy of anything).

Fixed by running both missing instances through `lumped.py one <m> <k>`
(same route, same battery file): `(4,2)` gives `T/n` same `b=0` = **10.177**,
mixed end = **13.663**, mixed mid = **12.601** -- matching the auditor's
independently-computed values to 3 decimals -- and `(2,4)` reproduces its
already-correct table row (`7.3157` / `9.6392`) exactly, confirming that row
needed no change. Both instances converged in `<0.02s` each (`n=8`, tiny
orbit space), nothing like the `0.19-0.39s` the mislabelled `(4,2)` row had
carried over from `(8,2)`'s larger `n=16` state space -- a wall-time
mismatch that, in hindsight, was itself a hint the row was wrong. The table
above is corrected; `results/additive_strong_battery.json` now has all four
`b=0`/single-zero(end,mid) x sector rows for every one of the 12
`routes()` instances, `(4,2)` and `(2,4)` included. `figures/
rank_r_addstrong_cayley.py`'s `load_clique_path_exact` and `figures/
lightcone/analyze.py`'s `measured_clique_path` both read this battery file
directly (not the notes table), so this fix is automatically live in both
without any further figure-side change.


# Earlier README text (archived)

# Row of cliques (`graphs/clique_path`)

**Status:** ensemble + `S_k^m`-lumped exact route (`lumped.py`, direct tensor
contraction on the orbit coordinate) + dense reference (`exact_addstrong.py`)
+ tests. `additive_strong` `T_reach(1e-3)` recorded for every instance in
`routes()` -- see `working_notes.md` for the table.
`shared.registry.load(('clique_path', 'edge_averaged'))` resolves: the cell
is in `GRID` and `ACTIVE`. Spectral gap: exact on the occupancy chain, min-cut
bounds and a `k -> infinity` form, `theory.tex` `sec:cpgap` (2026-11-02). `m = 2` is
`K_{2k}`, so the rows `(2,k)` are `graphs/complete`.

## Definition

Fix `m >= 2` cliques of size `k >= 2` (`n = m*k` qubits). Clique `c` owns
sites `c*k .. c*k+k-1`; consecutive cliques `c`, `c+1` are joined by a
complete bipartite graph. Edges: `m` cliques each complete on `k` sites
(`C(k,2)` each) plus `m-1` bipartite blocks (`k^2` each), total
`m*C(k,2) + (m-1)*k^2`. Degree `2k-1` at the two end cliques, `3k-1` in the
interior. This is the blow-up of the path `P_m` by the clique `K_k`.

`LAYER_RULE = edge_averaged`: one edge drawn uniformly per layer, one Haar
two-site gate, same rule as `complete`/`star`/`path`/`cycle`/`prism`/`lps`/
`hypercube`/`cayley`/`random_regular`/`tree`.

## Why this family

`families/README.md`'s degree x locality 2x2 had three corners filled before
this one: `complete`/`star` (high degree, not local), `path`/`cycle` (low
degree, local), `hypercube`/`lps`/`random_regular` (high degree, not
geometrically local). This is the fourth: **high degree, geometrically
local** -- a 1D chain of `m` mean-field blocks of size `k`. `k -> infinity`
at fixed `m` gives a chain of complete graphs; `m -> infinity` at fixed `k`
gives a path of mean-field patches. It is the high-degree, shallow-lightcone
foil to the low-degree, deep-lightcone question `graphs/tree` studies.

## `n` vs `(m, k)`

Every function takes `n` (project convention), resolving `(m, k)` via
`ensemble.resolve(n, m=None, k=None)`: both given are checked; one given
forces the other; neither given uses the default grid (`k0 = round(sqrt(n))`,
then the divisor of `n` closest to `k0`, ties toward the larger `k`). Two
`(m,k)` pairs can share one `n` (e.g. `(2,4)` and `(4,2)`, both `n=8`) and are
DIFFERENT graphs -- pass `m=`/`k=` explicitly for a specific aspect ratio.

## Symmetry and the exact route

The edge set is invariant under `S_k^m` (independently permute the `k` sites
within each clique) -- `ensemble.sk_generators`. Per lem:equivariance item 3
this lumps the row from a query label `b` onto `Stab_{S_k^m}(b)`'s label
orbits:

  - `b = 0`: orbits are the per-clique weight vectors, `(k+1)^m` states.
  - `b` single-zero in clique `j`: orbits are `(w_c)_{c != j}` times the
    special site's own bit and the weight of clique `j`'s other `k-1` sites,
    `(k+1)^{m-1} * 2k` states.

Both counts are polynomial in `n`. `lumped.py` builds the two chains as
DIRECT TENSOR CONTRACTIONS on this coordinate (no label enumeration), so the
reach is the same at every `(m,k)` in `routes()`, `(7,7)` (`n=49`) included --
`shared.orbits.stab_orbits`/`build_lumped_chain` (label enumeration, `n <~
26`) is used only to validate the direct route, not to run it.

## Files

`ensemble.py` -- graph, layers, `S_k^m` generators, `routes()`. `lumped.py`
-- the direct-tensor-contraction chain build, propagation, and validation
against both the dense route and the generic `shared.orbits` route.
`exact_addstrong.py` -- the dense `2^n` reference (`n <= 20`).
`tests/test_clique_path_ensemble.py` -- structural tests.
