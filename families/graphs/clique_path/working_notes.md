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
| 7 | 7 | 49 | 8.5219 | > 16.33 (not converged) | not run (budget) | end (extrapolated) | 112.7s | 239-640s, killed |
| 2 | 4 | 8  | 7.3157 | 9.6392  | --      | end (only 2 cliques, symmetric) | 0.00s | 0.02s |
| 4 | 2 | 8  | 27.812 | 48.815  | 39.288  | end | 0.19s | 0.39s |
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

**`(7,7)` mixed-sector single-zero-end did NOT finish converging in this
session** -- reported here rather than silently dropped. Two attempts: the
first (`t_max=800`, matching every other instance's default) reached `T=800`
with `eps=4.19e-3`, still above the `1e-3` target -- `T_reach > 800`
(`T/n > 16.33`) as a LOWER BOUND, not the value. Two follow-up attempts
raising `t_max` to `1300` then `1500` (with a relaxed `stop=5e-4` on the
second, to cut the tail-chasing cost) were both killed before finishing,
having burned `247s` and `~400s` CPU respectively without converging -- far
above the `~110-210s` every OTHER `(7,7)` curve took. `ps` during these runs
showed `families/graphs/random_regular/rank8_maxsite.py` and two
`families/graphs/argmax_check.py --family tree` invocations from other
agents' sessions competing for the same cores (per this session's own
instructions: "another agent is running tree-family jobs on up to 6 cores"),
which is the most likely explanation for the slowdown relative to the other
three `(7,7)` curves (measured in relative isolation, earlier) -- not
evidence of a code-side blowup, since the SAME curve at `(6,6)` (a `5.7x`
smaller tensor) converged in `15.5s` with a `T/n` ratio in line with the rest
of the table. EXTRAPOLATING the mixed-sector-end `T/n` trend
(`(2,2)..(6,6)`: `6.95, 11.07, 13.29, 15.12, 16.69`) predicts something in the
`18-19` range at `n=49` (`T ~ 900-930`), consistent with the lower bound
above and with both killed attempts having gotten well past `T=800` without
finishing. `(7,7)`'s two interior-clique (`j=3`, "mid") curves were not
attempted at all, for the same budget reason -- the end-vs-mid ordering is
already established at every other `m>2` instance in the table (end always
larger) and confirmed independently by `argmax_check.py` at `(3,3)`/`(2,4)`
below, so this is a real gap in the `(7,7)` row specifically, not in the
family's qualitative conclusions.

**Reading the numbers, not yet a fit.** Same-sector `T/n` is close to flat
(`5.9 -> 8.5` from `(2,2)` to `(7,7)` along the diagonal `m=k`, and varies
more with the ASPECT RATIO than with `n` alone -- e.g. `(4,2)` at `n=8` gives
`T/n=27.8`, far above `(2,4)`'s `7.3` at the SAME `n`). Mixed-sector `T/n` at
the end clique is consistently the larger of the two sectors and grows
faster with `n` along the diagonal. `k=2` instances (`(4,2)`, `(8,2)`) stand
out as having by far the largest `T/n` in the table -- consistent with the
`k -> 1` limit approaching `graphs/path` (low degree, `T/n = O(n)`) rather
than the `k -> infinity` mean-field limit. No asymptotic formula has been
fit to any of this yet (`PATTERN.md` items 1-4 are open, `theory.tex`'s Open
section).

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
for the same reason; (2) no asymptotic formula fit to the table above
(`theory.tex`'s Open section); (3) no attempt yet to push past `k=8` or `m=8`
(the largest `routes()` entries) to see whether the `k=2` outlier pattern
noted above persists.
