# Auditor suggestions — row of cliques

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

## Adam Auditor, 2026-09-03 — review of commit `0f08f15`

Scope: `ensemble.py`, `lumped.py`, `exact_addstrong.py`, `README.md`,
`working_notes.md`, `tests/test_clique_path_ensemble.py`, registry cell,
`results/*.json`. Interpreter: `/opt/miniconda3/envs/rqc-t2/bin/python`
(numpy). Independently re-derived `_build_T_intra` (hypergeometric,
draw-without-replacement) and `_build_joint` (independent-Bernoulli,
two-pool) from scratch against `shared.kernels.edge_kernel`, matched to
machine precision (`<2.3e-16`) at several pool sizes, both sectors.
Independently checked `pi @ step == pi` and mass conservation
(`sum(d)==sum(step(d))`) at `(3,3)` and `(4,4)`, both sectors, both label
types (`b=0`, single-zero-in-clique-`j`) — all held to `<1e-14`.
Independently reproduced the `(3,3)` mixed single-zero-end curve, `T=1..50`,
from a from-scratch `shared.kernels.apply_layer` call on the full `2^9`
space: max diff against `lumped.run_single_zero` `1.78e-15`, consistent with
the claimed `<4e-15`. All 39 tests in `test_clique_path_ensemble.py` pass.
The `(7,7)` mixed single-zero-end row's `T_reach: None` / `reached: False`
is stored correctly (not a fabricated number), and nothing in this repo yet
reads `additive_strong_battery.json` downstream, so the "lower bound, not a
measured value" caveat cannot currently be misread by a loader. Registry
cell, `GRID`/`ACTIVE`/`ALIASES` arithmetic all check out.

### [correctness] `working_notes.md`'s `(4,2)` table row is `(8,2)`'s data, divided by the wrong `n` — OPEN
**Where:** `families/graphs/clique_path/working_notes.md:101` (the `(4,2)`
row of the `additive_strong T_reach(1e-3)` table), compare line 105 (the
`(8,2)` row).

**Finding:** the `(4,2)` row's `T/n` values (`27.812`, `48.815`, `39.288`)
and wall times (`0.19s`, `0.39s`) are *exactly* `(8,2)`'s raw `T_reach`
numbers divided by `n=8` instead of `(8,2)`'s own `n=16`, not `(4,2)`'s own
data. Confirmed by direct computation:

- `(8,2)` in `results/additive_strong_battery.json`: same `b=0` T_reach
  `222.497`, mixed-end T_reach `390.516`, mixed-mid T_reach `314.304`, wall
  `0.19s`/`0.39s`/`0.39s`. Divide by `8` (not `16`): `27.812`, `48.815`,
  `39.288` — an exact match to the `(4,2)` row, including the wall times,
  which cannot coincide by chance.
- `(4,2)` never appears in `results/additive_strong_battery.json` at all —
  it was apparently never run via `lumped.run_battery`/`run_b0`/
  `run_single_zero`.
- I ran `lumped.run_b0(4,2,...)` and `lumped.run_single_zero(4,2,...)`
  directly: the *true* `(4,2)` values are T/n same `b=0` = `10.177`, mixed
  end = `13.663`, mixed mid = `12.601` — all confirmed against
  `results/exact_addstrong.json`'s independent dense `2^n` route for
  `(4,2)` (`T_reach` `81.419`/`109.308`/`100.808`, same ratios), so the
  *correct* numbers are cheaply available and were not the ones written
  down.

This is a "plausibly wrong number" in the strongest sense the project
tracks: `27.812` is not implausible on its own (it is even in the direction
the surrounding prose expects — "`k=2` instances stand out as having by far
the largest `T/n`"), and it sits in a table next to fifteen other rows that
are all correct. The true value (`10.177`) is roughly a third of the
reported one and changes how strongly `(4,2)` supports that same sentence's
claim, though it does not reverse the qualitative point (the true value is
still above `(2,4)`'s `7.316` at the same `n=8`).

**Suggested fix:** re-run `lumped.run_b0(4, 2, ...)` and
`lumped.run_single_zero(4, 2, j, ...)` for `j=0` (end) and `j=1` (mid),
append the rows to `results/additive_strong_battery.json`, and replace the
`(4,2)` row of the table at `working_notes.md:101` with the true values
(`10.177` / `13.663` / `12.601`, wall times from the fresh run). Re-check
every other row in the table against its source JSON entry by the same
match-on-wall-time method used here — that is what caught this one and nothing
else in the table's other 15 rows failed it, but the check was done by eye,
not systematically.

### [correctness / provenance] `(2,2)`'s `(4,2)` row's sibling, `(2,4)`, is correct but unverifiable against the currently-saved battery JSON — OPEN
**Where:** `families/graphs/clique_path/working_notes.md:100`
(the `(2,4)` row), `results/additive_strong_battery.json`.

**Finding:** `(2,4)` is also absent from `results/additive_strong_battery.json`
(only 10 of the 12 `routes()` instances appear there; `(2,4)` and `(4,2)` are
both missing). Unlike `(4,2)`, I confirmed the `(2,4)` row's numbers *are*
correct — `lumped.run_b0(2,4,...)`/`run_single_zero(2,4,0,...)` reproduce
`7.3157`/`9.6392` to 5 significant figures, and they also agree with
`results/exact_addstrong.json`'s dense route. So this one is not a wrong
number, but it is the C14/C17 "reference JSON is not an oracle yet" gap
named in `_agents/correctness-auditor/notes.md`: two of twelve `routes()`
instances were run at some point (their values are right) but the run that
produced them was never saved to the file that is supposed to be the
regenerable source of the table, which is exactly the condition that let
the `(4,2)` row's corruption above go undetected — there was nothing to
diff the table against.

**Suggested fix:** same re-run as above, for `(2,4)` too, so all 12
instances are present in `results/additive_strong_battery.json` and the
table is regenerable/diffable against it going forward.

### What I could not check
`(7,7)`'s convergence/non-convergence timing claim (external CPU contention
from other agents' concurrent jobs) is not independently checkable after
the fact — I have no way to reconstruct the machine's load at the time. The
`T/n` extrapolation to `18-19` at `(7,7)` mixed-end is explicitly flagged as
extrapolation in both the table and prose, and I did not attempt to
independently forecast it (no committed fitting code for this family yet;
`theory.tex`'s Open section confirms no fit has been made).
