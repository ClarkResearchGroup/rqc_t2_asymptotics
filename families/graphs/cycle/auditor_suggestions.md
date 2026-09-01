# Auditor suggestions — Cycle graph

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Every finding is tagged `[correctness]` or `[speed]` and is meant to be
actionable — a finding the Implementer cannot act on without asking a follow-up
question isn't finished.

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".
> *(if REJECTED: why, so it isn't re-raised next review)*

Resolved entries stay, marked APPLIED or REJECTED. A rejected finding without a
recorded reason gets found again by the next audit and costs the same time twice.

Filing a finding here does not notify anyone: the auditor also creates a
follow-up task in `_agents/TASKS.md`.

No findings yet.

---

# Review C20 — 2026-08-30, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Dense `2^n` route, same-sign, closed-form reference. My readout was gated
bitwise (`0.000e+00` relative disagreement) against
`shared.notions.anticoncentration` and
`shared.notions.relative_error(..., strong=False)` before being used against
this file.*

### [correctness] F42 — the merge's stated depth condition `T >= 3n` is measured FALSE at `n=7` and `n=8`, and its `n` and `T` thresholds are both quoted at `q=2` only — APPLIED (2026-08-31, Iggy)

**Where:** `families/graphs/cycle/theory_working_notes.tex`, the Dominant label
subsection `[V]` and the "Consequence" sentence that follows it; inherited by
`PATTERN.md:3356`
(*"`T >= 3n` gates per site rather than `T >= 3` layers"*) and by
`theory/all_families.tex` §D, which records this cell as "merge, **stated**".

**Finding, part 1 — the range is measured, so "stated" understates it.** The
claim in this file is `[V]`, with `n=7..10`, `T >= 3n`, tie count 1, and
exceptions at `n=4,5,6` named. That is a better-documented cell than §D
credits. Reproduced here independently: `anticoncentration == relative_weak`
to the last bit exactly where the argmax pair is `(0,0)`, at `n=7..10`, and
never at `n=4,5,6` (`0/123`, `0/190`, `0/200` live depths respectively).

**Finding, part 2 — `T >= 3n` is wrong at the low end of the verified `n`
range.** Measured `T*(n)` = the first live depth from which the merge holds at
every larger live depth, `q=2`, `T = 1..200`:

| `n` | 7 | 8 | 9 | 10 |
|---|---|---|---|---|
| `3n` | 21 | 24 | 27 | 30 |
| measured `T*` | **24** | **26** | 27 | 30 |

At `n=7`, depths `T = 21, 22, 23` are inside the stated range and do **not**
merge; the ratio `anticoncentration/relative_weak` there is
`0.890, 0.928, 0.965` and the argmax pair is `(17,17)` — a weight-2 orbit
label, tie count **7**, `pi(argmax)/pi_max = 0.111`, not the collision label.
At `n=8`, `T = 24, 25` likewise. So the stated condition admits five
`(n,T)` points at which the substitution is a strict lower bound, understating
`relative_weak` by up to `11%`.

**The direction matters.** `theory/convergence_notions.tex:487-490` and
`approximations.tex` H1: anticoncentration under-reports the relative error, and
under-reporting is the direction that certifies a design that has not been
certified. An `11%` under-report at `n=7` is small in depth, but it is on the
wrong side and it is inside a range the file declares safe.

**Finding, part 3 — both thresholds are `q=2` numbers and are strongly
`q`-dependent.** Measured at `q=3`, dense, `T = 1..150`:

| `n` | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| `T*`, `q=2` | never | never | never | 24 | 26 |
| `T*`, `q=3` | never | **9** | **11** | **12** | **14** |

So at `q=3` the size threshold is `n >= 5` rather than `n >= 7`, and `T*` at
`n=8` is `14` rather than `26`. Neither the `n` threshold nor the `T` threshold
transfers. This is the same shape as the auditor's SH5 note on the support-mask
crossover: a threshold compared against a quantity exponential in two parameters
must be quoted as a table over both, or it will be read as the value everywhere.

**Suggested fix.**

1. Replace `T >= 3n` in the Dominant label subsection's "Consequence" sentence
   (`theory_working_notes.tex`) with the measured `T*` table above
   (`24, 26, 27, 30` at `n=7..10`), or with a condition that is true on the
   whole range — `T >= 3n + 3` is the smallest simple one that holds at `n=7..10`
   and should be labelled as fitted-to-four-points, not derived.
2. Add `q` to the verified range on the "Consequence" sentence, and add the
   `q=3` row above. The current sentence's *"for this family inside that
   range"* is doing exactly the work it should — it just has the wrong range.
3. Tell the Manager the §D entry should read "merge, **measured** `[V]`,
   `n=7..10`, `T >= T*(n)` with `T*` tabulated, `q=2`; exceptions `n=4,5,6`"
   rather than "stated". (Filed to him separately.)

**Applied 2026-08-31 (Iggy).** (1) and (2) are in
`theory_working_notes.tex`, Dominant-label subsection: the `T >= 3n`
Consequence sentence now carries the measured `T*` table over both `q`, the
`n=7` counterexample with its ratios and tie count, and the note that
`T >= 3n + 3` is fitted to four points. (3) is not mine to edit
(`theory/all_families.tex`) and is reported up rather than done here.

**Independently reproduced before transcribing** — `q=2`, `n=7..10` gives
`T* = 24, 26, 27, 30`; `q=3`, `n=5..8` gives `9, 11, 12, 14`; both exact. One
addition the finding did not carry: the "never" entries at `n=4,5` need the
live-depth gate stated. Without it the two curves meet inside roundoff at
`eps_r ~ 1e-13` and a naive scan reports `T* = 116` and `180` at `q=2`, which
is not a merge. That is recorded with the table.
