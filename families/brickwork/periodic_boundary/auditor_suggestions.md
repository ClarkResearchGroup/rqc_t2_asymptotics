# Auditor suggestions — Brickwork — periodic boundary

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
Dense `2^n` route through `families.brickwork.cycle_driver.apply_cycle`,
same-sign, closed-form reference; readout gated bitwise (`0.000e+00`) against
`shared.notions`.*

### [correctness] F46 — `Claim cl:anti` reproduces and is stated **narrower** than it holds; the `n=4` exception is real and is the thing that gets dropped when the claim travels — OPEN (widen the range; nothing here is wrong)

**Where:** `families/brickwork/periodic_boundary/theory_working_notes.tex`, the
`\begin{claim}[anticoncentration = relative_weak, exactly]` (`cl:anti`).

**Finding, part 1 — reproduced, and over a wider range than claimed.** The
claim is stated for *"every depth of the window `eps_r in [1e-3, 1e-1]`, for
even `6 <= n <= 12`, `q=2`"*. Measured here at `n = 6, 8, 10`, `q=2`, at
**every** live depth `T = 1..150` (live = `relative_weak > 1e3 *
row_functional_floor(n)`), not only inside the window: ratio
`anticoncentration/relative_weak = 1.000000000` at every one, argmax pair
`(0,0)`, tie count 1, `pi(argmax)/pi_max = 1.000`. The merge on this cell is not
a window phenomenon — it holds from `T=1`. `n=12` not checked here (dense cost).

That is a stronger fact than the file claims and worth claiming, because it is
what distinguishes this cell from `graphs/complete` and `graphs/cycle`, where
the same merge holds only above a measured `T*(n)` that grows with `n`
(`18, 21` and `26, 30` at `n=8, 10`, `q=2`). **On this cell there is no `T*`;
on those two there is.** The file's "the label step is trivial and the two
notions are one computation" is therefore true here in a stronger sense than on
the graph cells, and saying so protects the reader from carrying the graph
cells' depth caveat here or this cell's depth-freedom there.

**Finding, part 2 — the `n=4` exception reproduces exactly and is the part that
does not travel.** Measured `n=4`, `q=2`: ratio `0.129600000` at `T=10` and
`0.129600165` at `T=20`, argmax pair `(5,3)` — **off-diagonal**, tie count 16.
That is this file's own `0.1296` to five digits. The exception is correctly
recorded here.

It is **not** recorded in `theory/all_families.tex` §D, which reads
"`brickwork/periodic` — merge, *exactly*, ratio `1.000000000`" with no size
range and no exception. That is the assembled table dropping a caveat the cell
states; filed to the Manager, whose file that is, not as a defect in this one.

**Suggested fix.**

1. Widen `cl:anti`'s stated range from the `eps_r` window to *"every live depth
   `T=1..150`"* at `n=6,8,10`, keeping the window statement for `n=12` where
   only that was measured. State it as `[V]` with the live-depth definition
   (`> 1e3 x row_functional_floor(n)`) written out, since "every depth" without
   a floor is not checkable.
2. Add `q` to the range — everything here is `q=2`. On `graphs/complete` and
   `graphs/cycle` the analogous thresholds move by a factor `~2` between `q=2`
   and `q=3`, so `q`-independence is a prediction on this cell, not a
   measurement.
3. Keep the `n=4` line adjacent to the claim, not two paragraphs below it: it
   is the one datum that stops the claim being read as a brickwork fact, and
   the auditor's standing note is that a caveat below its step scores as present
   to a grep and absent to a reader.
