# Auditor suggestions — Star graph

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

---

# Review C18 — 2026-08-30, Adam Auditor

### [correctness] F37 — the `3.3e-16` that `PATTERN.md` cites twice is a normalisation check run on a vector normalised one line above it — OPEN

**Where:** `families/graphs/star/gate_reduced.py:157-167` (`stage_teeth`,
corruption (a)); quoted in `families/graphs/star/working_notes.md` (the
`n=8 same` teeth row and conclusion 1) and inherited by `PATTERN.md` §0.6 item 3
and §2.8/§C as *"the normalisation check missed the same drop at `3.3e-16`"*.

**Finding.** The corrupted reference is built, then

```python
bad = bad/bad.sum()                                    # line 158
...
'normalisation_bad': float(abs(bad.sum() - 1.0))       # line 167
```

`abs((x/x.sum()).sum() - 1)` is `O(eps_mach)` for every finite non-zero `x`.
**The reported `3.3e-16` (and the `0.0` on the other three rows) is the
round-off of a division, not a measurement of a guard.** The check is
arithmetically incapable of returning anything else, so the star table's
conclusion 1 — *"Normalisation never fires on the multiplicity bug ... the
multiplicity-free measure is still a probability vector"* — is **true, and not
evidenced by the number offered for it**. The number would read the same if the
measure were not a probability vector at all.

This matters beyond this file because those two figures are the entire evidential
basis for `PATTERN.md`'s ranking of detailed balance above normalisation, and the
document then contradicts itself four lines later by quoting `0.768` for the same
check (see F32 in `families/perfect_matching/auditor_suggestions.md` — the two
numbers are different checks on different objects, and the placement question is
separately real).

Note also that this corruption is **not** the star table's stated
`multiplicity_dropped_from_reference` in the plain sense: because of line 158 it
is PM's C3 (*dropped **and renormalised***), which is the strictly nastier of the
two and the one only detailed balance catches. The label undersells the test.

**Suggested fix.** Two lines, both cheap, and they turn one vacuous number into
two live ones:

1. Record the normalisation of the **un-renormalised** corrupted reference —
   `abs(bad_raw.sum() - 1.0)` before line 158. On PM's identical corruption at
   `n=8` that reads `8.5e-1` (C1), which is what the guard is actually worth
   against a dropped multiplicity that has *not* been renormalised.
2. Record the normalisation of the **propagated mass**, taken **before** the
   `w -= w.sum()*bad` reprojection on line 160 — i.e. `abs(w.sum())` at each of
   the `depth` steps. This route reprojects in the additive gauge, so the same
   inertness F32 measures on PM applies here: after the reprojection the sum is
   restored by construction whenever `bad.sum() == 1`, which line 158 guarantees.
   On PM's C3 the pre-projection number is `8.0e-1` against `4.4e-16` for the
   reference sum.

Rename the recorded key while doing it: `normalisation_bad` names neither the
object (reference vs propagated mass) nor the placement (pre vs post
reprojection), and both distinctions decide the value.

**Verified range.** The arithmetic argument is exact and needs no range. The
`8.5e-1` / `8.0e-1` companions are measured on `perfect_matching`'s pair chain at
`n = 8`, `q = 2`, same-sign, `T = 1..24` — **not** on this family; I did not
re-run star's own teeth, and the two routes carry different gauges (star
additive, PM ratio). Reproducing them here is part of the fix.
