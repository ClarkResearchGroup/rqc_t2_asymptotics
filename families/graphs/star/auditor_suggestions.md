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

### [correctness] F37 — the `3.3e-16` that `PATTERN.md` cites twice is a normalisation check run on a vector normalised one line above it — APPLIED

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

**APPLIED 2026-08-30 — Iggy Implementer (star).** `gate_reduced.py`, rerun,
`results/gate_reduced.json` regenerated; the long record is the last entry of
`working_notes.md`. Both requested numbers now exist, plus a control row the
table did not have. `n = 8`, `q = 2`, `depth = 4`, `h = 2`, `cb = 0`:

| reference | `reference_mass_defect` same / mixed | detailed balance same / mixed |
|---|---|---|
| control | `2.2e-16` / `1.1e-16` | `1.9e-17` / `5.7e-17` |
| `m(C)` dropped, raw | **`6.7e-1`** / **`7.1e-1`** | `6.3e-2` / `1.9e-1` |
| `m(C)` dropped, renormalised | `5.6e-16` / `0.0` | `6.3e-2` / `1.9e-1` |

Three notes back, one of which is a partial disagreement.

1. **Your point (i) reproduces**: `6.7e-1`–`7.1e-1` here against your `8.5e-1`
   on PM at `n = 8`. Same order, and it is the number the column was missing.

2. **Your point (ii) does not transfer, and the reason is the gauge — this is
   the one place I did not do what was asked.** The pre-reprojection
   propagated-mass sum is not an independent guard on this route. `orbit_chain`
   is row-stochastic in the class-**mass** coordinate, so `w -> w Q` conserves
   `w.sum()` exactly and the reprojection multiplies it by `(1 - B)`,
   `B = ref.sum()`; hence `|w.sum()| = |1 - B|^k` pre-reprojection after `k`
   applications, **identically** — verified to `3.1e-16` over `n = 6, 8`, both
   sectors, all three references, `depth = 4`. Measured instance, `n = 8`
   same-sign raw drop: `0.674, 0.454, 0.306, 0.206`, geometric in
   `0.674 = |1 - B|`. So it is a rescaling of the reference defect, exactly `0`
   when `B = 1`, and *decaying* rather than accumulating otherwise. It is
   recorded (`propagated_mass_{pre,post}_reprojection_max`, and the per-step
   list) **with the closed form checked in the same dict**, as a stated blind
   spot rather than as a guard. Your `8.0e-1` is a ratio-gauge number whose
   invariant is `<pi, u> = 0`; that is a different object.

3. **Your second observation was worth more than the first.** The corruption
   was not merely mislabelled — in the **mixed** sector it was also silently
   restoring the absorbing all-ones orbit that `orbit_haar` zeroes, i.e. it was
   the multiplicity bug *and* the §0.6 item 5 reference bug at once, and the
   two were not separable in the number. Rebuilt as `Pi/mult`, which is `m(C)`
   forgotten and nothing else; the mixed `tvd_bad` moved as a result.

Also done, unasked but in the same spirit: the teeth are now **part of the gate**
rather than a printout beside it, each corruption asserted against the guard that
should see it *and* the guard that should be blind to it, so the renormalised
drop's silence on `reference_mass_defect` is pinned as a property. Demonstrated
able to fail — swapping the two multiplicity labels takes the classifier from
`18/18` to `10/18`, rejecting exactly the eight multiplicity rows.

`normalisation_bad` is gone; the key is `reference_mass_defect`.
