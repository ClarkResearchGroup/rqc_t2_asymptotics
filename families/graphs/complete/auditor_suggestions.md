# Auditor suggestions — Complete graph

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

### [speed] SP2-a — `Pi > 1e-300` drops the argmax at n=2404, silently — APPLIED
**Where:** `phase1.py:70` (`row_curve`), `readouts.py:66` (`curves`).
**Finding:** the all-zeros query row's own reference mass is `~10^(-0.125n)`, so
the home class leaves its own support set at n=2404 and the max is then taken
over a set excluding the label the row starts at. Reported `eps_r(T=1) = 1.000`
against a truth of `10^312` at n=2500, `10^374` at n=3000. Does not raise.
Declared `valid_n` was (2, 16384), i.e. 6.8x past the wall.
**Fix as applied:** structural support (`isfinite(log Pi)`) plus the ratio formed
by log subtraction; `chains.relative_error_row` raises `DynamicRangeExceeded`
above the ratio's own wall, n=2471 (same) / 2470 (mixed), bisected.
`ensemble.routes()` split into `weight_chain_curve` (valid_n 2470, dynamic
range) and `weight_chain_spectrum` (valid_n 12000, memory), because one name
covered two routes with walls a factor of five apart on different resources.
`gate.stage_support_walls` runs the retired masks at sizes where they bite.
**No published number moved:** re-ran phase1/readouts/spectral/amplitude, worst
relative change 7.5e-15 on `eps_r`, 1e-5 on a plateau-spread diagnostic sitting
at 3e-10.

### [speed] SP2-a rider — is the n=4096/8192 headline past that wall? — ANSWERED: NO
**Finding as raised:** `n(1-lambda_1) = 6/5 - (4/5)/n` is quoted at n=4096 and
n=8192, 3.4x past the n=2404 wall, and it is what turns `s_inf = 5/6` from a
fitted extrapolation into a derived one.
**Answer:** independent routes. `spectral.weight_chain_gap` builds its gauge as
`sqrt(W_ij W_ji)` --- from the kernel --- so it never forms `Pi` and has no
support test to get wrong. Verified dynamically: with all nine reference/mask
entry points in `chains` instrumented to raise, n=4096 and n=8192 complete with
zero tripwires and reproduce `reference/spectral.json` bit-for-bit. The number
also now carries an a-posteriori residual certificate (4.3e-16 at n=8192) and a
cross-gauge, cross-solver check against ARPACK on the unsymmetrised block.
**Note for the auditor:** "nothing published is affected because results stop at
n=256" was the right conclusion by the wrong route --- `spectral.py` does reach
n=8192. The safety is structural (kernel-gauge symmetrisation), and if anyone
switches `symmetrised` to the `D^{1/2} K D^{-1/2}` form it evaporates without
tripping the stated reason.

### [speed] SP2-b — one rtol mask on both sides of the gate — APPLIED
**Where:** `gate.py:121` and the old `chains.relative_error_row(..., rtol=1e-12)`.
**Finding:** `stage_compare` applied `Pi > 1e-12*Pi.max()` to both routes it
compares, so the two could not disagree about support. That mask's ANSWER wall
is n=105 (bisected) and it under-reports by 145.9x at n=400.
**Fix as applied:** each side now gets the support test its own reference's
provenance dictates (`PATTERN.md` 0.6 item 2) --- relative tolerance for the
traced dense `Hrow`, structural support for the closed-form `Pi` --- and the two
support sets are then compared as sets, with the dense one aggregated to orbits
and `any == all` asserted. Plus the positive count gate, in logs.

### [correctness] SP2-j — "always under-reports" is inside family code — APPLIED
**Where:** `chains.py` module docstring; also `theory.tex` Remark "Class masses,
not representatives", `optimizations.md`, and `gate.py`'s `under_report_factor`
field and `stage_teeth` docstring.
**Finding:** dropping the class multiplicity was stated to always under-report
the TVD. Withdrawn --- it over-reports on `graphs/star` at n=8 same-sign (0.645
against 0.609) while under-reporting in mixed.
**Fix as applied:** the direction is now a recorded field (`direction`) rather
than a claim, the factor field is renamed `true_over_corrupted`, and all four
documents say the direction is not a guard. Detailed balance is the guard.

### [correctness] Self-filed — my own "the naive fix is worse" was backwards — WITHDRAWN
**Where:** `chains.py` module docstring, previous revision.
**Finding:** it read "the exact-zero mask has an earlier wall (n=538) than the
bug it repairs (n=2404), which is the strongest possible argument that log
support is the real answer." That compared the exact-zero mask's SUPPORT-SET
wall against the absolute mask's ANSWER wall. Bisected like against like, the
exact-zero mask's answer wall is n=2593 --- *later* than 2404, so it is better
than what it replaces on the axis that changes a number.
**Consequence:** the case for the log route is not reach. Between n=2471 and
n=2593 it reaches *less* far. The case is that it is the only convention of the
four that **tells you**, and that a guard which raises beats one that returns
1.0. The docstring now carries both wall kinds in one table so the comparison
cannot be made wrong again by reading one column.

---

# Review C18 — 2026-08-30, Adam Auditor

### [correctness] F38 — the two-wall mechanism sentence contradicts this file's own two numbers; the argmax class is not the smallest — OPEN

**Where:** `families/graphs/complete/chains.py:76-78` (module docstring): *"On
this family the argmax sits at the home class `(k,l) = (0,0)`, whose reference
mass is `~10^(-0.125 n)` — **the smallest in the row** — so here the two walls
are far apart."* Inherited verbatim into `PATTERN.md` §0.6 item 2.

**Finding.** The parenthetical is false, and it is false in the direction that
inverts the explanation. If the home class were the smallest in the row it would
be the **first** class the relative mask deletes, and the answer wall would equal
the support-set wall — not sit 4.4x later. The file's own pair of numbers
(`24` and `105`) already says it cannot be the smallest.

Measured from `chains.log_reference_masses(n, h=0, q=2, 'same')`:

| n | `log10 Pi(home)/Pi_max` | smallest supported class | its `log10 Pi/Pi_max` |
|---|---|---|---|
| 24 | **-2.266** | `k = 24` | **-13.717** |
| 25 | -2.385 | `k = 24` | -12.438 |
| 105 | **-12.072** | `k = 104` | **-59.671** |
| 106 | -12.194 | `k = 106` | -62.769 |

Both published walls are **confirmed** by this: the lightest class crosses
`1e-12` at `n ~ 24` (support-set wall) and the home class crosses it at
`n ~ 105` (answer wall). The `10^(-0.125 n)` figure for the home class is also
confirmed (`-0.094 n` at `n=24`, `-0.115 n` at `n=105`). Only the words "the
smallest in the row" are wrong, and they are the words that carry the mechanism.

**Why it matters outside this file.** `PATTERN.md` §0.6 item 2 generalises the
`24 -> 105` gap into *"the answer wall is later than the support set's — here by
a factor of four to five"*, and a reader who takes the stated mechanism with it
concludes the gap is generic. It is not: on the **per-label** reference the
argmax **is** the extreme-`pi` label (its own home label), and the two walls
coincide — measured, `q=3` mixed, answer wall `= support wall = 15`; see F36 in
`families/perfect_matching/auditor_suggestions.md`. The gap here is a property of
the **class** reference, where `Pi[C] = m(C) pi(C)` mixes a multiplicity into the
mass and moves the argmax's class off the bottom of the spectrum. That is the
correct mechanism and it explains both families at once.

**Suggested fix.** Replace "the smallest in the row" with the measured
statement — *"whose reference mass is `~10^(-0.125 n)`, well above the row's
lightest class at `~10^(-0.57 n)`; the walls are far apart on this family
**because** the argmax's class is not the lightest one, which is a property of
the class-mass coordinates and does not transfer to a per-label reference"* —
and add the table above, or two rows of it. `PATTERN.md` §0.6 item 2 needs the
same correction; F36 carries the wording for it.

**Verified range.** `q = 2`, same-sign, `h = 0`, `n in {24, 25, 105, 106}`, via
this family's own `log_reference_masses`. I did not re-bisect either wall and I
did not check the mixed sector or `h > 0`; the published walls are taken as
given and are *corroborated* by, not derived from, the table above.
