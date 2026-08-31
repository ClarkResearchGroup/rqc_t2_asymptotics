# Auditor suggestions — Path graph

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
Dense `2^n` route, same-sign, closed-form reference; readout gated bitwise
(`0.000e+00` relative disagreement) against `shared.notions.anticoncentration`
and `shared.notions.relative_error(..., strong=False)`.*

### [correctness] F44 — `anticoncentration` is NOT `relative_weak` on the path; the cell was unaddressed and the answer is the negative one — OPEN (informational: nothing in this family asserts otherwise)

**Where:** nothing in `families/graphs/path/` states this either way, which is
the point. `theory/all_families.tex` §D lists this cell as **"not addressed
anywhere"** and its table header formerly read "`=` relative weak" across all
seven rows. Measured here so it stops being an assumption.

**Finding.** The merge is **false on the path at every size and depth
reachable**, and unlike `complete` and `cycle` there is no depth threshold: it
never merges.

`q=2`, dense, live depths `T = 1..200` (live = `relative_weak > 1e3 *
row_functional_floor(n)`): `0` merging depths out of `196, 200, 200, 200, 200,
200, 200` at `n = 4..10`. Ratio `anticoncentration/relative_weak` at fixed
depth:

| `T` | `n=4` | `n=6` | `n=8` | `n=10` |
|---|---|---|---|---|
| 40 | `0.0895` | `0.2316` | `0.3458` | `0.3858` |
| 80 | `0.0895` | `0.2330` | `0.3831` | `0.4824` |
| 120 | — | `0.2330` | `0.3861` | `0.5086` |

Climbing with both `n` and `T`, and not converged. `q=3`, `T=1..150`: still
`0/150` at `n=4..8`, ratio `0.270, 0.404, 0.509, 0.594, 0.663` at
`n=4,5,6,7,8` — so raising `q` moves it towards `1` without reaching it, and
the negative result is not a `q=2` artefact.

**The argmax, named, with its attainment.** The argmax pair is on the diagonal,
`(b,b)` with `b` the label that is **antisymmetric on the two endpoints and
symmetric in the bulk** — `b = 2^{n-1} + 1` in `shared/kernels`' site-0-is-MSB
convention (`9, 33, 129, 513` at `n = 4,6,8,10`), `|b| = 2`, **tie count 1** for
`n >= 5` (tie count 1 at `n=4` too, at depths above the floor).
`pi(argmax)/pi_max = s^2 = 0.111` at `q=2` and `0.250` at `q=3`, where
`s = (q-1)/(q+1)` — i.e. it is **not** at the extreme of the reference, and it
is not the collision label.

**This is the same label `brickwork/open_boundary` reports** (its
`theory_working_notes.tex`, on the dominant label: *"preparing an antisymmetric state on the two endpoints of
the line and a symmetric state in the bulk"*, and
`belkin_2designs.tex:432` for the source). It is worth saying explicitly that
the two cells agree on the label while differing in the layer rule, because
`_agents/correctness-auditor/notes.md` item 4 warns against the converse move —
`brickwork/open` and `graphs/path` are **not** the same ensemble
(`alternating_disjoint` against `edge_averaged`), and here they happen to share
a dominant label. Shared label, different object; the agreement is measured on
each separately, not inherited.

**Consistency with `theory/all_families.tex` §B.** §B reports
`relative_weak/anticoncentration` at depth 30 as `4.393, 3.175, 2.957` at
`n=6,8,10`; the reciprocals `0.228, 0.315, 0.338` are consistent with the
`T=40` row above once the depth difference is allowed for. So §B and this
measurement are the same fact; **§D's table, in the same document, records this
cell as unaddressed.** That is a document contradicting itself across sections —
reported to the Manager, whose file it is.

**Suggested fix (for this family's owner).**

1. Add a "Dominant label" subsection to `families/graphs/path/theory.tex`
   stating: same-sign argmax pair is `(b*,b*)` with `b*` the two-endpoints
   antisymmetric label, tie count 1, `pi(b*)/pi_max = s^2`, verified `[V]`
   `q=2` `n=4..10` `T=1..200` and `q=3` `n=4..8` `T=1..150`; hence
   `anticoncentration < relative_weak` strictly, with the ratio table above.
2. State the consequence in the direction that is safe:
   **anticoncentration is a strict lower bound on this cell**, so any depth read
   off it under-reports — the certificate-manufacturing direction
   (`approximations.tex` H1).
3. Do **not** state the ratio as converging to 1. It is climbing at every `n`
   and `T` measured and there is no evidence either way; the open cell's file
   makes the same careful non-claim (`0.61-0.65` at `n=12`, *"climbing towards 1
   but not there"*) and that wording is the right precedent.
