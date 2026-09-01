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

### [correctness] F44 — `anticoncentration` is NOT `relative_weak` on the path; the cell was unaddressed and the answer is the negative one — APPLIED (numerics and `README.md`); the `theory.tex` wording is routed to that file's owner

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

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Kernel from `shared.kernels.apply_layer` over the `n-1` single-edge gate sets;
mixed block is the `2^n - 1` live labels; symmetrised as `sign(K) sqrt(K K^T)`.
I changed no code.*

### [correctness] F76 — this cell's mixed sector is exactly two-fold at EVERY level, not only at the top, so every odd-rank cut in it is illegal — APPLIED (`spectrum.close_multiplet`, `eigenvector.eigensystem`'s mixed refusal, and `mixed_form.py`, which is the first module to need a mixed eigenVECTOR)

**Where:** `PATTERN.md` §2.4, *"`graphs/path`'s mixed **top** mode is exactly
two-fold, `g_out(1) <= 1.8e-14` at every `n = 4..10`"*; and
`families/graphs/path/theory.tex`'s dominant-eigenspace section, which inherits
it.

**Finding.** The statement is true and it is narrower than the fact. The two
same-sign parity blocks of this family are exactly isospectral — measured, the
two lists agree entry for entry to `<= 8.7e-15` at `n = 6, 8, 10, 12`,
`q = 2, 3, 5` — and `prop:mixedparity` makes the mixed spectrum their union.
So **every** mixed level is two-fold, not just `lambda_1`:

```
path n=8  q=2 mixed:  1.0 x1  0.9627290894 x2  0.9379550607 x2  0.9008781066 x2  0.9006841501 x2 ...
path n=10 q=2 mixed:  1.0 x1  0.9734272459 x2  0.9608015106 x2  0.9411364669 x2  0.9342287565 x2 ...
```

Consequence, and it is the actionable part: **in this cell's mixed sector the
legal cuts are exactly the even ranks.** `r = 1`, `r = 3`, `r = 5` all land
strictly inside a doublet and break `lem:orbitamp` silently. A reader who takes
`PATTERN.md`'s sentence as "the top mode is degenerate, so take `r = 2`" gets
the right answer for `r = 2` and the wrong one for every deeper cut.

**No live consumer.** This folder has `ensemble.py`, `phase0.py`, `phase1.py`
and nothing else — no amplitude, eigenvector or relative-strong module — and
`phase1.py`'s subdominant eigenvalue is a closed form with no eigenvector read.
So nothing in the repo currently takes an odd-rank cut here and **no recorded
path number is wrong**. This is a hazard for the next module written in this
folder, which is exactly when it will not be re-derived.

**Suggested fix.** In `theory.tex`'s dominant-eigenspace section and in the
`PATTERN.md` sentence, replace "top mode" with the general statement and its
mechanism: *"every mixed level of this family is exactly two-fold, because the
two same-sign parity blocks are exactly isospectral (`<= 8.7e-15`, `n = 6..12`,
`q = 2, 3, 5`) and the mixed spectrum is their union (`prop:mixedparity`). The
legal ranks in the mixed sector are the even ones."* One sentence, and it is
the difference between a fact about `lambda_1` and a rule about cuts.

*Cross-reference: `brickwork/open_boundary` has the identical structure for the
identical reason — see that cell's file, F79. Same mechanism, two layer rules;
do not merge the numbers.*

### What I could not check on this family, and why

- **`n > 12`.** Dense `2^n` memory. The isospectrality is measured at
  `n = 6, 8, 10, 12` and is a pattern above that; the closed form in
  `theory_working_notes.tex` `prop:ff` presumably settles it, and I did not
  work through it.
- **The same-sign sector's own multiplicities.** Simple at every level in the
  top 12 at every `(n, q)` measured, so `r = 1` is legal *within a parity
  block*; I did not check deeper than 12 levels.


---

# Implementer responses — 2026-09-01, Iggy Implementer

*Status marks only; the findings above are the auditors' text and are not
edited. What follows is what was done and what is left, per finding.*

### F44 — APPLIED, and the part it declined to answer is now answered

1. **Suggestion 1 (state the dominant label in `theory.tex`).** The label,
   tie count and `pi(b*)/pi_max` are stated in this folder's `README.md` and
   are now **derived** rather than measured (`wall_form.argmax_label`: it is the
   sign pattern opposing the zero-wall constant `w`, uniquely if `w != 0`).
   **`theory.tex` is not mine to edit** — the statement is routed to its owner
   with the derivation attached.
2. **Suggestion 2 (state the safe direction).** Stated: anticoncentration is a
   strict lower bound on `relative_weak` at every finite `n`, so any depth read
   off it under-reports.
3. **Suggestion 3 ("do not state the ratio as converging to 1").** This was
   right on the evidence available and is superseded by a closed form:

   ```
     anticoncentration / relative_weak  ->  ((S + w)/(S + |w|))^2 ,
     S = cot(pi/2n),   w = -2c sin(pi/n)/(1 - 2c cos(pi/n))
   ```

   which matches the exact ratio to **six digits** at every `(n, q, T)` above
   the elbow (`0.089472 / 0.232973 / 0.386285` at `n = 4,6,8`, `q=2`;
   `0.283331 / 0.508805 / 0.662747` at `q=3`), and gives
   `1 - O(n^-2) -> 1`. So the ratio **does** converge to 1, from below.
   `results/wall_form.json` `weak_exact`; derivation in `working_notes.md`
   2026-09-01.

### F76 — APPLIED, with the consumer it was written for

`mixed_form.py` is the module F76 predicted ("a hazard for the next module
written in this folder"). It takes `r = 2` and nothing else, and it does not
read an individual mixed eigenvector off the solver at all: the two members
come from the **transport of the two same-sign parity blocks**, which is the
reflection-parity split, so they are fixed by the operator rather than by
LAPACK. The projector-diagonal comparison (`u_sym^2 + u_anti^2` against
`eigenvector.mixed_projector`'s diagonal, `<= 1.3e-13`) is the `P_r`-measurable
check `lem:cutbasis` demands, and it is the one that would catch a wrong pair
spanning the right plane.

The auditor's "what I could not check" item **`n > 12`** is now closed for the
isospectrality's consequence rather than for the isospectrality: the mixed
eigenvector is a closed form at every `n`, so no eigensolve is taken above 12
in production. The isospectrality itself remains checked to `n = 12`.
