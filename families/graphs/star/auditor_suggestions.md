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

---

# Review C20 — 2026-08-30, Adam Auditor — the anticoncentration/relative_weak merge, and the star's parity behaviour

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Every number below is from the dense `2^n` route, same-sign, gated bitwise
(`0.000e+00` relative disagreement) against `shared.notions.anticoncentration`
and `shared.notions.relative_error(..., strong=False)` before any claim is made
against a document. Depths are counted live only where
`relative_weak > 1e3 * shared.notions.row_functional_floor(n)`.*

**First, the headline for this cell, and it is a confirmation:**
`anticoncentration` **does not** equal `relative_weak` on the star, at **any**
`n = 4,6,8,10` and **any** live depth `T = 1..200` at `q=2`, nor at
`n = 4..8`, `T = 1..150` at `q=3`. Measured ratio
`anticoncentration/relative_weak` at the deepest live depth: `0.128` (n=4),
`0.376` (6), `0.473` (8), `0.427` (10) at `q=2`. The `DO NOT MERGE` verdict in
`theory/all_families.tex` §D is correct and is now measured over a range rather
than at one point. The argmax pair is on the diagonal, tie count 1, and sits at
`pi(argmax)/pi_max = 3^{-(n-1)}` or `3^{-n}` — deep in the tail, as
`PATTERN.md` §0.3 says it should be.

The two findings below are about the *leader label*, not about the merge.

### [correctness] F40 — the dominant-label claim is measured at ONE depth and asserted over a two-decade window, and the leader changes identity inside that window at `n=10` and `n=12` — OPEN

**Where:** `families/graphs/star/theory_working_notes.tex`, the dominant-label
subsection (`sec:leader`, "The dominant label --- and the amplitude claim and
the curve claim") (the claim) and
`families/graphs/star/phase1.py:244-251` (the measurement).

**Finding.** `phase1.py` records `argmax_pair`, `tie_count_pair`,
`argmax_diagonal` and `collapse_ratio` at exactly one depth — the comment says
so: `# the argmax at the depth where relative_weak ~ 1e-2`,
`tk = int(round(rec['relative_weak@0.01']))`. `theory_working_notes.tex` then states the
result as a curve claim over `\varepsilon\in[10^{-3},10^{-1}]`. **The claim's
range is two decades wider than the measurement's, and the extra range is where
it is false.**

Measured, over **all `2n` orbit representatives `(c_b,h)`** (not only the two
candidates), by propagating those rows and taking
`max_a |K(b,a)/H(b,a) - 1|` on the closed-form reference:

| `n` | window `[1e-1 .. 1e-3]` | leader for the lower `T` | leader for the higher `T` | crossover `T` | `eps` at crossover |
|---|---|---|---|---|---|
| 10 | `T = 63..120` | `(0,9)`, `T<=82` | `(1,9)`, `T>=83` | **83, inside** | `1.80e-2` |
| 12 | `T = 80..148` | `(0,11)`, `T<=137` | `(1,11)`, `T>=138` | **138, inside** | `1.88e-3` |
| 14 | `T = 98..178` | `(0,13)` throughout | `(1,13)`, `T>=246` | 246, outside | `1.97e-5` |
| 16 | `T = 116..208` | `(0,15)` throughout | `(1,15)`, `T>=534` | 534, outside | `9.35e-11` |

**Control:** the `n=10` crossover reproduces the full `2^n` dense scan's value
`T = 83` exactly, so the representative-row reduction is not what is producing
it.

`phase1.json` records `(1,9)` at `n=10` and `(0,11)` at `n=12`. Both are
correct **at `eps = 1e-2`** and both are wrong over part of the window
`theory_working_notes.tex` claims:

* `n=10`: `(0,9)` leads for `T = 63..82`, i.e. `eps` from `1e-1` down to
  `1.95e-2` — the whole upper half of the window in log-`eps`;
* `n=12`: `(1,11)` leads for `T = 138..148`, i.e. `eps` from `1.88e-3` down to
  `9.7e-4`. **`n=12` is the smallest `n` of the claim's own stated range
  `n=12..60`.**

**The tie count is not protecting this, and that is the sharper half.**
`tie_count_pair` is 1 at every depth, and it is 1 because `TIE_TOL = 1e-12`
cannot see the actual margin: at `n=12, T=137` the runner-up is `0.99937` of
the leader, and at `T=138` the new leader's runner-up is `0.99916`. A `6e-4`
near-degeneracy is reported as `tie count 1`, and the leader claim rests
entirely on it. This is the same shape as `theory_working_notes.tex`'s own remark that the
even/odd `lambda_1` margin is `1e-14` by `n=48` — a tie count at `1e-12`
answers a different question from "is this argmax robust".

**Suggested fix, three parts, all mechanical:**

1. `phase1.py:244-251` — record `argmax_pair`, `tie_count_pair`, the runner-up
   label and **the runner-up's ratio to the leader** at *each* of the three
   `eps` targets (`1e-1`, `1e-2`, `1e-3`), and store the depth each was taken
   at. The runner-up ratio is the number that makes the near-tie visible; the
   tie count at `1e-12` cannot.
2. The dominant-label claim in `theory_working_notes.tex` (`sec:leader`) —
   restate as *"the leader is `(0,n-1)` at
   `\varepsilon=10^{-2}` for `n=12..60`"*, and add the crossover depth as its
   own measured row (the table above). A claim over a window needs the window
   scanned, not one point in it.
3. Add `T_cross(n)` to the family's recorded quantities: it is cheap (two rows,
   `0.6 s` at `n=12`, `21 s` at `n=16`) and it is the number that says how far
   the leader claim can be pushed. It leaves the window between `n=12` and
   `n=14`.

**What this does NOT affect.** The gap claim `T_2design - T_anticonc -> 2n
ln((q+1)/(q-1))` is verified at `n=68..448`, where `T_cross` is astronomically
beyond any live depth, so no published gap number moves. The exposure is
`phase1`'s `n = 6..16` rows and any statement quoting `(0,n-1)` as *the* leader
across the window at those sizes.

### [correctness] F41 — "the parity alternation stops at `n=12`" names the wrong coordinate and states the reverse of the data; and "which is upstream's rule" attributes the opposite parity to the source — OPEN

**Where:** `families/graphs/star/theory_working_notes.tex`, the dominant-label
subsection (`sec:leader`, "The dominant label --- and the amplitude claim and
the curve claim"), its "Exception" paragraph on the parity alternation.

> **Exception:** for `n=6..11` the leader alternates between `(1,n-1)` and
> `(0,n-1)` --- the heaviest *even-parity* label, which is upstream's rule.
> The parity alternation stops at `n=12`.

Three separate defects, and they need separating because they have different
fixes.

**(a) The alternation that stops at `n=12` is in `c_b`, not in the parity — and
the parity alternation STARTS at `n=12`.** Read straight off
`results/phase1.json`'s own `argmax_pair` column:

| band | `c_b` | `|b| = c_b + h` | parity of `|b|` |
|---|---|---|---|
| `n=6..11` | `1,0,1,0,1,0` — **alternates** | `6,6,8,8,10,10` | `0,0,0,0,0,0` — **constant even** |
| `n=12..40` | `0` — **constant** | `n-1` | `1,0,1,0,...` — **alternates** |

So the sentence attaches the word "parity" to the band where the parity is
constant, and asserts that the parity alternation stops at the `n` where it
begins.

**(b) The two coordinates are not interchangeable, because the parity of `|b|`
selects the reference AND the decay rate.** `shared/kernels.stationary` returns
a different measure per parity block, and the blocks have different `lambda_1`.
Measured here, one-layer same-sign kernel restricted to each parity block:

| `n` | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| `lambda_1` even | `0.8844738838` | `0.8993700656` | `0.9098650102` | `0.9180508263` | `0.9249044091` |
| `lambda_1` odd | `0.8565922005` | `0.8765862895` | `0.8942877364` | `0.9089930178` | `0.9197682804` |
| `ln(even/odd)` | `3.20e-2` | `2.57e-2` | `1.73e-2` | `9.92e-3` | `5.57e-3` |

(The `n=8` difference `1.558e-2` and the `n=9` values reproduce this file's own
Remark on the geometric split, so this is the same object it already records.)

**The even block always wins.** Consequence, and it is the mechanism of F40:
for **even** `n >= 12` the claimed leader `(0,n-1)` has `|b| = n-1` **odd**, so
it lives in the **faster-decaying** block and *must* be overtaken at some finite
depth — which it is, at `T_cross` in F40's table. For **odd** `n >= 13` the same
`(0,n-1)` has `|b| = n-1` **even**, lives in the slower block, and is never
overtaken. **So the star has a leader crossover at even `n` and none at odd
`n`.** That is a genuine even/odd structure in `n`, it is what makes F40's table
even-`n`-only, and the file does not have it.

Sanity check of the mechanism rather than the conclusion:
`T_cross ~ ln(A_odd/A_even)/ln(lambda_even/lambda_odd)`. `1/ln(lam_e/lam_o)` is
`31, 58, 180` at `n = 6,8,10` against measured `T_cross = 25, 49, 83`, implying
amplitude ratios `2.2, 2.3, 1.6` — `O(1)`, as it must be. Since
`lambda_even - lambda_odd ~ 0.53^n` (this file's own measurement), `T_cross`
grows roughly like `1.9^n`, which is why it exits the window between `n=12` and
`n=14` and never returns.

**(c) The attribution is backwards.** `theory/sources/belkin_2designs.tex:587`:

> For the star, the optimal experiment generally involves preparing the
> entangled (antisymmetric) state on all of the points of the star. **The parity
> of the center qubit depends on `n`; it should be chosen so that `\vec a` is
> odd.**

That is the **odd** rule. That Exception paragraph calls the **even** rule "upstream's
rule". The conventions are aligned, checked two ways, so this is not a
convention mismatch: `belkin_2designs.tex:536` has `a_i = 1` = singlet =
antisymmetric (ours), and `:549` says odd Hamming weight decays faster, which is
exactly the even-block-dominates result measured in (b).

Measured at the paper's own target `eps = 0.01`, dense `2^n`, `q=2`:

| `n` | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|
| leader `(c_b,h)` | `(0,4)` | `(1,5)` | `(0,6)` | `(1,7)` | `(0,8)` | `(1,9)` |
| `|b|` | 4 | 6 | 6 | 8 | 8 | 10 |
| parity | even | even | even | even | even | even |

So at `n = 5..10` the leader is the **even** label at every `n` and the paper's
rule is measured **false** there. At `n >= 12`, `phase1.json`'s `(0,n-1)` has
`|b| = n-1`, which is **odd for even `n`** (agrees with the paper) and **even
for odd `n`** (disagrees with the paper, at `n = 13,15,...,39` in this family's
own committed data). The paper's rule therefore holds for **even `n >= 12`
only**, on everything reachable here.

**Suggested fix.** Replace the two sentences with three statements that each
name their object:

1. `n=6..11`: the leader is the heaviest **even-parity** label; the coordinate
   that alternates is `c_b`, not the parity.
2. `n>=12`: the leader is `(0,n-1)` **at `eps=1e-2`**; the parity of `|b|` now
   alternates with `n`, and for even `n` this label sits in the faster-decaying
   block, with the crossover depth of F40.
3. Cite `belkin_2designs.tex:587` for the **odd** rule, and record that it is
   measured to hold for even `n>=12` and measured false at `n=5..11` and at odd
   `n>=13`. Delete "which is upstream's rule" from the even-parity band.

**One thing deliberately NOT merged.** This even/odd effect (two parity blocks,
different `lambda_1`, hence a depth-dependent leader) is **not** the same defect
as reading an amplitude against the sector's stationary measure instead of the
label's own parity block's. They share a cause — the same-sign sector has two
closed classes — and they are different failures: the first is a real spectral
crossover that a correct computation exhibits, the second is a wrong reference
object that changes a number by a factor `~2` with nothing to show for it
(C1 Class 3). Evidence that the crossover is the spectral one and not a
reference error: the crossover depth is *predicted* by the measured block
`lambda_1` ratio to within the `O(1)` amplitude factor, at three sizes, and the
`n=10` value is reproduced by the full `2^n` route which never forms a block
reference at all. **A reference-object error would not move with `n` like
`1/ln(lam_e/lam_o)`.**

---

## Status update on F40 / F41, same session — the file moved under me while I wrote

`families/graphs/star/theory_working_notes.tex` was rewritten during this review and now
contains `\subsection{The dominant label --- and the amplitude claim and the
curve claim part company here}`, which cites F40 by name and derives
`T_cross` in closed form (predicted `87.8 / 139.7 / 245.8 / 533.9` against my
measured `83 / 138 / 246 / 534` at `n=10,12,14,16`). Re-read before scoring, per
this project's own recorded incident about corrected sentences.

* **F41 — APPLIED, and improved on.** All three parts: the coordinate is named
  correctly (`c_b` alternates below `n=12`, the parity above it), the block
  mechanism is derived rather than measured, and the attribution to upstream is
  removed with the paper's line quoted. Nothing left open.
* **F40 — APPLIED IN THE DOCUMENT, STILL OPEN IN THE INSTRUMENT.** The prose now
  reads *"the curve claim is `(0,n-1)` **at `\varepsilon=10^{-2}`**"* and states
  where it is false. But `phase1.py:244-251` is unchanged: it still records
  `argmax_pair`, `tie_count_pair`, `argmax_diagonal` and `collapse_ratio` at the
  single depth `tk = round(rec['relative_weak@0.01'])`. **The next run
  regenerates a `phase1.json` that cannot see what the document now says.**
  Suggested fix (1) of F40 stands on its own: emit the argmax at each of the
  three `eps` targets, with the depth it was taken at and the runner-up's ratio
  to the leader. The tie count cannot substitute — at `n=12, T=137` the
  runner-up is `0.99937` of the leader and `tie_count_pair` is `1`.

### [correctness] F47 — "the two readouts differ only in their amplitude, so their depth curves are parallel" is refuted by this subsection's own crossover result, and measurably drifts by `1.3` layers at `n=12` inside the deliverable band — OPEN

**Where:** `families/graphs/star/theory_working_notes.tex`, `\subsection{Depth to reach, and
the anticoncentration/2-design gap}`, the sentence immediately before the boxed
`T_2design - T_anticonc -> 2n ln((q+1)/(q-1))`.

**Finding.** Three paragraphs earlier the same section establishes that the
`relative_weak` leader `(0,n-1)` and the `anticoncentration` label `\vec 0` lie
in **different parity blocks**, with different `lambda_1`. Two curves with
different rates are not parallel, and their depth gap is not
`\varepsilon`-independent: it drifts by `ln(lambda_1^{even}/lambda_1^{odd})` per
layer until the crossover, after which both readouts sit in the even block and
the gap does become constant.

Measured (row propagation over all `2n` orbit representatives, `q=2`,
log-linear interpolation for the crossing depth):

| `eps` | `n=12` gap | `n=16` gap |
|---|---|---|
| `1e-1` | `16.921` | `26.227` |
| `1e-2` | `16.163` | `26.492` |
| `1e-3` | `15.613` | `26.461` |
| `1e-4` | `15.602` | `26.360` |
| `1e-6` | `15.599` | `26.132` |

At `n=12` the gap moves **`1.32` layers, `7.8%`, across `\varepsilon\in
[10^{-3},10^{-1}]`** — the band the boxed claim names — and then goes flat to
`0.1%` (`15.613, 15.602, 15.599`) from `\varepsilon=10^{-3}` down. **The depth
at which it flattens is `T_cross = 138`**, this section's own number. So the
data confirms the mechanism and refutes the justification in the same table.

**No published number moves.** The boxed claim is `[F]` at `n=68..448`, where
the block splitting is `~q^{-68}` and the drift is zero in float64. The defect
is the *reason*, and it is this project's signature failure appearing inside the
paragraph rewritten to fix the previous instance of it: the section proves the
two labels are in different blocks, then asserts one rate two paragraphs later.

**Suggested fix.** Replace *"The two readouts differ only in their amplitude"*
with *"Above `T_cross(n)` both readouts are led by even-`|b|` labels and share a
rate, so the gap is `\varepsilon`-independent there; below `T_cross` it drifts
by `ln(lambda_1^{even}/lambda_1^{odd})` per layer — measured `1.3` layers,
`7.8%`, over `\varepsilon\in[10^{-3},10^{-1}]` at `n=12`. The `[F]` range
`n=68..448` is entirely above `T_cross`, so the boxed constant is unaffected."*
That is one clause and it makes the claim's own range do the work.

### [correctness] F48 — `Theta(q^{-n})` for the block splitting is CORRECT and is now checked at three `q`; the `0.53` it was read off is a finite-`n` artefact and should not be quoted as the rate — OPEN (corroboration plus one number)

**Where:** `families/graphs/star/theory_working_notes.tex`, `\begin{remark}[But the split is
geometric, not $1/n^2$]` (*"geometric with ratio `\approx 0.53` per unit `n`,
i.e. `~2^{-n}`"*), now load-bearing because F41's `T_cross = Theta(q^n/n)`
depends on the denominator being `Theta(q^{-n})`.

**Finding.** Measured `lambda_1^{even} - lambda_1^{odd}` on the one-layer
same-sign kernel, per parity block, `n=4..12`, and the ratio between successive
`n`:

| `n` | 8 | 9 | 10 | 11 | 12 | limit |
|---|---|---|---|---|---|---|
| ratio, `q=2` | `0.6837` | `0.5815` | `0.5670` | `0.5528` | `0.5411` | `0.5 = 1/q` |
| ratio, `q=3` | `0.3664` | `0.3554` | `0.3492` | `0.3455` | `0.3431` | `0.3333 = 1/q` |
| ratio, `q=4` | `0.2649` | `0.2603` | `0.2577` | `0.2561` | `0.2549` | `0.2500 = 1/q` |

`Theta(q^{-n})` is right, at three values of `q`, approached from above at every
one. **This matters because at `q=2` alone `0.53` and `1/q = 0.5` are not
distinguishable**, and this project's standing rule is that a form which is a
`q=2` coincidence must be checked at a second `q` before it carries weight —
the same discipline that resolved `3^{3/2}` versus `(q^2-1)^{3/2}` in this
file's own depth-gap section.

**The one correction.** `0.53` is not the rate; it is the ratio at `n \approx
11`, still `8%` above its limit, and the convergence is slow (`0.5411` at
`n=12`). Quoting it as "the ratio" under-states the splitting at large `n` by a
compounding factor — `(0.53/0.50)^{36} = 8.2x` by `n=48`. The file's own
`4.4e-14` at `n=48` should be checked against `q^{-n}` rather than `0.53^n`.

**Suggested fix.** Write the remark as *"geometric with ratio `-> 1/q`,
verified `q=2,3,4` at `n=4..12`; the finite-`n` ratio is `0.5411` at `n=12`,
`q=2`, approaching from above"*. Then `T_cross = Theta(q^n/n)` rests on a
measured `q`-law rather than on one `q`'s numerical coincidence.

---

## Resolutions — 2026-08-30, William Writer (star writeup)

Applied while getting the writeup into deliverable shape. `theory_working_notes.tex` compiles
(`tectonic`), zero overfull boxes; suite `217 passed / 4 skipped` unchanged.

### F47 — APPLIED

The sentence *"The two readouts differ only in their amplitude, so their depth
curves are parallel"* is gone, and **the reason was replaced rather than the
sentence softened**. §3.4 now carries a subsection *"Why the gap is
`eps`-independent — and it is not because the two curves have the same rate"*,
which states the mechanism you gave: the two labels sit in different parity
blocks, so the gap drifts by `ln(lambda_1^even / lambda_1^odd)` per layer up to
`T_cross`, above which both readouts are led by even-`|b|` labels and the gap is
exactly `eps`-independent. Your `n=12` table is quoted in full (`16.921 /
16.163 / 15.613 / 15.602 / 15.599`), with the `1.32` layers / `7.8%` across
`eps in [1e-3,1e-1]` and the flattening at `T_cross = 138` named as this
section's own number.

One number added that you did not ask for, because "no published number moves"
deserved a measurement rather than an assertion: over the `[F]` range,
`gap/n` at the three `eps` agrees to `7.4e-4` relative at `n=68` and `8.2e-5` at
`n=448`. **That residual is not the parity drift** — at `n=68` the drift is
`<~ q^-68` and is zero in float64 — it is the `O(1)` term in `A(n)`, which is
§4.6's open order. Said so explicitly so the figure's visible small-`n` spread
is not later read as evidence of drift at large `n`.

`figures/form_star_depthgap.png` plots all three `eps` for exactly this reason:
the box asserts `eps`-independence, so the figure has to test it, and the
separation at small `n` is your finding made visible.

### F48 — APPLIED, and the status tag moved

`0.53` no longer appears in `theory_working_notes.tex`. The remark is now *"the split is
geometric, and the rate is `1/q`"*, **[D] + [V]**: derived, because under `pi`
the `n` label bits are i.i.d. Bernoulli(`ybar`) and conditioning a product
measure on a parity perturbs it by `(1 - 2 ybar)^n`, which is exactly `q^-n`
since `ybar = (q-1)/2q` — so the two blocks are the same chain to `O(q^-n)`,
which is also why one `G` serves both. Verified at your three `q`.

Two departures from your suggested wording, both deliberate:

1. **I quote the ratios per *two* units of `n` at `n=22`, not per unit at
   `n=12`.** `results/eigenvector.json`'s `parity` block measures the split at
   even `n` only, so the recorded quantity is `q^-2` per two units: `0.2605 /
   0.1132 / 0.0633` against `0.25 / 0.1111 / 0.0625`. I used `n=22` rather than
   the `n=24` in the working notes because at `q=4`, `n=24` the split is
   `1.2e-13` and its ratio ticks *up* (`0.06325 -> 0.06392`) — float64 floor,
   not physics, and not a number to put in a document about convergence from
   above. `0.5411` at `n=12`, `q=2` is quoted as you asked, as the finite-`n`
   value.

2. **I did not write that `0.53` "under-states" the splitting, and I think that
   word in the finding is backwards.** `0.53^n > 0.50^n`, so quoting `0.53`
   makes the predicted splitting *larger*, i.e. it over-states it — by your own
   factor `(0.53/0.50)^36 = 8.2`. The document states the factor and the
   compounding without a direction word, which is true either way. Flagging it
   rather than silently reversing it.

Added, since F41's `T_cross = Theta(q^n/n)` now leans on this: the `n=48` value
is checked against `q^-n` as you asked. Extrapolating the measured `n=24` split
at the limiting ratio gives `3.3e-14` against a measured `4.4e-14` — consistent,
the residue being the slowly rising prefactor that also keeps the finite-`n`
ratio above `1/q`.

### F40 — unchanged status, made harder to lose

Still **applied in the document, open in the instrument**, and I did not touch
`phase1.py` — the instrument is the Implementer's. What changed is that the gap
is now recorded in three places instead of nought: `theory_working_notes.tex`'s
first remark (a
named remark immediately after the curve claim, with the `0.99937` runner-up and
the `TIE_TOL = 1e-12` reason), `README.md`'s Notes section, and the `phase1.py`
row of `README.md`'s code table. A re-run that regenerates `results/phase1.json`
would silently undo the correction, and that sentence now appears beside the
script rather than only in a review file.

### F41 — verified applied, not assumed

Checked rather than taken on trust, per the handover. `theory_working_notes.tex` names `c_b`
as the coordinate that alternates below `n=12` and the parity of `|b|` as the
one that starts alternating there; it quotes `belkin_2designs.tex:587` for the
**odd** rule and says explicitly *"Do not attribute the even-parity rule to
upstream; it is ours and it is the `n <= 11` regime."* All correct.

Swept for stale copies in `theory_working_notes.tex`, `README.md`, `optimizations.md`,
`reference/` and `figures/`: **none survive**. The stale sentences in
`working_notes.md` (the `n=6..11` entry saying *"which is upstream's rule"*, and
the original `~0.53` entry) are inside dated append-only entries that later
dated entries in the same file already correct, so they were left alone —
removing them would falsify the record rather than fix it.

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Mixed-sector kernel built from `shared.kernels.apply_layer` over this family's
`n-1` single-spoke gate sets, all-ones label deleted, symmetrised as
`sign(K) sqrt(K K^T)`. Gated against `theory/convergence_reductions.tex`
`rem:orbitreach`'s own table before being used against anything: my `r = 2`
values are `0.939409 / 0.955724 / 0.971198` at `n = 8/10/12`, `q = 2`, against
the table's `0.8878`-row neighbour `0.9394 / 0.9557 / 0.9712` — the same
numbers, so the route agrees with the one that produced the table. I changed no
code.*

### [correctness] F74 — `rem:orbitcutinside`'s star row is wrong in two of its three numbers, is tagged `[VERIFIED]`, and has no generator in the repo — OPEN

**Where:** `theory/convergence_reductions.tex:2638–2650`
(`rem:orbitcutinside`), repeated in `theory/README.md`'s T24 entry. Not this
folder's file, but it is this family's number and the fix needs this family's
spectrum.

**The claim.** *"Mixed sector, `n=10`, `q=2`, taking `r` through a degenerate
pair: `graphs/star` at `r=3` gives `tr(1_O Pi_C 1_O) = 1.4517` against
`|O| pi_b(b) A_C(b) = 0.9745` ... Both restore to equality to the last bit when
`r` is extended to close the multiplet (`r=4` and `r=3`)."*

**Measured, `n = 10`, `q = 2`, mixed, `O` = the `n-1 = 9` leaf shell,
`b* = 2^n - 2`:**

| `r` | gap at the cut | point `|O| pi_b(b) A_C(b*)` | trace `tr(1_O Pi_C 1_O)` |
|---|---|---|---|
| 1 | `5.136e-03` closed | `0.478436` | `0.478436` |
| 2 | `5.740e-03` closed | `0.955724` | `0.955724` |
| **3** | `7.8e-16` **inside** | **`2.311761`** | **`1.451664`** |
| 4 | `2.2e-16` **inside** | `3.026589` | `1.947604` |
| ... | inside | | |
| 10 | `7.297e-04` closed | `4.923243` | `4.923243` |

Three separate problems:

1. **`1.4517` is right and is the trace.** Reproduced to five digits.
2. **`0.9745` is not the point at `r = 3`; the point is `2.3118`.** I scanned
   `|O| pi_b(b) A_C(b*)` at `r = 1, 2, 3` over `n = 6, 8, 10` and
   `q = 2, 3, 4, 5` — twelve cells, thirty-six values — and **`0.9745` does not
   appear anywhere**. `0.9557` is the `r = 2` value at `n = 10` and is the one
   `rem:orbitreach` tabulates. `grep -rn '0\.9745'` over the tree finds only
   `families/graphs/star/results/qdep.json`'s `n_times_gap` at `n = 64`, an
   unrelated quantity.
3. **"`r = 4`" does not close the multiplet.** The level being cut is
   `lambda_3 = 0.9140285017` with multiplicity **8** at `n = 10` — the
   `(n-2)`-fold standard-representation multiplet this family's own `README.md`
   and `optimizations.md` already document. `r = 4 ... 9` are all inside it.
   The nearest closed cut above `r = 2` is **`r = 10`**, and its value is
   `4.9232`, not `0.9557`. At `n = 8` the multiplet is 6-fold and the closing
   rank is `8`; at `n = 12` it is 10-fold.

**And the fourth problem, which is why the first three matter.** The point side
of a broken cut is not a number at all. Same matrix, relabelled by a random
permutation of the live labels (an exact similarity), mapped back — the `r = 3`
point reads **`2.311761 / 1.064318 / 1.654986 / 1.880169`** over four
relabellings, a factor `2.17`, while the trace reads `1.451664` at every one and
the legal `r = 2` cut reads `0.955724` at every one. So `rem:orbitcutinside`
quotes, as a measurement of the breakage, a quantity whose value depends on
LAPACK's arbitrary basis inside the eigenspace. (The trace's invariance has a
reason: on a single `G`-irrep, Schur's lemma makes every orthonormal basis
vector carry the same orbit mass — visible here as the trace incrementing by
`0.4960` then `0.4959` per extra mode inside the 8-fold.)

**No generator.** `grep -rn '1\.4517\|0\.9745' --include='*.py'` returns
nothing. There is no script in the repo that produces this `[VERIFIED]` row, so
it cannot be re-run and cannot go red.

**Suggested fix.**

1. Replace the star clause with a reproducible pair at a stated rank:
   *"`graphs/star` at `r=3`, which cuts the 8-fold standard-representation
   multiplet at `n=10`: `tr(1_O Pi_C 1_O) = 1.4517` against
   `|O| pi_b(b) A_C(b*) = 2.3118`."*
2. Replace *"(`r=4` and `r=3`)"* with *"(`r=10` on the star, because the
   multiplet is `(n-2)`-fold; `r=3` on the cycle, where it is a doublet)"*, and
   say the two closing ranks are different for different reasons — a
   representation-theoretic multiplicity on the star, a momentum `+-k` doublet
   on the cycle. They are the same lemma and not the same object.
3. Add one sentence: *"the point side of a broken cut is basis dependent
   (`1.06`–`2.31` over four relabellings of the same matrix at `n=10`); the
   trace side is not. What is reproducible is that the identity fails, not by
   how much."*
4. Give the row a generator. `families/graphs/cycle/relative_strong.py`'s
   `cut_diagnostics` already computes exactly these three fields and this
   family's mixed dense solve is 15 s at `n = 12`; a `stage_cut_teeth`
   equivalent here would make the remark re-runnable and would give the star
   the negative control the cycle has.

### [correctness] F75 — `route_E` reads mode 2 alone; legal here, and the reason is the lumped chain, so record it — OPEN

**Where:** `families/graphs/star/amplitude.py:145–152` (`for i in (1, 2): u =
vecs[:, i] ... out['c2'] = amps[1]`), and `eigenvector.py:173`,
`additive.py:420–427`, which read mode 1 the same way.

**Finding — this is a negative result and it is worth recording as one.** All
three sites take a rank cut by index on the **`2n`-state lumped chain**, where
the `(n-2)`-fold multiplet does not exist (it lives in the standard
representation of `S_{n-1}` and no leaf-symmetric class can see it). Measured
gaps at the two cuts, `np.linalg.eig` on the stochastic gauge, both parity
blocks:

| `n` | `q` | gap at `r=1` | gap at `r=2` |
|---|---|---|---|
| 8 | 2 | `7.9e-2` / `1.3e-1` | `1.5e-1` / `1.9e-1` |
| 16 | 2 | `4.0e-2` / `4.5e-2` | `3.1e-2` / `4.7e-2` |
| 32 | 2 | `2.30e-2` | `2.17e-2` |
| 64 | 2 | `1.16e-2` | `1.14e-2` |
| 64 | 3 | `1.40e-2` | `1.39e-2` |

Both gaps are `Theta(1/n)` and never approach any degeneracy tolerance in the
range these routes run. **So `c2` is a well-defined quantity here and the cut is
legal — but it is legal because of the lumping, not because the spectrum is
non-degenerate**, and the full `2^n` mixed spectrum at the same `n` has an
8-fold level three places down (F74). This is `PATTERN.md` 2.4 mechanism (iii)
being what makes the rank legal, which this family's files already say for
`r = 1`; it has never been said for the `r = 2` read.

**Suggested fix.** One line in `route_E`'s docstring: *"mode 2 is read
individually. That is well posed here and only here: on the `2n`-state lumped
chain the two cuts are separated by `Theta(1/n)` (`1.16e-2` and `1.14e-2` at
`n = 64`, `q = 2`), while the full `2^n` mixed chain has an `(n-2)`-fold
multiplet at `lambda_3` and an individual mode there would be a basis
artefact."* The value of the line is that it names the lumping as the licence,
so nobody carries the read to the full chain.

### What I could not check on this family, and why

- **The star's own orbit-mass series.** There is no `relative_strong.py` here,
  so `rem:orbitreach`'s star row (`0.9394 / 0.9557 / 0.9712`) exists only in the
  theory document. I reproduced it, so it is now checked once — by me, in a
  scratchpad, which is not the same as having a generator.
- **`n > 12` mixed.** The dense solve is 15 s at `n = 12` and `~16x` that at
  `n = 14` before memory binds; the `(n-2)` multiplicity is measured at
  `n = 8, 10, 12` and is a pattern, not a proof, above that.
- **Whether `orbit_spread` can be small for some basis of the 8-fold.** The
  basis family is 28-dimensional; I sampled four and did not search it.

---

# Review C27 — 2026-09-02, Adam Auditor (the conditionality registry)

*Assignment: a per-family, per-notion registry of what each published number
rests on — `CONDITIONALITY.md` at the repo root. Two findings here. The second
is an **upgrade**, not a defect: this family has the best-measured margin in the
repo and its own README hides the direction.*

### [correctness] F112 — `NFULL = 60` is exemplary inside this family and invisible outside it: the board shows `relative_weak [448, trusted]` — OPEN

**Where:** `families/graphs/star/phase1.py:108` (`NFULL = 60`) and
`leaf_weights()`; `status/status.json` `star.data.relative_weak = [448, true]`.

**Finding.** Above `n = 60` the max over rows is taken over a **7-element subset**
of leaf weights (`{0, 1, 2, n//2, n-3, n-2, n-1}`) rather than all `n` of them.
Inside the family this is handled about as well as it can be: a named constant, a
docstring that says a subset "is a DOCUMENTED restriction of the max, never a
silent default", and an `h_set` field on every record so a subset number cannot
be read as a full max.

**None of that leaves the folder.** `status.json` records
`relative_weak: [448, true]` and `status/render.py` paints it the same green as
`spectral_gap`, which is an eigenvalue and rests on nothing. The one mechanism
the board has for exactly this — `identified_to`, which caps the displayed `n` at
the range over which the value was verified to *be* the notion — has a single
user, `perfect_matching`, and this family is not in it. So the `h_set` discipline
protects a reader of `phase1_xl.json` and not a reader of the board, and the
board is what gets looked at.

`anticoncentration [448, true]` and `spectral_gap [448, true]` are **not**
affected — neither is a max over labels — which is why this finding is narrow.

**Suggested fix.** One data edit, no code:

```json
"identified_to": {"star": {"relative_weak":
   [60, null, "q=2. Full max over all n leaf weights to n=60 (phase1.NFULL);
    from n=64 the max is over the 7-weight subset in leaf_weights(), recorded
    per-record as h_set. Adam F112."]}}
```

`render.py` already caps on `identified_to[0]`, so the cell becomes `60` with no
renderer change. The value at `448` is not withdrawn and should not be — it is
still the best available lower bound on the notion, and `results/phase1_xl.json`
remains its record.

### [correctness] F113 — the `additive_strong` margin is quoted by its endpoints, and its direction is the favourable one — OPEN (upgrade)

**Where:** `families/graphs/star/README.md`, headline table, row
"additive_strong label claim": *"mixed sector, `b* = (hub 1, leaf weight n-2)`,
tie count 1, runner-up ratio `0.34..0.51`"*.

**Finding.** `0.34..0.51` is the min and max over the whole `(n, q, eps)` grid.
Read as written it says the runner-up is somewhere between a third and a half of
the leader, and it is silent on the only question that matters at `n = 1024`:
which way it is moving. Read out of `results/additive_strong.json:B_label`, it is
moving the **right** way, monotonically, over nine sizes:

| `n` | 6 | 8 | 10 | 12 | 16 | 20 | 24 | 32 | 40 |
|---|---|---|---|---|---|---|---|---|---|
| `q=2, eps=1e-1` | `.505` | `.486` | `.471` | `.458` | `.447` | `.438` | `.434` | `.428` | `.425` |
| `q=2, eps=1e-2` | `.493` | `.445` | `.426` | `.405` | `.389` | `.380` | `.375` | `.369` | `.365` |
| `q=2, eps=1e-3` | `.483` | `.429` | `.401` | `.381` | `.363` | `.354` | `.349` | `.342` | `.339` |

Monotone down and flattening toward `~0.42 / 0.36 / 0.34` — the leader is pulling
away and the ratio is converging to a constant well below 1, at all three `eps`.
`B_exceptions` is empty. **This is the only dominant-label claim in the repo with
a nine-size margin trend, and it is the one claim that genuinely extrapolates.**
Quoting the interval throws that away and makes it look like the same kind of
statement as `graphs/complete`'s `h = 0` claim, whose margin **decays like
`1/n`** (`0.199 -> 0.023` nats over `n = 32..192`).

**Suggested fix.** Replace the README cell's `0.34..0.51` with the direction and
the limit: *"runner-up ratio falls monotonically `0.51 -> 0.42` (`eps=1e-1`) and
`0.49 -> 0.37` (`eps=1e-2`) over `n = 6..40`, `q = 2`, flattening — the margin
GROWS with `n`; `q = 3, 4` behave the same, no exceptions."* Same for the
`theory.tex` row if it carries the interval. The interval is not wrong; it is the
wrong summary statistic for a claim that is used past its measured range.
