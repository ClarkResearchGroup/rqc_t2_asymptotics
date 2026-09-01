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
**Where:** `chains.py` module docstring; also `theory_working_notes.tex`, the
Remark "Class masses,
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

---

# Review C20 — 2026-08-30, Adam Auditor

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Dense `2^n` route, same-sign, closed-form reference; readout gated bitwise
(`0.000e+00`) against `shared.notions.anticoncentration` and
`shared.notions.relative_error(..., strong=False)` before use.*

### [correctness] F43 — the Dominant-label proposition carries an `n` range and NO depth range, and is false at every `n` in its range below a measured `T*(n)`; the `n` threshold is also `q=2`-only — OPEN

**Where:** `families/graphs/complete/theory_working_notes.tex`, the
`\begin{proposition}[Dominant label]\emph{[V]}`, and the sentence it licenses:
*"So for `n>=8` the `relative_weak` and `anticoncentration` curves are the same
curve."* Inherited by `theory/all_families.tex` §D as "merge, measured `n>=8`;
`n=6` a stated exception" and by `PATTERN.md:3356`.

**Finding, part 1 — the missing depth range is not vacuous.** The proposition
says the same-sign `arg\max_b` is the all-zeros label *"for every
`n=8,12,16,20,24,32,40,48,64`, tie count 1 throughout"*, with no `T` quantifier
at all, and then concludes the two curves coincide. Measured `T*(n)` = the first
live depth from which the merge holds at every larger live depth
(`q=2`, `T=1..200`, live = `relative_weak > 1e3 * row_functional_floor(n)`):

| `n` | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| `T*` | never | never | never | 16 | **18** | 19 | 21 |

At `n=8, T=10` — well inside the live range — the ratio
`anticoncentration/relative_weak` is `0.4259`, i.e. **anticoncentration is
`2.3x` low**, and the argmax pair is `(255,255)`, the all-ones label, tie count
1. At `n=10, T=20` the ratio is `0.9948`, still not the merge. The proposition
is true for `n>=7` **and `T>=T*(n)`** and false for every `n` in its range below
that. It reads today as an `n`-only statement and is quoted that way downstream.

**Part 2 — the `n=4` and `n=6` exceptions are not depth-transient, and one of
them is misdescribed.** At `n=4` and `n=6` the merge holds at **no** live depth
at all (`0/106` and `0/174`), with the ratio settling to `0.2466` (`n=4`) and
`0.9204` (`n=6`) and the argmax pinned at the all-ones label. The file's
`n=4,6` exception is therefore correct; what it does not say is that at `n=6`
the deficit is a stable `8.0%` at every depth, not a shallow-depth artefact.
`n=5` is not in the file and also never merges (ratio `-> 0.64`).

**Part 3 — `n>=8` is a `q=2` number.** Measured at `q=3`, dense, `T=1..150`:

| `n` | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| `T*`, `q=2` | never | never | never | 16 | 18 |
| `T*`, `q=3` | never | **7** | **8** | **9** | **10** |

So at `q=3` the threshold is `n>=5`, not `n>=8`, and `T*` at `n=8` is `10`
rather than `18`. Both thresholds move by roughly a factor `2` between `q=2`
and `q=3`, in the same direction. Neither is stated with a `q`.

**Why this matters beyond bookkeeping.** `theory/convergence_notions.tex:470`
makes the merge *"a property of a particular family, size and depth,
established only by measuring it there"*, and `PATTERN.md:3356` currently
records the regime as **settled** on the strength of this cell and `cycle`. It
is settled at `q=2`, above a `T*` neither cell tabulated, and it is a different
regime at `q=3`.

**Suggested fix.**

1. Add the `T` quantifier to the proposition: `arg\max_b = \vec 0` for `n>=7`
   and `T >= T*(n)` with the table above, and say `T*` was measured on
   `n=4..10` and is *unmeasured* at the larger `n` in the proposition's own list
   (`n=12..64`) — the argmax there was presumably read at one depth, and F40 in
   `families/graphs/star/auditor_suggestions.md` is the same defect biting on a
   different cell.
2. Add `q` to the verified range and the `q=3` row.
3. Report `pi(argmax)/pi_max` next to the argmax: it is `1.000` when the
   all-zeros label wins (that label *is* `pi_max` in the parity-0 block) and
   `1.5e-4` (`n=8`) / `1.7e-5` (`n=10`) when the all-ones label wins. That one
   number distinguishes the two regimes at a glance and costs nothing —
   `shared.notions.pair_functional` already returns it.

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Two routes: the full `2^n` mixed chain from `shared.kernels.apply_layer`, and
this family's own `chains.orbit_transition(n, n-1, q, 'mixed')` for the
`2n`-state chain `cluster_amplitude` actually runs on. I changed no code.*

### [correctness] F77 — `cluster_amplitude`'s `k = 2` cut is closed everywhere it runs (a negative result, worth recording), and the guard it does not have is one line — OPEN

**Where:** `families/graphs/complete/relative_strong.py:281–315`,
`cluster_amplitude(n, q, k=2)`; `k` is taken unconditionally with no gap test.

**Finding — the cut is legal, measured, over the whole grid the stage runs.**
`lem:orbitamp` needs the cut to fall between two distinct levels. On the
`Stab(b)`-lumped `2n`-state mixed chain:

| `n` | `q=2` gap at the cut (`lambda_2 - lambda_3`) | `q=3` | `q=4` | `q=5` |
|---|---|---|---|---|
| 8 | `3.853e-02` | `2.853e-02` | `1.883e-02` | `1.281e-02` |
| 16 | `2.860e-02` | `1.440e-02` | `8.459e-03` | `5.528e-03` |
| 32 | `1.337e-02` | `6.677e-03` | `3.927e-03` | `2.567e-03` |
| 64 | `6.455e-03` | `3.227e-03` | `1.898e-03` | `1.241e-03` |
| 128 | `3.175e-03` | `1.587e-03` | `9.338e-04` | `6.105e-04` |
| 256 | `1.575e-03` | `7.874e-04` | `4.632e-04` | `3.029e-04` |

Never below `3.0e-4`, decaying like `1/n` and not like `q^-n`. **So this
family's `r = 2` amplitude is not exposed to the multiplet-cut defect that bit
`graphs/cycle` and `graphs/star`, at any `(n, q)` it is published on**, and the
file's own care about the *inner* pair (the `NEVER TWO AMPLITUDES AND A
DIFFERENCE` paragraph, which is correct and is the reason nothing here is
wrong) turns out to have a second justification it does not state: the cut
*below* the pair is wide.

**What it does not have is a check.** `k = 2` is a literal. The stage would
produce a plausible wrong number, silently, on any `(n, q)` where
`lambda_2 - lambda_3` collapsed, and the shape of that failure is recorded in
`theory/convergence_reductions.tex` `rem:orbitcutinside`.

**Suggested fix.** One assertion inside `cluster_amplitude`, next to the
existing `o = np.argsort(val)[::-1]`:

```python
gap = float(val[o[k]] - val[o[k + 1]])
if gap <= DEGEN_TOL:                    # this family's own constant
    raise AssertionError(
        f'n={n} q={q}: the k={k} cut lands inside a degenerate level '
        f'(gap {gap:.3e}); lem:orbitamp does not hold and its breakage is '
        f'silent (rem:orbitcutinside)')
```

with `DEGEN_TOL` calibrated **on this chain** and both sides recorded, per
`graphs/cycle/spectrum.py`'s pattern. The measured margins to quote are: noise
side, `2.4e-15` — the largest split `eigh` puts inside a genuine multiplet on
this family's full `2^n` mixed chain, `n = 6, 8, 10`, `q = 2, 3, 5`; genuine
side, the `3.0e-4` above. That is eleven decades of window at the far corner of
the grid, so `1e-10` would in fact sit inside it — but **it must be written down
as this family's measurement, not inherited**, because the genuine side decays
in `n` and in `q` and the cycle's docstring calibrates against a different
sector on a different chain.

### [correctness] F78 — the mixed `lambda_1 - lambda_2` reaches the float64 floor from `n = 32` at `q >= 3`, five sizes earlier than the recorded `n ~ 56`, and the recorded number is `q = 2` — APPLIED where it is mine

**Where:** `families/graphs/complete/theory.tex` / `additive.py`'s mixed record
and `families/perfect_matching/theory.tex` §`sec:pmcluster`, which cites this
family as *"`[V]` there for `n <= 48`; above `n ~ 56` it reaches the float64
floor"*.

**Finding.** Measured on `chains.orbit_transition(n, n-1, q, 'mixed')`:

| `q` | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| `lambda_1 - lambda_2` at `n = 16` | `7.2e-4` | `5.8e-6` | `1.3e-7` | **`6.6e-9`** |
| at `n = 32` | `3.1e-8` | `3.3e-13` | `3.3e-16` (floor) | `1.4e-15` (floor) |
| at `n = 64` | `3.3e-16` (floor) | `1.1e-16` (floor) | floor | floor |

`n ~ 56` is the `q = 2` figure. At `q = 4` and `q = 5` the splitting is at the
floor by `n = 32`, and at `q = 5, n = 16` it is `6.6e-9` — already below a
`1e-8` degeneracy tolerance and one decade above a `1e-10` one. This is the
`q`-dependence rule from `_agents/correctness-auditor/notes.md` (SH5): a
threshold compared against a quantity exponential in two parameters must be
quoted as a table over both, and a single number will be read as the value
everywhere.

**Nothing recorded is wrong** — `cluster_amplitude` takes `k = 2`, which
*contains* the pair, so the collapse costs it nothing and the file already says
the individual modes are meaningless. The exposure is entirely in the sentence
being carried to another family: `perfect_matching`'s file cites this cell's
`n ~ 56` as the reach of the arithmetic, and at `q >= 3` that reach is `n = 32`.

**Suggested fix.** Give the sentence its `q` column, in both files: *"reaches
the float64 floor at `n ~ 56` (`q = 2`), `n ~ 32` (`q = 3`) and `n <= 32`
(`q = 4, 5`)"*. And add one clause where the reach is used: *"the pair being at
the floor does not affect any published number here, because every amplitude in
this file is the `k = 2` projector diagonal, which contains both modes."*

**Fix as applied (2026-09-01), and it went further than the suggestion.** The
`q` column is now a measured table in `mixed_eigenvector`'s docstring and in
`README.md` item 4b (`56 / 40 / 32 / 32`), and `stage_basis_wall` produces it
rather than a sentence. In `additive.py`'s mixed record the field `splitting`
has been **renamed `splitting_eigh`** and a `splitting_tunnelling` put beside
it: the pair's splitting is now available in closed form
(`2 sqrt(pi_sh) dn[n-1] |u_bulk(n-2)|`, `README.md` item 6), which is
`Theta(n q^-n)` and correct at every `n`, so the floored `eigh` reading is no
longer the only number on the row. Measured beside it: a `1e-13` kernel
perturbation scrambles `eigh`'s splitting completely (`0.0` to `1.7e-7` across
three seeds) while `b` — the quantity that actually carries the splitting into
a deliverable — moves by `4e-12`. **The two `theory.tex` files are not mine**
(this family's is curated by the user, and `perfect_matching`'s belongs to
another cell), so the sentence being carried between them is still theirs to
fix; everything under `families/graphs/complete/*.py` and `README.md` is done.

### What I could not check on this family, and why

- **The full `2^n` chain above `n = 12`.** The multiplicity structure
  (`lambda_1` x1, `lambda_2` x1, `lambda_3` x`(n-1)`) is measured at `n = 8, 10`
  only, so *"`r = 3` is illegal on the full chain"* is a statement at two sizes.
  It does not affect `cluster_amplitude`, which runs on the `2n`-state chain.
- **`chains.py`'s relative support mask.** Out of scope this pass; it is the one
  flagged in SH5's blast-radius note as reaching `n = 256` on the lumped route.
