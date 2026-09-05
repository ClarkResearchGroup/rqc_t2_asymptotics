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
and `families/perfect_matching/docs/theory_working_notes/theory_working_notes.tex`
§`sec:pmcluster`, which cites this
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

---

# SP-C1, 2026-09-02 — the reach of the LABEL SEARCH, which is the only wall this family has left

*Sammy Speedster (speed auditor). Conditions: `/opt/miniconda3/envs/rqc-t2/bin/python`
3.14.7, numpy 2.5.2, Apple M2, 8 cores, 24 GiB physical, ~7.3 GiB available.
**Load average 2.2–8.7 across the pass, typically 3–6; nothing here was taken
at load 200.** Other agents were live on the box for the second half, so the
wall times at `n >= 192` are over-reads by perhaps 10%; the survivor sets, the
margins and the peak RSS are not load-sensitive and are what the argument rests
on. Longest single run 224 s (`n = 384`), deliberately, to bracket the cap.*

## The one-line finding

**Nothing in this family is stopped by time, memory or dynamic range at the
sizes anyone wants. Every notion here except `anticoncentration` is a max over
`n+1` query weights, and the reach of a notion is the reach of that SEARCH —
which was `n = 64` (additive, `additive.stage_argmax`) and `n = 48` at ONE
depth (relative, `relative_strong.stage_which_diagonal`). A `T`-independent
exclusion certificate moves it to `n = 256` in one script and `n = 384` in
three, and it covers every depth in `[3n, 1.3 n^2]` instead of one.**

New file `families/graphs/complete/reach.py`, `reference/reach.json`,
`tests/test_complete_reach.py` (17 tests, 1.4 s).

## [speed] F-C1.1 — the two walls, named, and only the second one binds

| route | reach demonstrated | binds on | measured |
|---|---|---|---|
| `additive.mixed_curve` (one row, mixed) | `n = 8192` in 46 s | **time** (`n = 16384` is 177 s) | coordinator, this date |
| `weight_chain_curve` (one row, `h = 0`) | `n = 2470` | **dynamic range on the ANSWER** | `ensemble.routes()` |
| `weight_chain_spectrum` | `n = 12000` | memory (`n^2`) | `ensemble.routes()` |
| all-`h` sweep, additive (`tvd_rows`, `tmax = 16n/34n`) | `n = 192`, **130 s both sectors** | **time**, `O(n^4)` | 3.9 / 12 / 32 / 130 s at `n = 64/96/128/192` |
| all-`h` sweep, relative, to the mixed band `T ~ 1.3 n^2` | `n ~ 140` in one script | **time**, `O(n^5)` | 1.4 s at `n = 48`, 4.1 s at `n = 64` |
| **the certificate (this pass)** | **`n = 256` in 52 s (mixed) / 83 s (same)** | **time**, `O(n^4)` with a 10x smaller constant | below |

Peak RSS never exceeded **0.15 GiB** anywhere in this pass, against the 8 GiB
ceiling. Memory is not a wall on this family and should stop being listed as
one. Dynamic range is not a wall on the certificate either: it reads
`log g = log w[home] - log Pi[home]` and never forms the ratio, so `Pi[home]`
underflowing at `n ~ 538` costs it nothing (SP3's rule that a dynamic-range
wall belongs to the *(route, readout)* pair, applied before it bit).

## [speed] F-C1.2 — the construction, and it is the same shape as PM's block chain

`g_h(T) = K^T(b,b)/pi_b(b) - 1` is a sum of NON-NEGATIVE terms because
`edge_averaged` makes the layer PSD (half A's own hypothesis, re-measured here
over **every** `h` at `n <= 32`, `q = 2,3`, both sectors: min eigenvalue
`+9.8e-2` at `q=2`, `+2.0e-1` at `q=3`, never near zero). Three consequences:

1. `g_h(T) <= lam_1^(T-Tp) g_h(Tp)` for every `T >= Tp` — **exact, not a fit**;
2. half A makes `eps_r(h,T) = g_h(T)`, so the relative notions *are* this
   quantity;
3. `eps_a(h,T) <= sqrt(g_h(2T)) <= lam_1^T sqrt(g_h(Tp) lam_1^(-Tp))`
   (Cauchy–Schwarz + reversibility).

So with `alpha_h = g_h(Tp) lam_1^(-Tp)` from a sweep to a SHALLOW `Tp`, and
`beta = min_T eps(h*,T) lam_1^(-T)` from the `O(n)`-state candidate row, the
whole depth axis collapses to one comparison of two numbers. **The expensive
sweep runs to `Tp ~ 3n` and licenses a claim over `Tdeep ~ 1.3 n^2`; that ratio
is the speedup and it grows like `n`.**

`lam_1` enters as an **upper** bound and is taken from the `h = floor(n/2)`
chain, which by the branching rule carries every distinct eigenvalue of the
`2^n` kernel (`spectral.py`, gated at `n = 6,8`). **So nothing here rests on
the unexplained `lam_1(mixed) = lam_1(same,even)` coincidence** — and as a
free by-product that coincidence is now measured at `n = 48..256` (`4.4e-16`,
`2.0e-15`), where `README.md` item 3(b) has it at `n <= 20`.

**What it gives up, stated because a speedup without a cost is uncharacterised:**

- **the additive side loses the `sqrt`.** Cauchy–Schwarz halves the nats, so
  the additive certificate is a **2.0x–3.8x pruning, not an identification**
  (63 of 129 rows survive at `n = 128` mixed). Those survivors still need the
  exhaustive sweep. The relative side loses nothing — survivor set `= {h*}`
  exactly, at every size and every `q` measured.
- **it certifies an interval `[Tp, Tdeep]` and says nothing below `Tp`.** `Tp`
  is small, so the exhaustive sweep covers `T < Tp` cheaply; but the claim must
  be quoted with its window.
- **`Tp` is measured, not derived:** `3n` (mixed) suffices to `n = 384`; the
  same-sign sector needs `6n` to `n = 128` and `8n` at `n = 192`. A `Tp` too
  small costs survivors, never correctness — `test_it_declines_when_Tp_is_too_shallow`.

## [speed] F-C1.3 — the certificate shown FIRING, in the commit that adds it

House rule. `stage_negative_controls`, and the first one is not synthetic:

- **the family's own `n = 4, 6` same-sign exception.** The same-sign argmax
  there is `h = n`, not `h = 0` (`reference/additive.json`). Fed `h* = 0` and
  not told, the certificate **refuses** to reduce to `{0}` — survivors
  `{0,2,4}` at `n=4`, `{0,6}` at `n=6` — and the true argmax is inside the
  survivor set both times. It collapses to `{0}` from `n = 8`.
- **`h*` deliberately wrong** (`n-2` for `n-1`, mixed): survivors `{n-2, n-1}`,
  never `{n-2}` alone, true argmax always kept.

And gated against the exhaustive sweep at **every depth** in `[Tp, Tdeep]`
(not one depth, not the cheapest size): `n = 32,48,64`, both sectors,
`0 of 257 / 1236 / 385 / 2852 / 513 / 5133` depths disagree.

## [speed] F-C1.4 — THE NUMERICAL FINDING: same-sign `h=0` dominance has an `O(1/n)` margin

The exclusion margin — how many nats of slack every excluded row has — is

| `n` | 32 | 48 | 64 | 96 | 128 | 192 |
|---|---|---|---|---|---|---|
| same-sign | 0.199 | 0.123 | 0.089 | 0.056 | **0.040** | **0.023** |
| mixed | 3.549 | 3.208 | 2.938 | 2.541 | 2.254 | 1.848 |

The same-sign column is `~6/n` and the exhaustive sweep's own smallest margin
runs the same way (`0.201 / 0.125 / 0.091` nats at `n = 32/48/64`). **So
same-sign `h = 0` dominance is a thin fact, not a robust one**, and its
extrapolation past the measured range is not free: at `n = 1024` the predicted
margin is `~0.006` nats. It is still eight decades above the propagation floor,
so this is a statement about the *object*, not about the arithmetic — but the
upstream repository's `ideas/complete_max_over_labels_proofs.md` tried to prove
`h = 0` dominance and failed, and this is why it is hard. **The honest record
is a measured range with the proof gap named. Do not let it firm up.**

The mixed column decays much more slowly (`~1/log n`-ish over this range) and
that sector's `h = n-1` dominance is a far more robust fact.

## [speed] F-C1.5 — `additive.stage_strong_max` takes its cross-sector max against a LOWER BOUND, and one recorded field is wrong — APPLIED

**Applied 2026-09-02 (Iggy Implementer).** `stage_strong_max` now computes
the same-sign side as a genuine max over all `n+1` weights (`tvd_rows`) and
routes both the same-sign row-max and the cross-sector max through
`shared.notions.additive_error` with `A1_LICENSED` (declared in
`ensemble.py`) passed explicitly. Grid extended to `n = 64, 80` per the task
instruction. Corrected `mixed_wins_from_T`: `1/1/1/2/8/6` at
`n = 16/24/32/48/64/80` — matches this finding's own table exactly.
`ratio_at_1e_3` and every other quoted-depth field is unchanged: blast
radius is `mixed_wins_from_T` only. See `working_notes.md`, this date, for
the full table and the run cost.

This is `perfect_matching`'s F55 shape, in a milder form, and the file that
would fix it is `families/perfect_matching/crosssector.py`.

`stage_strong_max` compares `mixed_curve(n,q)` (a genuine max, the mixed
argmax row) against the same-sign sector computed **at `h = 0` only**:

```python
W = chains.orbit_transition_sparse(n, 0, q, 'same')      # <- h = 0, hard-coded
...
es.append(float(np.abs(w).sum()))
ratio = em/es
cross = int(np.flatnonzero(ratio > 1)[0] + 1) ...
```

`h = 0` *is* the same-sign additive argmax — but only from `T = 25/44/64/109`
at `n = 16/24/32/48` (`reference/additive.json:argmax`'s own `settles_at_T`),
and `stage_strong_max` reads from `T = 1`. Measured, `q = 2`:

| `n` | `max_h / h=0` in the same-sign sector | at | true argmax there | recorded `mixed_wins_from_T` | true |
|---|---|---|---|---|---|
| 16 | **1.4347** | `T = 5` | `h = 16` | 1 | 1 |
| 24 | 1.3895 | `T = 14` | `h = 24` | 1 | 1 |
| 32 | 1.2924 | `T = 25` | `h = 32` | 1 | 1 |
| 48 | 1.2092 | `T = 32` | `h = 48` | **1** | **2** |

**`reference/additive.json:strong_max[n=48].mixed_wins_from_T = 1` is wrong;
the value is 2.** At `n = 48, T = 1` the same-sign sector actually wins the
additive max, and the record says it does not. **Blast radius: that field
only.** The `eps_a` values are untouched — mixed dominates by `105x`–`563x` at
every depth where a number is read (`ratio_at_1e_3`), so no published quantity
moves.

**Suggested fix.** `stage_strong_max` already imports `tvd_rows`, which is the
all-`h` unpadded route in the same file. Two lines: replace the `h = 0`
propagation with `tvd_rows(n, q, 'same', len(Tm)).max(axis=0)`, and record
`same_argmax_h` beside `mixed_wins_from_T` so the field says which row it beat.
Cost at `n = 48` is 0.6 s. Then rename: **the field is `mixed_wins_from_T` and
what it was computing is `mixed_beats_the_h0_row_from_T`** — a check named for
a stronger property than it tests, this project's most common shape.

## [speed] F-C1.6 — `relative_strong.stage_which_diagonal` answers at a depth eight times shallower than the one the number is read at

The routine picks `Tstar` = where the **same-sign** `h = 0` row crosses `1e-2`
(`T = 331` at `n = 48`). Its docstring justifies the common depth well — reading
each sector at its own crossing compares two different experiments — and that
argument is right for the *sector* comparison. But the same depth is then the
only one at which the **mixed argmax** is verified unpadded, and at `T = 331`
the mixed sector's `eps_r` is `e^54.5 = 4.6e23`. The depth where mixed crosses
`1e-2` is `T ~ 1.16 n^2 = 2654`. **So the mixed relative argmax was checked at
`T = 331` and used at `T = 2654`** — my own standing question, *ask what a
check's answer varies with*, and this one takes a depth argument it is only
ever given one value of.

The answer does not change (exhaustive, `n = 48`: `h = n-1` at all 2852 depths
in `[96, 2995]`; `n = 64`: all 5133 depths in `[128, 5324]`), and the
certificate now covers the whole window by construction. **Suggested fix:**
have `stage_which_diagonal` record `verified_depth_window = [Tp, Tdeep]` from
`reach.certificate` rather than a scalar `T`.

## [speed] F-C1.7 — `phase1.sweep_n`'s mixed-sector rows are read past their own padding window at every `n >= 6`

`sweep_n` pads a row that stopped at `eps_r < 1e-5` with its last value and
exposes `argmax_valid_to_T`. In the **mixed** sector every recorded reading
depth is past it:

| `n` | 8 | 16 | 32 | 64 |
|---|---|---|---|---|
| `argmax_valid_to_T` | 107 | 223 | 471 | 972 |
| `depth_to_0.1_relative` | 75 | 280 | 1128 | **4582** |
| `depth_to_0.001_relative` | 112 | 342 | 1251 | **4828** |

`_argmax_at` already prints `INVALID` there, so nothing is silently wrong, and
the *values* are safe for a different reason worth writing down: the padded rows
are frozen **below `1e-5`** while the live row is at `1e-1`, so they cannot
overtake and the max is exact. **That is a measurement, not an argument the
file makes** — I checked it against the unpadded sweep. Suggested fix: one
sentence in `sweep_n`'s docstring saying the VALUE survives padding when the
frozen rows are `>= 4` decades below the live one, and an assertion that
records the gap.

## [speed] F-C1.8 — what I could not do, and the follow-up that is worth more than anything above

- **I did not build the block route.** `spectral.py` already states the
  structure PM's `block_chain.py` exploits: `spec(K|W_b) = U_{j<=min(h,n-h)}
  spec(B_j)`, each value once, blocks independent of `h`. With the symmetry-
  adapted (Hahn) coefficients, `g_h(T)` becomes `sum_j sum_m lam^T c` in closed
  form — **every `h` and every `T` from ONE eigendecomposition, no propagation
  and no floor**, which is how PM got all-`h` `relative_strong` at `n = 128` in
  0.4 s against a 17 GiB memo. That is the lever that would take this family's
  label search to `n ~ 1000`. **Carry PM's warning with it:** the same expansion
  is catastrophic for the `l1`/additive readout (`2 max_b TVD = 4865` where the
  truth is `2.0`, at `n = 64`), because `1/sqrt(pi(b)) ~ 1e38` multiplies `O(1)`
  row entries. Build it for the diagonal readout only, and gate it at `n = 64`
  against a recorded row, not at `n = 12`.
- **`q` coverage.** The certificate is run at `q = 2,3,4,5` to `n = 96` and at
  `q = 2` only above that. `reach.py`'s `stage_reach` takes a `qs` argument;
  nobody has spent the 5 minutes.
- **`relative_weak` on the `h = 0` route.** With F-C1.4 the same-sign `h = 0`
  dominance is certified to `n = 256`, which licenses `relative_weak` riding
  the `n+1`-state weight chain to wherever *that* route goes (`n = 2470`,
  dynamic range). **The value is then computable 10x past where it is
  identified**, and the honest cell is `[2470 computed, 256 identified]` — the
  same two-number shape `perfect_matching`'s `identified_to` uses.
- **I did not re-time anything under real contention.** Load was 2–9 throughout.

## [speed] F-C1.9 — THE CROSS-SECTOR AUDIT, done against `perfect_matching/crosssector.py` as the template — items 1, 3, 4 APPLIED; item 2 not touched (already genuine); item 5 informational, no action needed

**Applied 2026-09-02 (Iggy Implementer).** (1) `A1_LICENSED = True` declared
once in `ensemble.py`, with the `lem:palindrome(3)` citation; `additive.py`
imports it and now calls `shared.notions.additive_error` (previously nothing
in this family called it or `relative_error`, at all). (3) same as F-C1.5
above. (4) `additive_strong.py` and `rank_ablation.py` each now carry a
`cross_sector` field citing the corrected table and noting their own depths
are past the handover `T`. (2) `relative_strong.py`'s `stage_which_diagonal`
was deliberately NOT routed through `shared.notions.relative_error`: it
works in LOG space (`max_log_ratio`) specifically to avoid overflow at the
depths this family reaches, and forcing it through the shared linear-scale
interface would be a second approximation (exponentiating a log-ratio),
not a declaration — out of scope for this task. `ensemble.A1_LICENSED` is
available for that file when someone does that properly. See
`working_notes.md`, this date.

*Asked for directly. Verdict in one line: **`relative_strong`'s cross-sector
step is genuine here and `additive_strong`'s is not**, and neither of them has
ever answered `shared/notions.py`'s A1 question. Not PM's F55 in full — this
family does take a max somewhere — but the same shape in the additive half.*

**1. A1 is undeclared, and it is a THEOREM here.** `shared/notions.py::_sectors_for`
refuses to collapse the sixteen orientation words onto two sectors unless
`sector_collapse_licensed` is passed explicitly, because A1 is measured FALSE at
even brickwork depth. **Nothing in `families/graphs/complete/` ever passes it,
because nothing in this family calls `additive_error` or `relative_error` at
all.** The answer is available and is not a measurement:
`theory/convergence_reductions.tex` `lem:palindrome` part (3) gives A1 from
(P_L) — the layer word being a palindrome in distribution — plus per-layer
transposition invariance. This family's layers are **i.i.d. across depth** and
each is one independent Haar gate, so (P_L) holds at **every** depth with no
parity restriction, exactly as for `perfect_matching` and unlike brickwork,
whose alternating offsets break (P_L). **Suggested fix: one sentence in
`ensemble.py` and one field in each strong-notion JSON, `a1 = 'theorem,
lem:palindrome(3), i.i.d. layers, every depth'`.** Undeclared and true is
better than undeclared and false, but the whole point of the no-default is that
the reader cannot tell which without doing this paragraph.

**2. `relative_strong`: genuine, and it is the good half.**
`relative_strong.stage_which_diagonal` propagates **all `n+1` weights in BOTH
sectors** and takes the max, recording `winning_sector`, `mixed_over_same_nats`
and each sector's own argmax and tie count. Mixed wins by `10.70 / 15.98 /
26.71 / 37.47 / 59.15` nats at `n = 12/16/24/32/48`. That is a supremum, not a
sector. Its limits are the two above: one depth per `n` (F-C1.6) and `q = 2`.

**3. `additive_strong` / `measurable_strong`: not a supremum.** F-C1.5 above.
And with the same-sign side computed correctly (`max` over all `n+1` weights
rather than the `h = 0` row), the recorded field is wrong at more sizes than I
first reported. `q = 2`, `eps_a`, both sectors exhaustive over `h`:

| `n` | 16 | 24 | 32 | 48 | 64 | 80 |
|---|---|---|---|---|---|---|
| `mixed_wins_from_T`, **true** | 1 | 1 | 1 | **2** | **8** | **6** |
| `mixed_wins_from_T`, recorded | 1 | 1 | 1 | 1 | — | — |
| same-sign `max_h / h=0` peak | 1.4347 | 1.3895 | 1.2924 | 1.2092 | 1.2104 | 1.1959 |
| mixed/same at `eps_a = 1e-3` | 105.5 | 223.7 | 337.5 | 562.6 | 787.8 | 1011.4 |

So **the same-sign sector genuinely attains the additive strong max at
`T = 1..7` when `n = 64` and `T = 1..5` when `n = 80`**, and the recorded `1`
says it never does. The whole row above costs **5.1 s at `n = 80`** and 0.1 s
at `n = 16` — `additive.tvd_rows` and `additive.mixed_curve`, both already in
that file. It is the cheapest correctness fix on this list and it extends the
recorded grid to `n = 80` at the same time.

**4. Two files put a strong notion's name on a mixed-sector series.**
`additive_strong.py` writes `notion='additive_strong', sector='mixed'` and
`rank_ablation.py` writes `sector='mixed', notion='additive_strong'`. Both say
`mixed` **in a field**, which is the standard `crosssector.py` sets and is
better than PM's pre-`crosssector` state — but neither cites where the
cross-sector step was taken, and per the table above the honest citation would
have to carry a depth condition (`T >= 8` at `n = 64`). **Suggested fix:** a
`cross_sector` field on each record, `'mixed wins from T=8 (additive.stage_strong_max,
q=2, n<=80)'`, in the shape `crosssector.py` uses — including its
`'mixed only'` value where no same-sign value exists.

**5. `readouts.stage_definition_gate` is a gate on the FUNCTIONAL, not on the
max.** It checks that this family's `eps_a`/`eps_r` per ROW equal
`shared.notions.row_functionals`' at `n = 6, 8`, both sectors — a good gate,
and the reason the units in §3 above can be compared at all. It is not, and
does not claim to be, a gate on the max over rows or the max over sectors. Do
not read it as covering the strong notions.

---

# Review C27 — 2026-09-02, Adam Auditor (the conditionality registry)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: build a per-family, per-notion registry of what each published
number rests on. The registry is `CONDITIONALITY.md` at the repo root. Two
findings on this family, both about the MARGIN rather than the claim, and both
measured today by calling `reach.py`'s own internals read-only — no code
changed, nothing regenerated.*

### [correctness] F110 — the mixed exclusion margin obeys `exp(margin) = 1219.5/n`, so F-C1.4's "`~1/log n`-ish ... far more robust" is the wrong functional form and the wrong conclusion — OPEN

**Where:** `families/graphs/complete/auditor_suggestions.md` F-C1.4 (the mixed
row of its table and the sentence after it); `families/graphs/complete/working_notes.md`
(the "standing limit" paragraph, which carries only the same-sign half);
`reach.py:255` (`alpha_runner_up`, which does not record which row attains it).

**Finding.** F-C1.4 tabulates the mixed `h = n-1` exclusion margin
(`3.549 -> 1.848` nats over `n = 32..192`) and says it "decays much more slowly
(`~1/log n`-ish over this range)" and that mixed dominance "is a far more robust
fact". The magnitude claim is right; the **form** is wrong, and with the right
form the conclusion needs a range attached.

Fitted on the seven `q = 2` mixed rows of `reference/reach.json`:

| model | rms residual (nats) |
|---|---|
| `a + b ln n` | **`0.018`** |
| `a + b n^{-1/4}` | `0.056` |
| `a + b/sqrt n` | `0.094` |
| `a + b/ln n` | `0.089` |
| `a + b/n` | `0.162` |

and the winning form is not a fit at all, it is a law:

```
exp(margin) * n  =  1114, 1188, 1208, 1215, 1218, 1220, 1219   (n = 32,48,64,80,96,128,192)
```

flat to four digits from `n = 64`. So `margin = ln(1219.5/n)`: the excluded row's
ratio decays like **`1/n`**, and the certificate's own law predicts it stops
closing at **`n ~ 1220`**.

**Two things this changes.**
1. The same-sign margin is `1 + 6.7/n` in ratio terms and the mixed one is
   `1219/n`. **They are the same decay class**; the mixed margin is not
   qualitatively safer, it has `~1200x` more headroom and the same exponent.
   "Far more robust" is true of the headroom and false of the trend, and a
   reader carrying it forward to `n = 4096` gets the wrong answer.
2. `1220` is inside the range this family talks about computing at
   (`weight_chain_curve` reaches `n = 2470`), so the number is not academic.

**Measured, additionally, and it is what makes the same-sign decay believable
rather than noise:** the same-sign runner-up is `h = n` at every size
(`n = 32, 48, 64, 96, 128`), with `h = n-1` a clear third — i.e. the margin is
the **two-extremal-label near-degeneracy `README.md` item 4 already derives**
(`|v(n)/v(0)| = 1 - 2.68/n`, doubled by the diagonal being a square, giving the
`~5.4/n` the table measures). The mixed runner-up is `h = n-2`, the adjacent
shell, at every size. Neither identity is recorded anywhere.

**Suggested fix, three parts, all small.**
1. `reach.certificate()`: record `runner_up_h=int(hs[argmax])` beside
   `alpha_runner_up`, and `runner_up_top3` if it is free. **A max reported
   without where it was attained is the standing defect in my notes**, and here
   the identity of the row is what converts a decaying number into a mechanism.
2. Replace F-C1.4's mixed sentence with the law and its predicted crossing:
   *"the mixed margin is `ln(1219.5/n)` nats, measured flat to four digits over
   `n = 64..192`; the ratio decays like `1/n` and the certificate's own law puts
   the crossing at `n ~ 1220`."*
3. Add the same-sign fit ambiguity in one line, because three forms fit and they
   disagree: `(9.736 - 0.975 ln n)/n` (rms `7e-4`) is negative past `n ~ 2.2e4`;
   `-0.0142 + 6.73/n` (rms `2.2e-3`) crosses at `n ~ 474`; `12.28 n^{-1.186}`
   never crosses. **Do not pick one.** Say the data cannot separate them, which
   is what `brickwork/open_boundary` does with its own two ansätze and is the
   right precedent.

### [correctness] F111 — F-C1.8's `[2470 computed, 256 identified]` proposal is right in shape and must not ship as one number — OPEN (documentation)

**Where:** `auditor_suggestions.md` F-C1.8, third bullet.

**Finding.** F-C1.8 proposes publishing `relative_weak` on the `h = 0` weight
chain to `n = 2470` "which licenses `relative_weak` riding the `n+1`-state weight
chain to wherever *that* route goes". The two-number shape it proposes is
correct. What is missing is that the licence is a **decaying** margin
extrapolated `10x` in `n`, and by F110 the three forms that fit disagree about
whether it survives to `2470` at all (one of them crosses zero at `n ~ 474`,
which is *inside* the proposed range).

**Suggested fix.** Keep the proposal; attach the condition. When the cell is
written, it should read `[2470 computed, 256 identified]` **and** carry the
registry anchor `CONDITIONALITY.md#graphscomplete--relative_weak` so the reader
meets the decay with the number. Do not publish a bare `2470` in any artefact,
including a figure axis.

**What I could not do:** settle which margin law is right. `reach.py` is `37.9 s`
at `n = 192` and scales `~n^4`, so `n = 384` is `~10 min` and out of the cap.
The block route already proposed in F-C1.8 (`spec(K|W_b) = U_j spec(B_j)`,
diagonal readout only) is what would settle it, and settling it is now worth
more than the `n` it buys: it decides whether a published cell is licensed.
