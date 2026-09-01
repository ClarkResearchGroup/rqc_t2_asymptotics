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

---

# Review C23 — 2026-09-01, Adam Auditor (the multiplet-cut audit)

*Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Kernels built from `shared.kernels.apply_layer` only; no family spectral module
imported, so nothing below inherits `spectrum.py`'s closed form. I changed no
code. Reading `226d7b1` as the current state.*

**The fix landed here is correct and I could not break it.** `close_multiplet`,
`cut_diagnostics` and `assert_cut_closed` do what they say, the guard fires on
`r = 2` at every `n` in the record, and the `r = 1` / `r = 3` values are
reproducible bit-for-bit from an independent build. The four findings below are
about the *tolerance's ownership*, the *status of the negative-control numbers*,
and two places outside this family that quote them.

### [correctness] F69 — `DEGEN_TOL` and `close_multiplet` exist in two copies, the copy in `spectrum.py` has zero consumers, and it names a consumer that does not exist — OPEN

**Where:** `families/graphs/cycle/spectrum.py:109–156` and
`families/graphs/cycle/relative_strong.py:426–474`.

**Finding.** The commit message for `226d7b1` says *"Degeneracy tolerance now
lives in `spectrum.py` with what it is measured against, so its two consumers
cannot drift apart."* The code does not do that:

- `relative_strong.py` **imports `spectrum`** (line 81) and then defines its own
  `DEGEN_TOL = 1e-10` and its own `close_multiplet`, and calls the local one
  (`close_multiplet(ww, 2)`, line 604);
- `grep -rn 'spectrum.close_multiplet\|spectrum.DEGEN_TOL'` over
  `families/ shared/ tests/` returns **nothing**. The `spectrum.py` copy has no
  consumer at all;
- its docstring names two consumers. One is the other file's private copy. The
  other, `stage_top_multiplicity`, **does not exist in `spectrum.py`** — the
  file's defs are `tol, close_multiplet, levels, boundary_condition,
  block_spectrum_closed_form, lambda_1, lambda_2, g_out_1, dense_kernel,
  block_spectrum_dense, stage_spectrum, stage_teeth, stage_gout, run`.

**The two copies have already drifted, in the half that matters.** Both carry
`1e-10`, so nothing numeric differs yet — but the *calibration* differs:

| | noise side | genuine side |
|---|---|---|
| `spectrum.py` | `<= 8.9e-16`, mixed, `n=6..12`, `q=2,3` | `3.6e-3` — **same-sign dominant block, `n=16`, `q=5`**, closing like `n^-2` in block / `n^-3` across |
| `relative_strong.py` | `<= 8.9e-16`, same range | `4.4e-3` — **`n=12`, `q=2`, mixed, top four**, closing like `n^-3` |

Two different measurements of "the smallest genuine gap", on two different
sectors at two different `(n, q)`, under one constant name. A reader who
re-derives the headroom gets a different answer depending on which file they
opened. That is the collision the label was supposed to force, arriving because
the constant has two homes.

**Suggested fix.** Delete the copy in `relative_strong.py` and use
`spectrum.DEGEN_TOL` / `spectrum.close_multiplet` (the import is already
there), keeping the *union* of the two calibrations in the surviving docstring
— both rows above, each with its own sector and `(n, q)`, because they are
measurements of different things and neither subsumes the other. Then fix the
consumer list: name the real call sites (`relative_strong.close_multiplet`'s
caller at line 604 and `cut_diagnostics`/`assert_cut_closed`), or delete the
sentence. **A named consumer that does not exist is worse than no list**, since
the next reader uses it to decide the constant is being watched.

### [correctness] F70 — the recorded `r = 2` negative-control values are eigensolver-basis artefacts; the trace side is invariant and the point side is not, and only one of them should be quoted as a number — OPEN

**Where:** `families/graphs/cycle/reference/relative_strong.json`,
`amplitude_projector[*].cuts[1]` (`orbit_mass_ratio`, `identity_residual`,
`orbit_spread` on the illegal `r = 2` cut) and `cut_teeth`; and the docstring of
`stage_cut_teeth`, which says the guard is *"only worth anything if it FIRES on
the case that bit two families"* and then records the damage as fixed numbers.

**Finding.** Inside a degenerate eigenspace the individual `u_j` are defined
only up to a rotation, so a quantity read off a *partial* cut is basis
dependent. Measured directly: same matrix, relabelled by a random permutation
of the live labels (an exact similarity), then mapped back — `n = 10`, `q = 2`,
mixed:

| | `r = 1` (legal) | `r = 2` (illegal) | `r = 3` (legal) |
|---|---|---|---|
| point `|O| pi_b(b) A_C(b*)`, four bases | `0.160436` x4 | **`0.221014 / 0.250125 / 0.416919 / 0.233600`** | `0.420033` x4 |
| trace `tr(1_O Pi_C 1_O)`, four bases | `0.160436` x4 | `0.290234` x4 | `0.420033` x4 |

So the stored `orbit_mass_ratio = 0.22101` for `r = 2` is one draw from a range
spanning a factor **1.89**, and `identity_residual = 0.2385` moves with it
(`0.304` at the seed-2 basis). `orbit_spread` moves too.

**And the asymmetry has a reason worth recording, because it is the mechanism
and not an accident.** The trace side is `sum_{j in C} ||1_O u_j||^2_pi`; when
the multiplet is a single `G`-irrep and `O` is a `G`-orbit, Schur's lemma makes
`sum_{a in O} pi(a) e_a e_a^T` a multiple of the identity on that irrep, so
every orthonormal basis vector of the multiplet contributes the *same* amount
and the partial sum is basis-independent. The point side reads **one label** and
has no such protection. Numerically, on the star at `n = 10` the trace
increments by `0.4960` and then `0.4959` per extra mode inside the 8-fold —
equal to five digits, which is the Schur statement showing itself.

**The guard is not weakened by this and I checked that specifically.** Scanning
the whole one-parameter family of bases of the doublet (`u = cos t A + sin t B`,
2001 points), `orbit_spread >= 0.809` and `identity_residual >= 0.121` at every
basis, against tolerances `1e-8`. So all three clauses fire for every basis
here; what is not reproducible is the *size* they report.

**Suggested fix.** Two lines, no recomputation:

1. In `cut_diagnostics`, add `basis_dependent=True` to the returned dict when
   `not cut_is_closed`, and say in the docstring which of the three outputs
   survive a change of basis: `gap_at_cut` (spectral, invariant),
   `orbit_mass_trace` (invariant by Schur, when the multiplet is one irrep and
   `O` is one orbit — state the hypothesis), and `orbit_mass_ratio`,
   `identity_residual`, `orbit_spread` (**not** invariant).
2. In `stage_cut_teeth`'s record and in `theory.tex` wherever the `r = 2`
   damage is quoted, quote the *range over bases* or quote only that the guard
   fired. A single number for a basis-dependent quantity is this project's
   signature failure — a plausible number that has not been checked — arriving
   inside the artefact built to document that failure.

### [correctness] F71 — `theory/convergence_reductions.tex` `rem:orbitcutinside` pairs this family's `r = 2` TRACE with its `r = 3` POINT, and the record in this folder has the correct pair — OPEN

**Where:** `theory/convergence_reductions.tex:2638–2650` (`rem:orbitcutinside`,
tagged `[VERIFIED]`), which reads *"`graphs/cycle` at `r=2` gives `0.2902`
against `0.4200`"*; and `theory/README.md`, which repeats the star half of the
same sentence.

**Finding.** The remark's sentence form is "`tr(1_O Pi_C 1_O) = X` against
`|O| pi_b(b) A_C(b) = Y`" — the two sides of `lem:orbitamp` at one rank. At
`r = 2` this family's own `reference/relative_strong.json` records
`orbit_mass_trace = 0.2902344971` and `orbit_mass_ratio = 0.2210143940`.
`0.4200` is the **`r = 3`** value, of both sides, and it is in the same file two
entries down. Reproduced independently here: `r=2` gives `(point 0.221014,
trace 0.290234)`, `r=3` gives `(0.420033, 0.420033)`.

So the remark states the breakage as a `0.2902` vs `0.4200` discrepancy
(ratio `1.45`) when the measured one is `0.2902` vs `0.2210` (ratio `1.31`),
and the number it quotes as the *broken* side is the value from a *legal* cut.
The `r = 3` half of the sentence ("restores to equality to the last bit ...
`r=3`") is correct.

**Suggested fix.** Replace the cycle clause with the pair from this family's
record — *"`graphs/cycle` at `r=2` gives `tr = 0.2902` against
`|O| pi_b(b) A_C(b) = 0.2210`"* — and add the sentence F70 earns: *"the point
side of a broken cut is basis dependent (`0.221`–`0.417` over four relabellings
of the same matrix); the trace side is not. Quote the discrepancy, not the
value."* The star half of the same remark is a separate and larger finding —
see `families/graphs/star/auditor_suggestions.md` F72.

### [correctness] F72 — `stage_mixed_selection_rule` records per-mode `c_i(b*)` for the two members of the doublet; the split between them is not a number — OPEN

**Where:** `families/graphs/cycle/additive.py:948–1000`, the docstring line
*"`c_i(b*)` for the doublet is `2.8e2 + 8.2e2` against the survivor's `7.1e2` at
`n = 8`"*, and the recorded field `modes[i]['c_i_at_b']` for the modes with
`degeneracy > 1`.

**Finding.** `c_i_at_b = U[b, i]**2` for `i` inside the doublet is a property of
the solver's basis, by the same mechanism as F70 — `2.8e2` and `8.2e2`
individually are not reproducible; only their sum `1.1e3` is. The docstring
quotes the split.

**The conclusion is safe and I checked why, so this is a labelling fix and not a
retraction.** `l1_coefficient = u(b) * E_pi[sign(u_1) u]` is a product of two
*linear* functionals of `u`. The record shows `c_i(b*) != 0` for both members,
so `u(b) != 0` on both, hence `E_pi[sign(u_1) u] = 0` on a basis of the doublet
and therefore — by linearity — on the whole two-dimensional subspace. The
selection rule is a statement about the subspace and is basis-independent. The
`assert md['annihilated'] == (md['degeneracy'] > 1)` at line 995 is likewise
sound.

**Suggested fix.** Report the doublet's `c_i(b*)` as one summed entry with its
multiplicity (`c_cluster_at_b`, `degeneracy=2`) rather than two, per
`PATTERN.md` 0.6 item 7 ("an index is not a place to put a multiplicity"), and
change the docstring's `2.8e2 + 8.2e2` to the sum. Keep the linearity sentence
above — it is the reason the rule survives the relabelling, and without it a
reader who learns F70 will suspect the rule too.

*(Minor, same file: the degeneracy test at line 985 is a bare literal
`np.abs(w - w[i]) < 1e-10`. That is a third copy of this family's degeneracy
tolerance, uncalibrated at the point of use. Point it at `spectrum.DEGEN_TOL`
when F69 is applied.)*

### [correctness] F73 — should `close_multiplet` move to `shared/`? Yes for the function, no for the constant — and here is the measured window — OPEN

**Where:** the Manager's question. `shared/kernels.py`, `shared/notions.py`.

**Finding, part 1 — nothing else in the repo makes this check.** I grepped
every rank truncation in `families/` (the full list, with verdicts, is in
`_agents/correctness-auditor/notes.md` C23). Two other cells take cuts that
would need it, and neither has any degeneracy test:
`graphs/complete/relative_strong.cluster_amplitude` (`k = 2`, unconditional) and
`graphs/star/amplitude.route_E` (reads mode 2 alone). Both are **safe**, and I
measured that rather than assumed it — but safe with no guard.

**Finding, part 2 — the tolerance, measured on both sides, grid-wide.** Cycle's
docstring calibrates `1e-10` on this family. Repeating the measurement across
every cell the dense route reaches — `graphs/{star,cycle,path,complete}`,
`perfect_matching`, `brickwork/{open,periodic}`, both sectors, both parity
blocks, `q in {2,3,5}`, `n <= 12`, top 12 levels, 1980 consecutive gaps:

| side | grid-wide | cycle's own docstring |
|---|---|---|
| largest split **inside** a genuine multiplet, `eigh` on the symmetrised gauge | **`8.7e-15`** (`path`, `n=10`, `q=2`, mixed) | `8.9e-16` |
| same, `np.linalg.eig` on the **stochastic** gauge (what `graphs/star`'s amplitude/eigenvector/additive routes use) | **`3.9e-14`** (`path`, `n=12`, `q=2`) and growing in `n` | not measured |
| smallest **genuine** gap in the top 12 | **`5.7e-7`** (`star`, `n=10`, `q=5`, mixed) | `3.6e-3` / `4.4e-3` |
| smallest genuine gap **at the `r = 1` cut itself** | **`4.6e-6`** (`star`, `n=10`, `q=5`, mixed) | — |

So the grid-wide window is `[3.9e-14, 4.6e-6]`, about **eight** decades, not the
fourteen this family sees, and `1e-10` sits inside it with roughly 4 decades of
headroom each way at `n <= 12`. **But the ceiling is not bounded below on two
cells.** `graphs/complete`'s and `perfect_matching`'s mixed `lambda_1-lambda_2`
closes like `q^-n`: measured on complete's `2n`-state mixed chain,
`6.6e-9` at `(n=16, q=5)`, `3.3e-13` at `(n=32, q=3)`, at the float64 floor from
`n = 32` (`q>=3`) and `n = 64` (`q=2`); PM's own exact-rational table gives
`2.5e-10` at `n = 48` and `1.0e-14` at `n = 64`. On those two cells a
gap-at-cut guard at any fixed tolerance eventually calls a genuine pair one
eigenspace.

**Suggested fix, and it is three things, not one.**

1. **Promote the function, not the constant.** Move `close_multiplet(w_desc, r,
   tol)` and a `cut_gap(w_desc, r)` to `shared/notions.py` with **`tol` a
   required argument and no default**. A default records a coincidence; a
   required argument records that someone chose (`_agents/correctness-auditor/
   notes.md`, SH5). Keep `DEGEN_TOL` per family, in the family's spectral
   module, with its own two-sided calibration — which is what this family
   already does and is the part to copy.
2. **Ship the calibration as code, not as a docstring.** Add
   `shared.notions.degeneracy_margins(w_desc, tol)` returning
   `(largest_gap_below_tol, smallest_gap_above_tol)` — the two numbers the
   docstring tables above are made of — so a family records its own margins
   from the run that used them instead of from a measurement made once. That
   turns "re-measure both sides before carrying this to another family" from an
   instruction into an output.
3. **Name it for what it checks.** The gap test is **necessary and not
   sufficient** for a legal rank: on `perfect_matching` at `n = 32` the `r = 1`
   cut has a gap of `4e-6` — decades above any tolerance — and is still wrong by
   `+11.5` layers, because the binding condition there is `PATTERN.md` 2.4's
   `s * g_in` / `kappa_C` pair and not degeneracy at all. So call it
   `assert_cut_between_levels` (or keep `close_multiplet` for the rank-finder
   and name the assertion for the gap), and make the docstring say in its first
   line that passing it does **not** mean the rank is right. Naming a necessary
   condition for a sufficient one is this repo's C5 shape and it has cost three
   findings already.

**Do not transplant the number.** `1e-10` is right for this family and for
`graphs/path` and both brickwork cells at the sizes they run; it is not
established for `graphs/star` at `q = 5` (genuine gap `4.6e-6` at `n = 10` and
falling), and it is wrong in principle for the mixed sectors of
`graphs/complete` and `perfect_matching`.

### What I could not check, and why

- **`n > 12` anywhere on the full `2^n` route.** Memory. All multiplicity
  structure above `n = 12` is inferred from the closed form (this family) or
  unchecked (everywhere else).
- **Whether the guard's two consequence clauses can be silenced on a family
  other than this one.** I scanned the whole basis family for the cycle's
  2-dimensional doublet and both stayed decades above tolerance. For the star's
  8-fold multiplet the basis family is 28-dimensional and I did not search it;
  the star's `orbit_spread` at `r = 3` is `1.28` at the solver's basis, which is
  one point, not a bound.
- **The non-symmetric solve's noise floor above `n = 12`.** It grows (`3.0e-15`
  to `3.9e-14` over `n = 6..12` on `graphs/path`) and I did not fit it.
