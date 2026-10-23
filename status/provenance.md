# Where each entry came from

Populated by hand, 2026-08-30. A first attempt to scan the result JSONs
heuristically returned `perfect_matching` as empty and four families as `n=4` —
the first entry rather than the maximum — so this was done by reading.

## data (max n)
- **perfect_matching** — `reference/*.json` carry an explicit `notion` field, so
  these are exact: `spectral_gap_weak` 1024 (q=2,3,5), `anticoncentration` 1024,
  `additive_weak` 1024, `relative_weak` 80, and **`relative_strong`,
  `additive_strong`, `measurable_weak`, `measurable_strong` all 14**.
- **complete** — `reference/spectral.json` 8192, `phase1.json`/`amplitude.json` 256;
  the six notions in `families/graphs/notions_sweep_complete.json` are **n=4,6,8,10
  at q=2 only**.
- **star** — `results/amplitude.json` 448 (q=2; 256 at q=3), `notions_all_curves.json`
  n=6..40 q=2 for all nine notions.
- **cycle** — `spectrum.json` 24, `amplitude.json` 18, `curve_same_n4_10.json` 10;
  sweep n=4..10.
- **path** — `phase1.json` and `path__relative_weak__same.json` 4..10; sweep n=4..10.
- **brickwork open / periodic** — `phase1.json` 18 / 12, `spectrum.json` 12.

`null` means no run of that notion was found for that family, not that it is zero.
`relative_strong` and `spectral_gap` are recorded in the sweeps as
*"NOT COMPUTED HERE"* / *"NOT RECOMPUTED"*.

## the invariant, and why the data block is entirely red
**A data cell may be green only if that family's plots cell is green.** Whether a
sequence has converged to a clean asymptotic form is a judgement made *from a
plot*; asserting it without one is the thing this project has been caught doing
repeatedly. **No family has its plots done, so no data cell is green** — and a
number shown in red means *the data exists and nobody has looked at it*. The
renderer enforces this, so it cannot be broken by editing the JSON.

## form / writeup
Read from each family's `theory.tex`: boxed forms and status tags for `form`,
whether the formula is actually stated for `writeup`. **`stuck`** is used where
somebody tried and hit a named obstruction — the cycle's amplitude constant
(a closed form matching q=2 to five significant figures and wrong by 3x at q=3,
recorded as refuted), both brickwork cells (`rem:rank` proves **no legal
truncation rank**, so no `A lambda^T` form exists), and perfect matching's two
strong rows (their form carries `kappa`, which is now known not to be a constant).

## known soft spots in my own judgement
- `complete`'s `relative_weak` is marked from the sweep's n=10, though its
  `theory.tex` argues the merge from `n>=8` and its anticoncentration curve
  reaches 256. The merge itself is measured only to n=10.
- `path`'s `spectral_gap` is derived exactly and verified to n=10 only; the
  green is for the form, and the data cell reflects the verification range.
- `theory` rows are the coarsest call here — "is the dominant label and dominant
  eigenspace explained" — and are the ones I would most expect to be argued with.

---

# 2026-08-31 — the brickwork columns, second pass

Read with `python status/read_brickwork.py`, which names the file and field
behind every number so this does not have to be re-read by hand a third time.
It deliberately does **not** write `status.json`: the numbers are mechanical, the
greens are a judgement, and mixing the two is how a chart drifts.

## the rule I applied for green, stated so it can be argued with

The existing invariant is *a data cell may be green only if that family's plots
cell is green*. I added a second clause and applied it: **green also requires a
FORM to have converged to.** A notion with data and a plot but no closed form
has nothing for the plot to be judged against, so it is a red number — which is
exactly what the legend already says a red number means. This is why the
periodic cell's `anticoncentration` and `relative_weak` are red at `n = 40`
while the open cell's are green at `n = 256`: same quality of data, and only one
of the two cells has a form.

## brick/open

- **`plots` no -> done.** Two figures now live in `theory.tex`:
  `figures/tn_brickwork.py` (the manuscript's own figure rebuilt to `n = 256`,
  with the residual against `f` as its own panel) and
  `figures/tn_brickwork_notions.py` (seven notions, the merge structure, and the
  diagonal collapse). Both compile into the document.
- **`form` anticoncentration / relative_weak: `stuck` -> `done`.** Both forms are
  **imported** from the Belkin manuscript (`eq:brickwork_alpha`,
  `eq:brickwork_beta`, and the collision variant); the derivations are on
  Overleaf and were not redone. What is local is the check, and it passes:
  residual within `[-0.12, +1.02]` layers for the relative-error form and
  `[-0.14, +0.79]` for the anticoncentration form, `n = 4..256`,
  `eps = 1e-1..1e-6`, plus `q = 3` at `n = 16..64`. **The cells were `stuck`
  because `rem:rank` argues no `A lambda^T` form exists — that reasoning was
  about deriving one HERE, and it never applied to importing one.**
- **`writeup` those two: `partial` -> `done`.** `theory.tex` now states both
  forms, with `[I]` on the import and `[V]` on the check, and the verified
  ranges attached (`sec:imported`).
- **`data` spectral_gap 12 -> 256, green.** Two independent grounds, and both
  changed today: the measured per-period decay rate agrees with the closed form
  to `1e-3` or better at `q = 2, 3`, `n = 4..256`; and the form is now
  **derived**, not merely verified — it is Deneris *et al.* Theorem 1 at `m = 1`
  (`families/brickwork/deneris_brickwork_gaps.tex`), matching to `2e-16`. Note
  the `n = 256` number is a DECAY RATE, not an eigensolve; the eigensolve still
  stops at 12 and `read_brickwork.py` says so.
- **`data` anticoncentration 18 -> 256, relative_weak 18 -> 256, green.** From
  `results/tn.json`. Both are `eps_diag` at one label, so both are
  `relative_weak`/`anticoncentration` only under the diagonal collapse and the
  dominant-label claim — and **that is why the exact route below matters.**
- **`data` the other five: `null` -> 14, except `relative_strong` -> 10. All
  RED.** From `results/tn_classes.json`: exact maxima over every label via the
  `2^(n/2)` label-class reduction, gated against
  `shared.notions.notions_at_depth` at `1.1e-13`. The three strong ones are
  odd-depth only, because `A1` is false at even brickwork depth and they are
  withheld there rather than returned wrong. Red because no form exists for them.

  **`relative_strong` is 10 and not 14, and finding that out is why the reader
  script exists.** I drafted 14 for all five from the fact that the *curve* runs
  to `n = 14`. It does — but `relative_strong` does not CROSS the quoted targets
  there, so there is no depth-to-reach to report. See the finding below.

## brick/peri

- **`plots` no -> done**, `figures/tn_brickwork_notions.py` in `theory.tex`.
- **`theory` partial -> done.** The one thing this cell's theory was missing was
  the exponent `4` in its gap, its own Open Question 1. That is now Deneris
  Theorem 1 — closed boundary is exactly the square of open, for all `m` and `n`
  — plus the dominant eigenvector in closed form. Answered by **citation**, not
  by us, and the document says so.
- **`form` anticoncentration / relative_weak: `stuck` -> `no`.** A downgrade in
  colour and an upgrade in fact. `stuck` means a named obstruction; the
  obstruction was the missing dominant eigenvector, and Deneris supplies it. The
  Belkin manuscript states `f` for the open chain only and says the periodic case
  follows "by a similar strategy" without carrying it out — so there is no form,
  and deriving one is now an exercise rather than a wall. **This is the single
  most valuable open item in the folder.**
- **`data`**: spectral_gap 12 -> 40 green (same two grounds as the chain);
  anticoncentration and relative_weak 12 -> 40, RED, because this cell has no
  form; the other five `null` -> 14, except `relative_strong` -> 12. All RED.

## the definition of "max n" I used, because it had to be pinned

**Max `n` at which that notion has a depth-to-reach at `eps = 1e-2`** — the
project's headline target and the one the manuscript's figure uses. Not "max `n`
at which a curve was run", which is larger and would have said 14 for
`relative_strong` in both cells. The distinction only bites for one notion, and
it bites hard: see below.

## a finding that came out of getting that number right

**`relative_strong` is in a different complexity class from the other six, in
BOTH brickwork cells.** Depth-to-reach at `eps = 1e-2` against `n`:

| notion | fit | slope | rms lin / rms log |
|---|---|---|---|
| open `relative_weak` | **log** | 10.18 / ln n | 0.67 / 0.30 |
| open `additive_weak` | **log** | 8.23 / ln n | 0.57 / 0.26 |
| open `relative_strong` | **LINEAR** | **6.36 layers/site** | 0.13 / 0.62 |
| peri `relative_weak` | **log** | 8.02 / ln n | 0.38 / 0.09 |
| peri `additive_weak` | **log** | 5.20 / ln n | 0.28 / 0.10 |
| peri `relative_strong` | **LINEAR** | **2.94 layers/site** | 0.06 / 0.61 |

`STATUS.md` item 16 records this for `perfect_matching` — *"`relative_strong` is
the only notion in a different complexity class — `T = Theta(n)` where the other
eight are `Theta(ln n)`"* — and says no dominant-pair theorem exists for any
family. **It is now measured in two more families**, which is what item 16 needs
to stop being a one-family observation.

The mechanism is visible and already documented one level down:
`shared/notions.py` records that the mixed sector's reference row has dynamic
range `(q^2-1)^n`, so the pair-ratio functional starts around `(q^2-1)^n` and
needs `T ~ n ln(q^2-1)/ln(1/lambda)` to come down. That predicts linear-in-`n`
with a slope set by the MIXED gap, which this repo has no closed form for.
Checking the two measured slopes against that prediction is one short
calculation and it is not done.

## what I did NOT change, and why

- **`audited` stays `no` for both.** Adam has not audited this route, and the
  route is new, truncated, and has already had four defects found in it during
  its own construction. It is the cell I would least like to see green on my own
  say-so.
- **`writeup` for the periodic cell's two notion rows stays `partial`.** There
  is no formula to state, so `done` is wrong; but `partial` was somebody else's
  reading of what that document does say, and I did not want to churn it.
- **`data` green for the five formless notions.** They are exact and plotted.
  Under the clause above they still cannot be green, and I think that is right:
  the chart would otherwise say "converged" about a sequence with nothing to
  converge to.

---

# 2026-09-09 — the `tree` column, added

Read from `families/graphs/tree/theory.tex` (current, Section 1's summary
table is authoritative) and `auditor_suggestions.md`, not scanned. Also fixed
something the reading turned up: all 5 of `theory.tex`'s figures were
rendering as `pending: ...` placeholders — `\IfFileExists` doesn't consult
`\graphicspath`, so it was checking for the bare filename in the wrong
directory and always failing, independent of whether the PNG existed. Added
the `figures/` prefix to each `\IfFileExists` check; confirmed via `pdftotext`
that all 5 now embed (`theory.pdf` 81KB of placeholders -> 557KB of plots).
**Without that fix, `plots` would read `no` and every `data` cell would be red
regardless of the numbers below**, by the standing invariant below.

## form / writeup

`theory.tex` §1's table is the source: three of the eight notions have a boxed
form (`spectral_gap`, `additive_strong`, `measurable_strong` — the last two
via the same eigenspace, `additive_strong \eqref` and `measurable = additive`
by `prop:meas`), the other five are literally `--- %% TODO: DATA PENDING` —
no form, no data, not `stuck` (no named obstruction, just not reached yet).
`form`/`writeup` are `done` for the three, `no` for the other five.

## data

Used the standing definition — max `n` with a *trusted* depth-to-reach, not
max `n` a curve was run to. For the three notions with a form: `theory.tex`
§4's accuracy section is explicit that this is **not settled** at any `n` —
`mu(q)`'s series is a truncation (`O(p^5)` dropped) with a residual drift the
document itself calls non-monotone ("`1/3` is not the limit"), and the
`additive_strong`/`measurable_strong` `R1` tail is flagged **[CONDITIONAL]**
(on `theta` and on `m_n`'s asymptotic form) and is shown overshooting exact
`T` by 5% at `n=24`, 20% at `n=31`. So: `max_n = 31` (the exact-comparison
range both cite, §3-4), `converged = False` for all three — red numbers, not
gray, per the legend ("the data exists and nobody has looked at it" reads
right here: it exists and *has* been looked at, and the look says not yet).
The other five notions get `[null, False]` — no data claimed, matching
`theory.tex`'s own TODO.

**This is a judgement call, not a mechanical read, and the most likely one to
be worth overriding.** `spectral_gap`'s constant matches to ~3% and the
`R2` walk form matches exact `T` to 0.3-4% within its own stated regime
(`eps~1e-3`, `n<=~100`) — both look closer to "done, modulo polish" than a
flat "not converged" suggests. I chose the conservative reading because
`theory.tex` uses the word "settled" itself and says no, twice, and because
that is the failure mode `provenance.md`'s own July invariant exists to
guard against (asserting convergence without the judgement being load-bearing
on a plot). If you read the residual drift as good enough, flip these three to
`True` — the plot now actually renders, so you can look at it and decide.

## theory

`partial`. The dominant *label* is identified and stated per row (deepest
lone leaf for mixed/single-zero, all-zero for same-sector past `n~10`,
§3.5), but the dominant *eigenvector* has no closed form — TTN-compressible,
a cavity recursion is conjectured, not derived (§2.1).

## audited

`no`. Two open findings in `auditor_suggestions.md`: **F-tree-3** (site-index
reversal — label-only for `tree`, maxima unaffected, but still unfixed) and
**F-tree-8** (the large-`h` "ballistic asymptote" claim in
`walk_fpp_tight.md`, refuted by its own reproduced table). `STATUS.md` item 27
says F-tree-8's *prose* was since corrected, but `auditor_suggestions.md`
itself — the primary record — still headlines it `OPEN` and I did not find a
closing entry, so I left it open rather than resolve the discrepancy myself.
Worth a two-minute check next time you're in that file.

## families list

Appended at the end (`[..., 'brick/peri', 'tree']`) rather than interleaved —
no existing ordering rule to slot it into, and appending doesn't reshuffle
the columns you already know how to read.

---

# 2026-10-07 — tree column refreshed; form-status letters added

Scope: `git log --since=2026-09-07` shows chart-relevant changes only in
`families/graphs/tree/` (the other seven families' notes are unchanged since
the 2026-09-08 cleanup, confirmed per family). No other column was edited.
Sources are `theory.tex` (all eight rows boxed since fc88fce, 2026-09-10),
`notions.md`, `reference/*.json`, `ttn_dmrg_tight.md`, `mn_exact_tight.md`,
`crossover_tight.md`, `prediction_tight.md`, `auditor_suggestions.md`.

## tree changes

- **form / writeup: done for all eight** (were `no` for five). Each now has a
  boxed form in `theory.tex` §1. The epistemic status is in the new letter, not
  the colour:
  - spectral_gap **E**: `1-lambda_1 = 0.33777/(n-1)`; mu(2)=0.337774046 from
    TTN-DMRG (chi-stable 1e-11) at n=255 (`ttn_dmrg_tight.md`); no closed form;
    series in p=q/(q^2+1) is truncated.
  - anticoncentration, relative_weak **F**: rate exact numerics, band amplitude
    `0.146n+1.35` is a fit over n=11..31 (`reference/notions.json`); mode
    expansion is a verified identity (rank 4 within 5e-3 %).
  - additive_weak, measurable_weak **F**: O(1) amplitude 0.42 measured (mean
    ln A_eff 0.436 over n=11..31); measurable = additive exactly (prop:meas).
  - additive_strong, measurable_strong **C**: R2 (walk first passage) is a
    verified heuristic reduction, R1 is conditional on theta and m_n's growth;
    the growth law of ln A1 is PARKED (2026-09-24) and R2 is not the eps->0
    limit (`theory.tex` §4, `prediction_tight.md`).
  - relative_strong **F**: exponent n ln q is a derived LOWER bound; fitted
    slope ~1.05 n (n<=24) lies above it; the O(ln n) offset is measured.
- **data**: spectral_gap `[255, True]` (TTN-DMRG on complete trees; relative gap
  to the n=255 value 2.8e-4 at n=31, 5e-6 at n=63). Weak rows and anticoncentration
  `[31, False]`: exact Aut-lumped values at the all-zero row, q=2
  (`notions.md` §3-4; n=30 hit the 600 s cap but its crossing is valid).
  relative_strong `[24, False]`: lumped mixed orbit-max (`notions.md` §5).
  Strong additive/measurable unchanged at 31.
- **identified_to for tree** (new; my judgement, most worth overriding):
  additive_weak, measurable_weak, relative_weak capped at **10**, because
  dense all-rows data show the weak argmax row is NOT the all-zero row at small
  n (n=8: 153.76 dense vs 147.00 all-zero), so n=11..31 are lower bounds on
  the row max. anticoncentration is a single entry and needs no cap. Strong
  rows were NOT capped: the single-zero argmax is verified exhaustively only
  at n=8,10,12 and by candidate family to 16, and F-tree-9 notes there is no
  dense-vs-lumped gate for relative_strong, so a cap of ~12-16 is arguable.
- **theory: partial (unchanged)**: no closed-form dominant eigenvector; STATUS 29
  records every local ansatz failing (wall-linear captured fraction 0.56 -> 3e-5,
  n=7 -> 31); Schmidt rank at the root edge is known at only 3 sizes.
- **audited: no (unchanged)**: F-tree-3 and F-tree-8 headline are OPEN; nothing
  after 2026-09-20 (TTN-DMRG, amplitude decomposition, cutoff test, stage model,
  prediction, largeq, crossover) has been audited.
- **Stale statements left in the tree notes, not fixed here**: README Status
  says the theory table is empty; `scaling_tight.md` and `heuristic_tight.md`
  quote mu(2)=0.339 and `ln A ~ 3.8 ln n` (both superseded); `theory.tex` still
  quotes "R1 overshoots exact T by 20% at n=31" while `crossover_tight.md` §5
  finds 5-6% with the exact ln A1.

## form_status letters (new schema field, `render.py` draws them on form cells)

E exact numerics, no closed form; D derived or cited theorem; I imported and
checked here; F contains a fitted or measured constant; C conditional on a
named assumption. Only tree and brick/* are annotated. brick/open
spectral_gap D (Deneris Thm 1, matches to 2e-16), anticoncentration and
relative_weak I (Belkin manuscript forms, residual [-0.12,+1.02] layers,
n=4..256). brick/peri spectral_gap D; anticoncentration/relative_weak F
(`eq:ringband`: lambda_k derived, amplitudes C_k "verified, NOT derived").

## Inconsistencies found and NOT fixed (for the owner of each file)

- brick/peri anticoncentration/relative_weak: this file's 2026-08-31 section
  records form `no`, data red; `status.json` now has form `done`, data green.
  `eq:ringanti` landed in commit 71ad380 from "another session"; no log entry
  records the green decision.
- status.json `identified_to` has no `complete` entry although complete's
  relative_weak/additive rows rest on a label max whose dominance margin decays
  like 1/n (AS F110; crossing predicted anywhere from n~474 to never).
- `_q_caveat` (PM large-n series q=2 only) is wrong for additive/measurable
  strong: `addstrong_deep.json` holds q=2,3,5 to n=4096. Same file's PM data
  paragraph near the top ("strong notions all 14") predates the 4096 chain.
- `_cycle_forms` calls three cycle strong forms PARTIAL; the cycle README and the
  form cells say done, but the amplitude E|u1^mix| is symbolic (A_mix n^3/q^n
  peaks at n=16 then falls to 10.7 at n=512).
- cycle additive_strong shows 16 but rank-8 approximate points exist at
  n=18,20,22 (`lps/results/rank_r_sweep_*`); path additive_strong shows 10 but
  exact dense reaches 14 (`path/results/exact_addstrong_check.json`).
- Brickwork README says class route exact to n=16; cached `tn_classes.json`
  stops at n=14 (`status.json` uses 14).

---

# 2026-10-20 — brickwork and tree refresh

Sources: brickwork `open_boundary/theory.tex` (OT, rewritten 2026-10-18/20), `exact_results/compressed`
(exact all-label route, n up to 36 open / 40 periodic), `tree/theory.tex` plus the `*_tight.md` notes,
`tree/results/weekend_merged.json` (gitignored; new exact data to n=37, in no tree document yet).
Cells marked `*` on the chart are listed with reasons under `"unsure"` in `status.json`. Where "done"
was ambiguous the rule was: green if the notes quote form-vs-exact agreement over the stated range;
a letter reflects the weakest named assumption.

## brick/open
- **data**: spectral_gap 256 (unchanged). weak rows 36, strong rows 34 (true max over all labels, exact).
  anticoncentration 1536 (MPS, within 0.006 layers; exact to 52). relative_weak raw 1536, identified 36
  (b* argmax verified over all 2^n labels n=18..36; beyond that a single row).
- **form / writeup**: the five rows that were `partial`/`no` are now `done`/`done`. Letters: anticoncentration
  I→D, relative_weak I→C (b* argmax), additive_weak and measurable_weak C (Gaussian closure + argmax),
  relative_strong C (argmax 1^(n-1)0), additive_strong and measurable_strong F (measured O(1)).
  The strong-additive green is the weakest call: the section-1 fixed-eps form is off by −4.5/−15/−39 layers
  at eps=1e-2/1e-4/1e-8; the walk box, not that form, matches the exact max (2.6e-6).
- Rule from the user, 2026-10-20: letter C = complete (green), letter F = not complete (yellow). Enforced in
  `render.py`, so the F forms (brick/open strong additive/measurable, brick/peri anticoncentration and
  relative_weak, tree relative_strong) draw yellow and AUDITED stays red.

## brick/peri
- Nothing derived since 2026-09-08. Data only: exact all-label max to n=40 for all five open rows; label 0
  exact to n=52. Data cells stay yellow (no form to judge convergence from). Writeups stay `no`.
- FYI, not a status change: a re-check found the k=1-only anticoncentration form's residual grows with n
  (0.004 layers at n=18, 0.14 at n=52), against the O(n^-2 ln) claim, and the constant 0.05699 vs 9/128
  (a +0.47-layer shift). The same effect was fixed for the open cell.

## tree
- **data**: anticoncentration 37 (exact, single entry). Weak rows 37 raw, still displayed 10 (identified_to).
  strong additive/measurable 34 (exact over all site orbits of the single-zero row; that row is the
  label max only to n=12 exhaustive / 16 candidate family; the old chart's 31 stood on the same footing).
  relative_strong raw 33, displayed 24; at n=33 `argmax_orbit_is_query_row_orbit` is False for the first time.
- **form**: four weak rows F→C (constants now from solvers, not fits; conditional on band additivity and on
  omega_inf/canopy extrapolation). THEORY stays `partial`.
- Stale: tree `theory.tex` captions still say n<=31 and `STATUS.md` has no October tree entry.

## summary table
- New `graphs/tree` column. Open brickwork cells filled (1.12 ln n, 0.83 n*, 3.11 n). Periodic brickwork
  still `~`. Tree weak rows use 1/nu2, not 1/mu (`given`, no p/r check). Starred cells: brickwork/open
  strong additive/measurable, tree strong additive/measurable, tree strong relative (reasons in
  `table_data.json`).

---

# 2026-10-20 (later) — brick/peri two-wall derivation

Source: `periodic_boundary/theory.tex` (commit 0b349c9, whose subject line says "cycle: n=28..."),
`wall_pair.py` and `reference/asymptotics.json` (fb93592). All eight notions now have a boxed form.
- **Anticoncentration**: constant 0.05699 → 9/128 = 0.07031 (the old form lacked the pi^2/8 odd-j band
  factor, +0.47 layers). The ln n coefficient is unchanged, so the table cell is unchanged. Letter F→D.
  The residual-grows-with-n flag from the morning entry is resolved.
- **Relative weak** F→C (label-0 argmax measured n=20..40, not proved). **Additive/measurable weak**
  C (chi^2_1 closure + argmax); table 1.12 ln n. **Relative strong** C (argmax 1^(n-1)0); table 1.55 n.
  **Additive/measurable strong** F (ballistic front 5/6 layers per site = 0.42 n gates/site, measured O(1)).
- Writeups all `done`. Data: weak and relative_strong green (starred); additive/measurable strong left
  yellow because the box over-reports the exact max by 1.7-3.9 layers (the open cell's walk matches to 2.6e-6).
- Gates/site = layers/2 exactly on the ring. Summary table now has no `~` cells; 0/56 open, 0/56 partial.

---

# 2026-10-21 — cycle and path exact dense data

Source: `families/graphs/{cycle,path}/working_notes.md` addenda (commits 9d602af..9f68735); local JSONs in
`families/graphs/{cycle,path}/results/exact_dense/` go to n=26, n=28-32 are only in the notes (cluster).
Route: dense 2^n float64, one propagated row per run (b=0 same sector; mixed single-zero row; path end row).
- **anticoncentration** cycle 18→32*, path 10→32* (label-0 diagonal is the notion itself).
- **additive/measurable strong** cycle 16→32*, path 10→30* (single-zero mixed row; max over labels verified
  only n<=12 cycle / n<=14 path; same footing as the old displayed numbers and as tree 34*).
- **weak rows and relative_weak**: raw reach 32 recorded, displayed n unchanged (identified_to = the old
  all-row dense ranges), because b=0 is not verified as the argmax row. relative_strong, spectral_gap unchanged.
- Colors unchanged: both columns are red because their plots cell is not done.

---

# 2026-10-21 (later) — plot review of every data cell

Rule applied (user, 2026-10-21): a data cell is green if the exact data in a plot make the trend clear. Tests used:
the discriminating trend (ln n vs n, etc.) is visible over the plotted range; the claimed form is overlaid and the
residual is flat or shrinking; no unresolved discrepancy in the notes. Six reviewers viewed every figure; new plots
were built where none existed (`figures/brickwork_forms.py`, `star_strong.py`, `graphs_weak_Tvn.py`,
`graphs_strong_Tvn_form.py`, `graphs_gap.py`). Cycle/path campus-cluster JSONs (n up to 32) fetched.

**Turned green**
- brick/open: weak, relative_strong (plot-backed, residual <=0.2 layers, flat or shrinking); additive/measurable
  strong* (linear in n, box over-reports ~2 layers, not growing; the O(1) sits in the F form cell).
- brick/peri: relative_strong, additive weak (plot-backed); additive/measurable strong* (same call as open).
- star: additive/measurable weak (448; exact full max, amplitude plateau, ratio 0.998); additive/measurable
  strong* (256 full max, data parallel to the K=1.00 slope guide, residual still creeping +0.04 per doubling).
  Also relative_weak identified_to 60 -> 448 (full max for n>=64 per weak_reach).
- complete: relative_weak*, additive/measurable weak (form tracks T within <0.5 layer, n<=64).
- perfect_matching: relative_strong* (slope 1 over n=16..80 only; residual 6 -> 0.25 layers).

**Stay not green, and why**
- tree: every non-gap cell. Residuals for the weak rows are anchored at the largest n; strong rows are single-row
  beyond n=12; relative_strong form is pinned at n=24. Several plots stop at n=31 while the cells say 37.
- cycle, path: the forms do not converge at n<=32 (cycle anticoncentration residual grows to +2.3 layers; cycle
  additive_weak sits +4..5 layers off; path anticoncentration drifts to +5.8; strong model over-predicts by
  5-9% and growing, against 0.2-0.34% claimed in path/theory.tex). Also blocked by the rule that a data cell
  needs the family's plots-in-writeup cell, which is not done for these two.
- complete strong rows (identification stops at 64, per-eps fitted O1), relative_strong (two doublings only);
  star relative_strong (residual drifts -0.94 per doubling, form misses a term); PM additive weak (borderline)
  and additive strong (eps-dependent plateau).

---

# 2026-10-22 — gap fill (laptop, all runs far under the 600 s cap)

Gaps came from campaign scope: early dense scans stopped at n<=10-16, cluster/weekend single-row jobs started at
n=17-19 (cycle/path) and n=18 (brickwork), so the cheap intermediate n were never run. Filled, no file overwritten:
- cycle zero_same n=11..18; path zero_same n=11..16; cycle probe mixed n=9,10,11,13,14,15,17; path end/middle mixed
  odd n=5..15. Re-runs of n=22 match the cluster values to 1e-10 or better.
- brickwork exact all-label max, open and periodic, same and mixed, n=6..16 (compressed route; n=18 re-run bit-identical;
  dense route agrees to 5e-9). Open MPS leader-label n=64, 96, 128, 192, 256 (chi_max 512, rtol 1e-13; within 0.006 layers).
- Finding: cycle and path anticoncentration residuals (data minus theory form) grow smoothly with n with no kink
  (cycle -0.3 at n=11 to +2.3 at n=32; path U-shaped, min +0.5..0.7 near n=16-18, +5.8 at n=32), so the forms do not
  converge in this range. Brickwork additive_strong offset is large at small n (-6 at n=6) and shrinks into 18..40.

---

# 2026-10-22 (evening) — hypercube column added; cycle/path/brick re-read

- **hypercube** (new column, last): sources `families/graphs/hypercube/{README.md,theory.tex,pattern_walk_tight.md}`.
  theory.tex Section 1 and all boxes are `---`, so form, writeup, theory = no; plots, audited = no. Data (all converged False):
  spectral_gap 16 (n=32 lambda_1 = 0.966917811 is the Aut-symmetric top, class top only if that holds there);
  anticoncentration 32 (b=0 Aut-lumped chain exact at n=32); relative_weak / additive_weak / measurable_weak raw 32 (b=0 row)
  but identified_to 16 (all-label argmax certified n<=16, n=32 argmax open), so displayed 16; relative_strong,
  additive_strong, measurable_strong 16 (single-zero mixed row exact dense; n=32 mixed Stab chain not run, hc_p32 unfinished).
  Doubts listed under `unsure.hypercube`. No row in the summary table: no boxed form exists to read a coefficient from.
- **cycle / path** (48ca9e1): additive/measurable strong forms are now the fixed-eps front (path 5/3 n^2 layers, cycle 5/6 n^2,
  i.e. 5/3 n and 5/6 n gates/site). Form cells stay `done` (derived by an exact walk; path matches dense to 4e-10, n=5..30);
  letters stay unannotated. Data maxima unchanged (cycle 32, path 30; max-over-labels check still only n<=12 / n<=14). The
  2026-10-21 note that strong forms over-predict by 5-9% concerned the older exponential-amplitude cell and no longer applies.
  Columns stay red: plots cell is not done.
- **brick/open, brick/peri** (4c6ad42): gap fill below n=18 and open MPS n=64..256 lie inside existing maxima
  (all-label exact 34-40, MPS leader label 1536); no data cell changes.
