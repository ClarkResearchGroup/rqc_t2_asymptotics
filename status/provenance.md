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
