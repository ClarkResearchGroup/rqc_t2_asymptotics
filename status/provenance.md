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
