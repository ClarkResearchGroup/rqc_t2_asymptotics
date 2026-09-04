# Auditor suggestions — incomplete d-ary tree graph

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

# Review 2026-09-03, Adam Auditor

*Scope: commit `55098e7` — `families/graphs/tree/{ensemble.py,
exact_addstrong.py, rank8_maxsite.py, README.md}`,
`tests/test_tree_ensemble.py`, the `shared.registry` cell, and the data on
disk (`results/exact_addstrong_maxsite.json`, `results/rank8_maxsite_n*.json`,
`results/argmax_check.json`). `working_notes.md` was written to concurrently
by another agent while I reviewed it; I read the version current as of this
review and note below where a late-arriving row changes the picture.*

### [correctness] F-tree-1 — README's "weight n-1" characterization of the same-sector argmax is contradicted by its own cited n=8 data — APPLIED

**Resolution (2026-09-03, `truemax.py`/`working_notes.md` re-read):**
confirmed directly from `results/argmax_check.json` — n=8 same argmax is
`weight-6` (zeros at `[0,1,2,3,4,5]`), i.e. weight `n-2`, not `n-1`; n=10
and n=12 are weight `n-1`. No parity explanation was derived (out of scope
for this pass); README now states the pattern as "weight `n-1` at
`n=10,12`, weight `n-2` at `n=8`" instead of asserting a uniform `n-1`
across all three, per the suggested fix's first option (restate rather
than re-derive). See `families/graphs/tree/README.md`,
"Non-vertex-transitivity" section.

**Where:** `families/graphs/tree/README.md` ("Non-vertex-transitivity"
section, "the true argmax is NOT single-zero: it is a near-all-zero label
(weight `n-1`, every site projected to `0` except one)... at every `n`
checked"); `working_notes.md`'s own table two sections below it.

**Finding.** The claim is stated as holding uniformly across all three
checked `n` (8, 10, 12), but the very table cited as evidence shows n=8's
argmax is `weight-6` (zeros at sites `[0,1,2,3,4,5]`, i.e. **two** sites —
6 and 7 — remain at bit=1/identity), not weight-`n-1=7`. Only n=10
(weight-9 = n-1) and n=12 (weight-11 = n-1) match the stated pattern; n=8
is weight-`(n-2)`. This is the "sentence whose premise its own evidence
refutes" shape already in `_agents/correctness-auditor/notes.md`: the README
reads the general shape off two of three data points and states it as
holding at all three, when the third (right there in the same file) does
not fit. I did not determine *why* n=8 differs — plausibly a parity
constraint (same sector splits into two parity-of-weight classes and
`method_a` unions both, so if no live weight-7 label exists in either
class's support at n=8 the true argmax within the scanned set is forced to
weight-6) but this needs checking, not asserting, before the README is
corrected.

**Suggested fix:** either verify the parity explanation and restate as
"weight `n-1` or `n-2`, whichever has the matching label-parity" with the
n=8 case shown, or re-run Method A at one more small n (e.g. n=9, 11 — odd
`n-1`/even `n-1` alternation) to see whether the weight-6-at-n=8 result is
itself an n=8-specific artifact before generalizing further.

### [correctness] F-tree-2 — a same-sector n=16 amplitude-proxy result appended during this review (ratio ~132x, single-zero absent from top-5) is unreconciled with the exact n=4..16 table and needs an exact check before the published n=16 same-sector value is trusted — APPLIED

**Resolution (2026-09-03, `truemax.py`):** ran the suggested exact check.
`truemax.py --dense 15 16` computes the same-sector `T_reach` exactly
(dense propagation, not the amplitude proxy) for the 3-label candidate
family at n=16: all-zero = 330.87, single-zero-at-last-site = 330.16,
single-zero-at-root = 259.11, vs. the max-over-single-zero-sites value of
289.64 already on disk. The exact `T_reach` ratio is **1.14x**
(330.87/289.64) — nowhere near the 132x amplitude-proxy ratio. Confirms the
auditor's own caveat: Method B's `ratio_max/probe` is an amplitude-space
quantity (`sum_r c_r(b) * norm_r`), not a `T_reach` ratio, and the two are
not on the same scale — the 132x amplitude gap does NOT imply a 132x
`T_reach` gap. The true same-sector `T_reach` at n=16 is consistent with
the 1.1-1.4x band seen at n=8,10,12, not evidence of a growing-without-
bound gap. `results/exact_addstrong_maxsite.json`'s n=16 same value
(289.64) is confirmed to be a lower bound, understating the true max by
1.14x, same order as smaller n.

**Where:** `working_notes.md`, the `argmax_check.py` Method B row appended
after my review started: `n=16 same [eigen k=8]: single-zero is NOT in the
top-5 predicted amplitude. ratio_max/probe=132.4`, versus the Method A
(exact) findings at n=8,10,12 (`ratio_true_over_probe` 1.38-1.71x).

**Finding.** Method B's `ratio_max/probe` is an amplitude-proxy ratio
(`sum_r c_r(b) * norm_r`, PATTERN 14's readout), not a `T_reach` ratio like
Method A's — the two are not directly comparable in scale, and I want to be
explicit that I have **not** shown this implies the true same-sector
`T_reach` at n=16 is ~132x the probe. But an amplitude gap two orders of
magnitude larger than the 1.4-1.7x band measured at n=8-12 is a real signal
that the same-sector gap may be *growing* with `n`, not flat — and n=16 is
exactly the size whose exact value (`T/n same = 18.102` in the exact table)
is currently published in `results/exact_addstrong_maxsite.json` and plotted
in `figures/rank_r_addstrong_cayley.py` as if it were the max-over-sites
value for that sector. Since n=16 is still inside the exact route's declared
range (`valid_n` goes to 22 for `dense_2n`, and the exact route was run
through n=16), an exact Method A argmax check at n=16 (matching what was
already done at n=8,10,12) is affordable and would resolve this directly
rather than leaving it as an extrapolation from a different-unit proxy.

**Suggested fix:** run `argmax_check.py --family tree --n 16 --method a
--sector same` (or extend the existing n=8,10,12 battery) before treating
the n=16 same-sector entry in `exact_addstrong_maxsite.json` as final.

---

## What I checked and found correct (recorded so it is not re-derived)

1. **Construction (task item 1).** Hand-traced `_build`'s BFS-fill for both
   n=7 and n=10, d=2. n=7: root 0 gets children 1,2; pop 1 gets children
   3,4; pop 2 gets children 5,6; `next_id=7` stops — edges
   `(0,1)(0,2)(1,3)(1,4)(2,5)(2,6)`, matching both the code and
   `test_n_7_matches_hand_checked_construction`. n=10: continuing the same
   fill, pop 3 gets children 7,8; pop 4 gets only child 9 (`remaining=1`,
   so `k=min(2,1)=1`, exactly the "last parent touched may get fewer than
   `d` children" case) — 9 edges total, matching `n-1`. Height by hand =
   3 = `floor(log2(10))`, matching `test_height_equals_floor_log2_n_for_d_2`.
   Diameter by hand (leaf 7 to leaf 5, via `7-3-1-0-2-5`) = 5, satisfying the
   code's own `height <= diameter <= 2*height` test (`3 <= 5 <= 6`) — the
   docstring's "`~2*log2(n)`" is stated as a motivational order-of-growth
   claim, not asserted anywhere as an exact formula, so no defect there.

2. **Label convention (task item 2, partial — see F-tree-1 for what did not
   check out).** Confirmed `bit n-1-i = site i` holds exactly as stated in
   the task (`argmax_check.label_desc`: `zero_sites = sorted(n-1-j for j in
   zero_bits)`), and confirmed the "weight" reported (`w = len(zero_sites)`,
   count of **zero** bits) is the standard Pauli/Hamming weight in this
   project's convention, not its complement: `w==0` is labelled
   `all-ones (identity/absorbing)` and the all-ones bit pattern is indeed
   the mixed sector's absorbing label used elsewhere in this repo, which
   only makes sense if bit=1 means identity and bit=0 means a nontrivial
   Pauli. So "near-all-zero" (few 1-bits, many 0-bits) and "high Pauli
   weight" (many nontrivial sites) genuinely describe the same object here
   — not a naming collision, just non-obvious without tracing the
   convention by hand.

3. **Rank-8 site selection vs. exact (task item 3).** Both stored
   cross-check points (n=12, n=16, both sectors) show the rank-8 route's
   `argmax_site` exactly matching the exact route's argmax site (11/0 at
   n=12, 15/0 at n=16), independently confirmed by reading
   `results/rank8_maxsite_n{12,16}.json` directly rather than trusting the
   working-notes table. At n=20 the rank-8-selected site (`8`, internal,
   depth 3, mixed sector) is internally consistent with the algorithm (uses
   the same b-independent `W`/`lam` eigenbasis solved once at the fixed
   probe, per `argmax_check.py`'s Method B derivation, applied via the
   closed-form `c_r(b)` — I traced this formula and it does not depend on
   which site was used to seed the Lanczos solve, so re-using one `eigen_
   model` solve across all `n` candidate sites is sound). **What I could
   not check:** whether the root-to-internal switch seen at n=17-21 is
   physical or a rank-8 selection artifact, because the exact route has no
   data past n=16 (the stated `dense_2n` wall) to compare against — this is
   an open gap, not a checked-and-passed item, and should be recorded as
   such rather than assumed physical by extrapolation from the two
   confirmed points.

4. **n=16 mixed rank-8 vs. exact, 0.72% (task item 4).** Consistent with
   the C-prism-1 pattern. Read `max_resid` directly from
   `rank8_maxsite_n16.json`: `4.46e-15` (mixed), `5.68e-15` (same) — the
   Lanczos solve is converged to machine precision, nine orders of
   magnitude below the 0.72% discrepancy, so (as in prism/hypercube) the
   gap cannot be Lanczos non-convergence and is consistent with being the
   rank-8 truncation remainder from modes 9+. `working_notes.md` already
   attributes it to "rank-8 truncation needing higher rank," which is the
   right explanation, but does not cite `max_resid` as the evidence ruling
   out the other explanation — same documentation gap as F-prism-1, not
   re-filed here as a separate finding since it is the identical shape
   already on record project-wide.

5. **`[VERIFIED]` tags and registry pin arithmetic (task item 5).** No
   `[VERIFIED]` tags anywhere in `families/graphs/tree/` (grepped, zero
   hits). The registry grid entries for `('tree', 'edge_averaged')` and
   `('clique_path', 'edge_averaged')`, added in the same commit, are
   distinct keys pointing to distinct folders (`graphs/tree`,
   `graphs/clique_path`) with no collision in `shared/registry.py`'s
   `FAMILY_TO_FOLDER`/alias tables; `tests/test_registry.py` and
   `test_tree_ensemble.py::test_registry_cell_loads` both exercise the
   `('tree', 'edge_averaged')` load path and pass.

## What I could not check, and why

- **Whether F-tree-2's amplitude signal at n=16 changes the true same-sector
  `T_reach`, quantitatively** — would need the Method A exact run at n=16,
  same sector, which I did not launch (estimated cost from the working-notes
  table: n=16 exact both-sectors already took 137.9s, close to the 120s cap
  on its own before adding the same-sector-only, both-parity scan Method A
  needs).
- **Whether the same-sector undercount ever flips `T/n max` from mixed to
  same at any `n` beyond what's stored.** Checked directly against the
  stored exact table (n=4-16) and rank-8 table (n=17-21): mixed exceeds same
  at **every** stored `n`, by a growing margin (mixed/same ratio ~1.3 at
  n=4 rising to ~1.9 at n=16), so the currently-published "tree, max over
  sites" figure is not currently affected by the same-sector lower-bound
  issue even though the underlying same-sector number is an undercount —
  but this conclusion is only as good as the same-sector numbers used to
  reach it, which is exactly what F-tree-2 puts in question at n=16.

---

# Review 2026-09-04, shape-lumped route

*Scope: raised while building `shape_lumped.py`, which had to pin its own
site<->bit convention against the existing route's.  Verified by direct
numerical experiment, not by reading.*

### [correctness] F-tree-3 — every per-site ROLE/DEPTH annotation on record is attributed to the reversed vertex — OPEN

**Where:** `families/graphs/tree/exact_addstrong.py`, `single_zero_label`
(clears flat bit `site`) joined with `roles[site]` from
`ensemble.site_roles` (indexed by graph vertex) in `maxsite_row`'s
`per_site` construction; the same join in `rank8_maxsite.py`'s
`site_diagnostics`.

**Finding:** `shared.kernels.apply_layer` carries a state of shape `(2,)*n`
with AXIS `i` = site `i`; a C-order reshape to length `2^n` puts axis `i` at
flat BIT `n-1-i`.  So the label `((1<<n)-1) ^ (1<<k)` is the single-zero
query at graph vertex `n-1-k`, not at vertex `k`.  The repo already knows
this: `families/graphs/argmax_check.py::label_desc` computes
`zero_sites = sorted(n - 1 - j for j in zero_bits)` with the comment "Site i
is bit n-1-i (apply_layer's convention)".  `exact_addstrong.py` never applies
that correction before indexing `roles[site]`.

Decisive experiment (n=8, `same`): propagating the same `n` single-zero
labels two ways -- (A) through `apply_layer` exactly as `maxsite_row` does,
(B) through an independent implementation in which bit `v` IS vertex `v` --
gives `max_k max_T |eps_A[k] - eps_B[k]| = 2.675e-01` but
`max_k max_T |eps_A[k] - eps_B[n-1-k]| = 6.661e-15`.

Concretely on disk, `results/exact_addstrong_maxsite.json` at n=8 mixed
records `argmax_site=0, argmax_role='root', argmax_depth=0`; the row is
really vertex 7, a LEAF at depth 3.  `working_notes.md` line 219, sourced
from the (correct) `argmax_check.py`, says of the identical measurement
"single-zero at site 7 (a leaf)" -- the repo contradicts itself.

**What is NOT affected:** every reported MAXIMUM.  `{eps[k]}` and
`{eps[n-1-k]}` are the same multiset, so `T_reach_max_over_sites`, the
mixed/same ratios and every published `additive_strong` number stand.  Only
the argmax's site id, role and depth are backwards.

**Also hit by the same cause:**
- `families/graphs/tree/rank8_maxsite.py` -- `argmax_diagnostics` /
  `fixed_diagnostics` role and depth.
- `families/graphs/random_regular/rank8_maxsite.py::site_diagnostics` --
  passes the raw index to `nx.eccentricity(G, v=site)` and `local_girth`,
  so those graph statistics are computed for the wrong vertex.  This one
  changes numbers, not just labels.
- `families/graphs/tree/truemax.py` -- the candidate NAMES.  `(1<<n)-2`
  clears flat bit 0, i.e. vertex `n-1`, which can never have a child, so
  `single_zero_root` is single-zero at a LEAF.  And `single_zero_last = 1`
  is a weight-`(n-1)` (single-ONE) label, not a single-zero label at all.
  The stored `zero_sites`/`weight` fields are correct (they go through
  `label_desc`); the names and the prose quoting them are not.
- `families/graphs/argmax_check.py` is CORRECT and needs no change.

**Suggested fix:** in `exact_addstrong.py` and both `rank8_maxsite.py`,
index roles/diagnostics by `n - 1 - site`, or (cleaner) build the query
label as `((1<<n)-1) ^ (1 << (n-1-site))` so that `site` means the graph
vertex everywhere.  Rename `truemax.py`'s candidates.  Regenerating data is
NOT required -- the values are right, only the labels move.

`families/graphs/tree/shape_lumped.py` is unaffected: it marks real graph
vertices and states its own convention (bit `v` = vertex `v`) in its
module docstring.
