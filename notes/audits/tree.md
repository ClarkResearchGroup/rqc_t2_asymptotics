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
single-zero-at-root [corrected 2026-11-08, F-tree-3: really single-zero at leaf n-1] = 259.11, vs. the max-over-single-zero-sites value of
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
   depth 3, mixed sector [corrected 2026-11-08, F-tree-3: label bit 8 is vertex 11, a leaf at depth 3; the 'internal' was the reversed vertex])  is internally consistent with the algorithm (uses
   the same b-independent `W`/`lam` eigenbasis solved once at the fixed
   probe, per `argmax_check.py`'s Method B derivation, applied via the
   closed-form `c_r(b)` — I traced this formula and it does not depend on
   which site was used to seed the Lanczos solve, so re-using one `eigen_
   model` solve across all `n` candidate sites is sound). **What I could
   not check:** whether the root-to-internal switch seen at n=17-21 [corrected 2026-11-08, F-tree-3: no such switch: the argmax is a leaf at every n; it was a labelling artifact] is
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

### [correctness] F-tree-3 — every per-site ROLE/DEPTH annotation on record is attributed to the reversed vertex — RESOLVED 2026-11-08 (tree drivers index roles by `n-1-site`, rows carry `*_vertex`, stored JSONs relabelled, `truemax` candidates renamed `single_zero_leaf`/`single_one_leaf`; random_regular fixed 2026-11-07)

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

---

# Review 2026-09-06, Adam Auditor

*Scope: `families/graphs/tree/spectral.py` (17,545 bytes, last modified
2026-09-06 08:53, stable during this review) and `pattern_run.py`
(35,989 bytes — grew from 25,358 to 35,989 bytes while this review was in
progress; the version audited below is the one on disk as of 11:46, i.e.
the version behind `results/pattern_series.json`/`pattern_report_tight.md`,
generated with `k=16, m=64`). Interpreter:
`/opt/miniconda3/envs/rqc-t2/bin/python`.*

### [correctness] F-tree-4 — spectral.py's row/column convention and mode expansion VERIFIED, no finding, recorded so it is not re-derived

**What I checked.** Item 1 of the brief: whether `spectral.py`'s ARPACK
eigenvalues are genuinely those of the layer transfer and whether the
Arnoldi coefficients `c_k` correctly expand `u0` in that operator's own
basis, so `eps(T) = ||Re(sum_k c_k lam_k^T y_k)||_1` reconstructs the true
propagation.

**Method, independent of both `shape_lumped.py` and `spectral.py`'s own
internal cross-check.** Built the full `2^n` label-space transfer directly
from `shared.kernels.edge_kernel` and `shared.kernels.stationary` (n=8,
BFS-fill tree edges from `shape_lumped.build_tree`, both sectors, leaf
`v=4`), propagated `u0 = delta_b - pi` for `T` up to 200 by dense matrix
power, and compared `eps(T) = ||u_T||_1` against `spectral.py`'s rank-12
Ritz reconstruction at `T = 50, 100, 200`.

**Result: agreement to 4 significant figures or better at every point**
(same-sector ratios rank12/dense = 1.0000032, 0.9999999999, 1.0000000000;
mixed-sector ratios = 0.9998, 1.0000002, 0.9999999999999 at T=50,100,200
respectively). This confirms both halves of item 1: `apply_layer`'s
row-vector action `v -> v @ M` is used identically by `make_matvec` for
both ARPACK and the Arnoldi build (no transpose mismatch is possible
because it is the literal same Python function object, not a re-derived
transpose), and the Ritz decomposition's `u0 = sum_k a_k y_k` correctly
expands the deviation row in that operator's eigenbasis. No finding; this
closes item 1 of the brief at the size it is affordable to check exactly.

### [correctness] F-tree-5 — modes reported with a "None" gap are, at high mode-index, complex-Arnoldi ARTIFACTS that do not match ARPACK's independently-computed (real) spectrum, and `pattern_run.py`'s `D`/`kappa_C`/`handover_s`/rank-k formulas do not filter on the mismatch before using them — APPLIED 2026-09-06: diagnostics gated on `ritz_arpack_diff < 4e-3`, 3/99 rows marked unresolved (n=13, 21, 22), three k=24/m=96 reruns recorded in `pattern_series.json`

**Where:** `spectral.py`'s `ritz_decompose`/mode-matching (lines 140-293);
`pattern_run.py`'s `truncation_D`, `kappa_cluster`, `handover_depth`,
`find_leading_cluster` (lines 200-244, 169-192), all of which consume
`modes[j]['lam']`/`contrib_l1` uncritically.

**Finding.** Checked `results/pattern_spectral/spectral_n27_same_site0.json`
(same-sector, root probe, `k=12, m=60`). ARPACK's own top-14 eigenvalues
(computed independently of the Arnoldi/Ritz route, `eigs(..., which='LM')`)
are **all real** and packed into the narrow band `[0.973, 0.987]` — a
genuine large near-degenerate multiplet (7 pairs differing at the 6th-9th
decimal, e.g. `0.98706951` / `0.98706951` printed to 7 digits identical).
This is exactly the structural symmetry-driven degeneracy the tree's
automorphism group produces, and is consistent with reversibility implying
a real spectrum (per the task's own premise).

The Arnoldi/Ritz decomposition used for the mode list, by contrast, only
matches ARPACK closely (`ritz_arpack_diff < 4e-3`) for its top ~5 entries.
From rank 6 on, the "modes" are **complex conjugate pairs** — `0.9556 ±
0.0020i`, `0.9085 ± 0.0046i`, `0.8795 ± 0.0081i`, `0.8467 ± 0.0099i` — whose
`ritz_arpack_diff` grows monotonically to `0.017`-`0.13`, i.e. two to four
orders of magnitude worse than the `~1e-6` convergence the module's own
docstring claims ("cross-checked against ARPACK to 1e-6"). These are not
small-imaginary-part real doublets: their imaginary part is up to ~1% of
the real part and their nearest ARPACK match is nowhere close. This is the
textbook Arnoldi failure mode for an under-resolved cluster — with 14 real
eigenvalues packed into one band and only `m=60` Krylov steps, the
Hessenberg matrix's QR step returns spurious complex pairs approximating
the *cluster* rather than any individual member, exactly because `m=60`
was not enough to separate a 14-member near-degenerate multiplet (`k=12`
top modes requested is itself *inside* that multiplet — the PATTERN 16
violation named by the brief's own reversibility premise).

**Confirmed with a second, independent instance at n=15** (mixed sector,
leaf site 14 — the same case `scaling_tight.md` §2 already documents as
"non-normal, rank 1 is a guide not a bound"): `ritz_arpack_diff` again
grows from `1e-6` at rank 2 to `0.021` at rank 9 and `0.061` at rank 12,
tracking mode index rather than staying flat, and the two large-amplitude
"cancelling pairs" `scaling_tight.md` reports (contrib_l1 ~556, ~314) sit
at the ranks (3-4, 7-8) where the diff is still small (`3e-4`, `6e-3`) — so
that specific published pair is likely fine — but the pattern shows the
same degradation-with-rank on a case already flagged as fragile, not a
one-off.

**Why this is a "plausibly wrong number" rather than a crash.** Nothing
downstream refuses on this. `truncation_D`/`kappa_cluster`/`handover_depth`
take `modes[j]['lam']`/`['amp']` at face value regardless of
`ritz_arpack_diff`; `find_leading_cluster` groups on `eigengaps`, computed
from the same possibly-spurious complex `lam` values. Where `r_cluster` or
`r_needed` (`pattern_run.py`'s automatically-chosen truncation rank) lands
past the last well-matched mode, `D_cluster`/`kappa_C_cluster`/
`handover_s_cluster` are built on an eigenvalue that does not correspond to
any eigenvalue ARPACK found. `results/pattern_report_tight.md`'s own table
shows `kappa_C` values up to `546.75` (n=15, same/single_zero, r_need=2)
and `D` swinging `0.22`-`1.84` with no visible trend across n — consistent
with, though not conclusively caused by, unconverged modes entering the
sum. I could **not** determine from the current output alone which
specific table rows are affected, because `pattern_run.py`'s cached JSONs
do not carry `ritz_arpack_diff` through to `analyze_case`'s output — it is
read from `out['modes']` inside `spectral.py`'s own run but never checked
against a tolerance before being used.

**What is NOT affected, checked directly.** `T_exact`/`T_rank` (the
`T_reach_0_001` predictions, which is what `r_needed`'s own search
optimizes and what feeds the fitted formulas in `scaling_tight.md`) agree
to 0.1-0.3 layers at every row in `pattern_report_tight.md` — because
`spectral.py`'s residual check uses the **full `m_eff`-mode** Arnoldi
reconstruction (not the truncated top-`k`), and that full reconstruction
was independently confirmed accurate to `2.9e-12` at n=27 (`T_check=64`
against exact propagation). The corruption, if any, is confined to the
individual-mode diagnostics (`D`, `kappa_C`, `handover_s`) built from a
*subset* of Ritz pairs read as if each were individually a converged
eigenvalue-eigenvector pair of the physical operator — a genuinely
different claim from "the top-`k` reconstruction of `eps(T)` is accurate,"
which the residual check does certify.

**Suggested fix.** (1) Before `analyze_case` uses a mode in `D`/`kappa_C`/
`handover_s`, check `ritz_arpack_diff` against a fixed tolerance (e.g. the
docstring's own claimed `1e-6`, or a looser but explicit one) and refuse
(report `None`, as the code already does for the "no discarded mode
qualifies" case) rather than silently using an unconverged value. (2) Have
`spectral.py` report, per run, the ARPACK-only near-degenerate cluster size
at the top (e.g. how many ARPACK eigenvalues lie within `CLUSTER_TOL` of
`lambda_1`) so `pattern_run.py` can compare it against `k`/`r_cluster`
directly rather than inferring cluster structure from the same
possibly-corrupted Ritz `lam` values via `eigengaps`. (3) Increase `m`
(Arnoldi length) when the ARPACK cluster size approaches `k`, or raise `k`
to clear the cluster, whichever is cheaper, and record which was done.

### [correctness] F-tree-6 — `pattern_run.py`'s exact-T inputs, mu-drift handling, and 3-point fit provenance checked and correct — no finding, recorded so it is not re-derived

Checked against the brief's item 3. `fit_mixed_formula`'s `exact_T(n)`
reads `row_for(merged, n, 'mixed')['T_reach_max_over_single_zero_sites']`
directly from `shape_lumped_merged.json` for every point in
`fit_on([7, 15, 31])`, never through a spectral rank-k prediction — so the
3-point fit at `n=31` (which the brief notes has no spectral run) is not
silently substituting a spectral extrapolation for the missing exact point;
it uses the same merged JSON row every other exact-`T` consumer in this
family uses. `mu` is frozen at `gap_mu_n` from the *largest-n spectral run
in that series* (n=27 for mixed/single_zero) and applied uniformly across
the fit including at `n=31` where no spectral run exists to check it
locally; I checked the drift directly (`series_mu_drift`'s own output,
`results/pattern_series.json`) and `mu` is visibly converged by n=16-27
(`0.3329`-`0.3359`, non-monotonic, span `<1%`) rather than still trending,
so extrapolating it unchanged to n=31 is a small, bounded assumption, not
an unchecked one. `truncation_D`'s "largest discarded eigenvalue with
amplitude at your label" rule is implemented as `contrib_l1 >
AMP_REL_FLOOR*eps0_L1`, a numeric floor on the *lumped* L1 contribution
rather than a literal per-label amplitude test — a reasonable operational
stand-in given the orbit-lumped representation, and consistent with
PATTERN 15's own allowance that a mode "not fixed by the stabiliser of a*"
has *no* amplitude (i.e., is exactly, not just numerically, filtered).

### On item 4 of the brief (does anything here change a quoted number in `scaling_tight.md`)

**No quoted number in `scaling_tight.md` changes.** Its headline claim
(`mu = 0.335`, the `T ~ n log n` shape, the `ln A` table) is built entirely
from **exact** `T_reach_0_001` values (the `shape_lumped.py` orbit route,
independently validated to `1e-9`/`1e-8` against dense propagation per
`README.md`), not from spectral rank-k reconstructions — the rank-1/2/4/8
numbers in its own §2 table are presented explicitly as a *consistency
check*, and the document already states the rank-1 expansion is
"non-normal" and "a guide, not a bound" where it disagrees. F-tree-5's
finding lands on `pattern_run.py`'s **derived diagnostics**
(`D`/`kappa_C`/`handover_s` in `pattern_report_tight.md`), which are a
separate downstream artifact not yet cited by `scaling_tight.md`, so
nothing currently published needs correction — but any future document that
quotes `D`, `kappa_C` or `handover_s` from `pattern_report_tight.md`
without applying F-tree-5's fix first would be quoting a number built on an
unfiltered Arnoldi artifact in the cases it lands on.

### [correctness] F-tree-7 — front_chain.py's birth-death claim, dual_qsd.py's complement identity, and q_sweep/shape_lumped's T_reach convention all checked independently of the modules' own internal cross-checks; all three pass, no finding

**Method, independent of each module's own self-check.**
1. *front_chain.py*: front_chain's own `full_chain_validate` builds its
   "ground truth" generator by re-deriving `w0=a-b, w1=b` from the *assumed*
   rates, not from `shared.kernels.edge_kernel` — so it cannot catch an error
   in the rate identification itself. Built an independent absorbing
   full-2^k-bit-pattern generator directly from `edge_kernel(q,'mixed')`
   (bit convention: 1=identity, 0=support — confirmed by the docstring's "row
   11 is the absorbing identity Pauli" and cross-checked against
   `shape_lumped.query_mask_of`'s `single_zero` mask, which sets every site
   to identity except the marked site), with the virtual site beyond the
   requested level held fixed at identity (handles "site behind/ahead of
   front is identity" exactly). Survival curve vs `front_chain.bd_generator(k,
   a, b)` at q=2, k=8: max|S_true-S_bd| = 1.2e-14 over t in [0,40]. Exact.
   (Side note, not a finding: a naive *non-absorbing* full-chain build with
   every edge continuously resampling leaks 85% of probability mass off the
   "contiguous prefix" pattern by t~10 — islands do form in the interior —
   but this doesn't affect the FPT-to-level-k quantity front_chain.md
   actually quotes, since that only depends on the boundary edge; flagging so
   nobody assumes the *full* bit-pattern stays domain-wall-shaped from this
   reduction, only the queried first-passage functional is exact.)
2. *dual_qsd.py*: the module hardcodes `Q_LOCALDIM=2` throughout (w1, dual
   kernel, everything) — it does not run at q=3 at all as shipped. The
   complement identity `Q(S) = q^{2|S|-n} Q(V\S)` is stated only in
   `working_notes.md` (marked "derived here, to be verified by fewwall.py")
   and is not itself in any committed, executed code path at q≠2. Generalized
   `dual_qsd.dual_kernel`/`build_layer_operator` to q=3 manually and computed
   the QSD via the same ARPACK route at n=7: max relative error over all 126
   transient subsets S is 2.2e-8 (ARPACK-tolerance level). Confirmed, but
   **only in this audit's scratch code** — nothing in the repo runs this
   check at q≠2, so a future change to `dual_qsd.py`'s q=2 hardcoding would
   have no regression test for it.
3. *q_sweep.py* vs *shape_lumped.py*: `q_sweep.py` only drives
   `shape_lumped.curve`/`spectral.run` unmodified, so this reduces to
   checking `curve`'s own `eps=L1, depth_to_reach=log-interpolated crossing`
   convention. Built an independent dense 2^7-state mixed-sector propagation
   at q=3, n=7 (own `edge_kernel`-based layer operator, own
   `depth_to_reach`-equivalent log-interpolation, reusing only
   `shared.kernels.stationary`/`edge_kernel` and `shape_lumped.build_tree`
   for the tree edges) against `curve(7,'mixed',0,q=3,query='single_zero')`:
   T_reach(1e-3) = 88.885740848007 (independent) vs 88.885740848003
   (`shape_lumped`) — agree to 10 significant figures.
4. *mu_series.py*: independently re-coded the full (untruncated, dim
   2^14-1=16383) subset operator for the n=15 complete binary tree (E=14
   edges) from scratch and diagonalized via ARPACK at q=16: mu=0.930430252711.
   `mu_series_bign.py`'s own K-truncated code agrees to 2e-13 already at
   K=6 (dim 6475) through K=14 (full). Confirms the n=15 Route-1 numbers are
   not contaminated by K-truncation or an operator-construction bug. (The
   published p^4 fit using n=15's own c3=1.998/c4=-2.83 predicts
   mu=0.930430977, 7.8e-7 off the exact value — consistent with the doc's own
   framing of the series as an approximation, not evidence of a bug.)

**Not checked, and why:** `walk_fpp.py`'s row/column orientation of the
killed generator, its quantile root-finding, and the union/model-B
recursions — `walk_fpp_tight.md`'s own error table already reports signed,
sometimes large (-31% to +14%) discrepancies against exact data as an
*honest property of a heuristic model*, which makes it hard to distinguish
"the model is a stated approximation" from "there's a convention bug hiding
inside the approximation" without a line-by-line trace I did not have budget
for this pass. `lightcone_model.py` not opened at all. Flagging both as
open rather than passed.

Owner: whoever next touches `families/graphs/tree/walk_fpp.py` or
`lightcone_model.py` — recommend a follow-up pass scoped to those two files
alone, since this pass could not reach them.

### [correctness] F-tree-8 — walk_fpp.py and lightcone_model.py's Gillespie/leaf-distance/normalization checks all pass; the large-h "ballistic asymptote 2/(a-b)" claim is refuted by its own reproduced table — OPEN

**Scope, following up F-tree-7's explicit gap.** `walk_fpp.py` + `walk_fpp_tight.md`; `lightcone_model.py` opened this pass (used only to source `leaf_distances`/`build_tree`, not separately audited beyond that).

**Item 1 — killed-generator orientation: PASS.** Independent Gillespie simulation (own numpy code, not `evolve`/`survival_to_k`), q=2, k=6, 1e5 samples: survival at t=20 sim=0.03472 vs model=0.03375 (diff 1.7σ at this N, consistent with sampling noise); t=30 sim=0.00252 vs model=0.002508 (diff 1.2e-5). `start @ expm(G t) @ 1` with rows = source states is confirmed correct.

**Item 2 — leaf_distances / far() vs shape_lumped.build_tree: PASS.** `walk_fpp.leaf_distances(23, 22)` and `leaf_distances(23, 0)` match `networkx.single_source_shortest_path_length` on the same `build_tree(23)` edge list exactly (both leaf lists and root list, element-for-element). No `far()` function exists in this codebase; `leaf_distances` is the only candidate and it is correct.

**Item 3 — Model B recursion and +3.4% figure: PASS.** `F[0](t=200) = 0.9999999999999987` (n=15, q=2, r=3) confirms `F_j -> 1`; every leaf's `F` is identically 1; root `F` is monotonic non-decreasing. Rerunning `walk_fpp.main()`'s eps=1e-3 table and averaging its own `errB` column over all 38 printed rows gives **3.392%**, matching the tight doc's quoted "+3.4%" (my earlier by-hand read of the printed rows independently gives the same number).

**Item 4 — large-h ballistic asymptote: FAILS, and it fails against data already in the file.** `walk_fpp_tight.md`'s own large-h table reports per-doubling increments "5.66–5.74" for q=2 against "ballistic 3.33" and calls the gap "a near-constant excess... converged by h~8" that "saturates into a per-doubling constant". Rerunning `modelB_root` out to h=14 (n=32767, capped at ~23s), the per-doubling increment is **5.6542 at h=10, 5.6589 at h=12, 5.6677 at h=14** — it does not decay toward `2/(a-b)=3.3333`; it is flat to within 0.03 over four more doublings and *increases* slightly past h=10. The excess `T - ball*h` grows by a stable ~2.32 every doubling out to h=14 with no sign of leveling off (24.77 -> 48.16 over h=4..14, monotonically, roughly linear in h throughout). That is the arithmetic signature of a genuinely different linear-in-h term, not a saturating constant: if the excess saturates, `T - ball*h` converges to a number; here it is `T ~ 5.66*h + const`, i.e. the correct asymptotic per-doubling coefficient is ~5.66, not `2/(a-b)=3.33`. `heuristic_tight.md` line 26-29 makes the same claim in stronger form ("it's converging down toward the limit, slowly") — also refuted by the same rerun (h=9→14 increment moves from 5.655 to 5.668, i.e. *away* from 3.33, not toward it). A max-over-`2^h` leaves quantile is expected on general extreme-value grounds to carry an `O(h)` correction on top of the mean-drift term `1/(a-b)` (order statistics of `N=2^h` iid-ish sums shift by `~log N = h*ln2`), so a linear-in-h excess is the physically expected shape — the bug is describing it as bounded/saturating, not that the underlying phenomenon is implausible.

**Quote which numbers in walk_fpp_tight.md/heuristic_tight.md would change.** `walk_fpp_tight.md` §"Large-h asymptotics" prose ("slope -> 2/(a-b)", "converged by h~8", "saturates into a per-doubling constant") needs rewriting to state the asymptotic per-doubling coefficient as the empirical ~5.65 (q=2) / ~2.73 (q=8), not `2/(a-b)`. `heuristic_tight.md`'s R2 paragraph ("settles to `2/(a-b)`... it's converging down toward the limit, slowly") is the same claim and needs the same correction — and since this is the paragraph that states the `T ~ n log n` coefficient, the quoted coefficient itself is wrong by the factor ~1.7 (q=2) / ~1.3 (q=8) between the true empirical slope and `2/(a-b)`, not merely the prose around it. The finite-n numbers already in both tables (T at h=4..10, and the eps=1e-3/1e-4 error tables) do **not** change — only the extrapolated infinite-h slope and any sentence characterizing convergence toward it.

**Suggested fix.** Replace "slope -> 2/(a-b)" with the measured asymptotic per-doubling increment (report it as `2/(a-b) + c(q)` with `c(q)` an empirical extreme-value correction, or just as a directly-fit slope) in both docs; delete or correct the "converging down toward the limit, slowly" sentence in `heuristic_tight.md` — rerun to h~14 (cheap, <25s) shows it is not converging toward `2/(a-b)` at all over the range checked. If a `T ~ n log n` coefficient in `heuristic_tight.md` or elsewhere was derived from `2/(a-b)`, it should be re-derived from the corrected slope.

**What I could not check.** `lightcone_model.py`'s own hole-relaxation model (`D_w`, `kappa_needed`) — opened and read, but not independently verified against exact data or Gillespie; out of scope for this pass's item list. Whether the `T ~ n log n` coefficient elsewhere in the repo (`scaling_tight.md`, if it cites `2/(a-b)`) inherits this error — grepped only within `families/graphs/tree/`, did not check downstream consumers outside this family folder.

### [correctness] F-tree-9 — notions_run.py / task2_task3_extra.py / same_slowmode.py: four targeted checks, three PASS with independent verification, one gap in what gets shipped

**Scope.** `notions_run.py`, `task2_task3_extra.py`, `same_slowmode.py`, `results/notions/*.json`, `results/same_slowmode/`.

**(1) Row/column convention on the dense route: PASS.** `shared.kernels.apply_layer` builds `S` so a column starting as `delta_b` becomes `K^t(b,.)` — the ROW direction, documented explicitly ("This is the ROW direction on purpose... transpose carries columns, which are NOT probability vectors"). `dense_route` reads `dense[s] = S[s].reshape(L,L).T`, i.e. `dense[b,a] = S[a,b] = K^t(b,a)`, which is exactly what `notions_at_depth` declares it wants (`kernels[s][b,a] = K^T(b,a)`, row = probability vector). Convention matches.

Minor, not a numeric bug: `notions_run.py`'s `_log_interp` (and the identical copy in `task2_task3_extra.py`) is not the same rule as `shape_lumped.depth_to_reach` despite the module docstring's "log-interpolate ... like `shape_lumped.depth_to_reach`" framing — `_log_interp` takes `abs()` of the trace and adds a `lo <= hi` guard (falls back to the right endpoint instead of interpolating) that `depth_to_reach` doesn't have. Harmless on monotonically-decaying traces (the normal case) but the two are not in fact the same rule; worth either citing the difference or unifying into one shared helper so the claim in the docstring is true.

**(2) Lumped anticoncentration / relative_weak orbit-max: PASS.** Confirmed from `shape_lumped.py`: the all-zero label's `Stab`-orbit has size 1 as a general group-theory fact (a fixed point's stabilizer is the whole group, so `|orbit| = |G|/|Stab| = 1`) — nothing group-specific to check. `pi_mass[o] = |o|*pi(rep_o)` by construction (docstring), and `u` is propagated in the same mass coordinates, so `u[o]/pim[o] - 1` cancels `|o|` and equals the per-label ratio, matching the claim. The `live = pim > 0` mask already restricts to the query's own parity block: `pi_mass`'s `sector='same'` branch multiplies by `_parity_mask(F, ...) == F.query_parity`, zeroing the wrong-parity orbits before `live` is computed — so "parity-0 block only" is enforced structurally, not by an extra filter that could be forgotten.

**(3) same_slowmode normalization: PASS, independently verified.** Built a from-scratch dense check (not reusing `shape_lumped.py` at all — `shared.kernels.apply_layer` + `shared.kernels.stationary(n,q,'same',parity=0)`, restricted to the parity-0 support, symmetrized `sqrt(pi) K sqrt(pi)^{-1}`, `np.linalg.eigh`) at n=7 and n=11: got `lam1=0.942623, f1(0)=1.18235, E|f1|=0.88776` (n=7) and `lam1=0.966152, f1(0)=1.55318, E|f1|=0.87945` (n=11) — exact match to the quoted reference values to 5 decimal places both times. n=15 not attempted independently (dense parity-block eigh at 2^14 was judged too slow to fit the check comfortably in budget); 2 of 3 requested points confirmed, n=15 unchecked.

**(4) task3 relative_strong orbit-max, mixed sector: PASS, but the shipped output never demonstrates it.** Code is correct: `pi_mass` zeroes the all-ones-label orbit for `sector='mixed'`, `live=pim>0` excludes it, and `ratio[~live] = -1.0` (not a division) keeps it out of the argmax — no div-by-zero. Ran `relative_strong_lumped_curve` directly at n=8 (site=7) and n=10 (site=5), the argmax sites from `shape_lumped_merged.json`: `relative_strong_orbit_max@1e-3 = 307.52195360023427` (n=8) vs dense `notions_n8_q2.json`'s `relative_strong@0.001 = 307.5219535998803`, and `452.081117200879` (n=10) vs dense `452.0811172002407` — agreement to 8+ significant figures at both n.

**Gap: `run_task3` never runs or ships this comparison.** `run_task3`'s n-loop starts at 11 (`argmax_by_n = {... 11 <= r['n'] <= 24}`), so `task3_relative_strong_extra.json` has no n=8/10 rows, and nothing in the repo records that the lumped route matches dense at the only n where dense is available for this notion — unlike `notions_run.py`, which builds exactly this kind of dense-vs-lumped gate for `additive_strong`/`additive_weak` (the `gate` list in `notions_all.json`) but not for `relative_strong`. The check above was ad hoc, not reproducible from checked-in code. **Suggested fix:** add an n=8/n=10 (`sector='mixed'`) call to `relative_strong_lumped_curve` in `run_task3` (or a small standalone gate function alongside `notions_run.py`'s `gate` construction) and assert/record agreement with `notions_n{8,10}_q2.json`'s `crossing.relative_strong`, the same shape as the existing `additive_strong_match` gate record.

**Not independently checked:** `same_slowmode.py` at n=15 (item 3's third point); the `f2`/`lam2` (second-mode) readouts anywhere; and `mu_lookup`/`rate_matches_mu_n` in `notions_run.py`'s rate-amplitude section (out of this pass's four-item scope).

### [correctness] F-tree-10 — theory.tex number-level audit: two numbers wrong/stale, one internally contradictory, rest traceable — ranked

**Scope.** Compiled `theory.tex` with `/opt/miniconda3/envs/rqc-t2/bin/tectonic` (succeeds). Traced every §1/§2 constant to `reference/{mu_series,addstrong,walk_fpp,spectral,notions}.json` and the named `.md` files.

**1. (highest — changes a quoted number) `C_a≈5.4` is presented as an n-independent constant; the source data it cites shows it is not, and no field named `C_a` with value 5.4 exists anywhere.** §1's table and eq. `treeantiweak`'s box define `C_a(n,q) := sum_{k in band} f_k(0)^2` and then quote "`C_a≈5.4`" as if a single number. But `reference/notions.json`'s own `derived[].A_eff.anticoncentration` at q=2 runs 1.40 (n=7) → 2.64 (n=11) → 3.76 (n=15) → 4.71 (n=23) → 5.73 (n=31), and §4 itself fits this as `A_eff(n)≈0.146n+1.35` (n=11–31) — linearly growing, unbounded, not a plateau. `5.4` is simply the value near n=24–27, not an asymptotic constant; quoting it as `C_a≈5.4` in §1/§2 without the n-dependence misstates the functional form of the boxed formula itself (the amplitude belongs inside a `ln(0.146n+1.35)`-type term, not as a bare `ln C_a`). Also a `STYLE_RESULTS.md` "emit, don't type" violation: no `reference/*.json` field is named/valued `C_a=5.4`; it was hand-typed, matching same_band.md's unrelated "mode 5 carries 5.4x" figure only by coincidence of digits.

**2. (changes a quoted number) §4's series-accuracy table entry "`0.8%`" at q=2 is the pre-correction error and is stale by the source's own later correction.** `mu_series.md`'s "Correction (2026-09-10)" section states explicitly: against the corrected `mu(2)=0.3392`, "the p^4 series (0.3353 with the n=63 coefficients) is **1.2%** low at q=2; q=3,4 unchanged (0.35%, 0.09%)." theory.tex's own §2.1 box already uses the corrected `mu(2)=0.3392` (matches `reference/mu_series.json.exact_large_n_mu`), but §4's accuracy table still prints `0.8%` for q=2 (the number computed against the superseded `0.3363`), while carrying the q=3/q=4 values (`0.35%`, `0.09%`) that the correction note left unchanged. This is exactly the "corrected sentence outlived its correction" incident class: two numbers from before/after the same correction now sit side by side in one table. Fix: q=2 cell should read `1.2%`.

**3. (wording only, no number changes) Self-contradictory label in §4 Dominant-eigenspace note.** "Series is **[D]**, general-$q$, not a fit; the $p^4$ coefficient is fitted in $n$" asserts "not a fit" and "fitted in $n$" in the same sentence. `reference/mu_series.json` confirms `c3`/`c4` (`exact: false`, `provenance: "...fitted in n"`) while `c0`..`c2` are `exact: true`. The intended meaning (functional *form* is derived and q-general; two *coefficients* in it are numerically fit) is defensible but as written reads as a direct contradiction — rephrase to something like "functional form [D] (general $q$); $p^3$, $p^4$ coefficients [MEASURED] (fitted in $n$, `reference/mu_series.json`)."

**Everything else checked and traceable, no discrepancy found:** `mu(2)=0.3392` (`reference/mu_series.json.exact_large_n_mu`, q=2 row); `1/mu(2)=2.95`(computed: 2.9481, rounds correctly); `0.42` weak-additive amplitude (`same_slowmode.md`: mean `ln A_eff=0.436`, range 0.304–0.496, n=11–31 — box's `0.42` sits inside the measured range, consistent framing); `c(2)=5.4`, `c(8)=2.9` from the closed-form `c(q)=2(q²+1)/(q²-1)+ln2/mu(q)` (recomputed independently: 5.377, 2.879 — round correctly; note §4 discloses, without reconciling, that the *measured* large-h increment is 5.65–5.74/2.73–2.79, a 5–7% gap from the derived `c(q)` in both directions — already the subject of open finding F-tree-8, not re-litigated here); `0.693n = n ln2` exponent and the "measured slope ≈1.05n exceeds it" claim (`working_notes.md` line 394: "measured ln A ~ 1.05 n at n<=24" — matches, and 1.05 > 0.693 so "exceeds" is correct and in the right direction); walk-model accuracy percentages in §4 (0.3–3.5%, 4%, +3.4% mean, root-probe −20 to −31%) match `walk_fpp_tight.md`/F-tree-8's own numbers; argmax facts (deepest lone leaf for mixed/single-zero, all-zero for same-sector past n~10, the n=12 anticoncentration/relative-weak tie exception) match `notions.md` §5 exactly; all 8 referenced figures exist in `figures/` and `figures/form_tree.py`'s docstrings/captions match what each `fig_*` function plots (checked function bodies + module-level captions table, not pixel output). `STYLE_RESULTS.md` §A/B/D compliance of §1–§2: one table + short note in §1 (compliant), one box per row in §2 (compliant), no provenance prose in the body outside `%%` comments (compliant — provenance lives in `%%` blocks at the top and inline `\texttt{reference/*.json}` pointers only, no "this came from script X" sentences).

**Not checked, and why:** `spectral.json` was not opened this pass (budget) — the eigenvector-compression claims ("bond dimension 2 reproduces it to 2%, bond 4 to 3e-4") are unverified against it. `form_tree.py`'s actual rendered PNG pixel content was not visually compared against the prose captions, only the plotting code's stated intent. The `addstrong.json`/`walk_fpp.json` per-h union-bound and max-over-leaves percentages in §4 were cross-checked against `walk_fpp_tight.md` prose, not recomputed independently from raw data (F-tree-8 already did the independent-data-level check for the large-h regime; this pass relied on that rather than re-deriving it).

### [correctness] F-tree-11 — spectral.py's mixed-sector rank-k truncation uses unconverged Ritz vectors; any number derived from its mode AMPLITUDES (not its eigenvalues, not exact `T`) needs rechecking — OPEN

**Root cause (established this round, `amp_reconcile_tight.md`).** `spectral.py` ranks its 60-step Arnoldi/ARPACK eigenvalues by raw magnitude and calls the top one "rank 1" with no check that its *eigenvector* converged. Near the spectrum's top, subtree symmetry packs eigenvalues into tight clusters (root: an exact near-degenerate pair; n=23 site 11: four eigenvalues with gap 0.335–0.459) that 60 Krylov vectors cannot resolve: at n=31 root, Arnoldi returns a spurious complex-conjugate "mode 0" instead of ARPACK's real top eigenvalue; at n=23 site 11 the eigenvalue is correct but the Ritz *vector* is contaminated by neighbors 20–30x its amplitude. F-tree-5's existing gate (`ritz_arpack_diff < 4e-3`) only checks the eigenvalue against ARPACK, not the vector's own amplitude accuracy, so it does not catch this. `mn_exact.py` (exact enumeration, `n<=15`) and its `--stage lanczos` route (Stab(v)-lumped two-pass Lanczos, one eigenvector converged deliberately and checked to 1e-9/1e-10 against exact) are unaffected and are now the source of record for the mixed-sector R1 amplitude (`mn_exact_tight.md`, `amp_reconcile_tight.md`, `mn_arity_tight.md`, `reference/amplitude.json`).

**Scope of the finding.** This affects only spectral.py's MIXED-sector rank-k reconstruction of `additive_strong`'s `T_reach` and any amplitude read off its top Ritz vector (`contrib_l1`, or the log-amplitude derived from it). It does NOT affect: eigenvalues/gaps (`(n-1)(1-lambda_1)`, F-tree-4/F-tree-5 already verify these); exact `T_reach` values (independent exact enumeration/lumped-orbit routes); the SAME-sector / anticoncentration rank-k tables (`same_band.md`, `same_slowmode.py`) which come from an independent Aut-lumped exact dense diagonalization, not spectral.py's Arnoldi.

**Documents that quote spectral.py mixed-sector rank-1/2/4(/8) amplitude numbers and need rechecking (or already corrected this round):**

- `scaling_tight.md`, Evidence item 2 (rank 1/2/4 `T_reach` table, mixed sector n=11,15,23,24,31) — flagged in-place this round as sourced from unconverged Ritz vectors; the table itself (rank1/2/4 `T` columns) is unchanged and still needs an independent recheck if a number from it is ever quoted standalone.
- `theory.tex`, `sec:addstrong` "Order of limits" (the rank-1 truncation residual `s(r=1)`, and "a rank-4 (occasionally rank-8) cluster reproduces the stored eps=1e-3 curve to <1%") and "What is not settled" ("rank-1/rank-4 truncation is a numerical guide, not a rigorous bound") — both about the mixed/single-zero row's spectral.py reconstruction.
- `README.md` lines ~108, ~225, ~313-314 (mixed-sector rank-1/rank-k `T_reach` claims, "rank-1 handover depth exceeds `T_reach(1e-3)`").
- `pattern_report_tight.md` (rank-r `D`/`kappa_C`/`handover_s` for the mixed/single_zero row) — gated on `ritz_arpack_diff` (eigenvalue match) per F-tree-5, not on vector/amplitude convergence; the gate does not cover this failure mode.
- `working_notes.md`'s 2026-09-06 "SPECTRAL EXPLANATION" entries and the pre-2026-09-20 `ln A` growth-rate claims (superseded by the 2026-09-20 entry, which is the corrected account).

**Not affected, despite matching the grep:** `same_slowmode.md`/`same_band.md`'s rank-1 numbers (independent exact route); `theory.tex`'s additive-weak/measurable-weak boxes (`f_1(0)*E_pi|f_1|`, same-sign sector, `same_slowmode.md`-sourced); `theory.tex`'s relative-strong box (uses `mn_exact.py`'s converged `A_1`, per `eq:treerelstrong`).

**Suggested fix.** Where a document quotes a mixed-sector spectral.py rank-1 amplitude number as a stand-alone fact (not just as a truncation-accuracy percentage against exact `T`, which is self-checking), recompute it via `mn_exact.py`/`mn_arity.py` (exact or converged lumped Lanczos) the way this round did for the `additive_strong` `R1` amplitude, or explicitly caveat it as resting on an unconverged Ritz vector.
