> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — LPS graphs

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Nothing yet.

## 2026-09-02 14:48 UTC -- lumped.py written, n=24 run not completed (stopped early)

Wrote `families/graphs/lps/lumped.py`: exact lumped rows from `b=0` on
`X^{5,3}` (n=24, |E|=72), via `shared/orbits.py`'s `stab_orbits` /
`build_lumped_chain` / `lumped_row_curve`, plus a numpy-vectorized
reimplementation of `build_lumped_chain`'s assembly
(`_build_lumped_chain_vectorized`) since the stock pure-Python assembly loop
was benchmarked (on a 2000-rep random sample over this family's 72 edges) at
~1.5s/2000 reps, i.e. ~260-400s extrapolated to the full ~350k-orbit set --
close enough to the 5-minute guidance to vectorize rather than wait. The
vectorized assembly was validated against `shared.orbits.build_lumped_chain`
on the n=8 hypercube fixture (both sectors, b in {0,1}): matches to ~1 ULP
(tol 1e-14), not bit-for-bit, because float64 summation order differs
(batched-by-edge-column here vs looped-by-representative there) -- this is
recorded in the code as a deliberate, checked tolerance, not a gap.

**Run status: STOPPED, not completed.** Kicked off a background timing probe
(automorphism enumeration via `networkx.GraphMatcher(G,G).isomorphisms_iter()`
+ `stab_orbits`) to measure `|Aut(X^{5,3})|` and the orbit count before
committing to the full T<=3000 propagation. That probe was still inside
`isomorphisms_iter()` after ~15 minutes wall time (RSS ~465 MB, one core
pegged, no output yet -- VF2 isomorphism enumeration apparently costs
noticeably more here than the `O(n_orbits)` steps downstream), so **neither
the automorphism order nor the orbit count nor any depth curve has been
measured yet**. Killed per a mid-task instruction to checkpoint rather than
let it run further. No `results/lumped_b0_*.json` files exist.

Also per that instruction: **Part 1 (committing `shared/orbits.py` /
`tests/test_orbits.py`) was skipped entirely** -- another agent
(`orbits-fix`) owns landing those, fixing a site-to-bit convention bug (audit
finding F117, `families/graphs/lps/auditor_suggestions.md`) first. This
script (`lumped.py`) was written and validated against the CURRENT
(pre-F117) `shared/orbits.py`; it has not been re-checked against the fix.
Whoever resumes this should re-run `_validate_vectorized_matches_dense()`
after F117 lands, and likely re-derive the automorphism-group timing (or
swap in a faster/structural generator set for `Aut(X^{5,3})` -- e.g. seed
`GraphMatcher` from a known symmetry rather than a cold search -- if
`isomorphisms_iter()` remains the bottleneck) before attempting the full
`T=3000` propagation.

## 2026-09-02 -- Handoff

Session done. Landed since the entry above (commits `ccf6118`, `af53bef`,
`e52351f`, `bf8622f`, `a7f0472`, `6030b51`, plus this handoff commit):

- `routes()`, a registry cell, 24+ tests, a theory stub set, and a general
  quaternion embedding so `r ≡ 3 mod 4` works. `X^{5,3}` (`p=5`, `r=3`,
  `PGL(2,3) ≅ S4`, `n=24`, 6-regular, bipartite, diameter 3, girth 4,
  `|Aut|=48` per `networkx` in the survey) is still the only LPS graph below
  `n=2184`. `(13,3)` raises `ValueError` (generator collision).
- Assumption audit in `theory_working_notes.tex`: A1-A6 satisfied; A7
  `[GUARD]` until checked at `n=24`; bipartiteness adds no extra grading
  (reasoned, `[GUARD]`).
- `shared/orbits.py` + `tests/test_orbits.py` landed: Stab(b)-orbit lumping
  for edge-averaged layers, validated to ~1e-15 against the dense route on
  cycle, path, hypercube Q3/Q4, plus two asymmetric fixtures added after
  audit finding F117 (site<->bit convention was reversed; fixed in
  `a7f0472`). 34 tests pass, corruption tooth included.
- `lumped.py`'s vectorized assembly is still validated only at `n=8`, **not
  yet run at `n=24`** -- the `GraphMatcher` stall documented above is still
  the open blocker, unchanged since that entry.
- The four-family reference table (path/cycle/complete/star at `n=24`, rates
  and `additive_strong` scaling) exists only in this session's transcript,
  not in the repo: same-sign `n(1-lambda_1)` at `n=24` -- path 0.2158, cycle
  0.4137, complete 1.1602, star (`n=12`) 0.7664; `additive_strong` is
  `Theta(n^2)` for path/cycle (exponential amplitude) and `Theta(n ln n)` for
  star/complete (polynomial amplitude), per `theory/all_families.tex` §C.
- Hypercube family (`families/graphs/hypercube`) committed and PARKED: user
  deprioritized it (degree unbounded); it remains the validation fixture for
  `orbits.py`.
- User decisions on record: cares mostly about `additive_strong`; bets
  anticoncentration dominates `relative_weak` (symmetric labels matter
  most); the rank-k Krylov code (`shared/solvers.py`, `rank_k_reach.py`) is
  declared BROKEN -- do not use until told; the `n=24` Krylov run was
  stopped and its outputs deleted. User has unspecified tricks for larger
  `n`.

**Blocked / next, in order:**

1. `Aut(X^{5,3})` enumeration: `networkx.GraphMatcher` stalled >15 min at
   `n=24`. Replace with the structural route: PGL(2,3)'s left-regular action
   on itself (24 permutations, derivable from `ensemble.py`'s
   `_group_elements` and the edge convention) is guaranteed in `Aut`; find
   the remaining coset (`|Aut|=48`) by testing candidate maps such as group
   inversion composed with the generator-set symmetries, verifying edge-set
   preservation. Budget: seconds.
2. Run `lumped.py` at `n=24`, `b=0` (all zeros; Stab = full Aut, expect
   ~2^24/48 ≈ 350k orbits), both sectors, depth until local rate flat to
   1e-4 (PATTERN 11); record `n(1-lambda_eff)`, the anticoncentration entry
   rate vs the TVD rate, and check A7 (two closed classes per sector). Speed
   review (`optimizations.md`) says: `canonical_labels`' full-group sweep is
   ~3 s per group element at `n=24` (~160 s for 48) -- iterate generators to
   a fixed point instead; propagation at 350k orbits is cheap, at 8M orbits
   ~26 min for 3000 layers.
3. Then `b` = single-zero and single-one labels (Stab order 2, ~8M orbits,
   ~2.4 GB chain), the `additive_strong` candidates by analogy with
   cycle/complete where the single-zero orbit is the argmax. Compare TVD
   curves across `b` to see which dominates.
4. Put the LPS `n=24` rate and `additive_strong` amplitude against the
   reference table; ask whether the amplitude looks exponential or
   polynomial (only one `n`, so this is a magnitude comparison, not a fit).
5. Open: no route to `lambda_1` outside the Stab(b)-invariant block without
   Krylov; the single-zero chain (Stab order 2) contains nearly all irreps
   and could be eigensolved with `scipy.sparse.linalg.eigs` if needed.
6. Audits filed: F117 (fixed), speed items 1-6 in
   `families/graphs/lps/optimizations.md`, `_agents/TASKS.md` C27-followup.

## 2026-09-02 (later) -- |Aut(X^{5,3})|=1152, first exact n=24 rows, corrected flat rates

- **[VERIFIED] `|Aut(X^{5,3})| = 1152`, not 48.** `autgroup.py`'s structural
  route (left translations by the generating set `S`, right translations by
  the elements of `S` that normalise `S`, and inversion `v -> v^{-1}`, each
  seed individually checked edge-preserving) generates a group of order 1152;
  an independent exhaustive backtracking search over distance-preserving
  bijections (`exhaustive_automorphisms`, which is `Aut` exactly, not a lower
  bound) agrees at order 1152 exactly. The earlier `48` in this file's first
  entry was never measured -- the `networkx.GraphMatcher` search that would
  have measured it stalled and was killed -- and is in fact the `n=8`
  hypercube fixture's group order, transcribed by mistake.
- **[VERIFIED] Generating-set identification.** The 6 canonical generators of
  `S` (the reduced Lipschitz quadruples for `(p,r)=(5,3)`, as elements of
  `PGL(2,3)`) act on the 4 points of `P^1(F_3) = {0,1,2,infinity}` as the 6
  distinct 4-cycles of `S4` -- a single conjugacy class, checked directly by
  computing each generator's action on the 4 points and its cycle type.
  This is exactly the hypothesis `autgroup.py`'s docstring states and is why
  the right-translation seeds cover all of `PGL(2,3)`: `S` a union of
  conjugacy classes means every element normalises it, so `|Aut| = |G|^2 * 2
  / 1` structurally, `|G|=24`, matching `1152 = 24*24*2`.
- **[VERIFIED] `b=0` run, both sectors** (`results/lumped_b0_same.json`,
  `results/lumped_b0_mixed.json`, `Stab(b=0) = Aut`, 18685 orbits by
  Burnside over the 1152 elements, both files agree on `n_orbits`):
  - same-sign: `M_nnz=1089207`, `T_reached=660`, stopped on `tvd < 1e-13`,
    max orthogonality residual `5.9e-15`, max A7 leak `0.0`.
  - mixed-sign: `M_nnz=926651`, `T_reached=640`, stopped on `tvd < 1e-13`,
    max orthogonality residual `5.1e-15`, max A7 leak `0.0`.
- **[VERIFIED] Flat-rate scan fixed and rerun on the stored curves** (no
  re-propagation): `_flat_from` (`lumped.py`) was pulling its tail median
  and flat-window scan from the raw local-rate series, which includes the
  post-`tvd<1e-11` roundoff tail -- float64 noise, not signal -- and both
  the tail median and the window comparison (`rate[idx:]`, not the filtered
  array) let that noise back in even after excluding it from the starting
  index. Fixed by (1) an `exclude` mask on `tvd < 1e-11` applied before the
  tail median, and (2) compacting the rate/depths arrays to the kept indices
  before the window scan, rather than slicing the original array. Recomputed
  from the existing JSON curves (`code_version` bumped 2 -> 3; raw curves
  untouched):
  - same-sign: `flat_rate = 0.046304` from `T=150`, `n(1-lambda_eff) =
    1.08597`. `entry_flat_rate = 0.046299` from `T=224`. `pair_max_flat_rate
    = 0.046299`.
  - mixed-sign: `flat_rate = 0.046294` from `T=143`, `n(1-lambda_eff) =
    1.08572`. `entry_flat_rate = 0.046299` from `T=175`. `pair_max_flat_rate
    = 0.045800`.
  - Matches the expected `r approx 0.04630` in both sectors, `n(1-e^{-r})
    approx 1.086`; the two sectors' TVD rates agree to 5 digits (
    `prop:sectorsim`), and the `entry_at_b` anticoncentration deviation
    decays at the same rate as TVD (both sectors' `entry_flat_rate` lands on
    `0.046299`, matching `pair_max_flat_rate` to 4-5 digits).
  - During the JSON update, `lumped_b0_same.json` was left truncated by a
    crashed write (an `int64` was not JSON-serializable on the first pass);
    repaired by recovering the intact raw-curve prefix (`depths` through
    `local_rate`, all present up to the crash point) and recomputing the
    tail fields and metadata from the pre-crash read -- the raw propagation
    curves were never touched or regenerated, only the JSON container was
    rebuilt around them.
- **[GUARD] Reference-table comparison.** `n(1-lambda_eff) = 1.086` at
  `X^{5,3}`, `n=24`, `b=0`, against the same-sign `n=24` reference values in
  this file's earlier entry: complete `1.1602`, star (`n=12`) `0.7664`,
  cycle `0.4137`, path `0.2158`. LPS's `b=0` rate sits between star and
  complete, closer to complete -- read off, not derived; no claim here about
  where `additive_strong`'s dominant `b` will land (`b=0` is not generally
  the argmax, per the earlier entry's plan item 3, still open).

## 2026-09-02 -- F118 provenance fix (`refit` subcommand) and F119 A7 closed-class check

- **[VERIFIED] F118: `refit` subcommand added to `lumped.py`.**
  `CODE_VERSION` bumped to 3 (matching what the two `b=0` JSONs already
  carried, closing the provenance gap the auditor flagged: the constant and
  the stamped `code_version` disagreed because a prior repair pass bumped
  the JSON but not the constant). `python -m families.graphs.lps.lumped
  refit <path...>` reloads a results JSON, re-derives `flat_rate`, `flat_T`,
  `entry_flat_rate`, `entry_flat_T`, `pair_max_flat_rate`, `lambda_eff`,
  `n_times_one_minus_lambda_eff` from the stored raw curves (`depths`,
  `tvd`, `entry_at_b`, `pair_max`) using the *committed* `_flat_from` and
  `haar_row` -- no re-propagation -- and rewrites the JSON with
  `code_version = CODE_VERSION`. Ran it on both `lumped_b0_same.json` and
  `lumped_b0_mixed.json`: **no field changed** (every re-derived value
  matches the previously stored value to 1e-12 in both sectors). The
  provenance gap is now closed on the value side too, not just the version
  stamp: the committed `_flat_from` demonstrably reproduces the stored
  `n(1-lambda_eff) = 1.086` numbers from the raw curves.
- **[VERIFIED] F119: A7 guard, doc-prescribed closed-class check, added as
  `closed_class_count(chain)`.** Builds the directed graph of nonzero
  entries of the lumped chain's `M`, finds strongly connected components via
  `scipy.sparse.csgraph.connected_components(connection='strong')`, and
  counts how many have no outgoing edge to a different component (a
  structural check, independent of `_forbidden_orbit_mask`/`max_A7_leak`,
  which only checks that mass didn't cross a class boundary under one run's
  own dynamics and cannot see whether more than two true classes exist).
  Cross-checked with a second, independent read: the number of eigenvalues
  of `M` within `1e-10` of 1 via a shift-invert `eigs(M.T, k=4, sigma=1 -
  1e-8)`. Validated first on a small fixture (star `n=6`, both sectors,
  `b in {0,1}`): 2 closed classes / 2 unit eigenvalues in all four cases,
  sizes matching the known decomposition (`{16,16}` same-sign,
  `{31,1}` mixed). Then rebuilt the actual `b=0` lumped chains at `n=24`
  (both sectors, ~9s orbit build + ~9s chain build + ~2-3min
  `closed_class_count` each) and ran it there:
  - same-sign: **2 closed classes**, sizes `[9453, 9232]` (sums to the full
    18685 orbits -- the two `|a|`-parity blocks, as the docstring assumes),
    **2 unit eigenvalues**.
  - mixed: **2 closed classes**, sizes `[18684, 1]` (the size-1 class is the
    all-ones/identity-Pauli orbit, the other 18684 orbits form the second
    class), **2 unit eigenvalues**.
  - Both counts agree with `_forbidden_orbit_mask`'s two-class assumption in
    both sectors and with each other (structural SCC count == unit-eigenvalue
    count).
  - Recorded `closed_classes`, `unit_eigenvalue_count`, `closed_class_sizes`
    in both JSONs via `refit(path, extra=...)` (same rewrite that stamps
    `code_version`).
  - **A7 verdict: [VERIFIED]** on the lumped `n=24`, `b=0` chain, both
    sectors -- 2 closed classes confirmed by construction, not assumed.
- Housekeeping: while testing `refit` on `lumped_b0_same.json` I hit the
  same `int64`-not-JSON-serializable failure the previous incident's note
  describes (`_flat_from`'s `flat_T`/`entry_flat_T` return `numpy.int64`
  from `kept_depths[k]`); this crashed the write mid-stream and corrupted
  the file a second time. Restored via `git checkout` before rerunning
  (the file was already committed in `6cd4fcb`), then fixed `refit` itself
  to cast `flat_T`/`entry_flat_T` to `int` before writing, so this failure
  mode cannot recur through this entry point.

## 2026-09-02 -- Symmetric-label sweep (28 labels, both sectors) and b=0 eigenvector shape

- **Sweep**: `n=24`, `q=2`, 28 labels (top 25 Aut-orbits by `|Stab| >= 48`
  plus `b=0`, all-ones, both bipartition labels, single-one, single-zero),
  55 `(b, sector)` rows, propagated to `T=400`, 1351s total. See
  `results/sweep_summary.json`.
  - Same-sign sector: `b=0` dominates both `tvd` (`1.68e-8` at `T=400`;
    prefactor `A(300) = tvd(300) e^{0.046297*300} = 1.854`) and `pair_max`
    (`2.03e-7`); next are single-one (`A=1.330`), all-ones (`A=1.300`),
    single-zero (`A=1.285`). Every swept label's local rate at `T=200-400`
    is `0.04630-0.04631`.
  - Mixed sector: single-zero dominates `tvd` by ~30x (`7.58e-6` at
    `T=400`, `A(300)=551`, `pair_max=3.4e4`), with local rate `0.0407` at
    `T=200-400` versus `0.0462-0.0463` for the other labels; `b=0ca8a8`
    shows `0.0601` (transient?). A7 verified both mixed classes closed (no
    leak into all-ones), so the slow rate is not a leak artifact -- it must
    be either a genuine slower eigenvalue visible only from low-symmetry
    rows, or a not-yet-converged transient. **Open**: direct eigensolve of
    the `Stab(single-zero)` chains in both sectors (in progress).
  - `additive_strong` (2 * max over sectors, max over swept `b`):
    `2 * 7.58e-6` at `T=400`, from single-zero/mixed.
    `additive_weak` (same-sign only): `2 * 1.68e-8`, from `b=0`.
- **Eigenvector shape** from `b=0` (`results/evec_shape_same.json`,
  `results/evec_shape_mixed.json`, `T=300`): per-label deviation is not a
  function of Hamming weight alone; within a weight class the spread is up
  to the class's own magnitude and is explained by the induced-edge count
  among the ones-set (grouping by it collapses spread 3-10x; bipartition
  split does not). Sign change at `w=6` in the same sector, tracking
  induced edges (0-4 negative, 5-8 positive); between `w=6` and `w=7` in
  the mixed sector. Magnitude falls ~10x per +2 in weight.
  [GUARD: shape read from a `T=300` row, not an eigensolve.]

## 2026-09-02 (later still) -- Direct eigensolve settles the rate; sweep transient retracted

- **[VERIFIED] Direct eigensolve of the exact `Stab(b)`-lumped chains**
  (`eig_lumped.py`, `scipy.sparse.linalg.eigs` on `M.T`, `k=8`), four
  chains at `n=24`, `q=2`: `b=0` (full `Aut`, 18685 orbits,
  `results/eig_b0.json`) and `b=0x7fffff` (single-zero, 48-element point
  stabiliser, 383360 orbits, `results/eig_single_zero.json`), both sectors
  each. Top sub-unit eigenvalue agrees across all four chains to
  `~1e-11`: `lambda_1 = 0.9547578912`. `lambda_2 = 0.9547501868` (split
  `8e-6` from `lambda_1`); `lambda_3 = 0.9425916` (`b=0x7fffff` chains) vs
  `0.9208282` (`b=0` chains -- the coarser full-`Aut` lumping merges more of
  the subleading spectrum, so a smaller `lambda_3` there is expected, not a
  discrepancy). `lambda_1` sits in the trivial isotypic block, present
  already under the full `Aut`. Rate `ln(1/lambda_1) = 0.046297`,
  `n(1-lambda_1) = 1.0858106`.
  [GUARD]: the `lambda_1`/`lambda_2` near-degeneracy is read as the two
  weight-parity closed classes of the same-sign sector each carrying a top
  mode (per the earlier A7/F119 closed-class finding), not verified by
  restricting the solve to one class. Truncation diagnostic
  `D = ln(lambda_1/lambda_3)/ln(1/lambda_1) = 0.277` (single-zero chains),
  vs path `0.099`, cycle `0.100`, complete `0.391` at `n=24`, star `0.755`
  at `n=12`.
- **[VERIFIED] Retraction: the sweep's `0.0407` local rate for
  single-zero/mixed at `T=200-400` was a transient, not a genuine slower
  eigenvalue.** Extending that row to `T=805` shows the local rate drifting
  up: `0.0429` (`T=400`), `0.0443` (`T=600`), toward `0.0463`. A
  least-squares fit of the `T=300` row onto the top-8 lumped eigenvectors
  (from the eigensolve above) is dominated by `lambda_1` in all four
  chains. The previous entry's "genuine slower eigenvalue" open question
  is closed: it was under-converged propagation, not a second timescale.
- **Standing results at `n=24`, `q=2`** (single `n`, no fit possible):
  rate `ln(1/lambda_1)=0.046297` as above; anticoncentration and
  relative_weak dominated by `b=0` among the 28 swept labels
  (`A(300)=1.854` for tvd, same sector); additive_strong dominated by the
  single-zero orbit in the mixed sector (`A(300)=551` on the common rate,
  `2 x 7.582e-6` at `T=400`) -- about 300x the `b=0` same-sign prefactor.
  With one `n`, whether `A` is polynomial (`n^2=576` is suggestive) or
  exponential (path's `4 pi^2 2^n / n^3 = 4.8e4` at `n=24`) cannot be
  decided; both comparators are recorded, neither preferred.
  Eigenvector shape from `b=0` depends on Hamming weight and induced-edge
  count, not weight alone [GUARD, read from a `T=300` row, not the
  eigensolve].
- **Open**: the max over all `2^24` labels (only 28 high-symmetry labels
  swept); a second `n` (none exists for LPS below 2184); the parity-class
  interpretation of the `lambda_1`/`lambda_2` pair; a closed form for
  `lambda_1 = 0.9547579` on `Cay(S4, 4-cycles)`.
- `theory.tex` filled with the `n=24` table and derivation/accuracy
  sections (all cells tagged "n=24 only, no asymptotic form", per-claim
  [VERIFIED]/[GUARD]); `README.md` status line updated to match.

## 2026-09-02 — rank-r sweep validation gate: STOPPED at step 1 (path cross-check)

Task: run `families/rank_r_sweep.py` across path (n=8,10), hypercube
(n=4,8,16), cycle (n=8,12,16), lps (n=24), in that order, gated on step 1
matching cached exact path values to `1e-6` relative. Step 1 failed the
gate, so steps 2-4 (hypercube/cycle/lps) were **not run**.

Commands (both launched via `nohup /usr/bin/time -l ... &`, logs under
`families/graphs/lps/results/rankr_logs/`):
- `python families/rank_r_sweep.py 8 path cycle` -> wrote
  `families/rank_r_sweep_n8.json`. Wall 0.70s real, peak RSS 55.4 MB
  (`maximum resident set size`, `/usr/bin/time -l`). Log:
  `rankr_logs/n8_path_cycle.log`.
- `python families/rank_r_sweep.py 10 path` -> wrote
  `families/rank_r_sweep_n10.json`. Wall 0.70s real, peak RSS 56.0 MB.
  Log: `rankr_logs/n10_path.log`.

Path cross-check, rank 20 (`T_reach_by_r["20"]`, eps=1e-3) vs cached exact:

| n  | sector | driver rank-20 T_reach | cached exact T_reach | source file | rel. diff |
|----|--------|------------------------|------------------------|-------------|-----------|
| 8  | same   | 109.4507692            | 196.6381986 (`exact_same`, route `dense_2n_deviation_row`, notion `additive_weak`) | `graphs/path/results/additive.json` | 4.43e-1 |
| 10 | same   | 154.9408893             | 277.4283100 | `additive.json` | 4.41e-1 |
| 8  | mixed  | 251.9533651             | 252.0292831 (notion `additive_strong`, q=2) | `path__additive_strong__mixed__formula.json` | 3.01e-4 |
| 10 | mixed  | 385.3858379             | 385.9851029 | `path__additive_strong__mixed__formula.json` | 1.55e-3 |

Rank 8 vs rank 20 internal check (same driver run): the two agree with
each other to ~1e-8 relative at n=8/n=10 same sector (legal_ranks include
both 8 and 20 there), so the driver's own rank truncation is not the
source of the gap above — it is fully converged by rank 8 already.

**Gate verdict: FAIL.** Mixed-sector agreement (3e-4 to 1.6e-3 relative)
is in the right ballpark but is not within `1e-6`. Same-sector agreement
is off by ~44%, which looks like a genuine notion mismatch rather than a
numerical-precision issue: `additive.json`'s cached `exact_same` route
picks the row/reference achieving the maximum deviation under an
`additive_weak` (`max_b|u_1| * E_pi|u_1|`, single-mode) formula, while the
sweep's `l1_curve` sums `|w_T(a)|` over one fixed reference row off the
full rank-20 (of 256, at n=8) eigendecomposition — these need not be the
same functional even when both are "exact" in their own route. No file
outside my ownership was touched to investigate further, per scope.

**Per task instructions, stopping here rather than proceeding to
hypercube/cycle/lps.** Files written: `families/rank_r_sweep_n8.json`,
`families/rank_r_sweep_n10.json`, and this note. No `routes()` edit was
needed (hypercube's `valid_n = (4, 8, 16, 32)` was already present).

## 2026-09-02 (cont.) — gate revised (direct-propagation reference, k=8), then steps 2-4

Coordinator correction: the earlier "FAIL" was against the wrong references
(`additive.json`'s `exact_same` is `additive_weak`, a different notion; the
`__mixed__formula.json` file is a fitted asymptotic, not exact). New gate:
propagate the deviation `delta_b - pi` directly through the family's own
exact `matvec` (`shared.solvers.layer_matvec`, the audited applier, no
truncation) for depth ~500 and read `T_reach(1e-3)` by log-linear
interpolation, using the SAME query label `b` the driver uses.

**Driver's query label** (`families/rank_r_sweep.py:248`, unchanged in the
local fork): `b = (1 << n) - 2` (the single-zero label, e.g. `11111110` at
n=8), used for BOTH sectors and for every family run so far (path, cycle,
hypercube, lps) since it is family-independent code in `run_one`; for
`sector='mixed'` it falls back to `b = (1 << n) - 1` only if `pi[b] <= 0`
(not triggered for path/cycle/hypercube at the n's run here). Note this is
one fixed row, not the `additive_strong` max over `b` — a genuinely
different quantity from the cached `_strong`/`_weak` files, which is why
comparing to them was the wrong gate.

Direct-propagation exact check (script: scratchpad `exact_check.py`, dense
`matvec` iterated to depth 500, `eps(T) = sum_a|w_T(a)|`, log-linear
interpolation for `T_reach`), path only, vs the driver's rank-r value:

| n | sector | rank | driver T_reach | exact-direct T_reach | rel. diff |
|---|--------|------|-----------------|------------------------|-----------|
| 8 | same | 20 | 109.4507692409 | 109.4507692409 | 2.8e-11 |
| 8 | mixed | 20 | 251.9533650601 | 251.9533650601 | 1.8e-13 |
| 10 | same | 20 | 154.9408893316 | 154.9408893317 | 8.4e-13 |
| 10 | mixed | 20 | 385.3858378613 | 385.3858378613 | 5.5e-12 |
| 8 | same | 8 (local, k=8) | 109.4507692598 | 109.4507692409 | 1.7e-10 |
| 8 | mixed | 8 | 251.9533650601 | 251.9533650601 | 1.2e-13 |
| 10 | same | 8 | 154.9409083344 | 154.9408893317 | 1.2e-7 |
| 10 | mixed | 8 | 385.3858378701 | 385.3858378613 | 2.3e-11 |

**Gate: PASS**, all four k=8 comparisons well under 1e-6.

Per coordinator: `families/graphs/lps/rank_r_sweep_local.py` created (owned
by this family), forked from `families/rank_r_sweep.py` with `K_PAIRS = 8`,
`ncv` following `eigen_model`'s own default (`min(N_live, max(2*(k+1)+1,
20))`, ~19-20 here) instead of a fixed 43, per-family output files
(`rank_r_sweep_n<n>__<family_tag>.json` under `families/graphs/lps/results/`
so co-running families at one `n` never overwrite), and `--k`/`--sector`
flags. Full list of changes is in the module docstring
("Local changes vs families/rank_r_sweep.py"). `families/rank_r_sweep.py`
itself was NOT edited.

Runs (all `nohup /usr/bin/time -l ... &`, logs under
`families/graphs/lps/results/rankr_logs/local_n<n>_<family>.log`):
- hypercube n=4: same SOLVE FAILED (`k=9 pairs requested >= N_live=8` in
  that parity block -- k=8 exceeds what an 8-state block can supply; not
  patched, reported as-is); mixed OK, T8=31.96, 0.41s, RSS 54 MB.
- hypercube n=8: both sectors OK, 0.31s, RSS 53 MB.
- hypercube n=16: both sectors OK, 13.1s, RSS 124 MB (peak footprint 68 MB).
- cycle n=8/12/16: all OK, 0.32s/0.55s/4.9s, RSS 54/57/119 MB.
- lps n=24: launched detached (pid 29230 python, wrapper pid 29228),
  `nohup ... > rankr_logs/local_n24_lps.log 2>&1 &`. After the one 10-minute
  poll: still running, RSS 333.8 MB, elapsed 11:01, no stdout yet (both
  sectors' `eigsh` had not returned). Not waited on further per
  instructions -- collect later.

`rank_r_sweep_local.py` committed alone (`git add
families/graphs/lps/rank_r_sweep_local.py`) since the gate passed. JSON
outputs and this note left uncommitted.

## Rank-8 route on the Cayley graphs, first figure

Driver `families/graphs/lps/rank_r_sweep_local.py` (k=8 eigenpairs, query
label `b=(1<<n)-2`, both sectors) gated on path `n=8/10` against a direct
dense propagation: agreement `1.2e-7..1.2e-13` relative. Rank-8
`T_reach(eps=1e-3)`, max over sectors: hypercube n=4: 31.96 (mixed only;
same-sector solve refused at `N_live=8`), n=8: 91.70, n=16: 206.36; cycle
n=8: 136.39, n=12: 281.55, n=16: 464.57.

Exact dense propagation (`families/graphs/hypercube/exact_addstrong.py`,
results in `families/graphs/hypercube/results/exact_addstrong.json` and
`families/graphs/cycle/results/exact_addstrong_check.json`) agrees with
rank 8 to `1e-5..1e-8` everywhere except hypercube n=16 mixed: exact
205.044 vs rank-8 206.364, relative `6.4e-3`, while the driver's
`depth_error_bound` for that row is `9.4e-13` -- the bound underestimates
truncation error there even though rank 8 is listed legal **[finding]**.
Filed as a task for the speed/correctness auditors (see `_agents/TASKS.md`).

Provenance note for the cross-family figure: the path series
(`path__additive_strong__mixed__formula.json`) is the closed-form rank-2
eigen-model, status [D], gated against propagation only at `n <= 10`;
complete's series is a fitted depth law; star's is the `stab_orbit_chain`
exact route. Figure: `figures/rank_r_addstrong_cayley.py` ->
`.png`/`.json`, y-axis is gates per site `T/n`.

Hypercube n=32 (`2^32` label states) is out of reach for both the dense and
eigensolve routes; lumping with the single-zero label's stabiliser (order
120) leaves ~36M orbits, beyond the current chain builder.

Result data (rank-8 sweep JSON, exact-propagation JSON, LPS eig/sweep/lumped
JSON) are file_cache: kept on disk under each family's `results/` directory
(`families/graphs/*/results/`) and `.gitignore`d, not committed. Only the
generating scripts and the figure are tracked in git.


# Earlier README text (archived)

# LPS (Lubotzky–Phillips–Sarnak) graphs

**Status:** Settled at `X^{5,3}` (`n=24`, `q=2`): direct eigensolve of the
exact `Stab(b)`-lumped chains (`eig_lumped.py`, `results/eig_b0.json`,
`results/eig_single_zero.json`) gives `lambda_1 = 0.9547579`,
`n(1-lambda_1) = 1.0858`, identical across sectors to ~1e-11
(`prop:sectorsim` confirmed exact on this family). This is the worst-sector top
with no class caveat, and `lambda_2 = 0.9547502` is the odd class's top
(`thm:glperron`, `theory/gap_lower_bound.tex`; both classes solved separately,
`families/graphs/walsh_consequences.py`). `|Aut(X^{5,3})| = 1152`
(structural, `autgroup.py`, confirmed by exhaustive search). Argmax over a
28-label symmetric sweep: `b=0` dominates anticoncentration/relative_weak
(same sector), the single-zero label dominates additive_strong (mixed
sector, prefactor ~300x the `b=0` same-sign prefactor); the sweep's earlier
apparent slower rate for single-zero/mixed was a transient, retracted. See
`theory.tex` for the full n=24 table and `working_notes.md` for the
eigensolve details. Open: no closed form yet for `lambda_1` on
`Cay(S4, 4-cycles)`; no second `n` exists below `n=2184` to fit against.
`ensemble.py` builds `X^{p,r}` (`_validate`, `_lipschitz_quadruples`,
`_generator_matrices`, `group_kind`, `is_bipartite`, `_group_elements`,
`_build`, `n_qubits`, `edges`, `layers`, `LAYER_RULE='edge_averaged'`) and now
also exposes `routes()` (one entry, `dense_2n`, the generic full-`2^n` route
-- no orbit reduction exists for this family yet).  `r = 1 mod 4` is no
longer required (see "General embedding" below); `_build` raises
`ValueError`, rather than returning a wrong graph, when the `p+1` generators
collide on a group too small to hold them (e.g. `(p,r)=(13,3)`).
`tests/test_lps_ensemble.py` checks vertex count, `(p+1)`-regularity,
connectivity, bipartiteness against `group_kind`, the `edge_averaged` layer
shape, and the Ramanujan bound `|lambda| <= 2 sqrt(p)`, for `(p,r) in
{(13,5), (5,13), (5,17), (13,17), (5,3)}`, plus the `(13,3)` `ValueError`
and `(5,3)`'s diameter and girth.
`shared.registry.load(('lps', 'edge_averaged'))` still raises `KeyError`: the
`lps` cell is listed in `families/README.md`'s grid table but `shared/
registry.py`'s `CONNECTIVITIES`/`GRID`/`ACTIVE` have not been updated to
include it -- a `shared/` change, out of this family's scope, needed before
any registry-driven harness can reach this family. Per `families/README.md`,
placed in the `edge-averaged` column: one edge drawn uniformly per layer, one
Haar two-site gate, same layer rule as `complete`/`star`/`path`/`cycle`/`prism`.

**Notation warning, read before writing any code here:** the literature's
usual name for this construction's second prime is `q`. **This project
already uses `q` project-wide for the local qudit dimension**
(`shared/kernels.py`, every other family's `q = 2,3,4,5`). Using the
literature's `q` for anything in this family's code would silently collide
with that. This README renames the construction's two primes `p` and `r`
throughout — `p` unchanged from the literature (it sets the regularity, no
collision), `r` standing in for the literature's `q` (the modulus prime).
Translate on import from any source that writes `(p,q)`; never let the
literature's `q` reach code or theory here.

## Definition

Fix two **distinct odd primes `p`, `r`**, with `p = 1 mod 4` (this sets the
Jacobi four-square parity trick in step 1 and is not relaxed). The
construction (Lubotzky, Phillips & Sarnak 1988, "Ramanujan graphs",
*Combinatorica*; extended below to `r = 3 mod 4` via the general quaternion-
algebra embedding) builds a `(p+1)`-regular Cayley graph `X^{p,r}` in three
steps.

1. **The `p+1` generators, from Jacobi's four-square theorem.** There are
   exactly `p+1` integer solutions of
   `p = a_0^2 + a_1^2 + a_2^2 + a_3^2` with `a_0` odd and positive and
   `a_1, a_2, a_3` even. Each solution is a Lipschitz quaternion of norm `p`.

2. **Reduce mod `r`.** The original paper's route needs `i = sqrt(-1) mod r`,
   which exists only for `r = 1 mod 4`:

   ```
   M(a_0,a_1,a_2,a_3) = [ a_0 + i a_1,   a_2 + i a_3  ]   mod r
                         [ -a_2 + i a_3, a_0 - i a_1  ]
   ```

   **General embedding (any odd prime `r != p`), implemented in
   `ensemble.py`'s `_generator_matrices`:** pick integers `(x, y)` with
   `x^2 + y^2 + 1 = 0 mod r` — always solvable for prime `r` (the sets
   `{x^2 mod r}` and `{-1-y^2 mod r}` each have `(r+1)/2` elements out of
   `r`, so they intersect) — and reduce each quadruple via

   ```
   M(a_0,a_1,a_2,a_3) = [ a_0 + a_1 x + a_3 y,   a_1 y - a_2 - a_3 x ]   mod r
                         [ a_1 y + a_2 - a_3 x,  a_0 - a_1 x - a_3 y ]
   ```

   This is a quaternion-multiplication homomorphism (`M(q_1) @ M(q_2) =
   M(q_1 q_2)`, verified numerically over random quaternions at `r = 3, 5, 7,
   11, 13, 19`) and reduces to the `r = 1 mod 4` matrix above at `y = 0, x =
   i`. `ensemble.py` keeps the original `i = sqrt(-1)`-based formula for
   `r = 1 mod 4` (so every graph built there is bit-for-bit unchanged) and
   uses the general `(x,y)` form only for `r = 3 mod 4`.

   In both cases, `det M = a_0^2+a_1^2+a_2^2+a_3^2 = p mod r` for every
   generator — `p != 0 mod r` since `p != r`, so every `M` is invertible and
   the images in `PGL(2,r)` are a `p+1`-element symmetric generating set `S`
   (no self-inverse element, since `p` is not itself a square of a rational).
   `S` generates a genuinely `(p+1)`-regular, simple graph **unless `p+1` is
   comparable to `|PSL/PGL(2,r)|`**, in which case distinct generators can
   collide at a vertex (e.g. `(p,r)=(13,3)`, `p+1=14 > |PSL(2,3)|=12`);
   `_build` detects this by checking the resulting degree sequence and
   raises `ValueError` rather than returning an under-regular graph.

3. **Pick the group by a quadratic-residue test.** Whether `S` lands in
   `PSL(2,r)` or only in `PGL(2,r)` turns on whether `det = p` is a square
   mod `r`:
   - **`p` a quadratic residue mod `r`:** `S subset PSL(2,r)` (after
     rescaling by `1/sqrt(p) mod r`). `X^{p,r} = Cay(PSL(2,r), S)`,
     `(p+1)`-regular, non-bipartite, on `|PSL(2,r)| = r(r^2-1)/2` vertices.
   - **`p` a quadratic non-residue mod `r`:** `X^{p,r} = Cay(PGL(2,r), S)`,
     `(p+1)`-regular, **bipartite**, on `|PGL(2,r)| = r(r^2-1)` vertices.

   The bipartite/non-bipartite split is a structural fact about the graph, not
   an implementation footnote — it changes what a layer's Haar-gate ensemble
   looks like (edges only ever cross the two parts in the `PGL` case) and
   should be carried into `ensemble.py` when this family is implemented.

**Why this construction, and not an arbitrary `(p+1)`-regular Cayley graph:**
the point of LPS is that `X^{p,r}` is **Ramanujan** — every eigenvalue
`lambda` of the adjacency matrix other than the trivial `+-(p+1)` satisfies
`|lambda| <= 2 sqrt(p)`, the Alon–Boppana bound, so these graphs are
asymptotically optimal expanders. The proof routes through the Ramanujan
conjecture for weight-2 holomorphic forms (Eichler/Deligne, via the
Jacquet–Langlands correspondence) applied to the `p+1` generators' free
structure as Hecke operators — not a spectral computation on the graph
itself. `X^{p,r}` also has large girth, `>= (4/3) log_p N` for `N` the vertex
count — no short cycles, which was part of the original motivation (best
known explicit large-girth expanders at time of publication).

## `n` means qubit count, resolved

Settled by the user: **`n` always means the number of qubits**, project-wide.
Here the constructor's natural parameters are the two primes `(p, r)`, not a
single integer, and the qubit count falls out as the vertex count:

```
n(p, r) = r(r^2-1)/2   if p is a quadratic residue mod r      (PSL case)
n(p, r) = r(r^2-1)      if p is a quadratic non-residue mod r  (PGL case)
```

`n` is realized only at the discrete values this formula produces for valid
`(p, r)` — there is no `X^{p,r}` at an arbitrary qubit count, unlike every
other `graphs/*` cell. **The natural growth axis is: fix `p` (it sets the
regularity `p+1`, i.e. it plays the role a `graphs/*` family's own fixed
structural parameter plays), and grow `r` over odd primes `!= p`** (any
residue mod 4, since the general embedding above lifts the old `r = 1 mod 4`
restriction) — growing `p` instead would change the regularity at every
step, i.e. hop between different `(p+1)`-regular families rather than
growing one of them. Not yet decided: which small `p` to fix as the working
family (`p=5` is the smallest available, being the smallest prime `= 1 mod
4`). With `r = 3 mod 4` now allowed, the smallest member of the `p=5` family
is `X^{5,3}` (`p=5` a quadratic non-residue mod `r=3`, `PGL` case,
`n = 3*(9-1) = 24`), ahead of the next-smallest `X^{5,13}` (`PGL`,
`n = 13*(169-1) = 2184`).

## Notes for later generalization (not part of the base construction above)

The original LPS paper requires `r = 1 mod 4`; this is no longer a
restriction here — see the general `(x,y)` embedding in the Definition above,
which handles `r = 3 mod 4` directly (verified as a quaternion-multiplication
homomorphism, and load-bearing tested via `tests/test_lps_ensemble.py`'s
`(5,3)` and `(13,3)` cases). Morgenstern (1994) additionally extended the
construction to prime-power `r` (not just prime `r`); that further extension
is not implemented here and is recorded so it isn't rediscovered from
scratch if prime-power `r` turns out to matter for the numerics.

## Aliases elsewhere

`LPS graphs`; `Ramanujan graphs` (LPS is one construction among several —
Ramanujan is the spectral *property*, not synonymous with this family); the
graph is denoted `X^{p,q}` in the original paper and in most literature,
**with the literature's `q` being this README's `r`** — see the notation
warning above.

## Files

- `ensemble.py` -- the construction (`_validate` through `_build`), plus
  `n_qubits`, `edges`, `layers`, `LAYER_RULE`, and `routes()`.
- `tests/test_lps_ensemble.py` (repo-level `tests/`, not under this folder --
  see `CONVENTIONS.md`) -- the checked-in version of the docstring's
  "VERIFIED, not just implemented" claim.
- `theory.tex` -- statement of results; currently a stub, no results yet.
- `theory_working_notes.tex` -- derivations, assumptions, open questions;
  currently a stub.
- `optimizations.md` -- family-specific tricks; currently a stub.
- `working_notes.md` -- the long append-only record; currently a stub.
- `auditor_suggestions.md` -- correctness/speed findings; currently a stub.

Not yet present: `reference/`, `results/`. Per `families/README.md`'s
per-family convention, these are created on first use.


# Profiling notes (moved from optimizations.md)

## Speed/stability audit of `shared/orbits.py` at LPS target scale (n=24, |G|<=48, 72 edges, up to 8M orbits, chain nnz up to ~2e8, up to 3000 layers)

*Sammy Speedster, 2026-09-02. `python` 3.14.7,
numpy 2.5.2, scipy, Apple M2, 24 GiB. Load 9.4-16.7 (1-min avg) at measurement
time — below the box's worst (>200), but not idle; single-shot small-n timings
below are not contention-proof the way a repeated-call comparison would be, say
so plainly. Measured at n<=20 per instructions; n=22/24 points below are two
short (3-27s) single calls run to directly answer the reach question, not a
full sweep — flagged inline. `shared/orbits.py` is not edited by me.

| finding | measured | projected at target | verdict |
|---|---|---|---|
| `canonical_labels`, per-group-element cost | `bit_permute` alone: 8.3/16.8/140/722/3032 ms at n=16/18/20/22/24 (cyclic gens, single call, warmed) | n=24, `\|G\|`=48: ~3.03s/element x 48 ~= **146-162s** (linear-in-`\|G\|` check: `\|G\|`=8 measured directly at **26.98s**, `x6 = 162s`) | **[speed] breaches the 120s cap on its own**, before `build_lumped_chain` or propagation even start |
| `build_lumped_chain`, Python-loop assembly | 5.0-5.5 us/(rep x edge), flat across n=16/20 and edge count 24/72 | 8e6 orbits x 72 edges x 5e-6s ~= **2880s (48 min)**; even at the low end, 350k orbits x 72 x 5e-6 ~= **126s**, already over cap | **[speed] breaches the cap at every orbit count in the stated range, not only the top end** |
| vectorized assembly (edge-outer-loop, numpy over all reps per edge, `np.concatenate` into `coo`) | prototyped in scratch, exact match to the original (`abs(M_vec - M_orig).max() < 1e-10`, sparsity-pattern identical): 14.3x / 13.6x / 20.2x / 11.2x speedup at (n,edges) = (16,24)/(16,72)/(20,24)/(20,72); n=20,72-edge: 1.75s vs 19.6s | scaling exponent from n=16->20 (72 edges) is ~1.10 in orbit count (mildly superlinear, likely `orbit_of[a]` cache misses on a 2^24-entry lookup table); 8e6 orbits x 72 edges -> **~350-400s**, still over cap alone | **[speed] necessary but not sufficient** — needs pairing with edge-orbit grouping (below) |
| edge-orbit grouping (not yet prototyped, but the file already has `canonical_edges` for exactly this) | n/a | `canonical_edges(edges, stab)` on 72 edges under a `\|Stab\|`-order group collapses the inner loop by up to `\|Stab\|`-many duplicate edges (bounded, family-dependent); combined with vectorization this is the only route that plausibly clears the cap at 8M orbits | **[speed] the actual fix, not vectorization alone** — the file's own docstring flags "no edge-orbit grouping" as the trade it made for correctness-over-speed; that trade needs revisiting at this scale |
| memory of the *unvectorized* assembly loop, before any sparse conversion | not measured directly (would OOM the box); reasoned from CPython object sizes | `rows_idx`/`cols_idx`/`vals` are plain Python lists of boxed `int`/`float` (list pointer 8B + object header+payload ~24-32B each) accumulated one scalar at a time via `.append()`. At 200M nonzeros that is **~90-100 bytes/entry x 3 lists ~= 18-20 GB of pure Python-object overhead**, before `coo_matrix` even copies them into typed arrays | **[speed+stability] a memory wall independent of runtime**, and the vectorized numpy-array-of-arrays-then-`concatenate` version above removes it as a side effect (numpy int64/float64 buffers throughout, ~12 bytes/nonzero pre-conversion) |
| propagation, `d = d @ chain.M`, CSR vs CSC | CSR: 7.51 ms/step, CSC: 8.42 ms/step at nnz=2.89M (n=20, 72 edges, mixed) — CSR is not slower for the row-vector-times-matrix convention this code uses; scipy handles the transpose-view internally either way | at nnz=2e8 (~69x the measured nnz), linear scaling gives **~0.52 s/step**; x3000 layers = **~1560s (26 min)** for one `(n,q,sector,b)` propagation | **[speed] the single largest cost in the whole pipeline**, and CSR-vs-CSC is not the lever — depth is. Same shape as SP-K's finding on `graphs/path`/`graphs/cycle` ("the cap binds on depth, not state space"); a rank-`k` Krylov compression of `chain.M` (already built in `shared/solvers.py::RankK` per those notes) turns 3000 sequential matvecs into `k` matvecs plus O(1)-per-depth Ritz readout, and should be tried here before trying to shave the matvec constant |
| dynamic range, `tvd`/`pair_max` in `lumped_row_curve` | measured n=20, mixed, q=3, 24 edges, 52488 orbits, min `pi_mass`(>0) = **1.32e-17** (already far below the `2^-24 ~ 6e-8` heuristic in the task description — some orbit masses are exponentially smaller than the naive floor). `tvd` (positive-part sum, 52488 terms) floors at **1.96e-15** by depth ~1000 and stays flat there for 200+ further layers (a genuine roundoff floor, not physical decay — visible as the curve going flat then failing to keep dropping). `pair_max` tracked smoothly down to 3.1e-10 by depth 1180 with **no floor visible yet** at that depth — i.e. I did not reach the regime where it goes noisy | at 8M orbits (~152x the terms summed into `tvd`), a floor that scales with the number of summed terms projects to **~3e-13** — close enough to the stated "decays to 1e-13" target that late-depth `tvd` points risk sitting *in* the roundoff floor, not above it. `pair_max`'s risk is structural, not yet witnessed: it is `max_o \|d_o/pi_mass_o\|` and the smallest `pi_mass` will only get smaller at n=24 (both the `2^-24` base and orbit-specific rarity), so once some orbit's `d_o` decays into that orbit's own roundoff floor, dividing by its tiny `pi_mass_o` can produce an arbitrarily large **spurious** `pair_max` that has nothing to do with the true worst-case ratio | **[stability] a floor risk, not yet a demonstrated failure** — I pushed depth past where `tvd` floors and `pair_max` was still clean; I did not push far enough (would need n=24 exact chains, unreachable at n<=20 with the same `pi_mass` structure) to see `pair_max` actually go noisy. Flag as open, recommend the implementer floor `pair_max`'s denominator support at a level tied to the propagation's own roundoff budget (e.g. `pi_mass_o > C * n_orbits * eps`), not merely `pi_mass_o > 0`, and report whichever `pi_mass`-support cut was used next to any `pair_max` curve |
| memory of the finished chain (`M` in CSR) | n=20, 72 edges: nnz=2.89M, well within budget | 2e8 nnz x (8B float64 + 4B int32 indices) = **2.4 GB**, acceptable against the ~8 GiB working ceiling other audits have used on this box | **[ok]**, but `sp.coo_matrix(...).tocsr()` holds the COO triplet arrays and the CSR arrays simultaneously during conversion — a transient **~2x** on top of the 2.4 GB (and, per the row above, the *pre*-conversion Python-list version transiently needs ~20 GB, not 2x) |

### Ranked recommendations

1. **[speed, highest payoff] `build_lumped_chain`: vectorize the edge-outer
   loop over all reps at once (numpy bit ops + `orbit_of` fancy-indexing,
   accumulate into numpy arrays, single `coo`->`csr` at the end), and add
   edge-orbit grouping via the file's own `canonical_edges` under `Stab_G(b)`.**
   Vectorization alone measured 11-20x and is necessary but insufficient (still
   ~350-400s projected at 8M orbits); edge-orbit grouping is needed to clear
   120s. This also fixes the ~20 GB Python-list memory blowup as a side effect.
2. **[speed] `canonical_labels` at `\|G\|` near 48: replace the full-group
   sweep with the fixed-point relaxation against generators that the function's
   own docstring already names as the documented alternative for large `\|G\|`.**
   Measured group-element cost (~3s at n=24) means the 48-pass sweep alone is
   146-162s, over budget before anything else runs. Not prototyped by me here
   (scratch was scoped to n<=20 with two short exceptions); the docstring's
   claim that min-relaxation converges to the same fixed point is sound
   (monotonicity of elementwise min) but its convergence *rate* (number of
   sweeps to fixed point) was not measured and should be, on the actual LPS
   generator sets, before relying on it.
3. **[speed, largest single cost] Propagation: do not run 1000-3000 sequential
   sparse matvecs against a ~2e8-nnz chain in one script.** Projected ~26 min
   at that scale, mechanically identical to the `graphs/path`/`cycle`
   depth-binds-the-cap shape SP-K already found and fixed with `RankK` in
   `shared/solvers.py`. Reuse that route rather than re-deriving a lumped-chain
   version of the same fix.
4. **[stability] `pair_max` in `lumped_row_curve`: the `pi_mass_o > 0` support
   cut is not the right floor.** Measured min nonzero `pi_mass` already at
   1.3e-17 at n=20 (mixed); `tvd`'s own roundoff floor was measured at 1.96e-15
   (52488 terms) and projects to ~3e-13 at 8M terms, uncomfortably close to the
   family's target "decays to 1e-13". Any orbit whose `pi_mass_o` is smaller
   than the propagation's roundoff floor divided by the target ratio will read
   a `pair_max` that is pure noise. Not demonstrated failing (I could not push
   depth far enough at n=20 to see it go noisy), but the mechanism is real and
   the fix is cheap: floor the support test on something tied to `n_orbits *
   eps`, and report that cutoff next to any `pair_max` curve.
5. **[ok, no action] Finished-chain CSR memory (2.4 GB at 2e8 nnz) and
   CSR-vs-CSC for the propagation matvec (7.5 vs 8.4 ms/step, not a real
   lever) are both fine as written.**

### Cross-check against `families/graphs/lps/lumped.py` (not the file I was asked
to review, but the sole caller of `shared/orbits.py` at this scale, and it
independently confirms two of the above)

`lumped.py` already vectorizes the assembly (`_build_lumped_chain_vectorized`,
validated to ~1 ULP against `shared.orbits.build_lumped_chain` on an n=8
fixture) — recommendation 1 above is already applied at the family level, and
its own working-notes entry states the stock loop timed "~1.5s/2000 reps" and
"extrapolated to ~260-400s for the full orbit set" — independent confirmation,
same order of magnitude as my 126-2880s range measured directly.

**What is not yet addressed, and looks live**: `lumped.py`'s `main()` calls
`stab_orbits(n=24, aut_gens, b=0)` — i.e. `canonical_labels` at `\|G\|=48`,
recommendation 2's exact case — and then propagates **both** sectors to
`T_MAX=3000` in the same script, un-chunked. `families/graphs/lps/results/`
is empty and I found no wall-time record in `working_notes.md`, so this script
has apparently not been run to completion. Projected cost from the numbers
above: `canonical_labels` alone ~146-162s, plus ~14s vectorized build, plus
~50ms/matvec-step x 3000 x 2 sectors ~= 300s propagation — **on the order of
500-600s total, well over the 120s cap, in one script**, before any Krylov fix
is applied. This is worth flagging to whoever runs `lumped.py` next before
they hit it live: split into a `canonical_labels`/`stab_orbits` script that
checkpoints `(reps, counts, orbit_of, stab)`, a build script that checkpoints
`chain.M`/`pi_mass`, and a chunked propagation script per `PATTERN.md`'s
"chaining many short scripts is fine" — rather than discovering the breach at
the top of a >500s run.
