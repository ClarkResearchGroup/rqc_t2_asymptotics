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
