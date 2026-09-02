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
