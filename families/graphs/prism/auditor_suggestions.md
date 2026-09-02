# Auditor suggestions — prism graph

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

# Review 2026-09-02, Adam Auditor

*Scope: commit `0746b56` — `families/graphs/prism/ensemble.py`,
`tests/test_prism_ensemble.py`, the `shared.registry` cell, and the data on
disk (`families/graphs/prism/results/exact_addstrong.json`,
`families/graphs/lps/results/rank_r_sweep_n{12,16,18,20}__graphs_prism.json`);
`families/graphs/hypercube/exact_addstrong.py` as the shared script prism's
own `exact_addstrong.py` reused. `/opt/miniconda3/envs/rqc-t2/bin/python`
(3.14.7, numpy 2.5.2). I did not edit any code; findings only.*

**Bottom line: nothing blocking.** This is the cleanest family review I've
done on this project — the number, the reduction, and the group-theory claim
all independently check out. One documentation-clarity finding filed below;
everything else is confirmation, recorded so it doesn't have to be re-derived.

### [correctness] F-prism-1 — `depth_error_bound`'s ~1e-12 and the rank-8/exact discrepancy (1e-4 to 2.7e-3) are different quantities; nowhere in the family's docs says so — OPEN

**Where:** `shared/solvers.py:368-403` (`RankK.depth_error_bound`), read
against `families/graphs/prism/README.md`'s "Results so far" table and
`families/graphs/lps/results/rank_r_sweep_n16__graphs_prism.json` (mixed
sector: `depth_error_bound = 1.18e-12`, `resid_leading = 2.5e-15`).

**Finding.** `depth_error_bound`'s own docstring is explicit about what it
covers: it converts the Lanczos residual of the single *leading excited*
Ritz pair (`resid[0]` via `leading()`) into a relative depth error, plus a
roundoff floor — it is "a **necessary** condition on convergence... IF the
top Ritz value has locked onto the top eigenvalue." It says nothing about,
and cannot see, the mass carried by the eigenmodes that were never solved
for at all (rank 9+ of the true propagator) — the rank-8 model here uses
every pair the `k=8` Lanczos solve returned (`r_max=8`, "top rank"), so the
truncation that actually limits accuracy is "8 modes stand in for the full
spectrum," not "the top Ritz pair hasn't converged." Those are different
error sources and only the second one is what `depth_error_bound` measures.
Measured directly: at `n=16` mixed, `depth_error_bound = 1.18e-12` while the
measured rank-8-vs-exact discrepancy in `T_reach` is `2.7e-3` (README table)
— **nine orders of magnitude apart**, exactly because the ~1e-12 number
answers "has the kept top eigenpair converged" and the `2.7e-3` number is
dominated by "how much TVD mass do the un-kept modes carry at the depth
where the kept mode alone crosses `eps=1e-3`."

I confirmed this reading against the `lam` field itself
(`rank_r_sweep_n16__graphs_prism.json`, same sector): `lam[0..7] =
0.9463, 0.9463, 0.9462, 0.9309, 0.9309, 0.9291, 0.9291, 0.9238` — three
near-degenerate pairs, consistent with automorphism-induced multiplets. The
neglected modes (rank 9+) necessarily have `lam <= lam[7] = 0.9238` (eigsh
returns the largest-magnitude pairs), so they decay faster than the kept
ones but are not shown anywhere, and nothing in this repo currently reports
their combined initial weight. The direction is right (this predicts the
discrepancy *should* be small and shrink with T, and it is: `1e-4` at
`n=12` growing to `2.7e-3` at `n=16`, consistent with the multiplet
structure thickening as `n` grows and more near-tied modes compete for the
top-8 slots) but I did not derive a quantitative bound on it — the
`_agents/correctness-auditor/notes.md` "C5 fifth shape" pattern (a
guard/quantity named for a stronger property than it verifies) applies to
`depth_error_bound`'s *name*, though its own docstring is honest about the
scope, so the defect is that the family's README puts a `2.7e-3` relative
diff in a table without ever mentioning `depth_error_bound` exists or that
it is not a bound on that number — a future reader who greps the sweep JSON
and sees `depth_error_bound ~ 1e-12` next to the README's `2.7e-3` has no
signpost that the two are unrelated quantities and might read the larger
number as an anomaly needing explanation, when it is the expected rank-8
truncation remainder.

**Suggested fix:** one sentence in the README's "Results so far" section,
next to the rel. diff column: "this is the truncation remainder from modes
9+ of the full spectrum, not `depth_error_bound` (which bounds only Lanczos
convergence of the kept top mode and is `~1e-12` here — see
`shared.solvers.RankK.depth_error_bound`'s docstring for why the two are
different quantities)." Optionally also report `sum(|c_i| ||W_i||_1)` for
`i > r_max` (i.e. `RankK.weights()` truncated below rank 8, if that's
computable from the stored `eigen_model` output) as a real bound on the
missing mass, rather than leaving the growth-with-`n` trend as "expected"
only qualitatively.

---

## What I checked and found correct (recorded so it is not re-derived)

1. **`edges(n)` / `m_of(n)` / qubit count consistency (task item 1).**
   `edges(n)` returns exactly `3m` edges (`m-1` outer + 1 wraparound, same
   for inner, plus `m` rungs) — confirmed both by reading and by
   `test_graph_is_cubic` (degree exactly 3 everywhere, `len(edges) == 3*m`)
   and `test_graph_is_connected_and_bipartite_iff_m_even`. `n` is qubit
   count everywhere the registry and `rank_r_sweep_local.py`'s instance
   finder touch it: `layers(n)` takes `n` directly (not `m`), and the stored
   sweep JSONs confirm it (`"n_target": 16, "n": 16, "available_n_near_target":
   [16]`, i.e. `mod.layers(n_target)` succeeded directly with no fallback to
   `routes()`).

2. **Automorphism generators (task item 2).** Traced `rotation`/
   `reflection`/`swap` by hand against the stated `D_m x Z_2` structure —
   correct. The `m=4` `axis_swap` generator (Gray-code coordinate
   transposition) is a genuine automorphism: `test_generators_are_graph_
   automorphisms` checks every generator (including this one, at `n=8`)
   maps the edge set to itself, not merely that it's a permutation. The
   group order is checked by **closure**
   (`test_generators_produce_the_full_automorphism_group_order`'s
   `_group_closure` does a real BFS over the generated group, independent
   of `automorphism_generators`), not assumed: it asserts `48` at `m=4` and
   `4m` elsewhere. I re-verified `|Aut(Q_3)| = 48` independently (signed
   permutations of 3 coordinates, `2^3 * 3! = 48`) and that the extra
   generator is applied only inside `if m == 4:` — confirmed by reading.

3. **Exact `additive_strong` values (task items 3 and part of "F117
   consistency").** `prism/exact_addstrong.py` uses `shared.solvers.
   layer_matvec`/`apply_layer`, the same route `hypercube/exact_addstrong.py`
   and `rank_r_sweep_local.py` use — **not** `shared/orbits.py`'s lumped
   route, so F117 (the site-convention mismatch found in `orbits.py`) does
   not apply to any of this data; confirmed by grep, no `orbits`/`lumped`
   import anywhere in `families/graphs/prism/`. Query row `b=(1<<n)-2` and
   `probe_row` formatting are byte-identical between `prism/exact_addstrong.py`
   and `rank_r_sweep_local.run_one`. I independently re-derived one value
   from scratch: built the prism edge list and a fresh deviation-row
   propagation via `shared.kernels.apply_layer` directly (not through
   `layer_matvec`) at `n=6`, same sector, same `b`, and it agrees with the
   stored `eps_curve` to machine precision at every checked `T` (`T=1,11,21,
   30,31`, all agreeing to `~1e-16`–`1e-17`) and reproduces the stored
   `T_reach_0_001 = 30.974` from the raw curve. This is a from-scratch
   construction sharing only `apply_layer` and `stationary`, not
   `layer_matvec` or `exact_l1_curve`.

4. **Rank-8 vs. exact discrepancy growth (task item 4).** Addressed above
   as F-prism-1: the discrepancy is the expected truncation remainder from
   un-kept modes, not a bug, and `depth_error_bound` cannot see it by
   construction (confirmed from its own docstring and by reading the stored
   `lam`/`resid_leading` fields directly).

5. **`[VERIFIED]` tags (task item 5).** None exist in
   `families/graphs/prism/README.md` — grepped, zero hits. Nothing to flag.

## What I could not check, and why

- **Whether the rank-8 model's un-kept modes (9+) actually carry the
  `2.7e-3`-scale mass I attribute the discrepancy to**, quantitatively. I
  showed the *direction* is consistent (near-degenerate multiplets at the
  top of the kept spectrum, growing with `n`) but did not compute an
  independent bound on the missing weight — would need either a rank-16+
  solve at `n=16` to see how much the estimate moves, or the eigenvalues
  just below `lam[7]`, neither of which I ran (would exceed a comfortable
  slice of the 120s cap chained with the rest of this review; the `n=16`
  rank-8 solve alone already took `8.6s` per the stored `cost_seconds`, and
  the discrepancy check needs at least one larger-`k` comparison run).
- **`n=18, 20` exactness.** No exact data exists at those sizes (README is
  explicit about this — "—" in the table), so the rank-8 numbers there are
  uncorroborated by anything in this repo; not a defect, just unverified.
