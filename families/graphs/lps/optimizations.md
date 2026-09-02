# Optimizations — LPS graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

Nothing yet.

## Speed/stability audit of `shared/orbits.py` at LPS target scale (n=24, |G|<=48, 72 edges, up to 8M orbits, chain nnz up to ~2e8, up to 3000 layers)

*Sammy Speedster, 2026-09-02. `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7,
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
