> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — random regular graphs

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

## 2026-09-02 ~22:00-23:06 UTC (18:00-19:06 EDT) -- n~30 approximation survey: Recon done (5/5), Prototype phase died (0/5, session limit)

**Provenance.** A 10-agent `Workflow` run ("find and prototype approximate
methods for `additive_strong` at n~30"), two phases: Recon (5 agents) then
Prototype (5 agents: fourier-degree-truncation, cavity/Bethe, MC bracket,
sparse/thresholded state, Krylov-in-reduced-space). Recon completed 5/5 with
substantial findings (below). **Every Prototype agent failed identically,
immediately**: `"You've hit your session limit · resets 10:40pm
(America/New_York)"` -- a quota, not a crash or a bug. So the actual
candidate methods were never built or compared; only the survey/verification
groundwork exists. All of it lived only in ephemeral scratch
(`scratch/
a9c69608-bb5a-4c7b-9519-9755d0fb6682/scratchpad/approx30/`, plus the workflow's
own structured output at `.../tasks/wnackpavy.output`) and was transcribed
here from that scratch before it could be lost. **The Prototype phase has not
been re-run; nothing below has been used to pick or build an actual n=30
route yet.**

### Headline correction to the informal framing that started this: fixed-small-k Fourier truncation does NOT hold up

A dedicated `degree_profile.py` run (matrix-free, gated against production at
n=6,8; results at n=8..14, both seeds, both sectors) measured the one
question that mattered: does a fixed degree cutoff `k` keep resolving the
slow eigenvector as `n` grows? **No.** Averaged over the top-6 non-trivial
modes, `cum<=6` (the L2 mass captured at degree `<=6`) falls **0.96 (n=8) ->
0.93/0.94 (n=10) -> 0.77/0.82 (n=12) -> 0.65/0.66 (n=14)** -- monotone
degrading, both seeds. The sharper number: the *mean Fourier degree* of the
exactly-propagated deviation `h_T` at `T=T_reach`, divided by `n`, sits in a
roughly **flat band ~0.35-0.45 across n=8..14** rather than shrinking --
i.e. the typical surviving degree scales like `c*n`, not like a constant. A
crude 4-point linear extrapolation of `avg cum<=6` crosses zero near
`n~27`. Naive reading: by `n=30` you'd need `k` around 10-14 to keep the
coverage this data had at `n=8` with `k=6`. That badly undercuts the
"k=4..6 dimensions (32k/174k/768k) are trivially in RAM" framing this task
started from -- those dimensions are for a `k` this data says is too small
by `n=30`, and the dimension at `k~10-14` (partial sum of binomials,
`n=30`) was not computed here but is much larger. **This is the decisive
question the earlier pastedump flagged as "being measured right now,"
and the measurement came back unfavorable for the fixed-k version of the
idea.** (Open: whether a `k(n)` that *grows* with `n`, e.g. `k~0.4n`, still
buys a useful sub-`2^n` dimension at `n=30` -- not computed.)

One real structural win survives this, though: `verify_structure.py` /
`degree_profile.py` found an exact similarity `D_full = diag((-1)^|S|)` with
`D_full . K_mixed . D_full = K_same` (same graph) -- the pi_full-symmetrized
spectra of the two sectors are **identical to machine precision** (max diff
3e-15 to 6e-15 over the top 16 Ritz pairs, n=8..14). This independently
confirms the theory doc's `prop:sectorsim`/`prop:mixedparity` (already
proven, `theory/convergence_reductions.tex:1087,1163`) specifically on this
family, and means: whatever route is eventually built, the mixed-sector
*rate* is free once the same-sector rate is known -- the ~2x gap in
measured `T_reach` between sectors is entirely an amplitude effect, not a
different eigenvalue.

### Structural checks (S1-S6 from the task brief): mostly confirmed, two premises corrected

- **(S1) TRUE, exact.** The same-sector layer *is* the parity-preserving
  heat-bath sampler for Bernoulli(1/4)^n, independently re-derived (not by
  calling `edge_kernel`), matching `shared.kernels.apply_layer`'s dense
  output to 2e-16..4e-16 at every `n` tested. (A convention bug was caught
  and fixed while re-deriving this independently -- `shared.kernels._spread`
  uses `edge_transfer = edge_kernel.T` internally, a documented trap in its
  own docstring; embedding `edge_kernel` un-transposed gives a spurious
  0.05-0.13 "discrepancy" that is pure bookkeeping, not physics.)
- **(S2) TRUE, exact.** `pi_full(a) = 3^{n-|a|}/4^n` is exactly stationary
  for the same-sector layer (residual ~1e-16..1e-17, i.e. float noise) and
  satisfies detailed balance.
- **(S3) the "spectrum doubling" claim is FALSE, and matters.**
  `diag(parity)` commuting with `K` is TRIVIAL (K is exactly parity-block-
  diagonal, so this is automatic) -- but the substantive claim, that the
  even- and odd-block spectra are then equal, is **measurably false**:
  `max|sorted(eig_even) - sorted(eig_odd)|` = 0.131 (n=4), 0.070 (n=6),
  0.026 (n=8), 0.015 (n=10) -- shrinking with `n` but 12+ orders above
  float noise, so a real (if closing) structural gap, not an artifact.
  Separately: every non-trivial eigenvector checked (idx 2..7, n=8..14) has
  self-overlap `<u.P, u> = +-1` to 1e-15, i.e. each is *already* parity-pure
  rather than pairing with an independent partner -- the informal "doubling"
  picture was the wrong mental model; what actually happens is two
  near-but-not-exactly-degenerate eigenvalues, one per parity block (e.g.
  n=14 seed0: 0.944928 vs 0.942016, gap 0.0029).
- **(S4), (S5), (S6-degree bound): TRUE, exact/tight.** Fourier basis
  orthonormal under `pi_full` to 1e-16; the one-edge same-sector 4x4 block
  matches the claimed matrix to 1.1e-16 (eigenvalues {1,1,0,0}); the mixed-
  sector analogue was *derived* (not assumed) and is identical to the
  same-sector block except one off-diagonal sign flips; the degree-change-
  by-at-most-1 / at-most-4-targets bound holds tightly (measured max 3
  targets, never exceeding the bound; max degree change exactly 1).
- **Mixed-sector "product measure only approximately stationary, O(4^-n)
  defect" premise: FALSE, and the truth is better than the approximation.**
  Measured defect is machine-precision zero (1e-17), twelve orders below
  the anticipated `4^-n` scale. Reason, verified directly on the dense
  matrix: the all-ones label is not just absorbing but **exactly
  unreachable** from every other state (every row of `edge_kernel(q,
  'mixed')` except row 11 has a structural zero in column 11), so the state
  space splits into two exactly non-interacting closed pieces and `pi_full`
  restricted to the complement is *exactly* stationary there -- no
  correction term needed at all for the Fourier route.

### The n=20 `(1-lambda)*n` anomaly flagged by the earlier pastedump: resolved, not a bug

Ruled out: ARPACK/rank-8 non-convergence (residual 4.9e-15 at n=20, same
order as n=12/16/18). What actually happens: the n=20 seed0 rank-8 top
eigenvalue (0.972049) is real and well-converged but has **near-zero
overlap with the probe row** `b=(1<<20)-2`, so it never appears in the
propagated `eps(T)` curve. A direct tail-slope fit on the *exact* curve
gives `lambda ~ 0.959402`, matching ARPACK's **third**-largest eigenvalue
(0.958334) to 0.11% -- the same agreement order the fit shows against the
true top eigenvalue at n=12/16/18. **Standing warning for any rank-k/
eigen-truncation route on this family: rank modes by `|lambda * u(b)|`
overlap with the actual query, not by `|lambda|` alone**, or a real decay
rate can be silently reported that never governs the observable at a given
probe. Excluding this resolved case, `(1-lambda)*n` (tail-slope fit) settles
into a 0.77-0.90 band (same sector) / 0.50-0.75 (mixed) over n=12-20 -- not
flat, no other discontinuity in the n=6-20 dataset.

### Exact-route reach, measured (not the earlier order-of-magnitude estimate)

`T_reach(1e-3)` vs `n` fits **linear**, not `n ln n` (linear residual 7.8/
12.6 same/mixed vs 9.3/16.6 for `n ln n`, over n=6..20/18): same-sector
`T_reach ~ 9.71*n - 22.95`; mixed `T_reach ~ 20.12*n - 55.69`. Reach table
against the 120s cap: n=18 fits both sectors comfortably (6-17s, 86-97MB).
n=20 same fits with 25-33% headroom (82-91s); **n=20 mixed does not fit**
(a 100s guard stopped both seeds at eps~0.19-0.21, nowhere near 1e-3;
completing needs an estimated 165-180s). n=22 needs ~400-440s (same) to
~700-900s (mixed) even with sustained-rate corrected timings. **RAM is
never the binding resource through n=24** (measured peak 625MB, 61% of the
1GB cap) -- wall-clock is, and short microbenchmarks understate true cost
by 1.5-2.4x due to measured thermal throttling on this machine after
80-100s of sustained compute. RAM only becomes binding around **n=26**
(~1.94GB extrapolated). `float32` is validated safe well below eps=1e-3
(gated bit-for-bit against on-disk `exact_addstrong.json` at n=14/16; max
relative error on `T_reach(1e-3)` is 1e-7 to 1e-8) and halves state memory
for free.

### Other routes surveyed and ruled out for this family specifically

- **MPS/tensor-network** (`families/brickwork/tn.py`): structurally
  inapplicable -- the engine raises on any non-disjoint (mixture-over-edges)
  gate set, which is exactly what `edge_averaged` is. The general
  mixture-over-edges variant was already built once upstream and archived
  for being 90-700x slower than dense CSR (unclear if that measurement was
  on a graph this unstructured, though). Static-graph treewidth is small
  (heuristic upper bound 5-8 at n=24-30) so a treewidth obstruction doesn't
  rule this out in principle, but the *dynamical* question (does the
  deviation state's entanglement stay bounded under this mixing, the way it
  does for brickwork) was not tested and is the load-bearing unknown if
  anyone wants to revisit this route from scratch.
- **Orbit-lumping** (`shared/orbits.py`, the mechanism that gets LPS/Cayley
  to n=24): dead end here -- measured automorphism group is essentially
  trivial (1-4 automorphisms found by isomorphism search) at n=16,20,24,30,
  vs LPS's 1152. No exploitable symmetry.
- **Closed-form/transfer-matrix**: no prospect -- even `prism` (genuine
  cyclic symmetry) failed to close a rung-transfer-matrix ansatz
  (`families/graphs/prism/theory_transfer_matrix.tex`), so a graph with
  essentially no symmetry has less chance still.

### Theory-doc facts that should inform whatever gets built next

- **`prop:l1computable`** (`theory/approximations.tex:3293`) is an existing,
  unused, *computable* certified bound on additive/l1 truncation error --
  built only from a retained-projector diagonal, the retained eigenvalues,
  and one chi^2 diagonal at depth `2T`. It replaces the naive `C_tail`
  constant, which the theory doc itself already proves is uncomputable
  (`rem:ctail`). This is the bound any n=30 Galerkin/degree-truncation
  route should report against, not an ad hoc estimate -- and there's a
  documented prior bug in an earlier version of this exact formula
  (`rem:l1computable_fix`) that silently understated error by 2 orders of
  magnitude in a near-degenerate case, worth guarding against explicitly
  given S3's near-degenerate pairs above.
- **`prop:nocutinside`**: for an l1/additive readout, truncating *inside* a
  near-degenerate cluster is catastrophic (cited example: 3.9e5x relative
  error). Directly relevant here given the measured near-degenerate top
  pairs (e.g. n=12 seed1, gap 0.0004) -- any fixed-`k` cut needs a
  `g_in`/`g_out` cluster check at the chosen `k`, not just a coverage
  number.
- **A7 (which `pi_b`/Haar-reference row) has never been checked on this
  family** -- it's carried on the "inherited by reasoning, not evidence"
  entry in `theory/convergence_reductions.tex`'s coverage table, and
  `random_regular` postdates that table entirely.
- **A relevant prior from a structurally similar family**:
  `OPTIMIZATIONS.md` records that on `graphs/path`/`cycle` (same
  `edge_averaged`-family layer rule), the mixed-sector `additive_strong`
  notion needed **rank 6-14** for 1e-13 accuracy, not rank 1 -- consistent
  with this session's degree-profile finding that the needed truncation
  order grows, not a fixed small constant.

### Next step, unresolved

The actual Prototype phase (build and compare the 5 candidate n=30 methods)
never ran. Resuming needs either (a) waiting for the session-limit reset
(~22:40 EDT, 2026-09-02) and re-running the same `Workflow` (its Recon
results are cached), or (b) using the corrected picture above -- especially
the "degree scales like ~0.4n, not a constant" finding -- to size a
narrower prototype (e.g. a growing-`k` Galerkin route, sized against the
real partial-binomial-sum dimension at `k~10-14`, `n=30`, gated with
`prop:l1computable`) before spending prototype budget on the original
fixed-small-k framing.

## 2026-09-02 (session continuation) -- rank-8 filled n=18/20 seeds 0-2; n=22 seed0 over cap

Code committed (a702a65): `ensemble.py`, `exact_addstrong.py`, registry cell,
tests. Numerics this pass, `d=3`, `eps=1e-3`, fixed probe site
`b=(1<<n)-2`, `T/n = max(same, mixed)/n`:

Exact (n=6..16, seeds 0-3, all present from prior session):
n=6 T/n 10.08 (9.65-10.22); n=8 12.26 (11.97-12.42); n=10 15.16
(13.01-17.26); n=12 16.53 (13.86-18.58); n=14 16.32 (14.38-19.57);
n=16 16.40 (15.54-17.56) -- mean/min/max over seeds.

Rank-8 (this pass, filled the gaps -- n18 seed2, n20 seeds1-2, n22
seed0): n=18 T/n mean 16.60 (15.68-17.74), walls 51.8/50.9/32.6s
(seeds 0/1/2). n=20 T/n mean 20.35 (19.89-20.65), walls 234.2/192.6/
184.9s. **n=22 seed0: hit the 600s cap (foreground run, exit 143 at
10m0s) -- recorded over cap, not retried; seeds 1-2 skipped per plan.**

Rank-8 vs exact, n=12/16 seed0: agreement to 0.00-0.10% relative
(n=12 same 92.88 vs 92.89, mixed 166.30 vs 166.30; n=16 same 129.47
vs 129.46, mixed 248.55 vs 248.31).

Girth/gap at n=6,8 (all 4 seeds): n=6 girth 3 (seeds 0,2,3) or 4
(seed1), 2nd|ev| 2.00 (girth-3) or 0.00 (girth-4, seed1's graph is
bipartite-adjacent-looking by coincidence of the rejection sample),
Ramanujan bound 2.83, all satisfy it. n=8: girth 3 all seeds,
2nd|ev| 2.41-2.56, bound 2.83, all satisfy.

Site-choice spread (max over single-zero sites minus fixed site,
from `site_sweep`) at n<=12: essentially 0 at n=6 (edge-transitive
instance), then real and growing with n -- n=8 spread 0-1.5, n=10
0-9.3, n=12 0-26.7 (T units), seed- and sector-dependent, no
monotone pattern; fixed-site reporting is not interchangeable with
argmax-site reporting once n exceeds ~8.

No exact runs added at n>16 or seeds 4-5 this pass -- time went to
closing the rank-8 gaps and the n=22 attempt instead (per the task's
stated order, exact seeds 4-5 was the last, "if time permits" item).
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (14 row(s), `families/graphs/random_regular/results/argmax_check.json`)

- n=8 seed=0 same: single-zero is NOT the argmax: true max T_reach=78 (label: all-zero) vs probe T_reach=53 (ratio 1.472x)
- n=8 seed=0 mixed: single-zero (this site) IS the argmax (T_reach=100, tied with the global max)
- n=8 seed=1 same: single-zero is NOT the argmax: true max T_reach=78 (label: all-zero) vs probe T_reach=53 (ratio 1.472x)
- n=8 seed=1 mixed: single-zero is NOT the argmax: true max T_reach=100 (label: single-zero at site 0 (weight-1 Pauli)) vs probe T_reach=98 (ratio 1.020x)
- n=10 seed=0 same: single-zero is NOT the argmax: true max T_reach=129 (label: all-zero) vs probe T_reach=96 (ratio 1.344x)
- n=10 seed=0 mixed: single-zero is NOT the argmax: true max T_reach=172 (label: single-zero at site 4 (weight-1 Pauli)) vs probe T_reach=168 (ratio 1.024x)
- n=10 seed=1 same: single-zero is NOT the argmax: true max T_reach=129 (label: all-zero) vs probe T_reach=86 (ratio 1.500x)
- n=10 seed=1 mixed: single-zero (this site) IS the argmax (T_reach=173, tied with the global max)
- n=12 seed=0 same: single-zero is NOT the argmax: true max T_reach=113 (label: all-zero) vs probe T_reach=93 (ratio 1.215x)
- n=12 seed=0 mixed: single-zero is NOT the argmax: true max T_reach=170 (label: single-zero at site 1 (weight-1 Pauli)) vs probe T_reach=167 (ratio 1.018x)
- n=12 seed=1 same: single-zero is NOT the argmax: true max T_reach=160 (label: all-zero) vs probe T_reach=97 (ratio 1.649x)
- n=12 seed=1 mixed: single-zero is NOT the argmax: true max T_reach=225 (label: single-zero at site 5 (weight-1 Pauli)) vs probe T_reach=223 (ratio 1.009x)
- n=16 seed=0 same [Method B, eigen k=8]: single-zero is NOT the top label: ratio max/probe amplitude = 2.928, top label = weight-15 (zeros at sites [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15])
- n=16 seed=0 mixed [Method B, eigen k=8]: single-zero is NOT the top label: ratio max/probe amplitude = 1.876, top label = single-zero at site 8 (weight-1 Pauli)


## 2026-09-02 max-over-sites reporting: exact_addstrong.py --maxsite, rank8_maxsite.py

Motivation (`argmax_check.py`, `results/argmax_check.json`): on random
d-regular instances the mixed-sector argmax label over the FULL `2^n` label
set is (with rare exceptions) a single-zero (weight-1 Pauli) label, but the
SITE it sits on varies by instance -- the fixed probe `b = (1<<n)-2` (bit 0
clear, "site 0") underestimates `T_reach` by 0-2.4% at `n<=12` and the
top-label amplitude by up to 1.9x at `n=16`. From this pass on,
`additive_strong` for this family is reported as the MAX OVER SINGLE-ZERO
SITES, not the fixed site-0 probe (see `README.md`).

Note: the SAME-sector TRUE global argmax is the *all-zero* label (per
`argmax_check.py`), not a single-zero one -- out of scope here, which only
ever compares the `n` single-zero labels against each other in both
sectors, per the task's framing.

### Exact route (`exact_addstrong.py --maxsite`, `dense_2n_maxsite`, batched
propagation of all `n` single-zero rows), `n=6..16` even, seeds `0..3`, both
sectors -- `results/exact_addstrong_maxsite.json`

T/n, mean (min-max) over the 4 seeds; spread% = (T_reach_max_over_sites -
T_reach_site0)/T_reach_site0, mean (min-max) over seeds:

| n  | sector | T/n site0        | T/n max-over-sites | spread%          |
|----|--------|-------------------|---------------------|------------------|
| 6  | same   | 5.12 (4.97-5.16)  | 5.12 (4.97-5.16)    | 0.00 (0.00-0.00) |
| 6  | mixed  | 10.08 (9.65-10.22)| 10.08 (9.65-10.22)  | 0.00 (0.00-0.00) |
| 8  | same   | 6.48 (6.35-6.55)  | 6.53 (6.46-6.55)    | 0.71 (0.00-1.77) |
| 8  | mixed  | 12.26 (11.97-12.42)| 12.31 (11.97-12.43)| 0.43 (0.00-1.57) |
| 10 | same   | 8.19 (7.30-9.57)  | 8.43 (7.30-9.57)    | 2.72 (0.00-10.89)|
| 10 | mixed  | 15.16 (13.01-17.25)| 15.38 (13.26-17.25)| 1.47 (0.00-2.30) |
| 12 | same   | 8.21 (7.74-9.06)  | 8.75 (7.74-10.10)   | 6.36 (0.00-13.92)|
| 12 | mixed  | 16.53 (13.86-18.57)| 17.36 (14.15-20.73)| 4.85 (0.71-12.01)|
| 14 | same   | 8.07 (7.70-8.46)  | 8.43 (7.71-9.67)    | 4.30 (0.14-14.41)|
| 14 | mixed  | 16.31 (14.38-19.57)| 16.37 (14.48-19.62)| 0.33 (0.00-0.72) |
| 16 | same   | 8.16 (8.06-8.24)  | 8.26 (8.11-8.45)    | 1.22 (0.17-2.70) |
| 16 | mixed  | 16.40 (15.53-17.56)| 16.68 (16.08-17.58)| 1.78 (0.00-3.74) |

Spread is noisy and seed-dependent, not monotone in `n` (matches the
`n<=12` site-sweep already on record in `results/exact_addstrong.json`),
but is real and never negative: the max-over-sites `T/n` is >= the site-0
`T/n` at every `(n, seed, sector)` checked, as it must be by construction.

### Rank-8 route with site selection (`rank8_maxsite.py`, `k=8`),
`n=16,18,20`, seeds `0,1,2` (`n=16` also cross-checked against the exact
route above) -- `results/rank8_maxsite_n<n>_seed<seed>.json`

| n  | seed | sector | T/n argmax | T/n fixed | spread% | argmax site | ecc | local girth |
|----|------|--------|-----------:|----------:|--------:|-------------:|----:|-------------:|
| 16 | 0 | same  | 8.10  | 8.09  | 0.14  | 9  | 4 | 4 |
| 16 | 0 | mixed | 16.09 | 15.52 | 3.68  | 7  | 4 | 5 |
| 18 | 0 | same  | 8.53  | 8.29  | 2.99  | 14 | 4 | 5 |
| 18 | 0 | mixed | 17.87 | 17.74 | 0.77  | 9  | 4 | 3 |
| 18 | 1 | same  | 7.96  | 7.95  | 0.19  | 11 | 3 | 6 |
| 18 | 1 | mixed | 15.86 | 15.68 | 1.15  | 11 | 3 | 6 |
| 18 | 2 | same  | 8.19  | 8.16  | 0.42  | 13 | 4 | 5 |
| 18 | 2 | mixed | 16.88 | 16.38 | 3.06  | 17 | 4 | 4 |
| 20 | 0 | same  | 10.14 | 8.50  | 19.33 | 13 | 4 | 3 |
| 20 | 0 | mixed | 22.67 | 20.50 | 10.62 | 12 | 4 | 3 |
| 20 | 1 | same  | 8.84  | 8.85  | -0.10 | 9  | 5 | 3 |
| 20 | 1 | mixed | 20.01 | 19.89 | 0.59  | 4  | 5 | 3 |
| 20 | 2 | same  | 10.16 | 8.60  | 18.14 | 10 | 5 | 4 |
| 20 | 2 | mixed | 23.12 | 20.65 | 11.93 | 17 | 5 | 5 |

Spread is again noisy and seed-dependent -- `n=20` seeds 0 and 2 show large
(10-19%) same-sector spreads, seed 1 shows essentially none (-0.1%, within
the route's own rank-8-vs-exact noise floor) -- so this is a per-instance
effect, not a systematic function of `n` alone.

### n=16 cross-check: exact max-over-sites vs rank8 site-selected, seed 0

| sector | exact T_reach(max-over-sites) | exact argmax site | rank8 T_reach(argmax site) | rank8 argmax site |
|--------|-------------------------------:|--------------------:|-----------------------------:|---------------------:|
| same   | 129.69 | 10 | 129.64 | 9 |
| mixed  | 257.86 | 4  | 257.46 | 7 |

`T_reach` VALUES agree to <0.2% (same 0.04%, mixed 0.15%), well inside the
rank-8-vs-exact tolerance already established elsewhere in this family's
notes (0.00-0.10% at `n=12/16` for the fixed-site route). The argmax SITE
differs between the two routes at both sectors -- consistent with several
sites carrying near-degenerate amplitude at `n=16` (Method B's `amp(b)`
proxy, used by `rank8_maxsite.py` to pick a site without evaluating
`T_reach` at all `n` sites, can pick among close competitors) rather than a
route error: the rank-8 route's own `T_reach` at ITS chosen site is within
the agreement band of the exact max, not below it by any meaningful margin.

### Argmax-site local diagnostics (degree is always `d=3`, so eccentricity
and local girth -- shortest cycle through the site, via `rank8_maxsite.
local_girth` -- are the site-varying quantities recorded instead)

> **SUPERSEDED (2026-11-07, F-tree-3):** this table and the "no detected
> correlation" conclusion below evaluated the diagnostics at vertex `k`
> instead of vertex `n-1-k`. See the 2026-11-07 entry at the end of this file.

`n=16`, all 4 seeds, exact route's argmax site vs the fixed site-0:

| seed | sector | argmax site | ecc | local girth | fixed site ecc | fixed site local girth |
|------|--------|-------------:|----:|-------------:|-----------------:|--------------------------:|
| 0 | same  | 10 | 4 | 3 | 4 | 4 |
| 0 | mixed | 4  | 4 | 4 | 4 | 4 |
| 1 | same  | 2  | 4 | 5 | 4 | 4 |
| 1 | mixed | 11 | 4 | 4 | 4 | 4 |
| 2 | same  | 13 | 3 | 5 | 4 | 3 |
| 2 | mixed | 0 (=fixed) | 4 | 3 | 4 | 3 |
| 3 | same  | 4  | 3 | 5 | 4 | 3 |
| 3 | mixed | 15 | 3 | 5 | 4 | 3 |

`n=18,20` rank8 argmax sites (from the table above): eccentricity 3-5,
local girth 3-6, spanning most of the range instance diameters allow, with
no consistent direction relative to the fixed site.

**No detected correlation** between the argmax site and either local
invariant: argmax sites are neither uniformly higher- nor lower-eccentricity
than the fixed site, and local girth at the argmax site ranges from BELOW
the global girth (girth 3 at `n=16` per `instance_info`, matching some
argmax sites) to well above it (girth 6 at some `n=18` argmax sites). Since
degree never varies on a regular graph, whatever selects the argmax site is
presumably encoded in the eigenvector overlap (Method B's `amp(b)`) rather
than in these two simple graph-local statistics -- consistent with
`rank_r_sweep_local.py`'s and `argmax_check.py`'s own framing of the
readout as a spectral, not combinatorial, quantity.

---

## Seed-count expansion, 2026-09-02/03 -- parallel driver, `run_seeds.py`

Goal: shrink seed-to-seed SEM of the max-over-sites `additive_strong` `T/n`
curve. Applied F-rr-speed-1 from `optimizations.md` (batched `maxsite_row`
in `main()`'s `n<=12` site sweep -- clean diff, `tests/
test_random_regular_ensemble.py` 26/26 pass unchanged, spot-checked
n=6 seed=0 same: site0 == max_over_sites to 1e-13, as it must for a
vertex-transitive-looking small instance).

Added `families/graphs/random_regular/run_seeds.py`: a `ProcessPoolExecutor`
driver over `(n, seed)` jobs, up to `--workers` concurrent, each job a
separate `subprocess.run(..., timeout=600)` (Python-level cap -- this box
has neither `timeout` nor `gtimeout` on PATH, checked). Two new/changed
pieces in `exact_addstrong.py`: `--maxsite-job --n <n> --seed <seed>` runs
ONE `(n, seed)` job (both sectors) and writes its own file under
`results/exact_maxsite/n<n>_seed<seed>.json` -- safe for concurrent
processes, unlike `--maxsite`'s `_save_maxsite` read-modify-write of the
single shared `exact_addstrong_maxsite.json`. `run_seeds.py --merge`
rebuilds that shared file from every per-job file (idempotent, same schema).
`rank8_maxsite.py` already wrote one file per `(n, seed)` (both sectors
inside), so it needed no change.

**Bug found and fixed en route**: the first 6-worker exact-route batch put
6/8 `n=16` jobs OVER the 600s cap (they had been ~5-9s/`(n,seed,sector)`
pair at `n<=14`, no reason to expect `n=16` alone to 10x that). Cause:
numpy's `eigvalsh` (Apple Accelerate/vecLib) spawns its own thread pool per
process, so 6 concurrent single-"threaded" Python processes were actually
oversubscribing far past 6 OS threads on an 8-core box. Fix: `run_seeds.py`
sets `OMP_NUM_THREADS=MKL_NUM_THREADS=OPENBLAS_NUM_THREADS=
NUMEXPR_NUM_THREADS=VECLIB_MAXIMUM_THREADS=1` in each child's env. This
alone cut the 6-way-concurrent `n=16` wall from ">600s (over cap)" to
"548-590s" (still tight) -- worker count still matters at `n=16`; the two
final holdouts finished in 156-168s once dropped to 2 concurrent workers.
No numerical change (env only gates BLAS thread count, not results) --
confirmed by diffing `T_reach_max_over_sites` for the jobs that succeeded
under both the unthrottled 6-worker attempt and the throttled reruns:
identical to the values already on record (n=16 seed 10/11, which finished
under the ORIGINAL unthrottled run, match the merged file's numbers this
notes entry's table is built from).

At `n=20` (rank-8 route), two seeds (3, 5) exceeded the 600s cap even at
`--workers 1` (no contention at all) -- these are genuine per-instance
ARPACK cost outliers, not a driver artefact, and were skipped per the
house over-cap rule rather than forced through with a longer cap. `n=20`
therefore has `k=6` seeds (0,1,2,4,6,7), not 8.

### Campaign run: exact max-over-sites, seeds 4-11, `n=6,8,10,12,14,16`
(48 jobs) + rank-8 site-selected, seeds 3-7, `n=18,20` (10 jobs, combined
with the pre-existing seeds 0-2 on disk for `n=18,20` -> 8 seeds at `n=18`,
6 at `n=20` after the two `n=20` over-cap skips)

Max over sectors, max over sites, `T/n` per seed -- `results/
summary_maxsite.json`:

| n  | k | mean T/n | SEM   | min    | max    |
|----|---|----------|-------|--------|--------|
| 6  | 8 | 10.149   | 0.071 | 9.653  | 10.220 |
| 8  | 8 | 12.909   | 0.574 | 11.350 | 15.428 |
| 10 | 8 | 13.658   | 0.573 | 12.578 | 17.255 |
| 12 | 8 | 15.028   | 0.525 | 13.241 | 17.980 |
| 14 | 8 | 16.759   | 0.718 | 15.111 | 21.592 |
| 16 | 8 | 17.535   | 0.553 | 16.090 | 21.004 |
| 18 | 8 | 18.193   | 0.707 | 15.860 | 22.565 |
| 20 | 6 | 19.235   | 1.297 | 15.679 | 23.117 |

**`n=18 -> 20` rise, revisited.** With 3 seeds (0,1,2), the earlier note
recorded a `16.9 -> 21.9` rise. With 8 seeds at `n=18` and 6 at `n=20`, the
means are `18.19 -> 19.24` -- the rise shrinks from `~5.0` to `~1.0`, well
under 1 SEM at either `n` (0.707, 1.297). The 3-seed rise does NOT survive:
it was largely driven by seeds 0 and 2 happening to be high-`T/n` instances
at BOTH `n=18` and `n=20` (mixed-sector `T/n`: seed 0 is 17.9/22.7, seed 2
is 16.9/23.1) while the newly added `n=20` seeds 4, 6, 7 (17.0, 16.9, 15.7)
sit well below the `n=18` mean -- consistent with large per-instance
variance at this size, not a systematic size-dependent rise.

**Wall time.** 6 `run_seeds.py` invocations total (1 initial exact batch +
2 retries fixing the over-cap/threading issue, 1 initial rank8 batch + 2
retries for `n=20`'s over-cap jobs): driver wall summed `5536s` (~92 min).
Sum of the 56 successful jobs' own walls (the serial-equivalent cost) is
`7215s` (~120 min) -- a modest ~1.3x net speedup, diluted by the
diagnose-and-retry overhead above; the clean, well-configured batches (e.g.
the `n<=14` exact sweep, 40 jobs in `<100s` total at 6 workers) show much
closer to the `optimizations.md` F-rr-speed-2 projection (~4-6x) once BLAS
threading was pinned to 1 and worker count matched to instance size.

`figures/rank_r_addstrong_cayley.py` re-run (unedited): confirms
`random_regular $d=3$: exact, max over sites` at 6 `n` points and `random_
regular $d=3$, max over sites` (rank-8) at 3 `n` points, using the expanded
data on disk; wrote `figures/rank_r_addstrong_cayley.png`/`.json`.

**numba dispatch integrated, 2026-09-03.** `optimizations.md`'s F-rr-speed-3
handoff ("proposed integration, not applied") is now applied: `shared/
kernels.py::apply_layer` gained a module-level `USE_NUMBA` flag (default
`True` iff `shared.kernels_numba` imports, overridable with
`RQC_USE_NUMBA=0`/`1`) that dispatches to `kernels_numba.apply_layer_numba`
only when every gate set in the layer is a single edge and the mixture is
exactly uniform (`_uniform_single_edge_layer`); anything else (a multi-edge
gate set, or an explicit non-uniform `probs`) falls straight through to the
unmodified `_spread` path, unchanged. A `RQC_NUMBA_THREADS` env var (default
1, i.e. `parallel=False`) gates numba's own `prange` path; off by default per
the handover's "parallel off unless asked" instruction. Gate:
`tests/test_kernels_numba.py` extended with `test_apply_layer_dispatch_
matches_spread` (random_regular n=12, path n=8, both sectors, `USE_NUMBA`
True vs False on the *whole* `apply_layer` call, < 1e-14 relative) and
`test_apply_layer_multi_edge_gateset_ignores_numba_flag` (a 2-edge product
gate set, brickwork-style, confirmed to route through `_spread` under both
flag settings and agree). Full suite: `873 passed, 14 skipped` (no
`--timeout` flag available in this env's pytest; ran to completion at
138s), no prior-passing test broken.

**End-to-end measurement, `exact_addstrong.py --maxsite-job --n 16 --seed
0`, both sectors, single-thread BLAS pinned in both runs (this session had
10+ other concurrent agent processes on the machine, so treat as directional
not a tight constant):**

| sector | numba off | numba on |
|--------|-----------|----------|
| same   | 23.2 s    | 29.0 s   |
| mixed  | 73.8 s    | 47.5 s   |
| total (both sectors, one process) | 97.0 s (97.66 s wall incl. startup) | 76.5 s (77.37 s wall incl. startup) |

Net **~1.26x** end-to-end at this `n`, both sectors combined -- smaller than
the 1.4x-24x per-layer multiplier the F-rr-speed-3 section measured, because
`exact_addstrong`'s wall is not 100% `apply_layer` (readout, batching over
sites inside `maxsite_row`, and Python overhead outside the kernel loop all
dilute it) and this run was on a contended machine. `same` sector went
slightly *slower* under numba in this single noisy run (23.2 -> 29.0 s) while
`mixed` dropped by more than a third (73.8 -> 47.5 s) -- consistent with the
optimizations.md table's own note that single-run numbers moved by up to 4x
under this session's load; a clean re-measurement on an idle machine would
narrow this, not contradicting the direction (numba wins on average).

---

## Growth-form fit, g(n) = T(eps=1e-3)/n (2026-09-03)

**This is a fit exercise, not a derivation** (PATTERN.md 11, 22-25 in
spirit). New script `families/graphs/growth_fits.py` (not committed, per
house rule) fits five forms -- (a) `a+b ln n`, (b) `a+b sqrt(n)`, (c)
`a+b n^p` (free `p`), (d) `a+b ln n + c (ln n)^2`, (e) `a+b n` -- to
`g(n) = T_addstrong(eps=1e-3)/n` (additive_strong = max over sectors of max
over sites), weighted by SEM where available (random_regular, over seeds)
and by ordinary least squares otherwise (prism, cycle: one deterministic
instance per n, no seed spread). Output:
`families/graphs/random_regular/results/growth_fits.json`.

**random_regular (d=3, n=6..20, seeds 4-11 canonical set, 6-8 seeds/n; n=18,20
via the rank-8 route):** best form by AIC is (a) ln n: `a=-3.167, b=7.434`,
chi2/dof=0.325. But the AIC gap to (b) sqrt(n) is only 1.89 (`a=-1.498,
b=4.761`, chi2/dof=0.640) -- "substantial support" for both by the usual
dAIC<2 convention, i.e. **not a decisive separation yet**. (c) n^p converged
to `p=0.0015` (degenerate -- essentially a log in disguise, chi2/dof=0.390,
dAIC=2.00) and (d) ln n + (ln n)^2 barely improves on (a) (dAIC=1.997) with a
small negative curvature term (`c=-0.078`). (e) linear-in-n is clearly
excluded (dAIC=7.75, chi2/dof=1.62). LOO at n=18: ln n predicts 18.36 vs
actual 18.19; sqrt predicts 18.87. LOO at n=20: ln n predicts 19.09 vs actual
19.24; sqrt predicts 19.85. ln n tracks the held-out points slightly better
in both cases, consistent with (but not proof of) the AIC ranking.

**Separation estimate:** extrapolating the fitted (a) and (b) curves and
holding SEM fixed at the current n=20 value (1.30, a conservative floor since
more seeds would shrink it further) as a proxy for future SEM, the two
curves differ by 3*SEM only at **n* approx 38** -- roughly double the current
max n. Confirms the weak dAIC=1.89 above: n<=20 genuinely cannot separate
ln n from sqrt(n) at this noise floor; would need instances out to n~40 (at
comparable seed count/SEM) to do so cleanly.

**prism (n=6..20, n=18,20 from rank-8 sweep, r_max=8; open per registry):**
best form is (d) `ln n + (ln n)^2`, decisively (dAIC to next-best (c) n^p =
6.6, to (b) sqrt(n) = 15.2, to (e) linear = 13.9, to (a) ln n = 30.4). (c)
n^p gives `p=0.761`. Both winners curve upward faster than either pure ln n
or sqrt(n) -- consistent with prism's known open status; this fit does not
resolve it, just characterizes the n<=20 curvature. LOO at n=18/20: all five
forms predict within ~0.2-0.7 of actual, (a) ln n undershoots most
(17.25 vs 17.59 at n=18; 17.86 vs 18.50 at n=20).

**cycle (n=8,12,16 only -- no n=18/20 data on disk):** only 3 points, so the
k=3 forms (c, d) have 0 dof (exact interpolation, chi2=0) and are not
meaningfully comparable to the k=2 forms by AIC here -- flagged in the JSON.
Among the k=2 forms, (b) sqrt(n) has the lowest chi2/dof (0.0057) vs (e)
linear (0.117) vs (a) ln n (0.238) over just these 3 points. **This
numerically "prefers" sqrt(n) over linear, which is the opposite of the
known-correct combinatorial answer** (cycle's lightcone is a true 1D
diameter ~n/2, so T ~ n is the exact asymptotic, not a fit artifact) --
with only 3 points and no SEM, 2-parameter curve families are essentially
unconstrained and this comparison has no statistical power. Not a finding
about cycle's asymptotics, just a demonstration that this fit pipeline needs
more than 3 points (or n=18/20 cycle data) to recover a known answer -- an
honest negative result for the "control" check as specified, not swept under
the rug.

**Lightcone / diameter comparison (random_regular):** pooled over all
(n, seed) pairs, `g_seed` regressed on instance diameter (from
`ensemble.instance_info`, d=3 so expected diameter ~ log_2(n)): pearson
r=0.931, R^2=0.867, slope 2.69 (gate-units per unit diameter). So g(n) is
reasonably linear in the *actual instance diameter* -- tighter than the
sqrt(n)-vs-ln(n) question above, since diameter itself has per-instance
scatter around log_2(n) that g tracks.

**Mixed/same ratio, constant in n?** Coefficient of variation of the
mean mixed/same T_reach ratio across n: random_regular 0.064, prism 0.082,
cycle 0.056 -- all under 10%, i.e. **yes, roughly constant in n** for all
three families over this range (no systematic drift visible against the
per-n noise).

## 2026-09-03 ~05:00-09:10 EDT -- d=4, d=5 exact max-over-sites, lightcone MC, degree-vs-expansion-class test

**Purpose.** `families/graphs/lightcone/README.md`'s "Does the local mixing
factor track degree" question: `B*mean_degree ~ 13-20` for the bounded-degree
families checked so far, but degree and expansion class (Ramanujan expander
vs not) were confounded across those families -- every bounded-degree
non-expander is d in {1,2} (cycle, tree) and every expander checked was
d=3 (random_regular, cayley). This run holds expansion class fixed (same
Ramanujan-conditioned ensemble, `families/graphs/random_regular/ensemble.py`)
and varies only d, at d=4 and d=5, to separate the two.

**Exact max-over-sites (`exact_addstrong.py --maxsite-job --d 4/5`, n=6..16,
seeds 0-3, both sectors, eps=1e-3, 48 jobs via `run_seeds.py --d`,
`--workers 4`).** All 48 OK, 0 over-cap -- fast (n=16 worst case ~50s/job at
d=5). Every instance found a connected, Ramanujan-bound-satisfying draw in
`attempts=1` (recorded in `instance_info`; no rejection pressure seen at
these n even at d=5, contrary to the pre-run guess that small-n d=5 might
need many attempts). Merged into `results/summary_maxsite_d4.json` /
`_d5.json` (`by_n[n] = {k, mean_T_over_n, sem, min, max}`, max over
sectors and sites already folded in per seed, mean/SEM over k=4 seeds):

| n  | d=3 T/n (k=8, prior run) | d=4 T/n (k=4) | d=5 T/n (k=4) |
|----|--------------------------|---------------|---------------|
| 6  | 10.149 (SEM .071)        | 9.229 (SEM ~0)| 8.804 (SEM ~0)|
| 8  | 12.909 (SEM .574)        | 10.720 (.067) | 10.155 (.006) |
| 10 | 13.658 (SEM .573)        | 12.114 (.476) | 10.873 (.027) |
| 12 | 15.028 (SEM .525)        | 12.402 (.167) | 11.533 (.046) |
| 14 | 16.759 (SEM .718)        | 13.237 (.382) | 12.102 (.127) |
| 16 | 17.535 (SEM .553)        | 13.752 (.146) | 12.524 (.168) |

T/n decreases monotonically with d at every matched n, as expected (higher
degree -> faster local mixing). d=3 rows are the prior k=8-seed run, quoted
for reference only (not re-run here, per the no-touch-d=3 rule).

**Lightcone MC (`lightcone_cover.py random_regular_d4` / `_d5`, all sites as
sources -- family not vertex-transitive -- seeds 0-3, n=6..64 step 2,
`RR_SAMPLES_PER_SITE=200`).** Both ran in ~9s each (well under the 260s
per-family soft budget), merged into
`families/graphs/lightcone/results/lightcone_cover.json` under
`random_regular_d4`/`random_regular_d5`. worst-site cover/n at n=64:
d=4 6.616, d=5 5.974 (vs d=3's larger value at comparable n, same
direction as the exact T/n table).

**Fit T/n = A*cover/n + B, d=3 vs d=4 vs d=5**
(`families/graphs/lightcone/mixing_factor.py`, extended with
`random_regular_d4`/`random_regular_d5` branches in `get_edges` and
`EXPANSION_CLASS` -- both mapped to expansion_class=1, same as d=3's
random_regular; fit itself needed no other change since it already loops
every family in `lvm['families']`):

| family            | d | A     | B     | B*d    | r^2  | n_pts |
|-------------------|---|-------|-------|--------|------|-------|
| random_regular    | 3 | 2.256 | 5.945 | 17.836 | .945 | 9     |
| random_regular_d4 | 4 | 2.188 | 5.073 | 20.294 | .980 | 6     |
| random_regular_d5 | 5 | 2.095 | 4.863 | 24.317 | .991 | 6     |

**Verdict: degree-driven, not class-driven -- but not the flat "B*d~13-20"
constant the README's earlier cross-family comparison suggested.** Holding
expansion class exactly fixed and varying only d, B*d rises monotonically
with d (17.8 -> 20.3 -> 24.3, roughly +3-4 per unit of d), not flat. So the
earlier cross-family B*mean_degree~13-20 clustering was NOT simply "one
constant, confounded by class" -- within one fixed expander class, B*d
itself has a real d-dependence (grows with d over this range), meaning the
"fixed decay per gate touching a site" candidate (`T ~ cover + (n/2)
ln(1/eps)/(c*d)`, i.e. B ~ ln(1/eps)/(c*d) with c constant) is not quite
right either -- if it were, B*d would be flat in d, not rising. A itself
also drifts down slightly with d (2.256 -> 2.188 -> 2.095), a smaller,
secondary trend. Only 3 (d, B) points on hand (n<=16 exact, n<=64 MC) --
not enough to fit B*d's own d-dependence (linear? sqrt(d)?) with any
confidence; would need d=6,7 at the same n-range to pin down the trend
shape.

**Walls / notes.** No over-cap runs, no Ramanujan-rejection pressure, no
overnight runs needed -- the whole campaign (48 exact jobs + 2 MC sweeps +
2 figures + 1 fit script) ran in well under two minutes of wall time total,
far inside the 1800s per-run cap. `run_seeds.py` and `exact_addstrong.py`'s
partial `--d` edit (present on disk at session start, from a killed agent)
were completed: `run_seeds.py` gained `--d` pass-through and d-aware job
dir/merge (`exact_maxsite_d<d>/`, `summary_maxsite_d<d>.json`, never
touching the shared d=3 files); `tests/test_random_regular_ensemble.py`
still passes (26/26) after both edits.

**d=3 rank8_maxsite: n=22 merged, n=24 seed 0 over-cap.**
n=22 per-seed T/n (max over sectors, max over argmax/fixed site;
`results/rank8_maxsite_n22_seed{0,1,2}.json`, already on disk from the
prior session): seed0 17.2647, seed1 19.4121, seed2 18.5278 -- mean
18.4015, SEM 0.6231, min 17.2647, max 19.4121 (k=8, 3 seeds). Merged into
`results/summary_maxsite.json`'s `by_n["22"]`.

n=24 seed 0 (`rank8_maxsite.py 24 0 --k 8`, both sectors in one job,
BLAS threads pinned to 1, run under a Python-enforced `subprocess.run
(..., timeout=3600)` per the overnight-cap exception): did NOT finish.
Killed at wall=3600.01s (over-cap, rc=124); peak RSS was climbing but
last observed ~4.3 GiB (well under the 6 GiB cap) with no sign of memory
blowup -- it is a genuine wall-time bottleneck at this n, not a memory
one. No output file was written (`rank8_maxsite.py` writes its JSON only
after both sectors finish), so nothing to merge for n=24 this session.
`summary_maxsite.json`'s note field records the omission. `figures/
rank_r_addstrong_cayley.py` (unedited) regenerated cleanly and its
`random_regular $d=3$, max over sites` rank-8 series now runs
n=16,18,20,22 (4 points; n=22 mean_T=404.83, n_seeds=3).

Retrying n=24 would need either a longer overnight cap or profiling
where the eigen_model solve spends its time at n=24 (k=8) -- not
attempted this session; not this agent's script to edit
(`rank8_maxsite.py`/`exact_addstrong.py` are owned by the d=4/5 agent
per session convention).

## 2026-11-02: the Walsh Perron results (`theory/gap_lower_bound.tex`)

Script `families/graphs/walsh_consequences.py`, stages `core`, `rr`. Three earlier
readings change; the numbers stand.

- **"The ~2x gap in measured `T_reach` between sectors is entirely an amplitude effect,
  not a different eigenvalue" is too strong for the fixed probe.** The two sectors'
  spectra are equal as multisets, but `b=(1<<n)-2` has odd weight at even `n`, so the
  same-sector row reads the odd block only, and the odd top is strictly below the even top
  on every instance here (`thm:glperron` says `<=`). n=14 seed 0: `0.944928` against
  `0.942016`, `R = 0.771` against `0.812`.
- **n=20 seed 0's "`0.972049` ... near-zero overlap with the probe row".** That eigenvalue
  is the odd block's top, so it is in the probe's class, and the even partner is
  `0.972055`. This instance has a 2-edge cut; `R = 0.5589` is the true gap. The overlap is
  small by the mechanism proved on the cycle (`cycle/theory_working_notes.tex`): at a
  single-zero label `Z_A(b) = +-(-1)^|A|`, so a mode supported on large sets of both parities
  nearly cancels. This is a reading, not a theorem here. The band "0.77-0.90 / 0.50-0.75"
  is tail slopes of rows, not `lambda_1`; the exact `R` by instance is in `README.md`.
- **n=16 seed 0's same-sector Method B label "weight-15" (one `1`) is an odd-class label.**
  Method B reads the probe's block, which does not contain the all-zero label. No conflict
  with the all-zero argmax of the exhaustive scans.



---

## 2026-11-07 -- site-index fix (F-tree-3) and the corrected argmax-site diagnostics

`argmax_site` / `fixed_site` are bit indices `k` of the cleared bit; the graph
vertex is `n-1-k` (`shared/orbits.py` BIT CONVENTION). `rank8_maxsite.main`
passed `k` to `site_diagnostics` as a vertex. Fixed: rows now carry
`argmax_vertex` / `fixed_vertex` and the diagnostics use them. The 24 stored
`rank8_maxsite_n*.json` files (here and `results/overnight_2026-10-07/rr/`) had
their diagnostic blocks recomputed in place; `T_reach_*`, `amp_*` and the
maxima are unaffected (only which vertex the diagnostics describe changed).

Corrected local girth of the argmax vertex [V, counts over stored instances, d=3]:

| route | sector | girth 3 | 4 | 5 | 6 | N | base rate of girth-3 vertices |
|---|---|---:|---:|---:|---:|---:|---:|
| exact maxsite, n=10..16 | mixed | 41 | 8 | 0 | 0 | 49 | 0.45 |
| exact maxsite, n=10..16 | same  | 12 | 21 | 11 | 5 | 49 | 0.45 |
| rank-8, n=16..22 | mixed | 15 | 3 | 0 | 0 | 18 | 0.29 |
| rank-8, n=16..22 | same  | 4 | 5 | 6 | 3 | 18 | 0.29 |

So the mixed-sector max over single-zero sites sits on a triangle far more
often than chance, and the same-sector max avoids triangles. This replaces
the earlier "no detected correlation". Not yet explained.


# Earlier README text (archived)

# Random regular graphs

**Status:** exact `additive_strong` data on disk at `n = 6, 8, 10, 12, 14,
16` (`d=3`, seeds `0, 1, 2, 3`, both sectors) plus a site-choice sweep at
`n <= 12`; a rank-8 route explored separately (see
`families/graphs/random_regular/working_notes.md`). No asymptotic derivation
yet -- `theory.tex`'s result table is empty.

## Definition

Fix a degree `d` and a seed. An **instance** is a `d`-regular graph on `n`
vertices, drawn by rejection sampling (`ensemble.py`'s `_build`, ported from
the user's `graph_convergence.py`'s `random_ramanujan`):

1. draw `G = networkx.random_regular_graph(d, n, seed=...)` (Steger-Wormald);
2. require `G` connected -- retry on failure, never assert (a disconnected
   draw is an ordinary outcome of the sampler, not a bug);
3. compute the adjacency eigenvalues; the eigenvalue `+d` (always present,
   the Perron mode) and `-d` (present iff `G` is bipartite) are *trivial*,
   every other eigenvalue is *nontrivial*;
4. accept iff every nontrivial eigenvalue satisfies the Ramanujan bound
   `|lambda| <= 2*sqrt(d-1)` (the Alon-Boppana asymptotic optimum for
   `d`-regular graphs); otherwise retry, up to `MAX_ATTEMPTS = 10000`.

The accepted graph's sorted edge list is cached and reused -- calling
`edges`/`layers`/`instance_info` twice on the same key never re-samples.

Default `d = 3` (needs `n` even, since a `d`-regular graph on `n` vertices
needs `n*d` even). `LAYER_RULE = edge_averaged`: one edge drawn uniformly per
layer, one Haar two-site gate -- same layer rule as `complete`, `star`,
`path`, `cycle`, `prism`, `lps`, `hypercube`, `cayley`.

## Instance key: `(n, d, seed)`, not a canonical graph

Every other `graphs/*` cell (`path`, `cycle`, `complete`, `star`, `prism`,
`hypercube`, `lps`, `cayley`) names one specific graph at each `n`. This
family cannot: "a random `d`-regular Ramanujan graph on `n` vertices" is a
*distribution*, not a graph. The instance key is `(d, seed)` on top of `n`,
and every result row this family produces records its own `seed` -- a number
from this family is not reproducible without it. `edges`/`layers`/
`instance_info` all take `d=None, seed=None`, resolved at call time to
`DEFAULT_D=3`/`DEFAULT_SEED=0` (looked up inside the function body, not bound
at `def` time, so an external driver with no other way to plumb a seed
through can select an instance by assigning to the module attribute before
calling).

Consequence: curves from this family are reported per seed, and as
mean/min/max over seeds -- never as a single instance standing in for "the"
graph at that `n`.

## Non-vertex-transitivity: the site-choice spread

Unlike every other `graphs/*` cell but `lps`'s general instances, a random
regular instance is **not vertex-transitive** in general -- different
vertices are not related by any automorphism, so which vertex the query
probe sits on can matter. `exact_addstrong.py`'s default probe is the fixed
site `b = (1<<n) - 2` (bit 0 clear); it also sweeps every single-zero label
`b_site(k) = ((1<<n)-1) ^ (1<<k)` for all `k`, at `n <= 12`.

Measured result (`results/exact_addstrong.json['site_sweep']`, `n=8`, all
four seeds, both sectors): `T_reach_max_over_sites - T_reach_site0` is at
most **1.8%** of `T_reach` in every case checked (same-sector `T_reach ~
50-52`, spread `<= 0.90`; mixed-sector `T_reach ~ 96-99`, spread `<= 1.53`).
The fixed site-0 probe is never observed to be the max over sites in this
sample, but stays close to it -- the non-vertex-transitivity effect is real
but small at `n=8`, and grows to a few percent by `n=16-20` (see below).

**Consequence -- reporting convention (2026-09-02).** `argmax_check.py`
found that on this family the mixed-sector argmax label over the FULL `2^n`
label set is (with rare exceptions) a single-zero (weight-1 Pauli) label,
but the SITE that label sits on varies by instance and is not the fixed
probe `b = (1<<n) - 2`; the fixed probe underestimates `T_reach` by
`0-2.4%` at `n <= 12` and the top-label amplitude by up to `1.9x` at `n=16`
(`results/argmax_check.json`). From this pass on, `additive_strong` for
`random_regular` is reported as the MAX OVER SINGLE-ZERO SITES, not the
fixed site-0 probe: `exact_addstrong.py --maxsite` (batched exact
propagation of all `n` single-zero rows, `results/
exact_addstrong_maxsite.json`, `n <= 16`) and `rank8_maxsite.py`
(eigenvector-readout site selection + rank-8 evaluation, `results/
rank8_maxsite_n<n>_seed<seed>.json`, `n` up to `20`) agree with each other
at `n=16` to within the routes' own rank-8-vs-exact tolerance (`<1%`), and
both show the max-over-sites `T/n` running `0.1-6%` above the old fixed-site
number, growing (noisily, seed-dependent) with `n`. In the mixed sector the argmax
vertex lies on a triangle (local girth 3) in 41/49 exact-route instances
(`n=10..16`, base rate 45% of vertices) and 15/18 rank-8 instances
(`n=16..22`, base rate 29%); in the same sector it is on a triangle less
often than the base rate (12/49). Eccentricity shows no pattern. A site
label is a BIT index `k`; the vertex is `n-1-k` (F-tree-3, fixed
2026-11-07; earlier tables used the bit index as the vertex and reported no
correlation) -- see `working_notes.md`. The same-sector TRUE argmax (over all `2^n` labels, not
just single-zero) is the all-zero label, not a single-zero one, and is out
of scope for `--maxsite`, which only ever compares the `n` single-zero
labels against each other.

## Spectral gap (2026-11-02)

Every statement of `theory/gap_lower_bound.tex` for fixed degree applies to each
instance; `thm:gluniv` and `sec:glamp`'s theorems do not (fixed `d`, not
vertex-transitive). Exact, `q = 2`, folded Walsh blocks with no lumping
(`families/graphs/walsh_consequences.py`, stages `core`, `rr`):

| `n`, seed | min cut | `R = n(1-lambda_1)` | `R_odd` | `R_J` (rigorous) |
|---|---|---|---|---|
| 12, 1 | 2 | `0.54885` | `0.55383` | `0.44065` |
| 12, 2 | 2 | `0.51369` | `0.51673` | `0.41922` |
| 14, 0 | 3 | `0.77101` | `0.81178` | `0.59290` |
| 16, 0 | 3 | `0.81047` | `0.83074` | `0.59272` |
| 18, 0 | 3 | `0.76034` | `0.76583` | `0.54477` |
| 20, 0 | 2 | `0.55890` | `0.55903` | `0.41852` |
| 20, 1 | 3 | `0.72885` | `0.74122` | `0.51155` |
| 20, 2 | 2 | `0.55902` | `0.55912` | `0.43531` |
| 22, 0 | 3 | `0.83989` | `0.84099` | `0.62240` |

`lambda_1` is the even class's top, and the worst sector, on every instance
(`thm:glperron`). The scatter in `n` is the instance's minimum cut: the Ramanujan filter
admits 2-edge cuts at these sizes, and `R <= 0.56` on all five such instances here against
`R >= 0.69` on all seven with cut 3. `thm:glupper` gives `R <= 6/5 - 12/(25d) - 2/(5d^2)
+ 3n 2^-n`: `0.9956, 1.055, 1.088` at `d = 3, 4, 5` as `n` grows, so `6/5` is not this family's
limit. A fixed-probe same-sector curve reads the odd class at even `n`; see
`working_notes.md`, 2026-11-02.

## Determinism caveat (networkx)

`ensemble.py` passes an explicit `seed=random.Random(seed)` to
`nx.random_regular_graph` (rather than relying on stdlib `random`'s global
state) so a call is reentrant and self-contained. This was verified, by
hand, to reproduce the *same* edge lists as the prior global-seed approach
for every `(n, d, seed)` triple already on disk in
`results/exact_addstrong.json` (24 combos, all matching bit-for-bit) --
see `auditor_suggestions.md`, finding F-rr-1.

The determinism claim still rests on an *undocumented* networkx
implementation detail: the exact sequence of RNG draws the Steger-Wormald
algorithm makes is not a stable public contract, so a future networkx
version bump could in principle change which graph a given `(d, seed)` draws
-- this would be silent unless caught. Mitigations in place: `networkx` is
pinned in `environment.yml` (floored at the installed `3.6.1`, with this
hazard stated inline); `networkx.__version__` is recorded in every
`instance_info()` row and in `exact_addstrong.py`'s output metadata; and
`tests/test_random_regular_ensemble.py` pins a fingerprint edge list for
`n=8, d=3, seed=0` so a version-driven change is caught by the test suite
rather than only suspected.

## Status

- Ensemble, tests, registry cell: done (`ensemble.py`,
  `tests/test_random_regular_ensemble.py`, `shared/registry.py` cell
  `('random_regular', 'edge_averaged')`).
- Exact `additive_strong` (`dense_2n_deviation` route): `n = 6..16` (even),
  `d=3`, seeds `0..3`, both sectors, on disk
  (`results/exact_addstrong.json`, not committed -- see repo convention on
  result data). `routes()['dense_2n']['valid_n']` names the *constructible*
  range (`6..22`, spot-checked by instance construction alone);
  `valid_n_exact_run` names what has actually been run (`6..16`) --
  see `auditor_suggestions.md` F-rr-4.
- Rank-8 route: explored separately, see `working_notes.md`.
- Max-over-single-zero-sites route: exact (`exact_addstrong.py --maxsite`,
  `n=6..16`, seeds `0..3`, both sectors) and rank-8-with-site-selection
  (`rank8_maxsite.py`, `n=16,18,20`, seeds `0..2`) both on disk; this is now
  the reporting convention for this family's `additive_strong` -- see
  "Non-vertex-transitivity" above.
- Asymptotic derivation: not started. `theory.tex`'s result table is empty.
- Degree-vs-expansion-class test (d=4, d=5): exact max-over-sites
  (`exact_addstrong.py --maxsite-job --d 4/5`, `n=6..16`, seeds `0..3`, both
  sectors) and lightcone MC (`lightcone_cover.py random_regular_d4/_d5`,
  all sites as sources, `n=6..64`), on disk in `results/exact_maxsite_d4/`,
  `_d5/`, summarized in `results/summary_maxsite_d4.json`, `_d5.json`
  (mean/SEM/min/max T/n per n, k=4 seeds), separate from and never touching
  the shared d=3 files. Holding expansion class fixed (same
  Ramanujan-conditioned ensemble) and varying only d isolates the "does the
  local mixing factor track degree" question from the class confound noted
  in `families/graphs/lightcone/README.md`: fitting `T/n = A*cover/n + B`
  per degree gives `B*d = 17.8, 20.3, 24.3` at d=3,4,5 -- degree-driven
  (T/n drops monotonically with d at fixed n, as expected), but `B*d`
  itself rises with d rather than staying flat, so the "one shared
  ln(1/eps)/c-like constant" reading of the cross-family `B*mean_degree`
  clustering does not survive within one fixed expander class; see
  `working_notes.md`'s 2026-09-03 entry for the full table and fit.

## File index

- `ensemble.py` -- instance sampler, `edges`/`layers`/`instance_info`/
  `routes`.
- `exact_addstrong.py` -- exact `additive_strong` driver (fixed probe +
  site sweep), writes `results/exact_addstrong.json`; `--maxsite` mode
  (batched max-over-single-zero-sites propagation) writes
  `results/exact_addstrong_maxsite.json`.
- `rank8_maxsite.py` -- rank-8 route with eigenvector-readout site
  selection among the single-zero labels, writes
  `results/rank8_maxsite_n<n>_seed<seed>.json`.
- `theory.tex` -- result statement (currently: definition and status only,
  no derivation).
- `working_notes.md` -- rank-8 route notes (owned by another agent; not
  edited from this file's changes).
- `auditor_suggestions.md` -- correctness-auditor findings and their
  disposition.
- `results/` -- generated data, not committed (`file_cache`, per repo
  convention).

## Aliases elsewhere

Random `d`-regular graph, Ramanujan graph (when the bound is achieved
asymptotically -- this family conditions each *finite* instance on
satisfying it, which is stronger than the asymptotic guarantee, hence "the
Ramanujan bound" rather than "a Ramanujan graph" in the code), random
`d`-regular expander, uniform random regular graph (the unconditioned
distribution before rejection).


# Profiling notes (moved from optimizations.md)

## Speed audit, 2026-09-02 — dense route profiled, three findings, all `[speed]`, none applied

**Status, 2026-09-02/03: F-rr-speed-1 and F-rr-speed-2 both applied.**
F-rr-speed-1 (batched `maxsite_row` in `main()`'s `n<=12` site sweep) landed
as the proposed diff, unchanged; tests pass, spot-checked bit-identical
against the pre-patch per-site loop at n=6. F-rr-speed-2 (multiprocessing
over seeds) landed as `families/graphs/random_regular/run_seeds.py` — see
`working_notes.md`'s "Seed-count expansion" entry for the campaign, the
BLAS-thread-oversubscription bug this surfaced (fixed by pinning
`OMP/MKL/OPENBLAS/NUMEXPR/VECLIB` thread envs to 1 in each child), and the
measured (not projected) speedups. F-rr-speed-3 (fused numba kernel) is
still not applied — numba is still not installed.

*Scope: `exact_addstrong.py` (both the fixed-probe/site-sweep route in `main()`
and `--maxsite`), the shared chain `SV.exact_l1_curve` / `SV.layer_matvec` /
`K.apply_layer` / `K._spread`. Env: M2, 8 cores, load 3.2–9.8 throughout (not
contended). Interpreter `python`. Nothing
below was applied — diffs are proposals for the implementer.*

**Profile.** cProfile at n=16 mixed (297 layers): 95.6% of wall inside
`K._spread`'s per-term loop (7128 calls = 297 layers × 24 edges), 2.7% in
`moveaxis`, 0.3% in the `exact_l1_curve` readout (`sum`/`abs`) — **the readout
is not a lever, the per-edge kernel is.** Wall/ms-per-layer measured at
n=12/14/16 (both sectors): 0.196–5.34 s total, 1.60–18.0 ms/layer, peak RSS
0.045–0.06 GiB throughout — memory is not a constraint at n≤16 (state is one
`2^16`-double array).

### F-rr-speed-1 [speed] — `main()`'s n≤12 site-sweep doesn't use the batching `maxsite_row` already implements: measured 4.2x, zero risk

`maxsite_row` propagates the `n` single-zero-label rows as one batched call
(shape `(2,)*n + (n,)`, one `apply_layer` call touching all columns per
layer). `main()`'s site-sweep loop instead calls `exact_row` once per site,
serially, on the *same* n single-zero labels for the *same* `(n, seed,
sector)`. Measured directly, n=12, seed=0, mixed:

- unbatched (current `main()` loop, sum of 12 `exact_row` walls): **4.748 s**
- batched (`maxsite_row` on the identical inputs): **1.130 s**
- **4.2x, same operator, same arithmetic, no exactness cost** — the speedup
  is entirely Python/readout overhead amortized over columns, confirmed by
  the batching microbenchmark below (per-column apply cost only rises
  0.35→0.42 ms, i.e. ~20% bandwidth overhead, going from L=1 to L=16 at
  n=16 — nowhere near the 12–16x a serial-in-Python batch axis would cost).

Proposed patch (not applied), replacing the site-sweep block in `main()`:

```diff
--- a/families/graphs/random_regular/exact_addstrong.py
+++ b/families/graphs/random_regular/exact_addstrong.py
@@ def main():
-    site_rows = []
-    for n in SITE_SWEEP_NS:
-        for seed in SEEDS:
-            info = mod.instance_info(n, d=D, seed=seed)
-            for sector in ('same', 'mixed'):
-                per_site = []
-                for site in range(n):
-                    b = single_zero_label(n, site)
-                    row = exact_row(mod, n, seed, sector, b,
-                                    tag=f'site_sweep_site{site}')
-                    per_site.append(row)
-                site0 = per_site[0]['T_reach_0_001']
-                vals = [r['T_reach_0_001'] for r in per_site
-                        if r['T_reach_0_001'] is not None]
-                max_over_sites = max(vals) if vals else None
-                site_rows.append(dict(
-                    n=n, d=D, seed=seed, sector=sector,
-                    T_reach_site0=site0,
-                    T_reach_max_over_sites=max_over_sites,
-                    spread=(None if site0 is None or max_over_sites is None
-                            else max_over_sites - site0),
-                    per_site=per_site, instance_info=info))
-                print(f'site-sweep n={n:3d} seed={seed} {sector:5s} '
-                      f'site0={site0} max_over_sites={max_over_sites}')
+    site_rows = []
+    for n in SITE_SWEEP_NS:
+        for seed in SEEDS:
+            info = mod.instance_info(n, d=D, seed=seed)
+            for sector in ('same', 'mixed'):
+                # SAME single-zero-label set `main()`'s per-site loop built,
+                # propagated as one batch instead of `n` serial `exact_row`
+                # calls -- 4.2x measured at n=12 mixed (4.748s -> 1.130s),
+                # no change to the operator or the readout formula (both
+                # routes call SV.depth_to_reach's log-interpolation; the
+                # batched path already does via `_depth_to_reach_cols`).
+                row = maxsite_row(mod, n, seed, sector)
+                # per_site entries from maxsite_row lack exact_row's
+                # eps_curve/tag fields the site-sweep JSON schema has;
+                # a shim keeping only the fields site_rows actually reads
+                # (T_reach_0_001, b_int/b) is enough, OR extend
+                # maxsite_row's per_site dicts with the missing fields --
+                # implementer's call, not proposed here.
+                site_rows.append(dict(
+                    n=n, d=D, seed=seed, sector=sector,
+                    T_reach_site0=row['T_reach_site0'],
+                    T_reach_max_over_sites=row['T_reach_max_over_sites'],
+                    spread=row['spread'],
+                    per_site=row['per_site'], instance_info=info))
+                print(f'site-sweep n={n:3d} seed={seed} {sector:5s} '
+                      f'site0={row["T_reach_site0"]} '
+                      f'max_over_sites={row["T_reach_max_over_sites"]}')
```

Caveat: `maxsite_row`'s `per_site` dicts carry `T_reach_0_001`/`eps_final`
per site but not `exact_row`'s `eps_curve`/`tag`/`route` fields the current
`site_sweep` JSON schema has — a consumer of `results/exact_addstrong.json`'s
`site_sweep` block that reads those fields would need the shim noted above.
Not a correctness issue, a schema-compatibility one for the implementer to
resolve before applying.

### F-rr-speed-2 [speed] — multiprocessing over seeds: projected 4–8x, untried, essentially free

The whole chain is single-threaded (78–104% CPU observed in every measurement
above, never multi-core) and per-process memory is trivial (one `2^16`-double
array at n=16, ~0.5 MB — the `--maxsite` batch axis raises this to `n` such
arrays, still under 1 MB at n=16). 8 cores are idle. Running `SEEDS =
(0,1,2,3)` (or more) as separate OS processes, one per seed, would give
close to a 4x wall-clock reduction on the existing campaign with **zero
numerical change** — it's a driver-level parallel-map over an
already-embarrassingly-parallel loop, not a change to any of the arithmetic.
Not implemented or measured end-to-end here (would require a small driver
change outside the profiled file); flagging as the single highest
(speedup × ease) item that touches no numerics at all.

### F-rr-speed-3 [speed, unvalidated projection] — fused single-pass edge kernel: 2–3x projected, NOT measured, numba unavailable

`K._spread`'s per-edge kernel already uses `np.moveaxis` (view, not copy) plus
an 8–10-term Python loop of strided `+=` ops — this beats naive flat
fancy-indexing by ~10x (measured, n=16: 0.40 ms/edge current vs 4.20 ms/edge
fancy-indexed), so it is not a naive baseline. But per-term dispatch overhead
is real: 10 term-ops each touching N/4 elements cost 0.33 ms total at n=16
vs 0.044 ms for **one** full-array op of the same total element count — a
measured **~3x overhead** attributable to per-call ufunc dispatch and
non-contiguous strided access (the `moveaxis` views are not C-contiguous
once site 0 is no longer axis `i`/`j`). A fused single-pass kernel (numba
`@njit`, one loop over the flat `2^n` array doing bit-tests on sites `i, j`
and accumulating all ~9 terms per element in one pass) would plausibly
remove most of this 3x, but:

- **numba is not in `environment.yml` and is not installed** in
  `/opt/miniconda3/envs/rqc-t2`; installing it was outside this review's
  authorization, so **no numba prototype was run and this number is a
  projection from the overhead measurement above, not a timed comparison.**
- Cost if applied: reassociating the sum (fusing 9–10 terms into one pass
  instead of accumulating via numpy's own summation order) changes rounding,
  the same "bit-identity" tradeoff the 2026-08-30 `apply_layer` allocation
  fix already made and characterized (worst `|old-new|` 3.55e-15 over 194
  cases). Would need the same re-validation before landing, not assumed to
  transfer.

### What was NOT measured, and why

- **`n=20`, `rank8_maxsite.py`.** n=18 measured directly: 23.1 s (same) +
  46.1 s (mixed) = 70.0 s wall, one seed, `k=8`. n=20's state is 4x n=18's;
  extrapolating ARPACK's per-matvec cost (not the iteration count, which is
  a separate unknown) gives a **projected ≥150–280 s**, which would breach
  the project's 120 s per-script cap on a single seed. Not run, to avoid an
  uncharacterized cap breach; this is itself a finding (needs a
  time-budget guard or reduced `k`/chunked seeds before `n=20` is run at
  all under the house convention), not a number.
- **A live numba comparison** (F-rr-speed-3) — see above.

---

## F-rr-speed-3, measured — fused single-pass numba kernel, `shared/kernels_numba.py`

*numba 0.67.0 installed 2026-09-02 (`environment.yml`, pinned not floored —
see that file's comment). New module `shared/kernels_numba.py` provides
`apply_layer_numba(S, gatesets, q, sector, out=None, parallel=False)`, scoped
to `LAYER_RULE = 'edge_averaged'` only (this family, `path`, `hypercube`,
`cayley`, `prism`, `lps` — NOT `brickwork/*`/`perfect_matching`, whose gate
sets are multi-edge products `_spread`'s scratch-buffer path still owns).
One `@njit` loop over the flat `2^n` output index, edges innermost: for each
output label, its own bits at the edge's two sites already ARE the
destination index, so `out[lab] = (1/|E|) sum_e sum_src K[dst_e(lab),src] *
S[...]` is computed in one pass with zero intermediate buffers — no
ping-pong scratch needed because every gate set here is one edge, never a
product. `tests/test_kernels_numba.py`, 32 cases: `random_regular` (d=3,
seed=0) n=8/12/16, `path` n=8, `hypercube` n=8, both sectors, random and
`delta_b - pi` deviation-gauge inputs, single column and the `maxsite_row`
batched shape (n columns), serial and `parallel=True` — all match
`shared.kernels.apply_layer` to **< 1e-14 relative** (max abs diff / max
abs). All 32 pass.*

**Timing.** Per-layer wall, `random_regular` d=3 seed=0 mixed sector, one
JIT warm-up call excluded from timing, M2 (this session ran with 10+ other
concurrent agent processes on the same machine — the 2026-09-02 profile's
"not contended" condition did NOT hold here; two independent runs are shown
because single-run numbers moved by up to 4x run-to-run under that load):

| n  | current (`_spread`) | numba, 1 thread | numba, `NUMBA_NUM_THREADS=6` |
|----|---------------------|------------------|-------------------------------|
| 12 | 6.1 / 30.9 ms       | 0.72 / 1.29 ms   | 0.53 / 1.12 ms                |
| 14 | 6.3 / 102.0 ms      | 2.93 / 5.04 ms   | 1.98 / 1.81 ms                |
| 16 | 70.7 / 97.6 ms      | 9.94 / 15.8 ms   | 2.42 / 2.57 ms                |
| 18 | 222.5 / 188.0 ms    | 158.7 / 82.2 ms  | 30.9 / 30.1 ms                |

(each cell: run 1 / run 2, same code, same machine, minutes apart)

Batch of 16 columns (`maxsite_row` shape), n=16: current 468–1383 ms, numba
1 thread 180–1078 ms, numba 6 threads 60–265 ms.

**Reading it under the noise.** Single-thread numba beats `_spread` at every
`n` in both runs — **1.4x–24x**, median around **2–7x**, consistent with the
3x-overhead measurement the 2026-09-02 profile made (per-term ufunc dispatch
+ non-contiguous `moveaxis` views) and at or above the 2-3x that profile
projected. `parallel=True` (6 threads, `prange` over the output-label axis,
exact per the test above — deterministic per-element summation order
regardless of thread count) adds another **2x–20x** on top, largest at
n=12–16 where the whole state fits comfortably in cache per thread; n=18 and
the 16-column batch (bigger working sets) show smaller but still real
multipliers (6–8x over current). **A clean, uncontended re-measurement is
worth doing once the seed run finishes** — these numbers are directionally
solid (numba wins everywhere, by a wide margin) but not a tight constant.

**Integration applied, 2026-09-03.** A `USE_NUMBA` flag now lives in
`shared.kernels.apply_layer` (default `True` iff `kernels_numba` imports,
overridable with `RQC_USE_NUMBA=0`/`1`); see `working_notes.md`'s "numba
dispatch integrated" entry for the guard condition, the extended
`tests/test_kernels_numba.py` gate, the full-suite result (873 passed, 14
skipped), and the measured `exact_addstrong.py --maxsite-job` n=16
end-to-end speedup (~1.26x, noisy single-run, machine contended). The
proposal below is kept for the shape of the diff that landed (matches, plus
a `try/except ValueError` fallback for a non-contiguous `out` and the
`_uniform_single_edge_layer` guard helper, and a `RQC_NUMBA_THREADS` env var
gating `parallel=True`, none of which change the guard's substance):

```python
# shared/kernels.py, near the top
USE_NUMBA = False   # flip after the in-progress seed run finishes

def apply_layer(S, gatesets, q, sector, probs=None, out=None):
    if USE_NUMBA and probs is None:
        try:
            from . import kernels_numba as _KN
            return _KN.apply_layer_numba(S, gatesets, q, sector, out=out)
        except ValueError:
            pass   # multi-edge gate set or other out-of-scope shape: fall through
    ...  # existing _spread-based body, unchanged, always the fallback
```

Gate: `tests/test_kernels_numba.py`'s exactness check (< 1e-14 relative,
every family/sector/gauge/shape combination it covers) must keep passing —
that test IS the license to flip the flag, not a formality after the fact.
`probs is None` in the guard restricts the fast path to the true
edge-averaged case (`apply_layer`'s own default when `probs` is omitted);
non-uniform `probs` and multi-edge gate sets fall straight through to the
unmodified `_spread` path with no behaviour change. Not applied here because
`shared/kernels.py` is off-limits while the seed run is in progress — this
section is the handoff.
