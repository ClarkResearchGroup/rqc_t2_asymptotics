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
(`/private/tmp/claude-501/-Users-danielbelkin-vibecoding-rqc-t2-asymptotics/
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
