> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# prism `additive_strong` asymptotics — working notes

Task: PATTERN 9-25, guess `lambda_1(n)` and the amplitude `A(n)` at `q=2`
from the data already on disk, so that `T(eps,n) = ln(A/eps)/ln(1/lambda_1)`.
Order of limits: `n` swept at fixed `eps=1e-3` (PATTERN 2). Script:
`families/graphs/prism/asymptotics.py`, output
`families/graphs/prism/results/asymptotics.json`.

## Step 1 — extend the ladder (PATTERN 9)

Ran `families/graphs/lps/rank_r_sweep_local.py 22 prism --k 8 --sector both`
detached (`nohup`) after a `--probe` confirmed reachability (0.62 GiB
krylov estimate, 33 edges/call at `n=22`, `m=11`). It did not converge
within the 25-minute budget stated in the brief (RSS climbed to ~1.0 GiB,
CPU pegged near 100-140%, no output written) and was killed at the cap.
**No `n=22` sweep is on disk** — only the earlier
`rank_r_sweep_n22__probe__graphs_prism.json` (probe only, no eigenvalues).
This is slower than the `n=12->20` progression (each of those took well
under a minute); worth a note for whoever runs this next — `n=22` may need
a coarser `k` or `ncv`, or simply more wall time than one sitting allows
when another job (the Cayley `n=24` propagation) is sharing the machine.
The rate/amplitude tables below therefore stop at `n=20`.

## Step 2 — rate (PATTERN 13, 15, 16, 18)

`lam` (top-8 rank-8 Krylov eigenvalues) read from
`families/graphs/lps/results/rank_r_sweep_n{12,16,18,20}__graphs_prism.json`,
both sectors. **Multiplet structure differs by `n` and by sector** — this is
the first finding, not a footnote:

- **mixed sector**: `lam[0]` is always the lone top value, non-degenerate,
  and `legal_ranks` always starts at `1` (`D=Theta(1)` at rank 1) at every
  `n in {12,16,18,20}`. `T_reach_by_r[1]` is within 2-8% of the
  rank-8-converged value — the residual at rank 1 is ordinary
  subleading-mode contamination at finite `eps`, not a missing leading
  term. So `lambda_1^{mixed}(n) = lam[0]`, no ambiguity.
- **same sector**: at `n=12`, `lam[0]` alone is legal at rank 1 and
  `T_reach_by_r[1]` matches convergence to `1e-7` relative — same story as
  mixed. But at `n=16,18,20`, `lam[0]=lam[1]` exactly (to displayed
  precision) — a degenerate pair sits *above* the next eigenvalue
  (`lam[2]`), `legal_ranks` excludes rank 1 (splits that pair), and
  **truncating at rank 2 (the full pair) gives a `T_reach` off by ~50%**
  from the rank-8 value, while truncating at rank 3 (pair + next) matches
  to `<1e-4` relative. That is the signature of a top cluster with
  ~zero net amplitude at this probe label (`b=(1<<n)-2`) — PATTERN 15's
  "a mode not fixed by the stabiliser of `a*` has none" — so
  `lambda_1^{same}(n) = lam[2]` for `n>=16`, not `lam[0]`. Diagnosed in
  code by `true_lambda1()` in `asymptotics.py`: walk `legal_ranks` in
  order, accept the first whose `T_reach_by_r` is within 15% of the
  rank-8-converged value (a threshold chosen to separate the two
  regimes cleanly — observed 2-8% vs ~40-50% on this data, nothing
  in between at these four `n`). **This 15% split is heuristic, not
  derived — flagged as an open gap below.**
- There is therefore a **level crossing between `n=12` and `n=16`** in the
  same sector: the singlet mode is dominant at `n=12` and subdominant
  (crossed by a doublet that turns out to carry no amplitude at this label)
  from `n=16` on. Nothing in the mixed sector crosses.

`lambda_1(n)` table (`q=2`, label `b=(1<<n)-2`):

| n  | sector | lambda_1(n)   | n(1-lambda_1) | m=n/2 | m(1-lambda_1) |
|----|--------|---------------|----------------|-------|-----------------|
| 12 | same   | 0.9230969069  | 0.922837       | 6     | 0.461419        |
| 12 | mixed  | 0.9343217283  | 0.788139       | 6     | 0.394070        |
| 16 | same   | 0.9462254224  | 0.860393       | 8     | 0.430197        |
| 16 | mixed  | 0.9508276862  | 0.786757       | 8     | 0.393379        |
| 18 | same   | 0.9531189465  | 0.843859       | 9     | 0.421929        |
| 18 | mixed  | 0.9563204905  | 0.786231       | 9     | 0.393116        |
| 20 | same   | 0.9583922647  | 0.832155       | 10    | 0.416077        |
| 20 | mixed  | 0.9607101906  | 0.785796       | 10    | 0.392898        |

Fit `n(1-lambda_1) = a + b/n + c/n^2` (4 points, 3 params, essentially
exact — residuals `<6e-6` both sectors, see `asymptotics.json
["rate_fits"][sector]["fit_n_resid"]`):

- same:  `a=0.7884, b=-0.2316, c=22.140`
- mixed: `a=0.7810, b=0.1120, c=-0.3122`

The two sectors' `a` (the `n->infinity` limit of `n(1-lambda_1)`) agree to
`~1%` (`0.7884` vs `0.7810`) despite wildly different `b,c` — the *rate* of
approach differs by sector (mixed is already flat at `n=12`, same is still
sweeping through the level crossing) but the bulk `n->infinity` constant
looks common to both, consistent with a single local spectral gap governing
both sectors at large `n` (as on `cycle`/`path`).

In the ring-size variable `m=n/2` the fit is cleaner (`a=0.394` same,
`a=0.390` mixed, `resid<3e-6`) — **both land near `c_q = q/(q^2+1) = 0.4`**
for `q=2`, off by 1.5-2.5%.

**Candidate closed forms tested against every `n`, per PATTERN 23** (residuals
in `asymptotics.json["rate_fits"][sector]["candidates_by_n"]`):
- cycle's own form with argument `n`: `2[1-2c_q cos(pi/n)]`. **Rejected** —
  residual `~+0.42` to `+0.47` at same, `~+0.34` to `+0.37` at mixed, huge
  and *not* shrinking with `n` over this range (`n<=20` too small to see it
  close, or the form is wrong for this family — can't yet tell).
- cycle's form with argument `m` (ring size): `2[1-2c_q cos(pi/m)]`.
  **Rejected**, but closer: residual shrinks from `-0.15` (`m=6`) to
  `-0.06` (`m=10`) at same, `-0.22` to `-0.09` at mixed — moving toward
  zero as `m` grows, unlike candidate A. This is the better of the two
  tested forms but not yet a fit (order-10% residual at the largest `m`
  reached).
- A `3(...)` variant scaling the prefactor `2->3` for the extra rung edge
  (guessing the layer-averaging rescales time by `3m` draws instead of
  `m`) was tried by hand and is worse (residual `~-0.3` to `-0.5`,
  overshoots).

**No closed form here is verified.** The empirical `a~0.39` in the `m`
variable is suggestively close to `c_q=0.4` but the residual is real and
does not visibly close over `m=6..10`. Escalating to `n=22+` (PATTERN
15: "if none qualifies... escalate") is exactly what the killed run was
for — still open.

## Step 3 — amplitude (PATTERN 18-19, 22)

`ln eps(T) = ln A + T ln(lambda_1)` fit at fixed slope `ln(lambda_1)`
(the eigensolve value from Step 2, not a free slope), over the flattest
available window of the exact `eps_curve` (depths sampled roughly every 10,
PATTERN 11). Only `n=12,16` have both an exact curve (`n<=16` only) and a
rank-8 `lambda_1` — the amplitude table stops there, two points per sector.

- **same sector**: local rate flattens cleanly — `|rate - ln(lambda_1)|`
  drops from `1.9e-2` (early `T`) to `<3e-5` (late `T`) at `n=12`, to `<7e-6`
  at `n=16`. `A` extracted from the last-4-sample window is stable to
  `<4e-4` relative spread both `n`. **Flat window found, trustworthy fit.**
  - `A(12,same) = 1.3835`
  - `A(16,same) = 1.1971`
- **mixed sector**: local rate **never flattens to `1e-4`** over the whole
  sampled range, even out to `T` past `T_reach` (`n=12`: best residual
  `2.2e-3` at `T~200`; `n=16`: best residual `3.2e-3` at `T~300`). Traced to
  the near-degenerate second eigenvalue: `ln(lam[1]/lam[0])` is `-0.0048`
  (n=16) to `-0.012` (n=12) — small enough that its contribution is still
  `>10%` relative at `T~T_reach`, so a single-exponential model is not yet
  valid there (PATTERN 22: this is a *geometric*, depth-dependent residual
  — attributable to a genuine subleading mode, not truncation, not
  numerics). `A` from the best-available (still-drifting) window:
  - `A(12,mixed) ~ 99.3` (relative spread over window `4.7%` — flagged
    not-flat)
  - `A(16,mixed) ~ 705.5` (relative spread `6.6%` — flagged not-flat)

**Power-law vs exponential growth of `A(n)`**: with only two usable points
per sector both a power law (`ln A = a + p ln n`) and an exponential
(`ln A = a + g n`) fit *exactly* (zero residual, zero degrees of freedom) —
**this cannot be discriminated with the data on disk.** Qualitatively:
- same: `A` shrinks mildly, `12->1.38`, `16->1.20` (factor `0.865` over
  `Delta n=4`) — consistent with an `O(1)`, weakly-decaying amplitude, more
  like `star`/`complete` (polynomial, order-unity) than `path`
  (`A ~ q^n/n^3`, which would predict a >10x growth over the same `Delta n`
  at `q=2`, the opposite sign of what's seen).
- mixed: `A` grows fast, `99 -> 705` (factor `7.1` over `Delta n=4`,
  i.e. roughly `2.66^{Delta n}` or `n^{6.8}`-ish by either fit) —
  qualitatively **closer to `path`'s exponential-in-`n` amplitude** than to
  `star`/`complete`'s polynomial one, but the two-point fit is not evidence
  of a functional form, only of a direction. **Cannot rule polynomial in
  vs. exponential in with 2 points — this is the clearest open gap in the
  amplitude story and the reason `n=22`'s exact curve (not just its
  eigenvalues) would matter, except `exact_addstrong.py` itself is capped
  at `n=16` by construction (dense route) — a third amplitude point needs
  either a bigger dense run or a lumped-symmetry exact route, neither
  attempted this session.**

The mixed sector's un-converged rate fit and its 2-point amplitude fit are
compounding: the `A` values quoted above are themselves biased (still
drifting upward with the window) on top of being too few to type the
growth law. Treat `A(mixed)` as order-of-magnitude only.

## Step 4 — deliverable candidate

```
T(eps, n) = ln(A(n)/eps) / ln(1/lambda_1(n))
```

with, per sector:
- `lambda_1(n)`: no closed form verified; use the tabulated rank-8
  eigensolve value (Step 2 table) or the empirical rational fit
  `n(1-lambda_1) = a + b/n + c/n^2` (coefficients above) for interpolation
  within `12<=n<=20`. **Do not extrapolate past `n=20`** — the same-sector
  fit's huge `c=22.14` is an artifact of fitting through the level
  crossing near `n=12-16`, not a trustworthy asymptotic tail.
- `A(n)`: same sector, `O(1)` and mildly `n`-decreasing — treat as
  approximately constant (`~1.2-1.4`) for a rough estimate, no verified
  functional form. Mixed sector, growing fast with `n`, direction only
  (polynomial-vs-exponential undetermined), and even the two numbers
  quoted are biased by the unresolved subleading mode.

**Verified `(n, depth, eps)` box**: the rank-8 sweep matches the exact
`T_reach(eps=1e-3)` to `<3e-3` relative at `n=12,16` both sectors (from
`families/graphs/prism/README.md`'s existing cross-check table — reused
here, not re-derived). Everything in Step 3's `A(n)` fit is inside that
box (`n<=16`); the rate table (Step 2) extends to `n=20` on rank-8 alone,
unverified against exact beyond `n=16`.

**Handover depth** (PATTERN 24), same sector, `n=16`, rank `r=3` (the first
converged rank found in Step 2): `s >~ ln(R_3/eta)/ln(lambda_1/lambda_4)`.
`lambda_4 = lam[3] = 0.930860483` (from the sweep row), `lambda_1 =
0.946225422`, so `ln(lambda_1/lambda_4) = 0.01633`. Not computing `R_3,eta`
here (no `resid`-to-depth-error conversion attempted this session) — flagged
open; `depth_error_bound` in the sweep JSON (`1.4e-13`-scale for `n=12`) is
in residual units, not yet converted, and PATTERN 24 wants it in depth
units explicitly.

## Open gaps

1. **`n=22` sweep did not finish in 25 minutes** and was killed — no
   confirmation the rate constants extrapolate past `n=20`, and the
   same-sector rational fit's large curvature coefficient makes any such
   extrapolation risky without it.
2. **The 15% threshold in `true_lambda1()`** (separating "needs more terms"
   from "wrong leading mode entirely") is chosen by eyeballing this
   dataset's two clusters of relative error (2-8% vs 40-50%), not derived.
   It has not been stress-tested on a case in between.
3. **No closed form for `lambda_1(n)` passes**: neither the plain cycle
   form nor an `m`-argument variant nor a naive edge-count rescaling closes
   the residual over the available range. `m(1-lambda_1) -> ~0.39` is
   close to `c_q=0.4` but the gap does not visibly shrink from `m=6` to
   `m=10`.
4. **Mixed sector's flat-rate window never actually flattens** to the
   `1e-4` tolerance PATTERN 11 asks for, at any `n` or `T` sampled — traced
   to a near-degenerate second eigenvalue whose contribution is still
   `>10%` relative at `T~T_reach`. The quoted `A(mixed)` values are biased
   estimates, not converged fits.
5. **Amplitude growth law (polynomial vs exponential) is undetermined**:
   only 2 usable `(n,A)` points per sector (`exact_addstrong` stops at
   `n=16`), both forms fit exactly with zero residual — no discriminating
   power. A third point needs either a bigger dense exact run or a lumped
   exact route for `n>16`, neither built this session.
6. **Handover depth (PATTERN 24)** not fully computed — `R_r`, `eta`
   conversion from residual to depth units not attempted.
7. Single query label only (`b=(1<<n)-2`), same caveat the README already
   carries; mixed-sector truncation drift up to `2.7e-3` at `n=16` noted
   there, not re-derived here.
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (8 row(s), `families/graphs/prism/results/argmax_check.json`)

- n=8 same: single-zero is NOT the argmax: true max T_reach=71 (label: all-zero) vs probe T_reach=51 (ratio 1.392x)
- n=8 mixed: single-zero (this site) IS the argmax (T_reach=92, tied with the global max)
- n=10 same: single-zero is NOT the argmax: true max T_reach=92 (label: all-zero) vs probe T_reach=71 (ratio 1.296x)
- n=10 mixed: single-zero (this site) IS the argmax (T_reach=128, tied with the global max)
- n=12 same: single-zero is NOT the argmax: true max T_reach=114 (label: all-zero) vs probe T_reach=91 (ratio 1.253x)
- n=12 mixed: single-zero (this site) IS the argmax (T_reach=169, tied with the global max)
- n=16 same [Method B, eigen k=8]: single-zero is NOT the top label: ratio max/probe amplitude = 56.132, top label = weight-15 (zeros at sites [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15])
- n=16 mixed [Method B, eigen k=8]: single-zero IS the (tied) top-amplitude label

## 2026-11-02: the Walsh Perron results (`theory/gap_lower_bound.tex`)

Script `families/graphs/walsh_consequences.py`, stages `core`, `prism`. Corrects the
reading of the `lambda_1(n)` table above; the numbers stand.

- `lambda_1^{same}` in that table is the top with amplitude in the probe's parity class,
  which is odd. The same-sector top is even and equals `lambda_1^{mixed}`; the
  `R` values of `theory_transfer_matrix.tex` are that row to four digits, as they must be.
- Odd class, exact: singlet `R = 0.922837` at `n=12`; from `n=16` a doublet sits above it
  (`0.946310687` against `0.946225422` at `n=16`, `0.958501446` against `0.958392265` at
  `n=20`). So the crossing is real and the doublet is not `Aut`-invariant: the case
  `rem:glcaveats` allows.
- "Carries no amplitude ... a mode not fixed by the stabiliser" is not the mechanism.
  One member of the doublet is fixed by `Stab(b)`. Its amplitude at a single-zero label is
  `|f(b)|/max|f| = 0.018, 0.019` at `n=16,20`, on the whole eigenspace, against `0.92` for
  the singlet at `n=12`. Small, not zero. On the cycle the same doublet vanishes exactly
  (`cycle/theory_working_notes.tex`); the prism has no such identity.
- `true_lambda1()`'s 15% rule can stay as a diagnostic; `lambda_1` itself needs no heuristic.



# Earlier README text (archived)

# Prism graph

**Status:** active. `ensemble.py` (`LAYER_RULE`, `edges`/`layers`,
`automorphism_generators`, `routes`) is written and registered at
`shared.registry` cell `('prism', 'edge_averaged')`; `tests/test_prism_ensemble.py`
covers `n in (6, 8, 10, 12, 16)`. Exact `additive_strong` `T_reach` is on disk
for `n = 6..16` (`exact_addstrong.py`, both sectors) and rank-8 Krylov values
for `n = 12, 16, 18, 20` (via `families/graphs/lps/rank_r_sweep_local.py`),
cross-checked against the exact values at `n = 12, 16` — see "Results so far"
below. No theory derivation yet (`theory.tex` is the empty per-family
skeleton).

## Why this family

Bounded degree 3, fixed independent of `n` — the first `graphs/*` cell with a
degree that does not grow, unlike `complete`/`star` (degree scaling with `n`)
and unlike `lps` (degree fixed too, but non-local: an LPS Ramanujan graph's
edges are algebraic, not geometric, so two adjacent vertices need not be
"close" in any embedding). The prism *is* geometrically local — it is
literally a ladder, an `m`-cycle doubled — so alongside `path`/`cycle` (degree
2, local) and `lps` (degree fixed, non-local) it fills in the fourth cell of a
2x2 the family set otherwise leaves implicit: **bounded-degree x local**. That
makes it the control this project wants when asking whether LPS's fast mixing
is really about expansion (non-locality) or just about bounded degree —
`prism` isolates the "bounded degree, still local" case cleanly, at a fixed
degree-3 comparable to LPS's own (`p+1`, `p=3` gives degree 4; `p=5` degree 6)
without LPS's algebraic non-locality.

## Definition

Fix `m >= 3`. The **`m`-prism graph** `Y_m` (also written `CL_m`, the
*circular ladder graph*) is the Cartesian product `C_m [] K_2` of an
`m`-cycle with a single edge:

- **Vertices:** two labelled copies of `Z_m` — call them the outer ring
  `o_0, ..., o_{m-1}` and the inner ring `i_0, ..., i_{m-1}` — `2m` vertices
  total.
- **Edges** (`3m` total, all three types disjoint):
  - outer cycle: `(o_k, o_{k+1 mod m})`
  - inner cycle: `(i_k, i_{k+1 mod m})`
  - rungs: `(o_k, i_k)` for every `k`

Every vertex has degree 3 — **the prism is cubic**, unlike every other
`graphs/*` cell so far (`complete`, `star` have degree scaling with `n`;
`path`, `cycle` are degree 2). It is vertex-transitive: it is the Cayley graph
of the dihedral group `D_{2m}` (order `2m`) on the generators `{x, x^{-1}, y}`,
`x` the ring rotation and `y` an order-2 reflection pairing each outer vertex
with its rung partner. `Aut(Y_m) = D_{2m} x Z_2` for `m != 4` (the extra `Z_2`
swaps the two rings); `m = 4` is the cube graph `Q_3` and its automorphism
group is larger (order 48, not `4m = 16`) — a special case to guard against if
anything here is ever checked at `m = 4`.

**Small-`m` identifications, so they're not mistaken for bugs later:** `m = 3`
is the triangular prism, also the line graph of `K_{2,3}`; `m = 4` is the
3-cube `Q_3`.

**Layer rule:** `edge_averaged` — one of the `3m` edges drawn uniformly at
random each layer, one Haar-random two-site gate applied on it. `s = T`, no
gates-per-layer factor, same convention as `path`/`cycle`.

## `n` means qubit count, resolved

Settled by the user: **`n` always means the number of qubits**, project-wide.
The constructor's own natural parameter need not be `n` itself — here it is
the ring size `m` — but whatever is reported as "`n`" in results and theory
is the qubit count, `n = 2m`. Consequences worth stating up front rather than
discovering later:

- **`n` is even here, and only even `n >= 6` are realizable** (`m >= 3`).
  Every other `graphs/*` cell admits any `n`; this one has a parity gap that a
  sweep over consecutive `n` will hit immediately.
- **`ensemble.py`'s functions take `n` (the qubit count) directly**, not `m` —
  `edges(n)`, `layers(n)`, `automorphism_generators(n)`, mirroring
  `graphs/hypercube`'s `layers(n)` (which internally resolves `m = log2(n)`
  via `m_of(n)`) rather than the scaffold this file replaced, which took `m`
  positionally. That scaffold's choice was wrong for this codebase: two
  pieces of shared tooling call every family's `layers` positionally with
  `n` — `shared.registry`'s interface contract, and
  `families/graphs/lps/rank_r_sweep_local.py`'s `instances()`, which tries
  `mod.layers(n_target)` before falling back to `routes()` — and a `layers(m)`
  silently builds a prism of `2*n_target` qubits instead of failing loudly.
  `m = n // 2` is exposed as `m_of(n)`.
- Any rate/slope asymptotic here is quoted against `n` (qubit count) for
  comparability with `complete`/`star`/`path`/`cycle`, per `PATTERN.md`
  item 9 — not against the ring size `m`.

## Aliases elsewhere

`circular ladder graph` `CL_m`; `Y_m`; the **generalized Petersen graph**
`GP(m,1)` is the same graph (`GP(m,k)` is vertex-transitive iff
`k^2 = +-1 mod m`, which `k=1` satisfies trivially). Literature on this graph
almost always calls the ring size `n` (e.g. `Y_n`, `CL_n`, `GP(n,1)`) — that
`n` is this project's `m`, not this project's qubit-count `n`; translate on
import. **Not** the same as the Möbius ladder `M_m` — the Möbius ladder
replaces the two `m`-cycles with a single `2m`-cycle plus "diameter" rungs
(crossed rather than parallel); same degree-3, same vertex/edge count,
genuinely different graph. Flag this the same way `families/README.md` flags
`brickwork` vs `graphs/path`: sharing degree and vertex count is not sharing a
cell.

## Files

- `ensemble.py` — `LAYER_RULE = 'edge_averaged'`, `m_of(n)`, `edges(n)`,
  `layers(n)`, `automorphism_generators(n)`, `routes()`. The registered
  family module at `shared.registry` cell `('prism', 'edge_averaged')`.
- `exact_addstrong.py` — exact (no truncation) `additive_strong` `T_reach`
  driver for `n = 6, 8, 10, 12, 14, 16`, both sectors, mirroring
  `families/graphs/hypercube/exact_addstrong.py`. Writes
  `results/exact_addstrong.json` (gitignored, `families/**/results/`).
- `theory.tex` — the empty per-family results skeleton; no derivation yet.
- `results/` — gitignored. `exact_addstrong.json` from this folder's own
  script; rank-8 sweeps for `n = 12, 16, 18, 20` live under
  `families/graphs/lps/results/rank_r_sweep_n<n>__graphs_prism.json` (that
  driver is owned by `graphs/lps` and writes all families' sweeps there, not
  moved here).
- `tests/test_prism_ensemble.py` (repo-root `tests/`) — vertex count,
  3-regularity, connectivity, bipartiteness iff `m` even, automorphism
  validity and generated-group order (`4m`, `48` at `n=8`), layer shape.

## Results so far

`additive_strong` `T_reach(eps=1e-3)`, `q=2`, probe row `b=(1<<n)-2`, both
sectors. Exact = `exact_addstrong.py` (no truncation); rank-8 = top-rank
output of `rank_r_sweep_local.py`'s rank-8 Krylov solve at the same `b`.

| n  | sector | T (exact) | T/n (exact) | T (rank-8) | T/n (rank-8) | rel. diff |
|----|--------|-----------|-------------|------------|--------------|-----------|
| 6  | same   | 30.97     | 5.162       | —          | —            | —         |
| 6  | mixed  | 61.32     | 10.220      | —          | —            | —         |
| 8  | same   | 50.65     | 6.331       | —          | —            | —         |
| 8  | mixed  | 91.70     | 11.462      | —          | —            | —         |
| 10 | same   | 70.88     | 7.088       | —          | —            | —         |
| 10 | mixed  | 127.64    | 12.764      | —          | —            | —         |
| 12 | same   | 90.38     | 7.532       | 90.38      | 7.532        | 1e-4      |
| 12 | mixed  | 168.46    | 14.038      | 168.44     | 14.037       | 1e-4      |
| 14 | same   | 109.37    | 7.812       | —          | —            | —         |
| 14 | mixed  | 214.06    | 15.290      | —          | —            | —         |
| 16 | same   | 128.22    | 8.014       | 128.23     | 8.014        | 1e-4      |
| 16 | mixed  | 264.33    | 16.521      | 263.63     | 16.477       | 2.7e-3    |
| 18 | same   | —         | —           | 146.5      | 8.139        | —         |
| 18 | mixed  | —         | —           | 316.6      | 17.588       | —         |
| 20 | same   | —         | —           | 164.7      | 8.235        | —         |
| 20 | mixed  | —         | —           | 370.1      | 18.505       | —         |

Rank-8 tracks exact to `<3e-3` relative at both cross-checked `n`, and the
mixed sector's `T/n` is roughly double the same sector's — both sectors grow
smoothly with `n`, no sign of the parity gap (`n` always even here) showing up
in the trend. `n=20` was run at 1M states x 30 edges/layer.

**`same` above is the probe's parity class, which is odd** (`b` has weight `n-1`).
The same-sector `lambda_1` is the even top and equals the mixed one (`thm:glperron`,
`theory/gap_lower_bound.tex`): `n(1-lambda_1) = 0.788139, 0.786757, 0.785796, 0.785138`
at `n = 12, 16, 20, 24` [exact]. Its limit is bracketed in `[0.5917, 0.9956]` [proved]
and `0.785` is not extrapolated. The odd class's top at `n >= 16` is a momentum doublet
with amplitude `0.018` of its maximum at a single-zero label: small, not zero, and not a
stabiliser effect, since one member is fixed by `Stab(b)`.
