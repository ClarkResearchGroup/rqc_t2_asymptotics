# Optimizations — shared

*Short and current. Tricks that apply across circuit families. Family-specific
ones live in `families/<family>/optimizations.md`.*

A trick belongs here the moment it helps a second family. Promote it and leave a
pointer in the family file — don't copy it. Seven copies of one idea is seven
things to re-audit and seven chances for them to drift.

Entry format:

> ### <name of the trick>
> **What:** one line.
> **Why it works:** the structural fact it exploits.
> **Applies to:** which families, and which it explicitly does not.
> **Speedup:** measured, with the instance measured on.
> **Costs:** precision, generality, or readability given up.

## Standing constraint

The 600 s per-script cap is a design constraint, not an obstacle. If code can't
produce a useful data point inside it, that's a speed problem to fix here — not
a reason to raise the cap. Watch for the cap being worked around (chunking a
long job into short scripts *is* allowed; silently needing hours is not).

## Measured on: Apple M2, 8 cores, 24.0 GiB, `rqc-t2` (Python 3.14.7, numpy 2.5.2)

Every entry below carries the instance. **`N -> 4N` per size step**, so anything
cubic is `64x` per size step, not `8x` — this caught the author out once.

### The one-period quantity computed once per depth
**What:** hoist the spectral gap (and the Haar reference) out of the depth loop.
**Why it works:** the gap is a property of ONE period; `K^T`'s gap is `lam_2^T`,
which is why `period_kernels` is a separate argument in the first place. Nothing
about it varies with `T`.
**Applies to:** every family. It is a property of the readout, not the ensemble.
**Speedup:** PM, nine notions, 12 depths, both sectors — 0.50 s -> 0.13 s at n=8
(3.8x), 13.76 s -> 2.47 s at n=10 (5.6x), ~330 s -> ~65 s at n=12. 90% of
`notions_at_depth` at n=10 was `np.linalg.eigvals`, called 24 times per `n` to
produce 2 distinct numbers.
**Costs:** nothing. See `notes/audits/perfect_matching.md` SF2 — including the half of
it that is a reporting defect: `cost_gap` currently names 1/13 of the eigensolve.

### The subdominant modulus in the reversible gauge, matrix-free
**What:** `eigsh(k=8)` on `D^{1/2} K D^{-1/2}` restricted to each closed class,
as a `LinearOperator`, instead of `np.linalg.eigvals` on the whole `2^n` block.
**Why it works:** the label kernel is exactly reversible on each ergodic class
(A7's two classes), so the gauged operator is symmetric — measured residual
`1.0e-17` for PM at every `n` tested. And `subdominant_modulus` returns a
MODULUS, not a mode, so Adam's Class 2 (eigenvector tails going to noise) does
not apply: his own C5 correction locates that failure in the eigenvector route.
`kappa(D^{1/2})` on the label measure grows like `3^{n/2}` — `7.3e2` at n=12 —
nowhere near the shell chain's `e^{Theta(N)}`.
**Applies to:** every family whose layer kernel is reversible, which is all of
them under the standing TRS fact — but that fact is a *checked precondition*,
so the route must assert self-adjointness rather than assume it.
**Speedup:** PM at n=12 — 26.9 s -> 0.145 s same-sign (**186x**), 35.4 s ->
0.238 s mixed (**149x**), agreeing to `6.4e-14`. At n=14 it is 17.6 s for both
sectors against an extrapolated 1700-2200 s, i.e. it is the difference between
having a spectral gap at n=14 and not.
**Costs:** two, both real. (1) With `k` modes you can only *count* up to `k`
near-unit eigenvalues, so `subdominant_modulus`'s F14 guard ("a frozen site
multiplies the unit eigenspace") weakens from exact to "detects up to `k-1`
spurious modes per class"; `k=8` keeps it well above the `2^{#frozen}` it exists
for. (2) It needs the closed-class decomposition to be *right*, and the
self-adjointness residual is **blind** to a wrong one — measured: merging the
two parity blocks gives residual `3.5e-16` and is caught only by the unit-mode
count. Assert both; they are complementary, not ranked.

### Carrying representative rows instead of the full `K^T`
**What:** propagate an `(R, 2^n)` block of query rows through the layer instead
of forming `K^T` as a `2^n x 2^n` matrix at every depth.
**Why it works:** every notion is a max over query rows, and if the ensemble is
invariant under a group acting on labels, the row functionals are constant on
orbits — so `R` = the number of orbits.
**Applies to:** as a *technique*, everywhere. The *size of R* is family-specific
and is where it can go wrong: PM and `graphs/complete` are `S_n`-invariant so
`R = n+1`; `graphs/path`, `graphs/cycle` and both brickworks are not, and get
`R ~ 2^n / |group|`, i.e. nothing. **Check the group before quoting a reduction.**
**Speedup:** PM at n=14 — 12 depths x 15 rows x 2 sectors in 12.6 s and no
`4^n`-per-depth storage, against 12 dense matmuls at 44 s each (~970 s) and
48 GiB. Values identical to the full-matrix route at n=10.
**Costs:** the licence has to be verified per family, and it is not free to
verify. For PM: row functionals constant within a Hamming-weight class to
`7.3e-12` over `T=1..8`, `n=6,8,10`, both sectors; `max over 2^n rows == max
over n+1 representatives` to `5.6e-16` (tvd) / `7.3e-12` (pair). Also
`shared.notions.row_functionals` assumes a square `K` today, so this needs a
`rows=` argument before it can be used.

### Not here, deliberately: the PM matching recursion
`(n-1)!!` -> `O(n * 4^n)` for the `uniform_random_matching` layer, taking PM's
exact reach from n=8 to n=14. It is **family-specific** — the licence is
conditional uniformity of the uniform PM measure — and the measured table shows
the other two layer rules never carried a factorial at all, so there is nothing
to promote. See `notes/audits/perfect_matching.md` SF1 and SF6.

### Layer-rule cost model, so nobody re-measures it
Depth-1 dense layer build, float64, one sector:

| n | `edge_averaged`/path | `edge_averaged`/complete | `alternating_disjoint` | `uniform_random_matching` (recursion) |
|---|---|---|---|---|
| 8 | 0.002 s | 0.006 s | 0.001 s | 0.001 s |
| 10 | 0.045 s | 0.239 s | 0.023 s | 0.014 s |
| 12 | 1.139 s | 5.710 s | 0.521 s | 0.245 s |

`edge_averaged` is `O(|E| * 4^n)`, `alternating_disjoint` is `O(n * 4^n)`.
**After the PM recursion, all seven family folders sit on the same `4^n` wall**
and the reach is a MEMORY reach: `8 * 4^n` bytes is 2.00 GiB at n=14 and
32.0 GiB at n=16. The step is `16x` per size, so no plausible memory ceiling
changes which side of it you land on — but a ceiling *does* decide how many
depths and sectors you may hold at once. See SF4/SF5.

### The deviation gauge, and reprojecting the stationary mode every step
**What:** propagate `d = K^T(b,.) - K_Haar(b,.)` instead of `K^T(b,.)`, and
after every layer subtract `<d, 1_C> pi_C` for each closed class `C`.
**Why it works:** two separate facts, and the second is the one that surprises.
(1) A truncation — SVD, low-rank, blocked float32, anything — commits an error
proportional to the CURRENT norm of what is being carried. `||d||` decays with
the answer and `||K^T(b,.)||` does not, so the deviation gauge holds the
relative error fixed instead of letting it grow like `1/eps`. (2) `sum_a d(a)`
is identically zero and is CONSERVED by any row-stochastic layer, so the error
a truncation injects lands partly on the stationary mode — **the one mode that
does not decay.** An error injected at depth 4 is still there, at full size, six
orders of magnitude later. `A7` fixes the count of stationary modes at two per
sector and both must go, not just the obvious one: a truncation can also leak
across the same-sign sector's parity blocks, and the leaked component's
stationary part persists too.
**Applies to:** every family and every approximate route. It is a property of
the kernel being row-stochastic with a known Haar limit, which is the whole
grid. **It is not only for tensor networks** — any route that truncates,
lumps, or samples has the same two problems. `PATTERN.md` §0.6 item 6 already
prescribes the deviation half; the reprojection half is what makes it work, and
must be the ADDITIVE gauge where `A6` fails (both brickwork cells, even depth).
**Speedup:** not a speedup — a reach. Brickwork MPS, `n=28` periodic, `T=34`,
against `rtol=1e-13`: `rtol=1e-8` gives `1.3e-2` relative without the
reprojection and `4.5e-8` with; `rtol=1e-6` gives `1.5e+0` and `6.7e-6`. At
`n=14`, depth 40, one tolerance: **447x** better on the open chain and
**1.06e7x** on the ring. In curve terms it is the difference between a route
that stops at `eps ~ 1e-4` and one that reaches `1e-8`.
**Costs:** one `O(n chi^2)` contraction and one `O(n chi^3)` recompression per
layer — an O(1) factor. And a real trap: at a size where the truncation does not
bite (brickwork `n=6`, exact bond 8, `rtol=1e-7`) the with/without runs are
bit-identical, so a demonstration written there shows nothing. Pin the test where
the truncation actually bites.

### Brickwork is the EASY case for MPS, and the archived-route note says the opposite
**What:** a brickwork half-layer is a product of disjoint nearest-neighbour
gates — a **bond-1 MPO** — so one layer is `n/2` two-site gates and one SVD
each: textbook TEBD.
**Why it works:** upstream archived its MPS route (`tools/mps_t2.py`) at
"90–700x slower than dense CSR", and that cost is **entirely** the edge
AVERAGE: its layer is `K = (1/m) sum_e G_e`, a bond-6 MPO paying `O(m n)` small
factorisations per layer. Brickwork's layer is not a sum, so it pays none of it.
**Applies to:** `brickwork/*` only, as stated. `graphs/*` are `edge_averaged`
and DO pay the penalty that archived the route — this entry is not a licence to
port it there. `perfect_matching` is a mixture over matchings, worse still.
**Speedup:** open chain `n=128` in 3.1 s at bond 37, 100 layers, against the
exact route's wall at `n=13`. The bond SATURATES (37 at `n=32`, 96 and 128
alike), so cost is linear in `n`. The ring does not saturate — an MPS cut of a
ring is two physical cuts — 32 at `n=16`, 239 at `n=40`, cost ~`chi^3`.
**Costs:** it is a truncated route and must report its truncation; and `max_a`
and `sum_a |.|` over labels are unavailable, so the additive/TVD notions are
out of reach and only single amplitudes and product-weighted quadratic forms
are readable.

### Rank-`k` Krylov compression: the route for when the cap binds on the DEPTH
**What:** `shared/solvers.py`. `k` matvecs build a Krylov space; after that the
depth enters only as `lam^T` on `k` scalars, so **every depth costs the same**
and the cost has no `T` in it: `O(k n 2^n + k^2 2^n)`.
**Why it works, and when it is the right question:** a family with no orbit
reduction (`graphs/path`, `graphs/cycle` — dihedral symmetry only) has one exact
route, "propagate one deviation row", which is `O(T n 2^n)` and **linear in the
depth**. The depths the notions are read at are `Theta(n log n)` weak and
`Theta(n^2)` strong, so `2^n` alone predicts a reach of `n = 24` and the true
reach of the exact route is `n = 19`. **Before optimising `f(n)`, ask whether
the cost is `O(f(n))` or `O(T(n) f(n))`.**
**Applies to:** any reversible layer kernel with a matrix-free matvec. It is
family-independent by construction — it takes a `matvec` and a `pi` and owns no
layer rule. Demonstrated on `graphs/path` and `graphs/cycle`.
**Unlike the MPS entry above, it reads the `l1` notions.** `eps_a = sum_a |.|`
over the whole row is exactly what an MPS cannot give and what this gives
directly, because the Ritz vectors are dense `2^n` arrays.
**Speedup:** `graphs/path`, `q = 2`, mixed, `k = 40`: **4x at `n = 20`
(12 s against 207 s, i.e. under the cap against over it) and 23x at `n = 22`
(55 s against 1263 s)**. Load 4.1–6.8 on every row. Below `n = 20` the exact
route fits in the cap and should be preferred — it is exact.
**Costs, three, and the second is the one people skip:**
1. It is an approximation for every `T >= k`, and the error must be quoted **in
   depth units**, not as an eigenvalue residual: `T_reach` is a *logarithm* of
   the spectrum, so an absolute `dlam` becomes a relative depth error
   `dlam/(lam ln(1/lam))`, and `ln(1/lam) ~ 1/n` here — the conversion
   multiplies by `n`. Gate: `k = 20` is `2.4e-2` in depth on `path` and
   `3.3e-4` on `cycle`; `k = 40` is `9.7e-6` / `8.5e-10`; `k = 80` is `2e-14`
   on both. **The `k` needed grows like `n^{1.5}` in the same-sign sector**
   because the top of the spectrum there is a continuum with gap `Theta(n^-3)`;
   in the mixed sector `k = 20` is already at machine precision.
2. **Memory is `k` times the exact route's** — the Krylov basis and the Ritz
   vectors are both live — and the measured peak RSS is a further **1.7–2.5x**
   above `2k 2^n`. That makes `n = 23` the wall on a 24 GiB machine, and it is
   the size at which a number can be *produced*; the size at which it can be
   *certified* is 22.
3. The readout is the `l1` deviation curve. A per-label amplitude read from the
   same object is what `shared.numerics.assert_amplitude_certified` refuses, and
   nothing here changes that.
**And a thing it does NOT cost, contrary to expectation:** the symmetrisation.
Lanczos on `S = D^{1/2} K D^{-1/2}` and Lanczos in the `pi^{-1}` inner product
(never forming `D^{+-1/2}`) agree in `T_reach` to `8.1e-14` over
`{path, cycle} x {same, mixed} x q in {2,3,5} x n in {8,10,12}`, and the
symmetric route still gives six correct digits in the depth at
`sqrt(pi_max/pi_min) = 2.4e19`. The `eps*||u||` conditioning bound overstates
this readout's error by ten orders because it is a **dense-matrix** bound and
this operator has `n+1` nonzeros per row. Take the symmetric route; the reason
is cost, not conditioning.

### `edge_transfer` is a rank-2 PROJECTOR, and `_spread` does not use it
**What:** `shared.kernels.edge_transfer(q, sector)` is idempotent with
eigenvalues `{1,1,0,0}` in both sectors at `q = 2, 3`. `_spread` applies it as 8
(same-sign) or 9 (mixed) general strided multiply-adds; a rank-2 factorisation
`T = A B` needs one `2x4` contraction and one `4x2`.
**Applies to:** every family — this is the shared kernel.
**Speedup:** **1.3–1.9x at `n >= 22`, 1.0x at `n <= 20`** (bandwidth-bound
there), measured `q = 2`, both sectors, both graph families, load 4.5–7.1.
Quote it as "up to 1.9x at the sizes where anything is slow", not as a flat
factor.
**Costs:** none numerically (agreement `1.1e-15`), but **assert idempotence
when factoring** — a future sector whose transfer is not a projector would
otherwise silently get a rank-2 approximation of a rank-3 operator.
**Not recommended, and why it looks tempting:** an assembled CSR matvec is
faster still (3.8–6x over `apply_layer`), but it costs **41 s to build at
`n = 22`** against a 55 s whole-Lanczos budget, and `12 (n+1) 2^n` bytes =
1.05 GiB at `n = 22`, 4.4 GiB at `n = 24`. The rank-2 factorisation has neither.

### Edge-outer rank-2 butterfly in the fused numba kernel (`kernels_numba`)
**What:** `apply_layer_numba` runs edges in the OUTER loop and, per edge, a
fixed 3-input / 2-intermediate / 3-output butterfly on the quad
`(s00, s01+s10, s11)`, instead of the old per-output-element dense 4x4 with
`w != 0` branches and recomputed indices. `1/|E|` is folded into the output
coefficients; edge 0 writes `out`, later edges accumulate.
**Why it works:** `edge_transfer(q, sector)` is exchange-symmetric and rank 2
(see the projector entry above), so `T = A B` on the symmetrized coordinates.
For every q, with `r = q^2+1`: mixed pools `u = s00+s01+s10` into
`((q^2-1)u, u, u)/r` and keeps `s11`; same-sign pools `g1 = s00+s11` into
`((q+1)^2, (q-1)^2) g1/(2r)` on (00, 11) and `g2 = s01+s10` evenly onto
(01, 10). `transfer_factors(q, sector)` returns this closed form and raises if
it disagrees with `edge_transfer` beyond 1e-14. The edge-outer loop walks four contiguous strides with no index
arithmetic. Parallel variant: `prange` over the quad index inside each edge
(edge-outer makes `prange` over edges a write race).
**Applies to:** `graphs/*` (`edge_averaged`, single-edge gate sets, uniform
mixture), every q tested (2, 3, 4, 5, 7), both sectors. Not `brickwork/*` or
`perfect_matching` (multi-edge gate sets still go to `_spread`).
**Speedup:** per-layer CPU (`time.process_time`, old/new back to back, same
process), random_regular d=3 seed 0, q=2, single thread, both sectors, best of
3-5. Single vector: 4.5-7.7x (n=16: 5.1-6.5x, n=18: 5.8-7.7x, n=20:
4.5-6.1x). Batched L=8: 3.2-4.2x. Batched L=n: 4.1-5.2x. Load average
(1/5/15 min) 6.0-6.7 / 6.5 / 9.4 for most cells; 16.6-22.0 / 9-11 for the
n=20 L=20 cells. End to end, `rank8_maxsite` n=16 d=3 seed 0, CPU 7.8 -> 2.0 s
(same), 7.5 -> 3.1 s (mixed); `exact_addstrong` maxsite n=14 4.8 -> 1.7 s,
7.7 -> 2.5 s. T_reach and amplitudes agree with the old kernel to <= 5e-11
(absolute, values ~100-250); argmax site agrees except an exact graph-symmetry
tie (sites 7 vs 9 differ by 1e-13 in T_reach).
**Costs:** results differ from the dense kernel at the 1e-15 relative level
(different summation grouping), so a near-tie argmax can flip. Force the old
path with `RQC_NUMBA_KERNEL=old` or `fast=False`; the old kernels stay in the
file as the test oracle.

### Krylov dimension is not a rank, and conflating them cost eleven orders
**What:** `shared/solvers.py::rank_k(k)` builds a `k`-step Krylov space and
keeps **all `k`** Ritz pairs. A `k`-step Lanczos converges roughly the outer
`k/2`; the interior Ritz values are still moving, and on an `l1` deviation
readout they are exactly the levels still contributing at the depth the curve
crosses `1e-3`. ARPACK's default `ncv = 2k+1` exists for this distinction.
**Applies to:** any rank ablation, on any family. The quantity an asymptotic
form built from a dominant eigenvector is comparable to is the number of
EIGENPAIRS KEPT, not a Krylov dimension.
**Speedup:** none — this is an accuracy correction, and the correction is the
point. `graphs/path`, `n = 10`, same-sign, relative depth error at
`eps = 1e-3`: `rank_k(k=20)` gives `2.41e-2`; `eigsh(k=21, ncv=43)` with the
unit mode dropped, `r = 20`, gives `9.4e-13`. Same `k`, eleven orders.
**Costs:** `ncv` vectors of length `2^n` instead of `k`, i.e. ~2x the memory of
the naive route, and ARPACK's restarts cost matvecs. Both are cheap next to
being wrong.
**And it retired an explanation.** "The same-sign sector needs `k ~ n^{1.5}`
because its top of spectrum is a continuum with gap `Theta(n^-3)`" was a
statement about **Krylov convergence**, not about how many LEVELS the readout
needs. Measured properly, the same-sign `additive_weak` row needs **rank 1**
(depth error `5.5e-8` at `n = 8`, `5.6e-5` at `n = 16`) and the mixed
`additive_strong` row needs **rank 6–14** for `1e-13`. Report the two numbers
separately or the second gets read off the first.
**Use ARPACK, not a hand-rolled Lanczos** (the project lead): implicit restarts,
selective reorthogonalisation and per-pair convergence testing, none of which
the three-term recurrence in `solvers.py` does properly. Wrap the family's own
`matvec` in a `LinearOperator` so the shared layer is still the only place a
layer rule lives.

### The stationary mode: let ARPACK find it and discard it, rather than deflating
**What:** `lam = 1` is a genuine eigenvalue of `S = D^{1/2} K D^{-1/2}` and
`which='LA'` finds it reliably. Request `k+1` pairs, assert exactly one Ritz
value within `1e-12` of `1.0`, drop it, keep `k` decaying modes.
**Why request `k+1`:** if the unit mode takes one of `k` slots then "rank 20"
silently means rank 19, and that is the axis a rank ablation is read on.
**Applies to:** every spectral route on a stochastic kernel.
**Speedup:** the two routes — deflating `op = P S P - shift v0 v0^T` inside the
matvec, versus letting ARPACK converge the pair — agree to `5.7e-15` in every
eigenvalue and measured no faster than each other here. **the project lead's note, worth
recording rather than deciding now: for a production route the trade should be
re-measured at a size where the extra pair is not free.**
**Costs:** one extra converged pair per solve.
**What must not happen either way:** a `lam = 1` term reaching the
reconstruction. `1.0**T = 1.0`, so `eps_a(T)` flattens to a clean constant and
**passes a plateau test** — measured in three of four `(family, sector)` cells.
The guard is now a bound on the KEPT RITZ VALUES (`RankK.__init__` refuses any
`lam > 1 - 1e-12`), so it holds however they were obtained.

### An `r = 1` cut is illegal wherever the spectrum is degenerate, and on `graphs/path` mixed that is every odd `r`
**What:** every mixed-sector eigenvalue on `graphs/path` is exactly two-fold
(reflection pairs; within-pair gaps `4e-16`–`1e-14`, between-pair gaps
`7e-3`–`1e-2`). An odd-`r` truncation keeps one member of a multiplet and drops
the other, and which member is a property of the solver's basis.
**Applies to:** every rank ablation in this repo. `graphs/path` same-sign
within one parity block is simple and is the negative control.
**Cost of ignoring it, measured in the readout's own units:** rotating INSIDE
the degenerate eigenspace — which leaves the operator untouched — moves the
relative depth error at `eps = 1e-3` by up to **`7.9e-1`** at odd `r`, and by
`1.7e-14`–`7.8e-14` at even `r`. Same-sign: `0.00e+00` at every `r`, because
there is nothing to rotate. The odd-`r` numbers also varied between runs of the
same script (four values seen for one cell, `1.6e-1` / `5.1e-4` / `5.3e-2` /
`3.6e-3`) while every even `r` was stable to `1e-13`; the trigger for the
run-to-run part I could not isolate and say so.
**Guard:** `RankK.splits_multiplet(r)` / `legal_ranks()`. Plot such points open,
never filled, and never quote one as an error.
