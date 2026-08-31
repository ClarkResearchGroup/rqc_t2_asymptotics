# Speed Auditor — carryover notes

*Sammy Speedster: read this first on every spawn, and Adam's notes at
`_agents/correctness-auditor/notes.md` after it.*

---

## SP1, 2026-08-29 — the n=14 lead REPRODUCES. What it is, and what it costs.

**Environment:** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 8 cores, 24.0 GiB. **Load at the start of every run below was between
2.5 and 8** (1-min average) and rose to 19–37 *during* the heavy runs — that
rise is self-inflicted, BLAS spawns 8 threads and macOS counts runnable
threads. No competing `python` process existed at any point (checked with `ps`).
The one contention check that matters: dense GEMM ran at **202.7 / 190.5 / 189.8
GFLOP/s at N = 4096 / 8192 / 16384**, i.e. flat, which is what a
contention-free measurement looks like. Nothing below was taken at load 200.

### The construction, which is the finding

Not an optimisation of the enumeration — a different algorithm. The layer
operator for `uniform_random_matching` satisfies

```
A_m[b,a] = (1/(m-1)) sum_{j=1..m-1} ek[b_0,b_j,a_0,a_j] * A_{m-2}[b_rest, a_rest]
```

**Licence:** a uniform random perfect matching of `[m]` pairs site 0 with a
uniform `j` in `{1..m-1}`, and *conditionally* the remainder is a uniform random
perfect matching of the other `m-2` sites. The `{0,j}` gate and the remaining
layer act on disjoint tensor factors, so the conditional layer operator
factorises; `A_{m-2}` is the same tensor for every `j` by relabelling, which
needs `ek[b_i,b_j,a_i,a_j] == ek[b_j,b_i,a_j,a_i]` (checked, `0.0`).

Cost `sum_m (m-1)*|nz(ek)|*4^(m-2)` instead of `(n-1)!!*(n/2)*4^n`. The
`(n-1)!!` never appears because **the mixture is never enumerated** — it is
summed one site-pair at a time.

### Reproduced, with the artifact

`n=14, same-sign: 5.13 s, peak RSS 2.44 GB` against the predecessor's
`4.5 s / 2.5 GB`. Exact: agrees with `dense.layer_matrix` (the enumerating
route) to `max|dK| = 1.3e-15` at `n=8` and `2.8e-15 / 1.1e-14` at `n=10`, both
sectors, and to `2.2e-16` at `q = 3, 5` as well.

| n | enumerating route | recursion | speedup |
|---|---|---|---|
| 8 | 0.064 s | 0.0009 s | 74x |
| 10 | 15.6 s | 0.011 s | **1403x** |
| 12 | ~1700–3800 s (extrapolated; over the cap) | 0.245 s | >6000x |
| 14 | ~1e5 s | 5.13 s | — |

### The three things it gives up, stated because a speedup without a cost is uncharacterised

1. **It is the uniform measure and nothing else.** The function's answer varies
   with `(n, q, sector)` and *not* with the mixture — there is no argument that
   could express a weighted matching ensemble. Measured: the same `(n-1)!!`
   matchings weighted by `exp(-beta*span)` give a kernel differing from the
   recursion's by `4.5e-1` on a `max|K| = 6.6e-1` scale at `n=8, beta=1`, and
   the wrong kernel is row-stochastic, non-negative and has the same Haar rows.
   This is Adam's third standing question ("what does the answer vary with?")
   answered on a *fast route* rather than on a check.
2. **It is a dense-matrix builder, not a matrix-free applier.** `A_n` is a
   mixture whose summands each need `A_{n-2}` on a *different* site subset, so
   recursing on a vector re-expands to `(n-1)!!`. There is therefore no cheap
   `A @ v`, and `8*4^n` bytes is unavoidable on this route.
3. **It does not transfer to another layer rule — and does not need to.**
   Measured, `n=12`, dense depth-1 layer: `edge_averaged/path` 1.14 s,
   `edge_averaged/complete` 5.71 s, `alternating_disjoint` 0.52 s, recursion
   0.27 s. **PM was the only family in the grid carrying a super-exponential
   prefactor**; the other two rules are `O(|E| * 4^n)` and `O(4^n)` already.
   So the right statement for `graphs/path` is not "does the speedup transfer"
   but "it never needed it" — after this, all seven family folders sit on the
   same `4^n` wall.

### And one thing it *gains*, which is the opposite of a cost

**The recursion is better conditioned than the route it replaces.** Row-sum
error: enumeration `5.6e-16` (n=8) -> `1.1e-14` (n=10), growing with the number
of matchings summed; recursion **`2.2e-16` at every `n` from 2 to 14**, because
each level sums only `m-1` terms and renormalises. Entries stay exactly
non-negative. Extrapolated, the enumerating route would carry `~1e-13` at
`n=12`, so the fast route is also the accurate one here. That is unusual on
this project and worth saying out loud.

## The general shape: the fast route moved the wall onto a *different* stage, and the cost record did not follow

This is the transferable half and it is a near-copy of Adam's C14 lesson
("record which term binds and at what size, not the leading asymptotic"), with
the polarity flipped: he found a reach recorded at its asymptotic when a
prefactor bound; I found a reach that **stayed** attached to a prefactor after
the prefactor was removed.

`all_notions.py`'s docstring says "the honest cost model is per-KERNEL, not
per-notion". That was true when the kernel cost `(n-1)!!`. Measured end-to-end
after the swap, `n=10`, nine notions, 12 depths, both sectors:

```
cost_kernels 0.43 s    cost_gap 1.05 s    cost_notions 14.12 s
```

The kernel is now **3%** of the run. Profiling says 90% of `cost_notions` is
`np.linalg.eigvals` — `notions_at_depth` recomputes the **one-period** spectral
gap once per depth (see PM finding SF2). The lesson to carry to the next family:

> **When a stage gets 1000x faster, re-derive which stage binds — do not scale
> the old model.** A cost model is a claim about a *ratio*, and a large speedup
> invalidates it even when every term in it is still individually correct.

## Memory is the binding resource now, and the ceiling is computed off the wrong number

`8*4^n` bytes per sector-layer: `n=10` 8 MB, `n=12` 134 MB, `n=14` **2.15 GB**,
`n=16` **34.4 GB**. The step is **16x per size**, so:

- **n=14 is the wall on this machine, and it is a memory wall, not a time one**
  (build 5.1 s vs 2.15 GB). n=16 is out by 4x on physical RAM alone.
- **Because the step is 16x, `MEMORY_FRACTION` cannot change the reach on this
  route.** Any fraction between `1/12` and `3/4` admits n=14 and refuses n=16.
  The fraction *is* load-bearing for costs that grow smoothly — depth counts,
  numbers of sectors held at once — and not for `n`.
- **But the base it is a fraction OF is wrong.** `physical_memory_bytes()` reads
  24.0 GiB, so the ceiling is 8.0 GiB. Measured on this machine mid-session:
  free 0.01 GiB, inactive 5.56 GiB, **available 5.60 GiB**, swap used 12.93 GB
  of 14.34 GB, and the compressor holding 48.2 GiB in 9.48 GiB. **The ceiling
  currently admits a job 1.4x larger than the machine can hold.** See SF5.

## Standing questions I now ask, in the order they are cheapest

1. **Which resource binds, at which size?** Not the asymptotic, and not the
   resource that bound last time. Say the size and say the resource.
2. **What does this fast route's answer vary with?** Adam's C14 question,
   applied to a route rather than a check. A route with no argument for the
   ensemble measure can only ever produce one ensemble.
3. **Is the guard's granularity finer than the call it guards?** `budget.hard_cap`
   is exact on a Python loop and overshoots by the length of one BLAS/LAPACK
   call otherwise — measured 5 s budget, `dgeev` at N=4096, **fired at 26.5 s**.
   The Archivist measured 17x on a 6000x6000 GEMM. Same phenomenon.
4. **Does the fast route give up precision, or gain it?** Ask rather than assume.
   Here it gained, and I nearly wrote the opposite from habit.

## Reusable numbers for this machine (Apple M2, 24 GiB, numpy 2.5.2)

| operation | N=4096 (n=12) | N=16384 (n=14) |
|---|---|---|
| `A @ A` (dgemm, float64) | 0.68 s | 44 s (`~190 GFLOP/s`, flat) |
| `np.linalg.eigvals` (dgeev) | 26.9 / 35.4 s | ~1700–2200 s (extrapolated `64x`) |
| `np.linalg.eigvalsh` on the reversible gauge | 0.76 / 2.69 s | not run |
| `eigsh(k=8)` matrix-free on the reversible gauge | 0.15 / 0.24 s | 17.6 s (both sectors) |
| 12 depths x (n+1) representative rows | 0.22 s | 3.2 s |

**`N -> 4N` per size step, so anything cubic is 64x per size step, not 8x.** I
got this wrong once in this session and predicted 6.75 s for a 44 s matmul.

---

## SP1 continued — the gauge/floor question (S2) and the verification ceiling

### A bound derived without a standing structural fact is a bound about a different object

The additive gauge's floor is recorded everywhere as `eps_mach * pi_max/pi_min`
= `eps * 3^n`, and a shared-layer change (S2) was proposed to escape it.
Measured, it is wrong by **~10 orders of magnitude** — the actual entry-wise
relative error of the additive gauge against a genuine function-direction gauge
is `3.3e-13` at n=12 through T=60, *including at the label of minimum `pi`*, and
the curve never plateaus at all.

The reason is one line of algebra that the bound omits. `w(a) = pi(a) u(a)`, so
by **reversibility** `(wK)(a') = pi(a') * sum_a u(a) K(a', a)` — every summand
carries `pi(a')`, there is no cross-scale cancellation, and the error is
relative to `pi(a')` rather than to `pi_max`. `eps * pi_max/pi_min` is correct
for a chain that is **not** reversible.

**Generalise it:** this project has a small set of standing structural facts
(reversibility, `S_n`-invariance for two families, the two ergodic classes,
sector similarity). **A floor, condition number or cost bound derived without
naming which of them it used is describing a more general object than the one we
have**, and the gap is not a factor — here it is ten orders. Before acting on a
bound, ask *which standing fact would sharpen this, and was it used?*

Corollary I now apply: **a bound is a gate or an error bar, never both** (Adam's
C5). `floor_estimate` is a fine refusal and a catastrophic estimate, exactly like
his `rel_bound` at N=400 that reported 7.4 for a truth of 3.4e17.

### Removing the binding term reveals the second one, and it is rarely the asymptotic

Twice in one session, in the same shape:

| route | recorded blocker | actual blocker after the fix |
|---|---|---|
| PM kernel | `(n-1)!!` matchings | `4^n` bytes at n=14, then the *depth* and *gap* stages |
| independent kernel | `2^n` materialised projectors (8.6 GB) | `apply_layer`'s temporaries at `q^{4n}`, 2.0 GiB at n=7 |

In both cases the term that bound *after* the fix was not the leading asymptotic
and not the one in the docstring. Adam recorded the same lesson from the
opposite direction (C14: a `2^n` prefactor bound where he had recorded `q^{4n}`).
**Three instances is a class: on this project the recorded blocker is reliably
one term stale.** Re-measure the split after every fix, not the total.

### Do not take a speedup that costs independence

`test_independent_kernel`'s PM mixture can be prefix-shared — matchings agreeing
on site 0's partner share a twirl, 45 -> 20 at n=6, exact CSE, no new identity.
**I recommended against it.** The oracle's entire value is that it shares nothing
with what it gates, and prefix-sharing gives its control flow the same shape as
the production recursion (SF1). `CONVENTIONS.md` warns that letting the oracle
import a shared helper destroys its only property; the sharper version is that
the refactor **does not have to import anything** to converge on the same idea.

**Standing question for a speed auditor, which is not a speed question:** *does
this optimisation make two things that are supposed to be independent resemble
each other?* If yes, the speedup is a cost.

### My own instance of the project's signature failure

My site-wise readout accumulated its label axes at the tail instead of the front,
so the second site contracted the wrong legs. It did not raise. It returned a
**block-structured, plausibly-normalised, wrong** answer — `0.525` off at n=2 —
and I only caught it because I had gated it against `IK.kernel` at n=2 before
believing any timing. Write the gate before the benchmark, always: a fast wrong
number is the easiest thing in the world to produce and the hardest to notice.


## The graph families are NOT 4^n families — two corrections, 2026-08-30

*Recovered from a report that survived only as a message when the shift's Speed
Auditor was killed by a session limit. Conditions: load average 2.18, no
competing python, 6.3 GiB available of 24 GiB physical, swap 11.45/12.29 GB.
**Not under load.***

**Confirmed as briefed.** Edge-averaged layer = uniform mixture over `|E|`
two-site kernels, `O(|E| 4^n)`, **no combinatorial prefactor**. Depth-1 dense
build: at n=12, path 1.09s, cycle 1.09s, star 1.02s, complete 5.94s.
complete/path = **5.4x against an `|E|` ratio of 6.0x** — so complete's `O(n^2)`
edges cost exactly their edge count and nothing more, and star's hub structure
costs nothing at all. **No new algorithm is needed for the build.**

### CORRECTION 1 — SF6's "all seven family folders sit on the same 4^n wall" is WITHDRAWN

The dense layer is **almost entirely zeros**: nnz per column = `|E| + 1`,
*exactly*, at n=10 and n=12, both sectors. path at n=12 is **0.29% dense**;
complete **1.64%**. So the layer is a sum of `|E|` two-site terms with
`(|E|+1) 2^n` nonzeros — and unlike PM **it has a cheap matrix-free apply.**

*(PM's recursion is a dense-matrix **builder**; its `A@v` re-expands to
`(n-1)!!`. That asymmetry is the whole difference.)*

Measured single-row single-layer matrix-free:

| | n=14 | n=16 | n=18 | n=20 |
|---|---|---|---|---|
| path | 1.5 ms | 4.9 ms | 24.7 ms | 162 ms |
| complete | 13.6 ms | 66 ms | 303 ms | 1549 ms |

**At n=20 the state vector is 8 MiB where the dense layer would be 8192 GiB.**
So anything needing only `A@v` — **the spectral gap via ARPACK above all** — was
never on a `4^n` wall for these families. **Do not materialise a dense layer to
get a gap.**

### CORRECTION 2 — the n+1-row reduction DOES transfer, to complete and star

The rider "licensed by `S_n`-invariance, which path, cycle and brickwork do not
have" is right about path and cycle and **omits the two families that do have
it.** Verified at n=6, q=2, both sectors:

- the layer commutes with the **full graph automorphism group** —
  `||P^T A P - A|| <= 3.3e-16` for all four families (`S_n` complete,
  `S_{n-1}` star, dihedral cycle, reflection path);
- so `K^T(b,.)` and the Haar row are **exactly constant on the orbits of
  `Stab(b)`** — max within-orbit spread `9.7e-17` after 5 layers;
- and complete is **strongly lumpable by Hamming weight**: residual `3.3e-16` at
  n=6, `9.99e-16` at n=8, both sectors.

| family | distinct rows | states per row | per depth |
|---|---|---|---|
| **complete** | `n+1` | `(h+1)(n-h+1) = O(n^2)` | **`O(n^3)`** |
| **star** | `2n` | `2(h+1)(n-h) = O(n^2)` | **`O(n^3)`** |
| cycle | ~`2^n/2n` bracelets | `2^n` — `Stab(b)` **trivial** for generic b | — |
| path | ~`2^n/2` | `2^n` — reflection only | — |

Orbit counts at n=6, max over b, of 64 states: **complete 16, star 24, cycle 64,
path 64.**

**So complete and star are not `4^n` families at all. Their exact reach is
polynomial — n in the hundreds, not n=14** — and the grid cell should be built on
the reduced chain with the dense `2^n` route kept only as the small-n gate.
Cycle and path get no per-row reduction; their saving is only in the *number* of
distinct rows.

### The gate to run before any timing

*A fast wrong number is the cheapest thing to produce here.* **Gate the reduced
chain against the dense `2^n` route on TVD at n=6 and n=8, both sectors, depths
1..6, before recording a single reduced-route number.**

**And carry class MASSES, not per-state probabilities times a multiplicity.**
`TVD = (1/2) sum_C |P[C] - Pi[C]|` is exact on class masses; dropping `m(C)` is
C1 Class 1. **CORRECTED 2026-08-30 — I wrote "under-reports"; the direction is
NOT a guard.** Measured on the star at n=8, dropping `m(C)` **over-reports** in
same-sign (0.645 against 0.609) and **under-reports** in mixed (0.579 against
0.602). The load-bearing clause is the second one: it **passes every upper-bound
assertion** and every normalisation check (3.3e-16). What catches it is
**detailed balance** (1.5e-1 on the star). I relayed the direction as a general
fact and it was propagated as one; it is not.

### Two things already visible for the memory item
- `shared.kernels._spread` allocates a fresh `zeros_like` **per edge**, so a
  full-row-set layer at n=14 peaks near **3x** its 2.15 GB array and **will swap
  on this machine.**
- The memory ceiling is **again above measured availability**: 8.0 GiB ceiling
  against 6.3 GiB available.

---

# SP2, 2026-08-30 — THE PER-FAMILY WALL TABLE, WITH THE BINDING RESOURCE NAMED

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python`, Apple M2, 8 cores,
24 GiB. Load average ran **2.6 to 10.6** across the pass, with one competing
`pytest` holding ~1 core of 8 for the first third. **Nothing here was taken at
load 200.** Every row below says whether it was taken under load; where a number
matters and was taken under contention, both readings are given.

## The method, in one line

For each route, push *past* the declared `valid_n` and record which of **time,
memory, dynamic range** fails first — then say whether the declared number came
from a resource or from someone stopping.

## The table

| family / route | declared `valid_n` | **binds on** | at | the measurement |
|---|---|---|---|---|
| `perfect_matching` / `dense_2n_recursive` | 14 | **MEMORY** | n=16 | 2.44 GB peak at n=14 in 5.13 s; step is exactly 16x, so n=16 is 32 GiB against 24 GiB physical. n=15 does not exist (PM needs even n). |
| `perfect_matching` / `pair_chain` | **40** | **MEMORY** | n≈110 | `matching_dp(80,2)` = **15.2 s / 1.78 GiB**. The declared 40 with the note "n=48 exceeds the 120 s cap" is **contradicted by the family's own `phase13.py`**, which runs the same chain to n=80 and says memory. Measured n=48 = 41.8 s for all row weights x 24 depths. **routes() is stale by 2x.** |
| `perfect_matching` / `shell_chain` | 1024 | **DYNAMIC RANGE (loud)** | n=1280 | `comb(n,k)` -> float raises `OverflowError: int too large to convert to float` at n=1280. Build at n=1024 is 12.4 s / 0.10 GiB. **But a SILENT underflow starts at n=538** (below: it does not move the answer). |
| `graphs/star` / (the reach route is **not in `routes()`**) | routes() says **20** | **DYNAMIC RANGE (loud, named)** | n=512 | n=448 in **24.0 s** (`results/phase1_xl.json`), n=512 raises `phase1.DynamicRangeExceeded` at smallest positive reference mass 1.113e-308. `ensemble.routes()` tops out at `matrix_free_2n` n=20 — **22x below the demonstrated reach, and the route that reaches it is not listed at all.** |
| `graphs/complete` / `orbit_chain` (max over rows) | 400 | **TIME (the 120 s cap)** | n≈230, **bracketed by measurement** | 0.13 / 0.68 / 5.31 / 20.76 / 67.87 / **136.09** s at n=25/50/100/150/200/**250** (the last two at load 3.6-5.0). 200 is inside the cap, 250 is outside it. Memory 0.141 GiB at n=250 — nowhere. |
| `graphs/complete` / `weight_chain` (single label) | **16384** | **DYNAMIC RANGE (SILENT)** | **n=2404** | see below — this is the serious one |
| `graphs/cycle` / `single_row_all_zeros` | 20 | **TIME (the cap)** | n=20-21 | n=20 was **143.2 s under load 8-10**, and **39.3 s after the `apply_layer` fix at load 5.6-8.4**; per-layer isolated 170 ms at n=20, 329 ms at n=21. State 8 MiB. Dynamic range nowhere: `pi_min ~ 3^-n` underflows near n=645. |
| `graphs/path` / `dense_2n` (the eps_r curve, all rows) | 12 | **TIME (the cap)** | n=11 | measured ms/layer 41.2 / 235.6 / 1028.4 / 5155.7 at n=10/11/12/13; the curve needs 397 depths at n=10 growing ~58 per size, so n=11 is ~108 s of layers alone and n=12 is ~530 s. Production `phase1.run` stops at **n=10** (21.9 s). Memory does not bind until n=14. |
| `graphs/path` / a single-label route | **does not exist** | — | — | **This is a stopping point, not a wall.** `graphs/cycle` has exactly this route (`amplitude.py`) and reaches n=20 with an 8 MiB state; the path's per-layer single-column cost is measured **identical to the cycle's** (4.6/30.2/170.0/336.1/840.4 ms at n=16/18/20/21/22). The path is the only `graphs/*` cell with no reduced route. |
| `brickwork/*` / `all_labels_cycle` | 13 (open), 12 (periodic) | recorded **TIME**; **actually MEMORY first** | n=14 | the note says "101 s at n=14 for T=8, all inside the 8 GiB ceiling". Measured: `apply_layer`'s transient peak for a single `n/2`-edge gate set is **5.00x |S|**, flat at n=8,10,12 — so n=14 needs `6 x 2.0 GiB = 12 GiB` live against an 8.0 GiB ceiling and ~6 GiB availability. **The 101 s is a swap measurement.** After the allocation fix it is 4.25x = 8.5 GiB, still at the ceiling. |

## The one that matters: `graphs/complete/weight_chain` returns 1.0 for 1e2047

`phase1.row_curve` masks with `sup = Pi > 1e-300`. The all-zeros query row's own
reference mass is `Pi[home] ~ 10^(-0.125 n)`, so **at n = 2404 the home state
leaves its own support set** (bisected exactly: in at 2403, out at 2404). Above
that the max is taken over a set that **excludes the label the row starts at**,
which is where the relative error lives.

| n | reported `eps_r(T=1)` | truth, from the log reference |
|---|---|---|
| 2400 | 3.208e+299 | 3.564e+299 |
| 2500 | **1.000e+00** | ~1e312 |
| 4000 | **1.000e+00** | ~1e499 |
| 16384 | **1.000e+00** | ~1e2047 |

It does not raise. It runs n=16384 in **28.2 s / 0.099 GiB** — comfortably inside
both other resources — and returns a number that is wrong by two thousand orders
of magnitude. The declared `valid_n` is **16384, i.e. 6.8x past the wall.**
No recorded result uses it (`reference/phase1.json` stops at n=256), so nothing
published is wrong; the reach declaration is.

Separately, `chains.relative_error_row`'s `rtol=1e-12` **relative** mask (used by
`gate.py`) moves the same family's answer by **145.9x at n=400** and 15.1x at
n=200 against an exact-zero mask, because the argmax sits at `pi/pi_max = 2.3e-49`.
`gate.py` applies the same mask to *both* routes it compares, so the gate agrees
with itself and cannot see it — and it runs at n=6,8 where the mask is inert.

## The generalisation, which is the transferable half

> **A dynamic-range wall is only a wall if the ARGMAX is on the wrong side of
> it. Which side it is on is a measurement, not a deduction — and the same
> resource, in two families, gave opposite answers.**

- `perfect_matching/shell_chain`: 307 of 513 supported classes (60%) have
  underflowed to exact zero by n=1024, silently, starting at **n=538**. Measured,
  it **does not matter**: the argmax is at class k=0 at every n and depth tried
  (n=256, 512, 640; T=1,4,16,64), and `Pi[0] = 2.31e-128` at n=1024, far above
  the floor. The route's answer survives to the loud OverflowError at n=1280.
- `graphs/complete/weight_chain`: the argmax **is** the home class and the home
  class **is** what underflows. Same resource, same silence, and the answer is
  destroyed.

So "carry `log(1+error)` end to end" — upstream's unimplemented fix, which moves
a dynamic-range wall and nothing else — buys:
- **`graphs/complete/weight_chain`: everything above n=2404** (currently wrong);
- **`graphs/star`: n=512 upward** (currently refused, loudly and correctly);
- **`perfect_matching/shell_chain`: n=1280 upward**, but only after the
  `comb -> float` conversion is also fixed, and it buys nothing below that;
- **nothing at all** for `graphs/path`, `graphs/cycle`, `brickwork/*` or PM's
  `dense_2n_recursive`, whose walls are time and memory at n <= 20.

## Two of my own methods corrected in this pass

1. **Never time under `tracemalloc`.** `matching_dp(80,2)` measured **69.1 s**
   with tracemalloc active and **15.2 s** without, twice, at the same load —
   a 4.5x instrumentation cost on allocation-heavy code. I nearly filed the 69 s
   as evidence that time binds where memory does.
2. **"Dropping `m(C)` under-reports" is withdrawn** — see the correction inline
   above. The direction is not a guard; the second clause is. It is repeated as a
   general fact in `families/graphs/complete/chains.py`'s module docstring
   ("**always under-reports**"), which is my error propagated into family code.

## And the standing question this pass adds

5. **Did the declared reach come from a resource, or from someone stopping?**
   Four of the ten routes above have a `valid_n` that no measurement supports:
   `pair_chain` (40 against a measured 110), `star`'s whole table (20 against a
   demonstrated 448), `weight_chain` (16384 against a wall at 2404), and
   `graphs/path`'s missing single-label route. `valid_n` is the field
   `CONVENTIONS.md` makes every recorded number cite, so a stale one is not a
   comment — it is a provenance claim.

## `apply_layer` allocation: measured, landed, and what it gives up

`shared/kernels.py::_spread` allocated `np.zeros_like` **per edge** and
`apply_layer` allocated a full-size `acc` **per gate set** plus a `p*acc`
temporary. Transient peak, measured with `tracemalloc` at n=8,10,11,12 (flat in
`n`, so structural):

| gate-set shape | before | after |
|---|---|---|
| 1 edge (`graphs/*`) | **3.25x |S|** | **1.25x** |
| `n/2` edges (`brickwork/*`, PM) | **5.00x |S|** | **3.25x** |

Fix: the **last edge of a gate set writes straight into `out`** with the mixture
weight folded into its coefficient (`out` is an accumulator starting at zero, so
that is exactly the operation), and intermediate edges ping-pong **two** reusable
buffers. A single-edge gate set now allocates nothing at all.

Wall time, ms/layer, no tracemalloc, load 5-10:

| case | n | before | after | speedup |
|---|---|---|---|---|
| `graphs/path`, full row set | 10/11/12 | 39.4 / 213.1 / 902.3 | 15.4 / 88.2 / 404.4 | **2.6 / 2.4 / 2.2x** |
| `graphs/path`, single column | 18/20/22 | 37.2 / 176.8 / 808.9 | 24.7 / 100.9 / 583.5 | 1.5 / 1.8 / 1.4x |
| `brickwork/open`, full | 10/12 | 18.5 / 428.9 | 18.9 / 382.5 | 1.0 / 1.1x |
| `perfect_matching`, full | 8 | 116.7 | 87.1 | 1.3x |

End to end: `graphs/cycle` `amplitude(20)` goes **143.2 s -> 39.3 s** with
`A = 17.938803` unchanged to every digit printed — but the 143.2 s was taken at
load 8-10 with a competing `pytest` and the 39.3 s at load 5.6-8.4, so the
honest claim is *"1.75x per layer, and n=20 moves from over the cap to inside
it"*, both measured.

**What it gives up, stated because a speedup without a cost is uncharacterised:
bit-identity.** Folding `p` into the per-term coefficient reassociates the sum,
so results are no longer bit-reproducible against the old applier. Measured over
194 cases (5 graph/PM families x n=4..7 x q=2,3 x both sectors x uniform and
random weights, plus both brickworks and an `out=`-reuse depth-2 case): worst
`|old-new|` **3.55e-15**, bit-identical in 48/194. On real depth-12 kernels the
relative disagreement is **<= 6.8e-15** and the row-sum conditioning is
unchanged (`3.4e-15` against `3.2e-15` at n=10). Suite green before and after:
**201 passed, 4 skipped**.

---

# SP3, 2026-08-30 — THE ROUTE TABLE TRANSLATED TO THE NOTION BOARD (perfect_matching)

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 8 cores, 24 GiB. Load average **4.0 at the start, 6.7–13.9 across the
pass**, one other agent live in `families/perfect_matching`. **Nothing here was
taken at load 200.** Longest single run 11.6 s (n=4096 TVD); the n=12 dense
gate is 14.5 s per sector. No profiler, no `tracemalloc`, ever, on a timing.

## The one-line finding

**Four of PM's eight notions are recorded at n=14 and NONE of them needs the
dense route.** Two need *no computation at all*, one needs a transcription, and
one needs ~40 lines whose gate I have already run. `n=14` is `dense_2n_recursive`'s
memory wall (real, SP2) attached to notions that left that route this afternoon.

## 1. Per notion: route, reach, binding resource, measurement

| notion | best route | reach | binds on | the measurement |
|---|---|---|---|---|
| `spectral_gap_weak`/`strong` | `shell_chain` | **1024** | representation (loud) | as SP2; `lamstar.json` at 1024. strong = weak by G2 sector similarity. |
| `anticoncentration` | `shell_chain` | **1024** | representation (loud) | `anticoncentration.json` at 1024. |
| `additive_weak` | `shell_chain` | **1024** | representation (loud) | `ladder.json`, `residuals.json` at 1024. |
| `measurable_weak` | **= `additive_weak`, identically** | **1024 TODAY** | **nothing** | `shared/notions.py::_measurable_from_additive` is `return value`. The 14 comes from `all_notions.py::stage_sweep_fast` being the only stage that emits a row *named* `measurable_weak`. **Zero compute.** |
| `relative_weak` | `pair_chain` | **80 recorded, ~110 reachable** | **MEMORY** on `matching_dp` | `phase13.json` has 1560 `relative_weak` rows to n=80 on this route. `matching_dp(80,2)` = 15.2 s / 1.78 GiB (SP2). Cost is `O(n^5)` floats -> n=96 ~2.7 GiB / ~38 s, n=110 ~5.4 GiB / ~73 s against ~6 GiB available. **n=96 and n=110 are EXTRAPOLATED from the measured n=80, not measured.** |
| `relative_strong` | **`mixed_chain` marked/weight chain** | **1024 TODAY**, ~4096 in <120 s | time, then a loud int-digit limit at n≈7143 | see §2 and §3. Build + 2.2n depths at n=1024 = **3.02 s / 0.067 GiB**; n=2048 = 19.4 s / 0.198 GiB. |
| `additive_strong` | **`mixed_chain` marked chain, direct mass propagation** | **≥4096**, bracketed | loud int-digit limit at n≈7143 | see §4. n=1024, 60 depths = **0.63 s / 0.155 GiB**; n=4096 = **11.6 s / 0.70 GiB**; n=8192 **raises**. |
| `measurable_strong` | **= `additive_strong`, identically** | rides on it | nothing | same one-line identity. |

**Nothing in this family genuinely needs all `4^n` pairs.** `dense_2n_recursive`
is a *gate* for the strong notions, not their route: it is what establishes
*which row* the max sits on, at n<=12, and the lumped chain then carries the
value. `theory.tex` already says this in prose ("the chain cannot see the argmax
and the dense route cannot see the depth"); the board does not.

## 2. The licence that moves the two strong notions: THE MIXED ARGMAX ROW IS ALWAYS SUPPORT-SIZE 1

Measured on the full `2^n` mixed kernel at **n=6,8,10,12**, q=2, T=1,4,8,12,24
(`recursion.layer_matrix_recursive`, 14.5 s at n=12):

- the argmax query row for **both** TVD and the pair ratio is a **support-size
  `k=1`** label at **every one of those 40 (n,T,functional) points**;
- the TVD-by-support-size profile is strictly maximised at `k=1` with a clear
  margin (n=10, T=12: `1.246e-2` at k=1 against `3.45e-3` at k=2);
- the spread **within** the k=1 class is `<= 6.2e-16` — an exact `S_n` tie, so
  the argmax *label* is roundoff-chosen and the argmax *class* is not;
- the mixed value dominates same-sign at every point (n=12, T=12: `1.69e-2`
  against `4.10e-4`), so **the strong notions ARE the mixed numbers.**

A `k=1` row's stabiliser is `S_{n-1}`, whose orbits are **exactly**
`mixed_chain.marked_states` — so the 2n-state marked chain is not a bound for
that row, it is **exact**. I gated it: marked chain vs full `2^n`, n=6,8,10,
T=1..24, **worst relative disagreement `3.3e-10` on TVD and `6.3e-12` on the
pair ratio at T=24, `<= 1.8e-13` at T<=12** — and the T=24 residual is the
*dense* route's own cancellation floor (it propagates rows directly), not the
chain's.

> **The generalisation.** A lumped chain is exact for a query row whose
> stabiliser generates the lumping — and *which* row that is, is a
> **measurement**. PM's same-sign side already knew this (`shell_chain` is
> exact for b=0 and the extremal row is measured to be the argmax); nobody ran
> the same measurement on the mixed side, so four notions stayed on the dense
> route. **Ask, per sector, which row wins, before deciding a notion needs the
> full space.**

## 3. `relative_strong`'s n=1024 DATA ALREADY EXISTS — as prose

`theory.tex` §5 records the depth-to-reach at `eps=1` as
`191.212/191.290`, `384.143/384.190`, `770.719/770.747`, `1544.601/1544.616`
(form/measured) for **n=128,256,512,1024, q=2 and q=3**, tagged
`[VERIFIED, 128<=n<=1024]`. **It is in no JSON**: the only `relative_strong`
rows in `reference/` are `extremal_row.json` and `support_audit.json`, both at
n=12.

**Independently reproduced, cheaply.** My own crossing depths on the marked
chain: `T(eps_r<1)` = **96 / 192 / 385 / 771 / 1545** at n=64/128/256/512/1024,
against theory.tex's 191.29 / 384.19 / 770.75 / 1544.62. Agreement to the layer.
So the prose numbers are real and the transcription is safe.

**And the value itself overflows float64.** `log10 eps_r(T=1)` = 37.4 / 75.9 /
153.0 / 307.1 / **615.3** at n=64/128/256/512/1024 — i.e. `~10^{0.6n}`. Above
n≈512 `relative_strong` **cannot be recorded as a float**; it must be recorded
as `log10`, or as the depth-to-reach. That is a property of the notion, not of
the route.

## 4. `additive_strong`: the direct mass route, gated, and it is trivially cheap

Do **not** reuse `diagonal_curve`'s gauge for it (§5). Propagate the row
distribution directly on the marked chain, `P <- P M`, and read
`TVD = (1/2) sum_C |P[C] - Pi[C]|` in **mass** coordinates. `P` is a probability
vector so nothing underflows; `Pi[(1,1)] = 10^-616` at n=1024 underflows to
`0.0` and contributes `10^-616` of **absolute** error to an absolute quantity.

Gated by me against the full `2^n` route at n=6,8,10, T=1..16: **worst relative
disagreement `3.0e-12`.**

| n | 60 depths | peak RSS | T(TVD<1e-3) | T(TVD<1e-6) |
|---|---|---|---|---|
| 64 | 0.004 s | — | 21 | 29 |
| 256 | 0.04 s | — | 24 | 33 |
| 1024 | **0.63 s** | 0.155 GiB | 28 | 36 |
| 4096 | **11.6 s** | 0.70 GiB | 32 | 40 |
| 8192 | **raises** | — | — | — |

**The depth of interest grows logarithmically** (21 -> 32 across a 64x in n), so
60 depths is enough at every size — unlike `relative_strong`, whose depth grows
like `1.5n`. That asymmetry is why `additive_strong` is the cheaper of the two.

## 5. THE NUMERICAL DEFECT, AND IT IS THE "ARGMAX ON WHICH SIDE" RULE AGAIN

`mixed_chain.diagonal_curve` builds `u = delta_{i0} - Pi[i0]*one` from the
**float** reference. `Pi[i0] ~ 10^{-0.6n}` underflows to exactly `0.0` from
**n≈538** (measured: `8.5e-306` at n=512, `0.0` at n=768). The subtraction
silently vanishes and the routine propagates `P/Pi` where it means `P/Pi - 1`.
The docstring fixes the *sibling* issue in the same function — "`lgPi[i0]` is an
EXACT `log10`, not `log10(Pi[i0])`" — and misses this one.

**Measured consequence for the diagonal readout: NONE, and that is the finding.**
Against a scaled-init route that does subtract, at n=768 and n=1024:
`T(eps<1)` = 1158 / 1545 and `T(eps<1e-3)` = 1166 / 1553, **identical on both
routes**. They differ only below `1e-12`, past the scaled route's own floor.
**So the recorded n=1024 `relative_strong` numbers stand.** The omitted term is
`10^-613` and is unrepresentable, so it never contaminates the vector.

**Measured consequence for a max-over-classes or TVD readout on the same
propagation: FATAL.** My prototype log-domain TVD on that gauge returned a
**constant `0.5`** at n=1024 and n=2048 — and reported `T(TVD<1e-3) = 19` at
n=1024 against `26` at n=512, i.e. *more converged at larger n*, a curve that
looks better than the correct one. It did not raise.

> Same resource, same function, two readouts, opposite outcomes — exactly
> SP2's `shell_chain`-vs-`weight_chain` pair, now **inside one routine**. The
> rule sharpens: *a dynamic-range wall is a property of the (route, READOUT)
> pair, not of the route.* Do not inherit a route's clean bill of health when
> you change what you read off it.

Two more, both loud and both unrecorded anywhere:

- `mixed_chain._big_log10` uses `len(str(x))`, so it hits Python's 4300-digit
  integer-to-string limit at **n≈7143** (q=2) with
  `ValueError: Exceeds the limit (4300 digits)`. Measured: n=4096 fine, n=8192
  raises. **This is the true ceiling of every mixed-chain readout**, and it is a
  one-line `sys.set_int_max_str_digits` away from not being one.
- `lumped.py`'s module docstring still asserts *"Dropping `m` always UNDER-reports
  a TVD, so no upper-bound assertion can catch it"*. **That direction is my own
  withdrawn claim** (measured on the star: over-reports same-sign, under-reports
  mixed). This is the **second** copy of my error in family code, after
  `graphs/complete/chains.py`. The second clause is the load-bearing one and is
  correct; the direction word must go.

## 6. Cells per hour, ranked

| rank | move | cells | work | why it is where it is |
|---|---|---|---|---|
| **1** | `measurable_weak` 14 -> 1024 | 1 | **minutes** | one recorded row citing `_measurable_from_additive`. No computation exists to do. |
| **2** | `relative_strong` 14 -> 1024 | 1 | **~30 min** | transcribe theory.tex §5 to JSON, or re-run: 3.0 s at n=1024. Record `log10`, not the value. |
| **3** | `additive_strong` 14 -> 4096 **+ `measurable_strong`** | **2** | ~1-2 h | ~40 lines; my gate at n=6,8,10 (3.0e-12) is the one to reproduce in the commit. Carries `measurable_strong` free. |
| 4 | `relative_weak` 80 -> 110 | **0** | half a day, memory-bound | it is already recorded at 80 and the cell does not change colour. **Do this last or not at all.** |

**Ranks 1-3 are four cells and none of them runs a job longer than 12 s.** Rank
4 is the only PM item that genuinely fights a resource and it buys nothing.

## 7. Stale `routes()` in `families/perfect_matching/ensemble.py`

Two, and both are the shapes SP2 named:

1. **`pair_chain: valid_n (2, 40)`** with the note *"n=48 exceeds the 120 s
   cap"* — **contradicted by this family's own recorded data**:
   `reference/phase13.json` carries 1560 `relative_weak` rows at
   `route='pair_chain'` up to **n=80**, and `matching_dp(80,2)` is 15.2 s. The
   declared reach is half the reach the folder has already published on.
   *A `valid_n` that a sibling JSON in the same directory refutes is the worst
   case, because `CONVENTIONS.md` makes every recorded number cite the field.*
2. **`mixed_chain`'s two chains are absent from `routes()` entirely.** Same
   shape as `graphs/star`, where `routes()` said 20 and the route that reached
   448 was not listed. Measured reach **4096** (11.6 s), loud failure at
   n≈7143. This is now the route behind two — soon four — notions.

`dense_2n_recursive: (2,14)` and `shell_chain: (2,1024)` are **correct** and I
re-affirm them. But `dense_2n_recursive`'s note is why four notions are recorded
at 14; it should say what does **not** need it.

## 8. What I did NOT get to — do not redo my reading

- **Everything mixed-sector here is q=2 only.** The k=1-argmax measurement, the
  marked-chain gate, and all timings. `theory.tex` claims q=3 at n<=1024 for
  `relative_strong`; I did not check it.
- **The k=1 argmax is measured only to n=12** (the dense route's own reach) and
  only for T in {1,4,8,12,24}. It is a measurement, not a theorem, and the
  strong-sector dominance over same-sign is measured on the same 40 points.
- **`relative_weak` at n=96 and n=110 are `O(n^5)` extrapolations** from the
  measured n=80, *not* measurements. I deliberately did not run them: ~5.4 GiB
  against ~6 GiB available with another agent live on the box.
- **The other six families' notion-by-notion translation is untouched.** This
  pass is PM only. `graphs/star` is the likely twin (SP2: `routes()` 20 vs a
  demonstrated 448) and nobody has asked which of ITS notions sit on the dense
  route for no reason.
- I did not check whether `sn_rows` could serve the strong notions past 14; it
  sits on `dense_2n_recursive` and inherits its memory wall, so I believe not,
  but I did not measure it.
- I did not read `all_notions.py`'s `stage_reach`/`reach_fast` blocks, which are
  the cost model the family uses to decide what to run.
