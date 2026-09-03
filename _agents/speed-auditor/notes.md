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

---

# SP4, 2026-08-31 — A REJECTED OPTIMISATION THAT WAS REJECTED ON THE WRONG RESOURCE

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 8 cores, 24 GiB. Load average **1.9–11.5, typically 3–7. NOT under
load.** No competing `python` at the start of any timing. **Swap was already
10.7 GB used of 11.3 GB before I began** and grew to 12.5/13.3 GB across the
pass; every run that pushed pages out says so and by how much. Never timed
under `tracemalloc` (my own SP2 correction). Longest single run 131 s.

## The finding in one line

`families/perfect_matching/optimizations.md` recorded *"sharing the memo across
`h` would be 11x faster and needs 1.5 GB, so it is not done."* **The 1.5 GB is
the union over all `h`; the memo is never asked to hold the union.** With
eviction the shared memo's peak is **identical to the byte** to the per-`h`
memo it replaces (0.008 / 0.070 / 0.351 GiB at `n = 32/48/64`) and the sweep is
**5.8x faster** at `n = 64`, bit-identical.

## The eleventh shape, and it is the cheapest one on this list to check

> **A cost recorded for a shared object is a cost for its LIFETIME, not for its
> peak — and a rejection has to name which one it weighed.**

Every memoisation decision has two numbers, the *total ever allocated* and the
*maximum live*, and they can differ by 5x (9.91 GiB vs 0.351 GiB here). The
rejection compared the shared route's **total** against the per-`h` route's
**peak** and concluded the shared route was expensive. Both numbers were
correct. Neither was comparable to the other.

**The diagnostic, and it costs one paragraph of algebra rather than a run:**
*for how long is a cached entry actually needed?* Here the answer was exact and
sitting in plain sight — `_census_law`'s key `(a,b,c,d)` **does not mention
`h`**, so key `(a,b,c,d)` is used by exactly `h in [a+b, n-c-d]`, a contiguous
interval, and an ascending sweep can retire a key the instant it passes the
end. Interval liveness ⇒ monotone order is optimal ⇒ peak = max over `h` of the
per-`h` set ⇒ **sharing is free.**

I now ask this of every cache before benchmarking it: **is the key's live range
an interval in the loop variable?** If it is, the memory objection is usually a
mirage and the only question left is the loop order.

## Corollary: the resource that rejected an optimisation should be re-measured before the optimisation is re-proposed

Three of my own findings this year (SP1's `4^n` bytes, SP2's `MEMORY_FRACTION`,
this one) turn on someone quoting a memory number that was *measured on a
different program*. Adam's C14 is the time-side twin ("record which term binds
and at what size"). The union of the two is: **a recorded cost is a measurement
of a program, and it expires when the program does.**

## What actually binds this sweep, and the shape is unusual

After the fix, `n = 100` runs in 70.5 s — **59% of the 120 s cap** — and is
refused at `n = 104` by **memory**, at 96% of the 8.0 GiB ceiling. So:

> **A cell where the time cap is not the binding resource and never was.**
> `n = 104` would take ~92 s, comfortably inside the cap, and cannot run.

The peak lives at `h = n/2` — the live set is `{a+b <= n/2, c+d <= n/2}`,
growing like `n^6`, i.e. `n -> n+12` is 2.3x — and it is *the same set the
unshared route needed*. So the optimisation neither bought the reach nor cost
it, which is worth saying because a 5.8x speedup normally gets credited with
the size it enables and here it should not be.

Peak-memo counting, `q = 2`, box vs reached (the reached/box ratio is flat at
**0.58–0.61**, which is why a counted box is a usable refusal):

| n | 48 | 64 | 80 | 88 | 96 | 100 | 104 | 112 |
|---|---|---|---|---|---|---|---|---|
| box, GiB | 0.114 | 0.586 | 2.117 | 3.676 | 6.093 | **7.728** | 9.712 | 14.97 |
| reached, GiB | 0.070 | 0.351 | 1.249 | 2.157 | 3.557 | **4.502** | — | — |
| seconds | 2.67 | 9.36 | 25.54 | 39.10 | 61.63 | **76.75** | ~92 | ~128 |

## Two stages, two walls, and after a speedup the OTHER one binds — again

Exactly SP1's lesson ("when a stage gets 1000x faster, re-derive which stage
binds"), third instance. `stage_argmax` is `T <= 40`, build-dominated, and the
memo fix moved it 5.8x. `stage_deep` is `T = 4n`, so its readout carries **one
extra power of `n`** (depth window `~n` on top of `sum_h states^2 ~ n^5`) and
the readout **overtakes the build between `n = 80` and `n = 100`**:

| n | build | deep readout | total |
|---|---|---|---|
| 80 | 22.3 s | 11.3 s | 34.3 s |
| 100 | 63.6 s | **63.9 s** | **131.3 s — over the cap** |

The right move is the cap's own: **split at `h = n/2` into two ~70 s scripts.**
Peak memory is unchanged because it sits at `h = n/2` either way, so the split
costs only the duplicated low-`N` keys. Filed, not taken.

## The numerical half, and it is the more valuable one

`tvd_log_curve`'s floor detector (`a >= last` on `sum_O |w|`, latched by
`floored is None`) is **named for the round-off floor and measures the
saturation plateau.** At shallow depth the row is unmixed and `sum|w|` is
exactly `2.000...` to 16 digits; the last-bit wobble on a flat sequence trips
it at `T = 2`. The plateau **lengthens with `n`** — `{2}` at 48, `{2,3}` at 64,
`{2,3,4}` at 80 — and that is the *entire* content of the recorded
`h_with_observed_tvd_floor` going `2 -> 4 -> 80`. Meanwhile `h = 1` descends to
`log10 TVD = -116` at `T = 320` and floors nowhere.

Two generalisations I did not have before:

1. **A latching detector inherits the earliest false positive it can produce,
   forever.** Because the clause is `and floored is None`, one plateau hit
   masks every genuine floor after it. Past `n = 80` all `n` values of `h` are
   masked, so a guard whose docstring says "a curve is usable only below
   `floored_from`" now says "usable only below `T = 2`" and nobody reads it
   that way. **Ask of any first-crossing detector: what is the earliest thing
   that can trip it, and is that the thing it is named for?**
2. **A diagnostic that degrades with size is worse than one that is absent**,
   because it is trusted most exactly where it is least informative. This one
   reported `2` of 48 at `n = 48` (plausible, nearly right) and `80` of 80 at
   `n = 80` (meaningless), and the trend reads as "numerics getting worse with
   `n`", which is the story a reader expects.

## The cap constant is 600, and that is why the deep stage's overrun was invisible

`shared/budget.py:105`: `CAP_SECONDS = 600.0`, from an overnight lift whose own
comment says *"Restore 120.0 when the shift ends."* Consequences I measured
rather than assumed: a 131.3 s stage passes `hard_cap()` silently while being
9% over the cap every docstring in the family reasons about; and two stage
predictions in this file alone were stale by 4–5x (`argmax` predicted 40 s for
a 4.7 s job, `gate` 12 s for 2.5 s) because nothing re-ran them and nothing
objected. **A cap that is 5x looser than the documented one does not fire on
the cases the documentation was written to catch, and its second-order effect
is that every cost prediction downstream stops being maintained.**
I did not change it — it is shared infrastructure and a cap is not an
auditor's to move. Filed with an owner.

## Method notes from this pass

- **Write the bit-identity gate before the benchmark, and write its control in
  the same commit.** 264 layer matrices under `array_equal` cost 0.2 s and
  turned "5.8x, probably safe" into "5.8x, and here is the JSON reproducing to
  the bit". The control (a memo keyed on `(a+b, c+d)` — the two array
  dimensions, which is the *natural* wrong sharing) moves the answer by `1.0`,
  so the assertion has been seen to fail.
- **A refusal should be a counted bound, not a fitted one.** I first wrote
  `peak_memo_bytes` as `0.62 * box`, calibrated on `n = 48..96`, and it
  under-predicted at `n = 14` — where its own test lives. Returning the exact
  box and recording the measured 0.58–0.61 fill *in the docstring for the
  reader* is strictly better: it errs in the safe direction and cannot go
  stale. C5's "a bound is a gate or an error bar, never both", one more time.
- **Two algorithmic ideas that did NOT work, recorded so nobody re-runs them.**
  (a) Reordering the recursion's distinguished-vertex preference to consume
  *support* sites first, so it terminates at `a = c = 0`: measured
  **identical** cost and memory at `n = 32..80` (26.20 s vs 25.54 s at
  `n = 80`) — the reachable key set is the same. (b) Trimming the memo arrays
  to their true nonzero bounding box: only **17%** (the arrays are 61%
  nonzero, but the sparsity is triangular, not rectangular). Neither moves the
  memory wall.
- **`git status` at the top of a session is a snapshot of a live tree.** Three
  files listed as modified when I started were committed by someone else
  mid-pass, and `reference/stab_chain.json`'s `deep` unit strings were stale
  against their own source — my re-run is what surfaced it. Diff every path
  against `HEAD` field-by-field before committing, not just `--stat`.

---

# SP5, 2026-08-31 — THE SYMMETRY THAT HALVES THE TIME AND NOT THE MEMORY

**Conditions.** Same box. Load **2.9–6.8 with no competing `python`** for
everything in §1–§3 (**not under load**); load **8–46** after 21:01 from
another agent's job, and the two numbers taken then are marked. Available RAM
fell 6.56 → 6.05 GiB across the pass; swap 12.4–12.8 GB used of 13.3
throughout. Never timed under `tracemalloc`.

## The finding, and it corrects my own SP4 postscript

SP4 filed `census_law(a,b,c,d) = census_law(c,d,a,b)^T` as an untaken 2x. It is
real (`2.220e-16`, 1743 cases) and it lifts to `M_{n-h} = P M_h P^T`
(`2.220e-16`, `q=2,3`, `n=6..12`, every `h`). Taken, it is **2.0x on time**
(76.75 → 36.73 s at `n = 100`) and **1.12x on memory** (4.502 → 4.039 GiB).
It was proposed, and accepted by the brief, as a 2x on **both**. It is not.

**Two structural reasons, and the second is the transferable one.**

1. *Building only `h <= n/2` cannot reduce the peak, because the peak IS at
   `h = n/2`.* The live set `{a+b <= h, c+d <= n-h}` is a product of an
   increasing and a decreasing factor. Truncating the sweep removes the cheap
   tail and leaves the expensive end in place. I should have seen this from the
   `n^6`-at-`h=n/2` sentence in my own SP4 note and did not.

2. > **A symmetry of the OBJECT is not automatically a symmetry of the WORK.**

   The census law is exactly swap-symmetric; the *recursion that computes it*
   is not — `cv` is the first nonzero in the fixed order `(a,b,c,d)`, which
   breaks the swap — and **the memo pays for the recursion, not for the law.**
   So canonicalising the key halves the enclosing box and not the reached set:
   production reaches 0.615/0.600/0.590 of the box at `n = 48/64/80`, the
   canonical route 0.544/0.534/0.528. That 0.06-of-box gap is the entire
   memory saving.

   **The diagnostic, and it is cheap:** before pricing a symmetry as a memory
   saving, ask *is the algorithm equivariant under it, or only the answer?* If
   only the answer, you get the time (you skip work) and not the space (you
   still touch the same intermediates). Making `cv` swap-equivariant would
   close the reached set and buy the real 2x — untried, because even a perfect
   2x does not reach the size that motivated it.

This joins SP1's "which resource binds" and SP4's "lifetime vs peak" as the
third distinct way a memory number about a memoised recursion has been wrong on
this project. All three have the same root: **the memo is a fact about the
control flow, and every estimate that reasoned about the mathematics instead
was wrong in the safe-sounding direction.**

## The readout does NOT inherit the symmetry, and the argmax is in the half you would have skipped

`P` carries chain-`h`'s query state `(h,0)` to chain-`(n-h)`'s `(0,h)`, which is
**not** that chain's query state `(n-h,0)`. Measured, mixed sector, `T = 4`,
`n = 12`, `q = 2`: `tvd_1 = 7.31e-1` against `tvd_11 = 1.37e-2` (**53x**), and
`|d_1| = 3.34e4` against `|d_11| = 3.15e-2` (**10^6**). At `q = 3` it is 780x
and 10^10. `h = 0` makes it false trivially (`0` against `1.4e-2`).

Iggy's `tvd_h = tvd_{n-h}` to `1.0e-14` at `n = 80` is the **same-sign
additive** readout; the mixed strong readout is a different object and the
result does not transfer. **This is Adam's seeded item 4 — "same graph,
therefore same object" — in its numerical form: same symmetry, therefore same
readout.** And the sting is that the argmax sits at `h = 1`, i.e. in the half
the symmetry would have made "free", so a route that had assumed it would have
returned a plausible, smooth, wrong answer with no exception.

**What is actually free** (and is the whole win): the `n-h` readout runs on
`M_h` with no new array — start at chain-`h` state `(0, n-h)` and use the
**same** reference, because `Pi_{n-h}[(i,j)] = Pi_h[(j,i)]` identically and
`(0,0)` is fixed by `P`.

## `n = 128` is out of reach on this machine, and it is a COUNT

A 3-point fill-fraction extrapolation is not good enough for a number someone
will free RAM on. Walking the recursion **storing sizes instead of arrays**
gives the exact peak live memo in ~300 MB and 3–7 s. Validated against the
measured peak at `n = 48/64/80/96/100`, both routes: **exact to every digit
recorded** (e.g. 4.5024 vs the recorded 4.502).

| n | production | symmetric | fraction of 24 GiB | x the 8.0 GiB ceiling |
|---|---|---|---|---|
| 104 | 5.6471 | 5.0684 | 0.211 | 0.63 |
| 108 | 7.0228 | 6.3074 | 0.263 | 0.79 |
| 112 | 8.6708 | **7.7890** | 0.325 | **0.97** |
| 120 | 12.9368 | 11.6309 | 0.485 | 1.45 |
| **128** | 18.8298 | **16.9369** | **0.706** | **2.12** |

`n = 128` needs `MEMORY_FRACTION >= 0.706` for the memo and `>= 0.757` for RSS.
**Not a ceiling question:** 16.94 GiB is 71% of everything the machine has, and
there were 6.05 GiB available and 0.54 GB of free swap. Both bounds were shown
refusing it. I ran neither 128 nor 112.

**Third instance of the ceiling standing above what the machine can supply**
(SP1: 8.0 vs 5.60 available; SP2: 8.0 vs 6.3; now 8.0 vs 6.05). It is not
drifting — it is a constant fraction of a *nominal* 24 GiB on a box that never
has 24 GiB free. The fraction is not the problem; **the base it is a fraction
of is.**

## A refusal that is a counted bound can still be the thing that binds

`peak_memo_bytes` returns the enclosing box and errs upward on purpose — my own
SP4 rule, "a refusal should be a counted bound, not a fitted one", and I still
believe it. But the box is **1.72x loose, flat in `n`**, and it is now what
stops the sweep: `stage_argmax_contiguous` refuses `n = 104` saying it needs
8.6 GiB, and `n = 104` needs **5.65 GiB**. The exhaustive claim stopped at
`n = 100` for a bound, not for a resource.

> **The rule needs a second clause. A refusal must be counted rather than
> fitted, AND it must be counted on the set the program actually touches.** A
> loose counted bound is safe and it is still a wall — and unlike a fitted one
> it never announces that it is wrong, because it is not wrong, it is only
> distant. **Measure the slack in any refusal that is currently binding**; here
> the exact count costs 3–7 s against a 40–120 s stage and moves production
> alone from `n = 100` to `n = 108`.

That is the same shape as my SP2 standing question 5 ("did the declared reach
come from a resource, or from someone stopping?"), with a third answer added:
*or from a bound that nobody re-measured the slack of.*

## Method notes

- **My first symmetric-route timing said 14x SLOWER.** The cause was my own
  instrumentation: `entry()` called `live_bytes()`, an `O(#entries)` sum, on
  every insertion. A 36 s "measurement" of a 1.5 s job. *Instrument a memo with
  an incremental counter, never a re-scan* — and when a prototype of a
  known-cheaper algorithm comes out an order of magnitude slower, suspect the
  harness before the algorithm.
- **Validate a counting model against a measured instance before you predict
  with it, at more than one size.** The dry walk reproduced five measured peaks
  exactly; only then did I quote 128. Two sizes would have been a fit.
- **Re-baseline against the independent route, never against the stored JSON.**
  The dense `2^n` gate at `n = 8,10,12,14` × `q = 2,3` is unchanged on its worst
  cell (`diagonal_abs 7.994e-15`, identical to every digit) and moves 1.7% on
  `tvd_abs` (`1.547e-14 -> 1.573e-14`), 578x inside tolerance. And **0 of 203
  recorded rows moved at all** — `old == new` as float equality — because every
  recorded value is driven by `h = 1` and `h = 2`, whose keys are already in
  canonical orientation. The reassociation happens only near `h = n/2`, which
  never attains a max. *Worth predicting next time: reassociation only matters
  where the argmax is.*

---

# SF16, 2026-09-01 — `n = 128` exhaustively, and the route change SF15 said was needed

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 24 GiB. Load average 6–12 with Chrome and Messages resident
throughout, so **every wall time below is an over-read, not a clean number**;
the memory figures are not load-sensitive and are the ones the argument rests
on. New file `families/perfect_matching/block_chain.py`, tests in
`tests/test_pm_block_chain.py` (20, all passing; suite 530/14).

## What SF15 asked for, and what it turned out to be

SF15 counted `stab_chain`'s census memo at `n = 128` as **16.94 GiB** and
concluded "the route has to change ... the only untried lever is a
swap-equivariant distinguished-vertex rule, and even a perfect 2x lands at
8.5 GiB". That was right about the lever being insufficient and **wrong about
which lever was left**. Two structural facts remove the memo entirely.

### (B1) The layer kernel is a function of four intersection cardinalities

`K(S,S') = rho(|S&S'|, |S\S'|, |S'\S|, n-|S|S'|)`. Colour each site by
`(in S?, in S'?)` — `P,Q,R,Z` — and note the layer forces
**old-active iff new-active** on every matched pair, which leaves exactly six
admissible pair types. One-vertex conditioning then gives `rho` by a recursion
whose **memo entry is a SCALAR and whose key does not mention `h`**: one table
serves every `h`.

| | n=64 | n=128 | n=192 | n=256 |
|---|---|---|---|---|
| `rho` table | 0.07 s | **0.99 s** | 7.3 s | 32.4 s |
| peak RSS | 0.07 | **0.15 GiB** | 0.45 | 0.95 GiB |

**0.15 GiB against 16.94 GiB**, and the `n^6` is gone because the memo holds
numbers where the old one held `(a+b+1)(c+d+1)` arrays. Gated against an
independent closed form (edge enumeration, not vertex conditioning) at
`2.8e-17` and against `stab_chain.layer_matrix` itself at `2.2e-16`, every `h`,
`n = 8..14`, `q = 2,3`.

### (B2) The ~`n` chains are generated by `n/2+1` small matrices

`L^2({0,1}^n) = (+)_d S^(n-d,d) (x) W_d`, `dim W_d = n-2d+1`, so the layer acts
on `W_d` by `K_d` of size `n-2d+1` — and **`K_d` does not depend on `h`**. The
`(j,i)` chain at support `h` is `(+)_{d<=min(h,n-h)} W_d`, which is where its
`(h+1)(n-h+1)` comes from. Inside level `k` the orbit masses are hypergeometric
(and `q`-independent), so the symmetry-adapted basis is the orthonormal **Hahn
polynomials in `j`** and the transform is ORTHOGONAL.

Measured: blocks taken at `h = n/2` rebuild **every other `h`'s chain** to
`2.8e-16`, off-block leakage `4.6e-16`, eigenvalues `8.9e-16`. So one chain
build yields the complete spectral decomposition of all `n+1` chains, and the
blocks are `~n^3/6` numbers — **2.8 MB at `n = 128`.**

## THE FINDING, and it is a numerical one, not a speed one

**The route that is exact for one readout is catastrophically wrong for the
other, on the same eigenvectors — and the small-`n` gate cannot see it.**

- `relative_strong` (the per-label diagonal) is `sum_m lam^T psi_m[b]^2/pi(b)`,
  a sum of **non-negative** terms (the layer is an average of orthogonal
  projections — PSD measured at `-8.5e-17`). Nothing cancels, every depth comes
  out of one eigendecomposition, and **it never floors**. Exhaustive over `h`
  in **0.4 s at `n = 128`**.
- `additive_strong` (the `l1` ROW) from the same expansion carries
  `1/sqrt(pi(b)) ~ 1e38` in its coefficients while the row entries are `O(1)`,
  so the small entries die. At `n = 64` it returns **`2 max_b TVD = 4865`
  where the truth is `2.0`.** At `n = 12` it agrees to `5e-15`.

I had a green gate at `n = 12/14` and the method was already wrong. What caught
it was running the **`n = 64` acceptance test against recorded rows** before
believing anything at `n = 128`. Standing question to add to my list:

> **Does this gate's instance size reach the regime the failure lives in?** A
> dynamic-range failure is invisible below the size where the range opens. Gate
> at the largest size with an independent answer, not the cheapest one.

## The `h`-max is cut by two THEOREMS, never by an assumption

`h = 1 attains the max` stays an OUTPUT. The row readout is done by
propagation, on a set cut down by:

1. a TVD is at most `1`, so where `2 TVD(1,T)` already rounds to `2.0` the max
   is `2.0` to float precision;
2. `TVD(h,T) <= (1/2) sqrt(d(h,2T))` (Cauchy-Schwarz + reversibility), and `d`
   is the well-conditioned readout.

Surviving set, `q=2`, `T<=40`: `h <= 16 / 21 / 21 / 22 / 28` at
`n = 64 / 80 / 96 / 100 / 128` — **100 of 127 values of `h` excluded by theorem
at `n = 128`.** The bound is ~11 decades loose at small `h`, which is why it
prunes the tail and not the head; the head is cheap.

## Reproduced, then extended

Against the recorded exhaustive stages, worst RELATIVE difference:

| | n=64 | n=80 | n=96 | n=100 |
|---|---|---|---|---|
| `relative_strong` | 9.0e-15 | 2.7e-14 | 7.7e-15 | 3.2e-14 |
| `additive_strong` | 1.5e-5 | 1.3e-5 | 1.6e-5 | 1.6e-5 |

**The `1.5e-5` is the RECORDED row's floor, not mine, and it is demonstrated
rather than asserted:** the `rho`-built and census-built layers agree to
`8.2e-15` in the same deviation gauge, and at `n=64, T=40` the deviation gauge
gives `9.95012727e-11` against the absolute gauge's `9.94997487e-11`.
`stage_argmax` records `curves`, the absolute gauge, whose floor at `n = 64` is
`~1e-14` against a TVD of `1e-10`. **The recorded `argmax*` additive rows carry
~5 significant digits at `T = 40`, not 16** — filed for whoever quotes them.

`n = 128`, `q = 2`, `T <= 40`, all inside the cap, four processes:

```
blocks + all-h diagonal            60.2 s     peak RSS 0.62 GiB
exact l1 rows, h = 1..20           90.5 s
exact l1 rows, h = 21..25          80.3 s
exact l1 rows, h = 26..28          64.2 s
```

`additive = measurable strong` at `T = 8/16/24/32/40`:
`1.99953290 / 1.70320436e-1 / 4.14842350e-4 / 5.41281641e-7 / 5.87543246e-10`,
`h = 1` attaining at every depth, ties `28/16/4` at `T = 1/2/4` and `1` beyond.
`relative_strong(T=40) = 7.71839135e+58`.

## Two of my own gates were wrong, and both were caught by being run

1. **An unreorthogonalised Hahn basis is a silent `2.5e-8`.** Stieltjes loses
   orthogonality with the degree — `2.2e-14 / 4.7e-14 / 2.7e-13 / 1.6e-12` at
   `n = 64/96/128/160` — and the loss at the ENDPOINT `j = h`, the only value
   the diagonal reads, is four orders worse. One MGS pass returns `8.9e-16`,
   **flat in `n`**. The `relative_strong` value did not move, so this was a
   gate failing, not an answer failing — but it is the gate that would have to
   hold at `n = 256`.
2. **A certificate that checks only the excluded set passes on `h = 1` alone.**
   My `stage_assemble` verified that every EXCLUDED `h` stayed under the
   reported max and did **not** verify that the non-excluded `h` had actually
   been computed. When the three additive slices silently failed to run it
   reported "certificate closes at every depth" from `h = 1` — **and the number
   was still right**, because `h = 1` is the argmax. That is what makes the
   hole invisible. Coverage is now asserted and
   `test_assemble_refuses_when_a_non_excluded_h_was_not_computed` is the
   demonstration that it fires.

**Generalised:** a certificate has as many halves as it has quantifiers. "All
excluded `h` are safe" and "all non-excluded `h` were computed" are two claims;
checking one of them and reporting the conjunction is the same class of error
as C1's dropped multiplicity — it passes every assertion in sight.

## What binds now, and at what size

The `h = n/2` layer build (60 s at `n = 128`, growing like `n^5`) and the
residue `l1` chains (235 s in total, three slices). **Memory is nowhere near
binding any more: 0.62 GiB peak at `n = 128` against an 8.0 GiB ceiling.** So
the wall moved back onto TIME, and the next lever is the residue build, not the
memo. `n = 160` should fit the same four-process shape; `n = 192+` needs the
residue chains split further or built from the blocks (measured ~2.7x cheaper,
**not taken** — it is a signed sum where the `rho` build is non-negative, and I
would not trade entrywise relative accuracy for 2.7x without a gate that can
see the difference).

---

# SP-C1, 2026-09-02 — `graphs/complete`: the reach of a NOTION is the reach of its label SEARCH

**Conditions.** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 8 cores, 24 GiB, ~7.3 GiB available. **Load average 2.2–8.7, typically
3–6; nothing here was taken at load 200.** Other agents live on the box for the
second half, so `n >= 192` wall times are over-reads by ~10%; survivor sets,
margins and RSS are not load-sensitive. Longest run 224 s (`n = 384`),
deliberately, to bracket the cap. Landed: `families/graphs/complete/reach.py`,
`reference/reach.json`, `tests/test_complete_reach.py` (17 tests, 1.4 s; suite
651/14, was 634/14).

## The transferable finding, and it generalises past this family

**A board cell that looks like a compute wall was a SEARCH wall.** `complete`'s
cells read `10` while `additive.mixed_curve` reached `n = 8192` in 46 s. Two of
those `10`s were stale bookkeeping (the coordinator fixed them to 64). The rest
is that every notion except `anticoncentration` is `max over n+1 query weights`,
and the recorded value is the notion only as far as **which weight attains the
max** is established. That step cost `O(n^4)` (additive) or `O(n^5)` (relative)
where the value itself costs `O(n^2)` per depth.

> **Standing question, added.** For any max-valued notion, ask *two* reaches,
> never one: how far the VALUE computes, and how far the ARGMAX is established.
> They differ by an order of magnitude here and by a factor of 40 in
> `perfect_matching`. A single number in a cell has silently answered one of
> them.

## The construction: a `T`-independent exclusion certificate from PSD-ness

Reusable wherever a family's layer is a mixture of tensor products of
orthogonal projectors (`edge_averaged`, `uniform_random_matching`, any i.i.d.
Haar-gate layer). Write `g_h(T) = K^T(b,b)/pi_b(b) - 1`. PSD makes it
`sum_m lam_m^T c_{h,m}` with `c >= 0`, hence **exactly**

    g_h(T) <= lam_1^(T-Tp) g_h(Tp)                            for T >= Tp
    2 TVD(h,T) <= sqrt(g_h(2T)) <= lam_1^T sqrt(g_h(Tp) lam_1^-Tp)

so `alpha_h = g_h(Tp) lam_1^(-Tp)` — from a sweep to a SHALLOW `Tp` — beats
`beta = min_T eps(h*,T) lam_1^(-T)` on the cheap candidate row, and the whole
depth axis collapses to one comparison of two numbers. **Sweep to `Tp ~ 3n`,
claim over `Tdeep ~ 1.3 n^2`; the ratio is the speedup and it grows like `n`.**

Measured on complete, `q = 2`: relative survivor set `= {h*}` exactly at
`n = 32..256` both sectors (`n = 256`: 52 s mixed / 83 s same; `n = 384`: 224 s,
three scripts), and at `q = 2,3,4,5` to `n = 96`. Peak RSS **0.15 GiB anywhere**.
Against exhaustive: `n = 140` in one script for the relative search before.

**What it gives up.** The additive side loses the `sqrt` — Cauchy–Schwarz halves
the nats, so it is a **2.0x–3.8x pruning, not an identification**. The relative
side loses nothing. It certifies an interval `[Tp, Tdeep]` and is silent below
`Tp`. `Tp` is measured per sector (`3n` mixed, `6n`–`8n` same-sign) and a `Tp`
too small costs survivors, never correctness.

**`lam_1` must be an UPPER bound and must not come from a coincidence.** I took
it from the `h = floor(n/2)` chain, which by the branching rule carries every
distinct eigenvalue (`spectral.py`, gated `n = 6,8`) — so nothing rests on
complete's unexplained `lam_1(mixed) = lam_1(same,even)`. Cost 0.31 s at
`n = 192`. As a by-product that coincidence is now measured at `n = 48..256`
(`4.4e-16`, `2.0e-15`) where the README had it at `n <= 20`. **A structural fact
already written in a sibling module is usually cheaper than the measurement you
were about to make on it.**

## The numerical half: a dominance margin that decays is a licence that expires

Same-sign `h = 0` dominance margin: `0.199 / 0.123 / 0.089 / 0.069 / 0.056 /
0.040 / 0.023` nats at `n = 32/48/64/80/96/128/192` — `~6/n`, and the exhaustive
sweep's own margin runs the same way. The mixed sector's `h = n-1` dominance
goes `3.549 -> 1.848` over the same range. **So "the argmax is `h = 0`" and
"the argmax is `h = n-1`" are facts of very different robustness in one family,
and only the second is safe to extrapolate.** Upstream tried to prove the
same-sign one (dual Hahn, stochastic ordering) and failed; this is why.

> **Added to the list.** When a dominance claim is carried past its measured
> range, quote the MARGIN and its trend, not the argmax. An argmax is a label;
> a margin is the thing that runs out. (Adam reached the same rule from the
> other side — *the margin, not the argmax, is the quantity to record*.)

## Two of my own methods, corrected by being run

1. **`chains.initial_masses` puts `delta_b` at `(k,l) = (h,0)`, not `(0,0)`.**
   I read the diagonal at index `0` and got a "violation of half A" — a
   theorem — at `n = 48`, with `log g = -inf` on the argmax row. It looked
   like a real result for ten minutes. **A theorem contradicted by your own new
   code is an indexing bug with probability ~1**; check the index against the
   function that writes it before writing up the contradiction. `home_index` is
   now a named function with that story in its docstring.
2. **The margin I first reported was the wrong one.** I quoted
   `alpha[h*] - max(runner-up, beta)`, which is `~0` by construction because
   `alpha[h*] >= beta` always. The margin the exclusion actually uses is
   `beta - max_{h != h*} alpha[h]` — the slack every EXCLUDED row has. Same
   shape as a guard calibrated to the constant it guards: a margin measured
   against a quantity that bounds it by construction is not a margin.

## The cross-sector shape, seen a third time (PM F55, now complete)

A strong notion is `max over BOTH sectors`. `complete`'s `relative_strong` does
take a genuine max (both sectors, all `h`, `stage_which_diagonal`).
`additive.stage_strong_max` compares the mixed max against the same-sign
**`h = 0` row**, understating that sector by up to `1.4347x`, and
`reference/additive.json:strong_max[n=48].mixed_wins_from_T = 1` is **wrong** —
the true values are `1/1/1/2/8/6` at `n = 16/24/32/48/64/80`. Blast radius: that
field only. Fix costs 5.1 s at `n = 80` with functions already in the file.

And: **nothing in `graphs/complete` calls `shared/notions.py`'s
`additive_error`/`relative_error`,** so A1 — which that module deliberately
gives no default — has never been declared for this family. It is a THEOREM
here (`lem:palindrome(3)`: i.i.d. layers of independent Haar gates make the
layer word a palindrome in distribution at every depth), but nobody wrote it
down. *Undeclared-and-true and undeclared-and-false look identical in a
repository; that is the whole reason the default was removed.*

> **Generalised.** Three families now have the pattern: the per-ROW functional
> is gated against `shared/notions.py` and the MAX over rows and sectors is
> not. Gating the functional is necessary and reads like sufficiency. Ask
> separately: is the max taken, over what set, and where is that recorded.

## Cost model corrections for this machine

- complete's lumped sparse route: **1.9e7 state-depths/s** (9 nnz/row CSR
  matvec, `S = (h+1)(n-h+1)`). Use this, not the `3e7` some cost predictions
  in the family carry — the `3e7` is a different loop.
- all-`h` additive sweep, both sectors, `tmax = 16n/34n`: **3.9 / 12 / 32 /
  130 s** at `n = 64/96/128/192`. `O(n^4)`, empirically closer to `n^{3.4}`
  below `n = 128` because scipy matvec overhead dominates small `S`.
- `eigsh(k=3)` on the `h = n/2` symmetrised chain: 0.03 / 0.10 / 0.14 / 0.31 /
  1.43 s at `n = 48/96/192/256(mixed)/384`. The dense `eigh` alternative is a
  `9409 x 9409` factorisation at `n = 192`.
- **Memory is not a wall anywhere on this family.** 0.15 GiB peak at `n = 384`
  against an 8 GiB ceiling. Stop listing it.

---

## SP-K, 2026-09-02 — the rank-`k` Krylov route. Five things that transfer, and two of them correct my own standing method.

**Environment:** `/opt/miniconda3/envs/rqc-t2/bin/python` 3.14.7, numpy 2.5.2,
Apple M2, 24 GiB. Load at the start of each measurement is recorded in every
`reach` JSON row and in the tables below. The `k = 40` batch ran at load
**4.1–6.8**; the `k = 80` batch at load **11–16.2**, and in that batch the
`path` `n = 20` matvec measured **629 ms against 127 ms for the identical call
forty minutes earlier** — a 5x contention artefact. That pair is the cleanest
contention witness I have on this box: same call, same process shape, 5x,
explained entirely by the load average. **Quote a wall-clock without its load
and it is not a measurement.**

### 1. The cap binds on the DEPTH, not on the state space, and that is a different optimisation problem

New shape, and I had not seen it before on this project. `graphs/path` and
`graphs/cycle` have no orbit reduction, so the exact route is "propagate one
row", `O(T n 2^n)`. Every previous family's wall was `2^n` or `4^n` — a memory
wall, or a per-step wall. Here the per-step cost is trivial (`n+1` nonzeros per
row of the layer kernel, measured exactly) and it is the **number of steps**
that is `Theta(n log n)` weak / `Theta(n^2)` strong.

The consequence: `2^n` alone predicts a reach of `n = 24`, and the actual reach
of the exact route is `n = 19` (mixed), because `T` multiplies. Measured, path,
`q = 2`, mixed: the exact route needs 39 s at `n = 18`, **207 s at `n = 20`**,
**1263 s at `n = 22`**.

> **Standing question, and it goes in the list: is the cost `O(f(n))` or
> `O(T(n) f(n))`? If the second, the reach computed from `f` alone is wrong by
> the depth law, and the fix is a route with no `T` in it — not a faster `f`.**

A Krylov compression is that route: `k` matvecs, then every depth costs the
same. Measured 4x at `n = 20`, 23x at `n = 22`, and it is the difference
between over the cap and under it at `n = 20` mixed.

### 2. The largest eigenvalue is not the rate, and reading `lam.max()` was wrong by 29%

**The sharpest finding of the pass, and it is numerical rather than a speed
number.** On `graphs/cycle`, same-sign, odd parity, the query row
`b = 1...10` has overlap `|c| ~ 1e-15` — machine zero, a selection rule — with
the **top** eigenvector of its own block. The row decays at a smaller
eigenvalue. Reading `lam.max()` as the rate gives a depth **28.7% too large at
`n = 10`, 13.4% at `n = 16`**.

Three independent confirmations that the smaller number is the physical one:
an exponential fit to the exact propagation reproduces it to nine digits; the
Krylov residual on that pair is `4e-24`; and both numbers are exactly free-
fermion band sums in the family's own closed form, so both are real eigenvalues
and the only question is which the row excites.

It does **not** fire on `graphs/path` (0.00% at every `n` tested) nor on
`cycle`'s mixed sector (0.00%). One cell in four.

> **The general shape: a spectral route answers "what is the slowest mode of the
> operator" and the readout asks "what is the slowest mode THIS INITIAL VECTOR
> HAS ANY OF". Those are the same question only when the overlap is nonzero,
> and nothing in a `lam.max()` announces which one it answered.** The fix is to
> weight the Ritz values by `|c_i| * ||v_i||_1` and take the largest
> `lam` with weight — `shared.solvers.RankK.leading_index`.

This is my own instance of the correctness auditor's C14 shape ("ask what a
check's answer varies with"): my first `depth_error_bound` varied with the
operator and not with the row, and passed at a size where its property was
false.

### 3. `amplitude_bound` is a DENSE-matrix bound, and on a sparse operator it is loose by ten orders

The correctness audit's F17 validated `2 eps ||u||/|u_i|` on a **dense**
birth--death surrogate and it tracked the truth within 2–5x there. Its `l1`
analogue on this route (`solvers.l1_reconstruction_floor`) predicts, at
`graphs/cycle` mixed `n = 14`, `q = 31`, `kappa = sqrt(pi_max/pi_min) = 2.4e19`:
**refuse everything, floor `8.3e3`**. Measured depth error against exact
propagation: **`2.0e-6`**.

The mechanism is structural and transfers: the bound spreads one huge entry's
`eps*||u||` perturbation over the **whole** vector. On an operator with `n+1`
nonzeros per row, after `k` Krylov steps that perturbation has reached only the
`k`-ball around the source in the Hamming graph. The bound assumes a dense
operator.

> **A conditioning bound validated on a dense surrogate does not transfer to a
> sparse operator, and the direction of the error is "refuses work that is
> fine". Say which structure a bound was validated on, next to the bound.**

Corollary I had wrong going in: I expected the symmetrised gauge to be the wall
on these families, because `CONVENTIONS.md` says a symmetrised solve returns
silent noise past a family-specific crossover. **It is not the wall here at any
reachable size.** Time and memory are.

### 4. `sqrt(pi_max/pi_min)` is not the right wall metric, and its base is not `q`

Two corrections to the number people reach for:

- **The base is sector-dependent.** `((q+1)/(q-1))^{(n-2)/2}` same-sign,
  `(q^2-1)^{n/2}` mixed. At `q = 5`, `n = 12`, one family's two sectors read
  **`7.6`** and **`3.9e7`**. Not `q^n` in either.
- **It drops `sum_a sqrt(pi_a)`**, worth up to `sqrt(2^n)` — three decades at
  `n = 20` — so it is not even an upper bound on an `l1` readout's exposure. It
  is loose in one direction and tight in the other, i.e. not a bound.

Same shape as the correctness auditor's "the crossover is `q`-dependent and
`n ~ 25` is the `q = 2` number only", one level up: **when a threshold is
compared against something exponential in several parameters, the base itself
may be one of the things that varies.**

### 5. Two gauges, and the choice turned out to be free — which is itself the result

Daniel's ordering (Lanczos on `S = D^{1/2} K D^{-1/2}`, similarity applied
**once** to the `k` Ritz vectors, depths taken on the `k` eigenvalues
afterwards) against the `pi^{-1}`-inner-product route that never forms
`D^{+-1/2}` at all. Worst disagreement in `T_reach(1e-3)` over
`{path, cycle} x {same, mixed} x q in {2,3,5} x n in {8,10,12}`: **`8.1e-14`**,
eleven orders below the `k = 20` truncation error.

> **Report a free choice as a free choice.** The temptation is to defend one;
> the useful output is "these agree to 1e-13, so take the cheaper one and the
> reason is cost". `sym` is cheaper — the `row` route pays `O(k^2)` full-length
> divisions inside the inner products.

### 6. Numbers for this machine, added to the standing table

| operation | `n = 18` | `n = 20` | `n = 22` | note |
|---|---|---|---|---|
| `apply_layer` matvec, path same | 26 ms | 127 ms | 986 ms | load 4–6 |
| rank-2 factorised tensordot | 20 ms | 123 ms | 771 ms | 1.0–1.3x |
| assembled CSR matvec | 4.2 ms | 22 ms | 258 ms | 3.8–6x, but 41 s to build at `n = 22` and 1.05 GiB |
| `rank_k` build, `k = 40` | 2.9 s | 12 s | 55 s | `sym` gauge, full reorth |
| peak RSS, `rank_k`, `k = 40` | 0.50 GiB | 1.54 GiB | 4.26 GiB | **1.7–2.5x the `2k 2^n` prediction** |

**`edge_transfer(q, sector)` is a rank-2 PROJECTOR** — eigenvalues `{1,1,0,0}`,
both sectors, `q = 2, 3`. `shared/kernels.py::_spread` applies it as 8 or 9
general strided multiply-adds where two contractions suffice. Worth 1.3–1.9x at
`n >= 22` and nothing at `n <= 20` (bandwidth-bound). Filed as F104.

### 7. My own cost model was wrong by 1.7–2.5x, and the way I found out is worth keeping

I predicted `2k 2^n` bytes for the Krylov basis plus the Ritz vectors and
measured 1.7–2.5x that, because `Q.T @ Y` has both operands and the result live
at once. `budget.predict_bytes` printed the prediction and `ru_maxrss` printed
the outcome **in the same line of output**, which is the only reason I noticed.

> **Print the prediction and the outcome adjacently or the comparison does not
> happen.** `PATTERN.md` asks for the estimate; the comparison is the half that
> turns a slow run into a finding, and it only happens if the two numbers are
> next to each other in the log.

### 8. What I could not measure, and why

- **`n >= 24`.** `k = 40` needs ~10 GiB peak against a `MEMORY_FRACTION`
  ceiling of 8 GiB and 7.5 GiB free+inactive when I checked. I did not run it;
  swapping with fifteen agents live would have poisoned everyone's timings, and
  a killed process reports no reason at all (F31's lesson). The two-pass
  Lanczos in F108 is what moves it.
- **Where the symmetrised gauge actually breaks on these families.** I pushed
  `kappa` to `2.4e19` by raising `q` to 31 in the mixed sector and it still
  gave 6 correct digits in the depth. I did not find the wall; I only showed it
  is not at any `(n, q)` these families will be run at. That is a bounded
  negative result, not a located crossover, and it should be quoted that way.
- **Whether `graphs/cycle`'s selection rule is a theorem.** Measured at four
  sizes; not derived. Flagged for the correctness auditor and the implementer,
  not adjudicated by me.

## SP-ORB, 2026-09-02 — `shared/orbits.py` at LPS scale (n=24, |G|<=48, 8M orbits): two independent 120s breaches, one memory landmine, one open floor risk

Full writeup: `families/graphs/lps/optimizations.md`. Env: same M2 box, load
9.4-16.7. Measured at n<=20 per instructions, plus two short (3-27s) direct
n=22/24 calls to pin the reach question.

1. **[measured] `canonical_labels` sweeps `|G|` full passes, each `O(2^n)`.**
   `bit_permute` alone: 3.03s/call at n=24 (measured). `|G|=8` measured
   directly at 26.98s -> linear projection to `|G|=48`: **~162s, alone**.
2. **[measured] `build_lumped_chain`'s Python-loop assembly: 5.0-5.5 us per
   (rep, edge), flat n=16/20.** At 350k orbits x 72 edges: **126s**; at 8M:
   **48 min**. `families/graphs/lps/lumped.py` independently found the same
   order of magnitude and already vectorized around it at the family level
   (11-20x measured by me on a from-scratch reimplementation, exact match).
   Vectorization alone is not sufficient at 8M orbits (~350-400s projected);
   needs edge-orbit grouping via the file's own unused `canonical_edges`.
3. **[reasoned, not measured] The unvectorized assembly's Python-list
   accumulation (`rows_idx.append(...)` etc.) costs ~18-20 GB of pure
   object overhead at 200M nonzeros** — a memory wall independent of the
   speed one, fixed as a side effect by the numpy-array vectorization.
4. **[measured+projected] Propagation is the single largest cost**: CSR
   matvec 7.5ms/step at 2.89M nnz (CSC not meaningfully different, 8.4ms —
   not a lever). At 2e8 nnz x 3000 layers: **~26 min**, same
   depth-binds-the-cap shape as SP-K's `graphs/path`/`cycle` finding — reuse
   `shared.solvers.RankK`, don't re-derive.
5. **[measured, open] `pair_max`'s `pi_mass_o > 0` support cut is not the
   right floor.** Min nonzero `pi_mass` already 1.3e-17 at n=20; `tvd`'s own
   roundoff floor measured at 1.96e-15 (52488 terms), projecting to ~3e-13 at
   8M — close to the family's stated 1e-13 target. I pushed depth past
   `tvd`'s floor and `pair_max` stayed clean to 3e-10 (depth 1180); did not
   reach where it goes noisy. Mechanism is real, not yet witnessed failing.
6. **[live, unconfirmed] `families/graphs/lps/lumped.py`'s `main()` runs
   `canonical_labels` at `|G|=48` AND propagates both sectors to `T=3000` in
   one un-chunked script.** `results/` is empty, no wall-time in
   `working_notes.md` — looks not yet run to completion. Projected ~500-600s
   total. Flagged there, not fixed (not my file).

---

## SP-K2, 2026-09-02 — the same-day correction. Three shapes, and one of them is mine from four hours earlier.

### 1. A Krylov dimension is not a rank, and I reported one as the other

`rank_k(k)` builds a `k`-step Krylov space and keeps **all `k`** Ritz pairs.
About half are converged. So "rank 20" was ten converged pairs plus ten
unconverged directions — and the unconverged ones are precisely the interior
levels still contributing where an `l1` readout crosses `1e-3`. Same `k`, done
properly (`eigsh(k=21, ncv=43)`, unit mode dropped): `9.4e-13` against
`2.41e-2`. **Eleven orders.**

> **Two numbers were travelling under one name: "how big a Krylov space" and
> "how many eigenpairs". Whenever a truncation parameter is also an algorithm
> parameter, they are two parameters, and the one the SCIENCE is about is the
> one that has to be on the axis.** ARPACK has said this for thirty years by
> having both `k` and `ncv`; I had one.

**And the conflation manufactured an explanation.** My F107 said the same-sign
sector needs `k ~ n^{1.5}` "because the top of the spectrum is a continuum with
gap `Theta(n^-3)`". The gap fact is the family's own and is true. The inference
was a statement about Krylov *convergence* dressed as a statement about how
many *levels* the readout needs. Measured properly the same-sign
`additive_weak` row needs **rank 1**.

> **A mechanism that explains a number you measured wrong is worse than no
> mechanism: it is the thing that stops you re-measuring.** Mine was plausible,
> cited a real structural fact, and was wrong. The tell I missed: my own
> `resid` field was in the model, per pair, and I kept every pair anyway.
> **If a routine computes a per-item quality measure and then uses every item,
> ask what the measure was for.**

### 2. Use the library. The hand-rolled Lanczos was the whole defect

Daniel: "just use `scipy.sparse.linalg.eigsh`, don't reinvent the wheel." He is
right and the cost of not doing so was the finding above. ARPACK does implicit
restarts, selective reorthogonalisation and per-pair convergence testing; my
three-term recurrence approximated the second and omitted the first and third.
What was worth keeping was the **readout** — `l1_curve`, the integral-`T`
refusal, the depth-error conversion — i.e. the part that encodes what the
notion is, not the part that encodes linear algebra.

> **Own the readout, borrow the solver.** The two failures I caught this week
> were both in the readout (`(-0.3)**200.5 = nan`; a `lam = 1` term flattening
> the curve). Neither was in the eigensolve, and I had written the eigensolve.

### 3. The stationary mode: let ARPACK find it and drop it, and ask for `k+1`

`lam = 1` is a genuine eigenvalue and `which='LA'` finds it reliably. Deflating
inside the matvec also works — the two agree to `5.7e-15` in every eigenvalue —
and neither is faster here. **Ask for `k+1` so that dropping it leaves `k`**;
asking for `k` and dropping one makes "rank 20" silently mean rank 19, on the
axis the whole ablation is read on.

> **Where a guard lives changes what it protects.** Mine moved from the caller
> ("deflate, or the curve flattens") to `RankK.__init__` ("no kept Ritz value
> above `1 - 1e-12`"). Same failure, but the new home is a bound on the
> VALUES, so it holds for any provenance. It went red on my own earlier test
> the moment it landed, which is the right way round.

### 4. An `r = 1` cut is illegal wherever the spectrum is degenerate

`graphs/path` mixed is exactly two-fold everywhere (reflection pairs, within-
pair gap `4e-16`, between-pair gap `7e-3`). Odd `r` keeps one member of a
multiplet, and which one is the solver's basis.

The experiment that settles it and needs no second solver: **rotate inside the
degenerate eigenspace.** That leaves the operator untouched, so anything that
moves is not a property of the operator. Measured spread in relative depth:
`2.8e-2`–`1.8e-1` at odd `r`, `2e-15`–`4e-13` at even `r`, and `0.00e+00` in
the same-sign sector, which has no degeneracy and is the negative control.

> **The negative control is what makes the rotation an experiment.** My first
> version rotated the pair `(r-1, r)` whether or not it was degenerate, got a
> `1.8e-1` "spread" on the same-sign sector — which has no multiplets at all —
> and would have read as a spectacular confirmation. Rotating two eigenvectors
> with different eigenvalues changes the operator; that is not a symmetry and
> not evidence.

### 5. An asymptotic form's error can be entirely in a place the ablation does not probe

The prediction was "the form should land near rank 1". In the same-sign sector
it lands **three to six orders WORSE**. `T = ln(A/eps)/(-ln lam_1)` has
`lam_1` closed-form exact, so the rate carries no truncation; the error is
100% the **large-`n` expansion of the amplitude**. Substituting the exact
finite-`n` rank-1 amplitude reproduces the form's depth error to four digits at
every `n` (`4.499e-2` vs `4.500e-2` at `n = 8`).

> **Before overlaying two error curves, decompose each into what it is an
> approximation OF.** "Rank" and "asymptotic form" sound like the same axis and
> are not: one truncates the operator, the other expands a scalar. They can
> only be compared where both are the only approximation present.

And the honest caveat: the form is verified on `n = 32..512`; the exact route
stops at `n ~ 19`. **The two ranges barely overlap**, so this comparison prices
the form below its own verified box. Saying which box a number came from is
worth more here than the number.

### 6. Numbers

| | `r = 1` | `r = 2` | `r` for `1e-13` | form |
|---|---|---|---|---|
| same-sign `10...01`, `n = 8` | 5.5e-8 | 5.5e-8 | 5 | 4.50e-2 |
| same-sign `10...01`, `n = 16` | 5.6e-5 | 5.6e-5 | 16 | 1.42e-2 |
| mixed `1...10`, `n = 8` | *8.2e-3 | 3.0e-4 | 6 | 3.35e-2 |
| mixed `1...10`, `n = 16` | *1.2e-2 | 1.6e-2 | 14 | 2.31e-2 |

`*` = splits a multiplet, not a number. `r1 == r2` exactly in the same-sign
sector at every `n`: `u_2` vanishes at that reflection-symmetric argmax, which
this family's `deliverables.handover_depth` already knew.

Closed-form gate (`graphs/path` only): all 20 eigsh eigenvalues against the
subset sums `1 - sum_{k in S} e_k` agree to `2.2e-15`–`4.7e-15` at `n = 8..16`;
one-wall eigenvectors against `wall_form.u_dense` give `|cos| = 1.0`. The
one-wall prefix is only `r <= 3` (`r <= 4` at `n = 16`) — the two-wall levels
interleave from the fourth — so the closed form cannot supply a rank-`r`
truncation beyond that, and the gold standard above it is a dense `eigh`.
**Two off-by-ones cost a run each and both looked like real disagreements:**
the closed-form list still containing the empty subset (the stationary mode,
`2e-2`), and comparing `W = pi*u` against `sqrt(pi)*u` (`|cos| = 0.73`–`0.85`).
Both were gauge/bookkeeping, both read as physics.

---

## HANDOVER — 2026-09-02, end of SP-K3. Read this before touching `families/rank_r_sweep.py`.

**State: the general rank-`r` route is written and PROBES correctly on all nine
active cells. It has been SOLVED on none of them.** The code is in `HEAD` —
swept in by the Manager's `32d6628` (`git add -A`), not by a commit of mine, so
nothing in the history says what state it was in. That is what this note is for.

### Where it got to

- `shared/solvers.py` gained `LAYER_KIND`, `spec_sites`, `layer_matvec`,
  `mixture_size`. These are family-independent: they take a layer spec and the
  declared rule and return a matvec built from `shared.kernels.apply_layer`.
  Smoke-tested on path/cycle/star/complete/brickwork-open; the cycle shape
  guard fires on the confusable `[even, odd]` spelling. **No unit tests
  written for any of it.**
- `families/rank_r_sweep.py` — the registry-driven driver. `--probe <n>` works
  and is the part I would trust. `run_one` is written but **has never
  completed a single family**: every attempt exceeded the 120 s bash timeout
  and I killed it.

### The probe result at `n = 20`, which is a real answer

    brickwork/open_boundary      mix=  1  edges/call= 19   0.34 GiB  ok
    brickwork/periodic_boundary  mix=  1  edges/call= 20   0.34 GiB  ok
    graphs/complete              mix=190  edges/call=190   0.34 GiB  ok
    graphs/cycle                 mix= 20  edges/call= 20   0.34 GiB  ok
    graphs/path                  mix= 19  edges/call= 19   0.34 GiB  ok
    graphs/star                  mix= 19  edges/call= 19   0.34 GiB  ok
    graphs/hypercube             REFUSED: no instance at n=20
    graphs/lps                   REFUSED: no instance at n=20 (grid is 24, 120, 2184, ...)
    perfect_matching             REFUSED: layer spec did not build in 8 s

Six of nine cells are *sized* to reach `n = 20`. The three refusals are three
different reasons and only one is a gap in my code:
- **`lps`, `hypercube`: no instance at `n = 20` at all.** Their sizes are a
  discrete grid (`lps`: 24, 120, 2184, 2448, 4896; `hypercube`: powers of 2).
  Not a defect — but `hypercube` reports an empty grid because it declares no
  `valid_*` list in `routes()`, so the driver cannot enumerate its sizes. **The
  message should say "no declared instance list" rather than showing `[]`.**
- **`perfect_matching`: structural.** Its layer averages over `(n-1)!! = 6.5e8`
  matchings at `n = 20`. The mixture is the cost, not `2^n`. Its own `routes()`
  records that the recursion which removes the enumeration builds a dense
  `2^n x 2^n` matrix (8 TB at `n = 20`) and that **no matrix-free apply
  exists**. I convinced myself a matrix-free version of that recursion costs
  `(n-1)!!` anyway, because each branch needs `A_{n-2}` applied to a *different*
  vector and the dense route's reuse-by-relabelling does not survive. **Worth a
  second opinion before it is written down as impossible.**

### The one thing that bit me and will bit the next person

`instances()` calls `mod.layers(n_target)` to infer `n`. For PM that enumerates
`19!!` and **hangs the whole sweep before a single byte is allocated**. Fixed
by wrapping every spec construction in `shared.budget.capped(SPEC_SECONDS=8)` —
SIGALRM fires inside a pure-Python recursion, which is what `matchings()` is.
Without that the probe is unusable and the family looks like an unexplained
hang rather than a named refusal.

### Next step, in order

1. **Run `run_one` for ONE family and ONE sector per invocation.** My mistake
   was `rank_r_sweep.py 20 path cycle star`, which is six solves in one script
   and blows the cap. The CLI already accepts a single family name; it needs a
   `--sector` argument too so one invocation is one solve.
2. Time `graphs/complete` first — 190 gate sets per matvec against path's 19,
   so ~10x, and `ncv = 43` matvecs plus ARPACK restarts is where I expect the
   cap to bind. If it does, that is a finding: the mixture size, not `2^n`, is
   what binds on the complete graph.
3. Expect the memory wall between `n = 22` and `n = 24`: `ncv = 43` vectors is
   1.4 GiB at `n = 22` and 5.7 GiB at `n = 24` against a `MEMORY_FRACTION`
   ceiling of 8 GiB, with available RAM seen as low as 5.6 GiB. **Name the
   resource, do not just report where it stopped.**
4. `legal_ranks` is computed and recorded per family but **has been checked on
   nothing except `graphs/path`**. `graphs/cycle` and
   `brickwork/periodic_boundary` have momentum multiplets and `graphs/star` an
   `(n-2)`-fold one; those are exactly where odd `r` should be illegal and it
   is unverified.
5. No test file exists for any of the general machinery. `tests/test_solvers.py`
   covers the `path`/`cycle` route only and passed (17 tests) at last run.

### What I did NOT do, deliberately

No findings write-ups, no `OPTIMIZATIONS.md` entry for the general route (there
is no timing worth recording yet), no `theory/`, no `status.json`. The two
`OPTIMIZATIONS.md` entries and the `auditor_suggestions.md` findings that ARE
in the tree are from SP-K/SP-K2 and are about the `path`/`cycle` route, which
was measured.

---

## SP-RR, 2026-09-02 — `random_regular` dense route: the batching function already exists and a sibling caller doesn't use it

Full writeup and diffs: `families/graphs/random_regular/optimizations.md`.
Env: M2, load 3.2-9.8 (not contended) throughout. `exact_addstrong.py`'s
chain (`exact_l1_curve` -> `layer_matvec` -> `apply_layer` -> `_spread`)
profiles the same way every other `graphs/*` cell has: 95.6% of wall in
`_spread`'s per-edge term loop at n=16, readout (`sum`/`abs`) **0.3%** —
another data point that the depth-loop readout is never the lever on this
route, only the matvec is, worth assuming true elsewhere without
re-measuring it every time.

**The generalisable finding: `--maxsite`'s batching (`maxsite_row`, one
`apply_layer` call over a trailing `(..., n)` axis for all `n` single-zero
labels) is real and vectorised** — confirmed by scaling (16x batch costs
19.6x wall, not 1x as a per-call-overhead-dominated Python loop would show,
not 16x as pure bandwidth-bound would show) — **but a sibling code path in
the SAME FILE, `main()`'s site-sweep, does the identical computation
serially and doesn't call it.** Measured 4.2x (4.748s -> 1.130s, n=12
seed=0 mixed) for reusing existing, already-validated code. This is
different from every other batching finding in this project so far (Cayley,
LPS): those needed the batching *written*; here it existed one function
away and the second caller just didn't reach for it. **Worth checking, on
every family with more than one driver script touching the same layer
spec, whether a batched primitive one script built is available to the
other and simply unused** — a five-minute `grep` for the batched function's
name across sibling files in the same family directory would have caught
this without any profiling at all.

Also: numba is not in `environment.yml` and not installed in
`/opt/miniconda3/envs/rqc-t2` — checked (`ModuleNotFoundError`), not
assumed. Any future numba-based speed finding on this project needs either
an environment change (out of scope for a speed audit alone) or a
projection clearly labelled as such, never presented as a measured number.
The task instructions specifically asked for a numba prototype comparison
here and I could not produce one for this reason — stated in
`optimizations.md` as what was not measured and why.
