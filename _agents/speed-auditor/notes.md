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
C1 Class 1, which **under-reports and passes every upper-bound assertion**.

### Two things already visible for the memory item
- `shared.kernels._spread` allocates a fresh `zeros_like` **per edge**, so a
  full-row-set layer at n=14 peaks near **3x** its 2.15 GB array and **will swap
  on this machine.**
- The memory ceiling is **again above measured availability**: 8.0 GiB ceiling
  against 6.3 GiB available.
