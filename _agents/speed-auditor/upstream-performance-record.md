# The upstream performance record — a finding aid for the Speed Auditor

*Anna Archivist, 2026-08-29. Working-record tier: this is an import, not a
living document. `OPTIMIZATIONS.md` at our root is the living document and it
currently says "Nothing recorded yet" — promoting from here into its entry
format is yours, not mine, and §7 below is my shortlist of what qualifies.*

Source: `/Users/danielbelkin/vibecoding/graph_t2_simplified` at HEAD `91ae5a1`,
READ ONLY. Every number below is theirs and measured on **their machine, which
is this machine** (24 GB, 8 cores, P/E asymmetry — they measured it, §5.3).
Nothing is ported; nothing is endorsed. Where I checked their arithmetic and it
did not reproduce, that is flagged **[CHECK]** and is a finding in its own
right.

---

## 1. Read this first: the n=14 lead

Their `tools/curves.py` docstring, unprompted:

> `spectral_history` — dense eigh, exact, while `2**N` memory fits (**~N<=14**)

That is an independent statement of the same ceiling SP1 is chasing, from a
codebase that reached it by measurement. Their cost model, verbatim from
`tools/curves.py:71-100`:

```
SPECTRAL_SECONDS_AT_13 = 75.0                    # measured, circle graph
SPECTRAL_MAX_BYTES     = 12 * 1024**3
def spectral_seconds(N):
    if 3*8*(2**(N - 1))**2 > SPECTRAL_MAX_BYTES: return np.inf
    return SPECTRAL_SECONDS_AT_13 * 8.0**(N - 13)
```

with the comment that matters more than the code:

> Peak memory of one spectral solve: **three** half-size `2**(N-1) x 2**(N-1)`
> doubles are live at once (matrix, eigenvectors, LAPACK workspace), **which is
> what actually rules the spectral route out rather than its runtime**.

Evaluated:

| n | 3 live half-size f64 | their predicted eigh time |
|---|---|---|
| 12 | 0.09 GB | 9 s |
| 13 | 0.38 GB | 75 s (measured) |
| 14 | 1.50 GB | 600 s |
| 15 | 6.00 GB | 4800 s |
| 16 | 24.0 GB | refused by the byte check |

**What this says about "n=14 in 4.5 s / 2.5 GB".** Their route at n=14 is
1.5 GB and ~10 minutes. 4.5 s is 130x faster than their model at the same n.
Two readings, and the difference is the finding:

1. **The 2.5 GB is one array, not three.** One dense `2^14 x 2^14` float64 is
   **exactly 2.00 GB**; three are 6.00 GB. So 2.5 GB is consistent with
   *building and holding one kernel* and inconsistent with having
   diagonalized it. If the measured 4.5 s is a build (or a matvec route) and
   the n=8 / 30 s figure was a build-plus-solve, the comparison is between two
   different operations and the ceiling has not moved at all.
2. If it genuinely includes a solve, this machine is 130x faster at `eigh`
   than theirs was, which is not credible without a BLAS change — and their
   TODO item 9 records the opposite ("scipy `eigh` is ~2x better than this
   numpy's but still **~30x off tuned LAPACK**"), i.e. they knew their LAPACK
   was slow.

**The check that settles it in one line:** report peak RSS and wall time
separately for *build* and for *solve*, at n=12, 13, 14. Their model says the
solve is `8x` per site and the build is not; a route whose 4.5 s does not grow
by 8x from n=13 to n=14 is not doing their O((2^n)^3) work.

**The size arithmetic to carry** (float64; complex128 doubles every entry):

| n | one `2^n x 2^n` | two live | three live |
|---|---|---|---|
| 12 | 0.12 GB | 0.25 | 0.38 |
| 13 | 0.50 GB | 1.00 | 1.50 |
| 14 | **2.00 GB** | 4.00 | 6.00 |
| 15 | 8.00 GB | 16.0 | 24.0 |
| 16 | 32.0 GB | 64.0 | 96.0 |

On 24 GB shared with several live agent sessions: **n=14 is the last size where
one kernel is comfortable, and n=15 is out for anything holding two.** That is
the ceiling statement, and it is a memory statement.

`shared/budget.py` now has `dense_bytes` / `predict_bytes` for exactly this
table; `predict_bytes` refuses before allocating and its message says
"this is a memory limit, not a time limit".

## 2. Their nine-notions cap is n=12, and it is memory — **[CHECK]: it is also wrong**

`tools/eight_notions.py:52-55`, the whole reason their exact route stops:

> Two `2^n x 2^n` float64 arrays are live during a matrix product, which is
> **2 GB at n = 12 and 8 GB at n = 13**. A hard cap rather than a warning: the
> failure mode above it is **paging, which turns a minute into an hour**.
> `MAX_N = 12`

**The stated numbers do not follow from the stated formula.** Two f64
`2^n x 2^n` arrays are 0.25 GB at n=12 and 1.00 GB at n=13 — **8x smaller than
claimed**. Their "2 GB / 8 GB" is the size of *one* array at n=14 / n=15. The
scaling (4x per site) is right; the anchor is off by two sites.

So `MAX_N = 12` is **not a measured wall** — it is arithmetic that does not
reproduce, and by its own criterion (two arrays, 2 GB budget) it should have
been n=13 or n=14. This is corroboration for the n=14 lead from an entirely
independent direction, and it is the third instance on this project of a
resource ceiling being stated rather than measured.

Do not treat their `n=12` as the number to beat. Treat it as unfounded.

Adjacent, same file family:
- `eight_notions_reference.OPERATOR_ROUTE_MAX_N = 5` — "the operator route
  builds `(q^n)^2 x (q^n)^2` matrices: 256x256 at n=4 and 4096x4096 (270 MB) at
  n=6, **so 5 is the honest cap**." This is our `q^{4n}` route, and their honest
  cap on it is n=5. Ours reached n=6 (51.6 s/row-sector) once the materialised
  projectors were removed. So we are already one site past them there.
- `sector_kernels.MOMENT_MAX_Q = 3` — `moment_tensor(q^2)` has `(q^2)^8`
  entries: **64 KB at q=2, 344 MB at q=3, 34 GB at q=4.** Ours has the same
  constant. It is a memory cap, correctly stated as one.

## 3. Memory ceilings stated as time limits — their four instances

The user asked for these specifically. Upstream has four, all documented in
their own source, all of which cost them real hours.

**3.1 The one that cost 354 minutes.** `WORKING_NOTES.md` "Two performance
changes this needed":

> Peak is `MAX_BATCH_BYTES + KERNEL_MAX_BYTES` *per process* — 5 GB on the
> defaults... Running the tail of the figure set as five parallel jobs put
> ~14 GB of budgets on a 25.7 GB machine with an editor and Spyder open, and
> **drove swap to 20.3 GB of 21.5 GB**. Nothing failed, but everything paged,
> and **that is most of why the actuals came in at 2-3x the estimates**:
> lollipop N=17 took **354 min against a 58 min estimate**, and star N=22
> **3975 s against 441 s**. Paging does not announce itself — the job just gets
> slower.

The 6x and 9x "cost model misses" were memory contention, not cost models. If
we ever report a `COST MODEL MISS` from `shared/budget.check`, **rule out
paging before believing the model is wrong** — and note that several agents
share this machine, so the condition is normal here, not exceptional.

**3.2 A 1 GB cap that cost an hour.** Same section:

> `KERNEL_MAX_BYTES` is untuned and the 1 GB default **looks too low**. Star
> N=22 falls just outside it (2.1 GB of matrix) and **took over an hour on the
> slicing kernel, against a ~1400 s estimate** — moving two axes of a 22-index
> array is far worse than the N=13 measurement suggests, presumably cache.

A memory *cap* silently routed the job to a slower *algorithm*, and the report
was a time overrun. This is the exact failure shape to watch for in any
`if bytes > CAP: use_the_other_route` branch.

**3.3 Reach is memory, not time — stated as a heading.** `OPTIMIZATIONS.md`
§5i, "PCG all-label search: reach is memory, not time":

> Profiling the all-label search found the cap is **peak memory per worker**,
> not runtime — every worker builds its own matrix, so the peak is multiplied
> by the worker count.

Restructuring the loop (hoisting `n` outward) took peak from `O(N^5)` to
`O(N^4)`, **bit-identical output (0.00e+00, the same sum in the same order)**
and slightly faster for locality:

| N | 20 | 28 | 36 | 40 | 48 |
|---|---|---|---|---|---|
| before | 7.1 MB | 32.5 | 108.4 | 182.2 | 453.9 |
| after | 2.3 MB | 8.8 | 25.3 | 39.8 | 88.1 |

plus 1.3x more from parity blocking → 453.9 → 68.0 MB at N=48, **6.7x**, which
is what moved the reach from **N~72 to N~112 comfortable, N~128 reachable**.
**This is the source of our "n=40 that was actually n=72" confusion** — 72 is
the *pre-restructure* reach and 112/128 is the post-. Their per-worker table on
a 24 GB machine:

| N | 8 workers | 4 workers |
|---|---|---|
| 64 | ~1 min, 2.4 GB | ~1 min, 1.2 GB |
| 80 | ~4 min, 6.2 GB | ~5 min, 3.1 GB |
| 96 | ~12 min, 13.6 GB | ~15 min, 6.8 GB |
| 112 | 25 GB — too big | ~38 min, 12.8 GB |
| 128 | 45 GB — too big | ~1.6 h, 22 GB at 3 workers |

**3.4 The clean statement of both, for the orbit route.** `WORKING_NOTES.md`
"Full orbit search: how far 8 cores and an hour reach":

> Memory is the looser constraint and only binds later: at 8 workers on 24 GB,
> **n=20 needs ~5.6 GB and fits, n=22 needs ~57 GB and does not. So n<=20 is
> time-limited, n>=22 is memory-limited, and the hard ceiling on this machine
> is ~n=21.**

That sentence is the template for how a reach should be reported here: *which*
resource binds, at *which* size, on *which* machine.

## 4. Measured speedups, each with the precondition that voids it

The user flagged that `shared/numerics.log_matmul` carries a 62x claim nobody
here has re-measured. Here is that claim's full context and every sibling.

**4.1 `log_matmul` — 62x, and the balancing precondition.**
`OPTIMIZATIONS.md` §5e. Replacing an O(N^3) per-cell `logsumexp` with a
maxima-factored BLAS GEMM:

| N | 50 | 200 | 1000 | 2000 | 4000 |
|---|---|---|---|---|---|
| before | 0.003 s | 0.038 | 5.49 | 34.4 | ~4 min |
| after | 0.001 s | 0.004 | 0.122 | 0.557 | 2.92 |
| speedup | 5.9x | 8.8x | 45.1x | **61.8x** | — |

**The speedup is size-dependent and the 62x is at N=2000.** At N=50 it is 5.9x.
Our PM chains are `(N+1) x (N+1)`; at PM's working sizes (n≈40–100) the honest
number is 8–45x, not 62x. Quoting 62x at n=40 overstates by ~7x.

The precondition, which is a *correctness* precondition and not a speed one:

> **Balancing is not optional.** `A[h,j] + C[j,h']` is invariant under
> `A += s[j]`, `C -= s[j]`. Without choosing `s` the two factors peak at
> different `j`... measured at N=2000, unbalanced **loses entries outright and
> moves the curve by 2e-6**, while balanced holds it to 1e-13, **at the same
> speed**.

Balancing is free. There is no speed/accuracy trade here — which means any
implementation that omits it has given up accuracy for nothing. Their guard:
a cell that underflowed is bounded by `a + b + log(n_j) - 708`, and
`_log_matmul` asserts such a cell lies ≥700 nats below its row max, else it
raises and the caller falls back to the exact per-cell loop. **Check ours has
that assertion and that it has been shown to fire.**

**4.2 float32 — "2x per column" is true only at width ≥ 256.**
`OPTIMIZATIONS.md` §4b. Per-column cost against float64: **0.67x at L=8 —
actively worse** — 1.5x at L=16, 2.0x at each dtype's own best width. End to
end at realistic widths, **1.81–1.89x**, worst relative error 5e-4 to 1.2e-3.

Three traps they record:
- **The readout breaks, not the matvec.** Reducing along axis 0 of a C-ordered
  array is numpy's naive (non-pairwise) axis: error grows like `n_terms*eps`,
  measured **8e-3 relative at N=16 and 0.25 at N=20, moving a threshold
  crossing by 20 layers** while every value looks plausible. Fixing it with a
  float64 accumulator costs **3x the float64 baseline**; summing in row blocks
  costs nothing (1.00 ms vs 0.95 naive f32 vs 1.52 f64).
  *(This hazard is already in our `shared/numerics.py` docstring — it is the
  same fact, arriving from the other direction.)*
- **A fixed byte budget halves the batch width per extra site** (1365 at n=16,
  341 at n=18, 85 at n=20), which walks float32 out of the regime where it
  pays. So float32's benefit *decays with n* under a fixed memory cap — the
  opposite of the intuition.
- **Do not use it below ~1e-5 relative.**

**4.3 Everything else they measured, one line each.**

| trick | speedup | precondition that voids it |
|---|---|---|
| CSR instead of axis slicing | 2–5x (linear N=13: 133 s → 32 s) | shrinks as the graph densifies (5x at 15 edges, 2.2x at 45); **loses for a single column at N=8**, where the matrix cannot be amortized |
| parity block restriction | **2.0x time AND memory** (2.05x measured) | needs a parity-conserving layer; free if the state space is bigger than the reachable set |
| depth halving `<l|S^t|l> = <S^a l, S^b l>` | ~1.5x | needs a **symmetrizable** operator |
| `lam_1` early retirement | 2–3x measured (oracle headroom 73–511x) | needs a max-over-labels caller; **the whole benefit is in the 3rd decimal of `lam_1`** — an overestimate of 0.005 halves it, 0.01 removes it, `lam_1 = 1` is 0.9x, i.e. worse than not testing |
| `COMPACT_AT` 0.875 → 0.5 | 1.22x | needs converged-column dropping; broad plateau 0.30–0.60 |
| sector (Stab-invariance) reduction | **5680x** on the star at N=22 (3975 s → 0.70 s) | tracks how much of the graph the symmetry covers — the lollipop gets **14x**, and their generic implementation is *slower* than the plain route there (152 s vs 6 s at N=12) |
| reachability + edge-class collapse | another ~5x on top (0.70 → 0.14 s) | reachability alone is `O(|E|)` per state, count-grids are `O(P^2)`; complementary, not competing |
| parity-split spectral solve | 1.5x time (109 → 75 s at circle N=13) **and 4x memory** — "bought back about one site of reach" | the asymptotic bound is 4x; **LAPACK does not deliver it at these sizes** |
| popcount via `np.bitwise_count` | 240 ms → 2 ms at N=20 | none; pure win |
| cache-first dispatch | cached star N=21: **126 s → under 10 ms** | their cost *estimator* walked all `2^N` labels in Python **before** checking the cache |
| MPS parity blocking (not built) | ~4x on the SVDs → ~3x overall | needs block-sparse site tensors — "a real refactor" |

## 5. Bandwidth, cache, and cores — what they measured about the machine

**5.1 Parallel scaling is route-dependent, and the reason is bandwidth.**
`TODO.md` item 9, answered 2026-08-24:

> **It is memory bandwidth, not core asymmetry.** On the same 8 cores the
> **bandwidth-bound sparse orbit route gets 2.11x** while the **compute-bound
> PCG matrix builds get 4.33x** (1.87x / 3.35x at 2 / 4). So more cores will
> not help the sparse route and a bandwidth-richer machine will.

**5.2 A measured bandwidth figure.** `OPTIMIZATIONS.md` §5d, profiling
`fast_architectures.sample_curves` at N=36: 53% in one generator expression,
33% in `_ring_half_layer`, and

> that is genuine memory traffic, not Python overhead (**343 us per call on a
> 2 MB array is about 10 GB/s**). Bandwidth-bound, so float32 halves it.

10 GB/s is the number to compare any of our own profiles against. A kernel
below it is bandwidth-bound and float32/blocking will help; above it, it is
compute-bound and cores will help.

**5.3 numba did not beat scipy, twice.** §7: "numba-parallel CSR matvecs
(rows-parallel and column-parallel `prange`) do not beat scipy's `csr_matvecs`
— its loop order already reuses the matrix across columns, and **the gather
pattern is what binds, not thread count**."

**5.4 Cache residency as the binding constraint of a whole module.** §5d on
`fast_filter`: "the module's own binding constraint is cache residency (larger
batches get slower once the working set leaves cache). Halving the working set
buys batch size as well as flops."

**5.5 Width is inversely proportional to worker count.** §4c: "each process
needs its own budget, so width is inversely proportional to worker count, and
going from one process to a hundred gives back roughly 1.5–2x of per-column
efficiency. Still a large net win from the cores, but the scaling is not linear
and **the usual instinct (more chunks) works against the other knob**."

## 6. How they got a 3.4x that was not there — read before measuring anything

`OPTIMIZATIONS.md` §5c, the single most useful paragraph in the file for SP1:

> **A measurement hazard worth naming, because it produced a 3.4x that was not
> there.** The first pass at this ran each configuration once, back to back.
> That reported weight-ordering at 3.4x; **interleaved repeats put it at
> 1.05x**. Two things contaminated it — file-cached values being cold on the
> first configuration only, and **the machine heating across the sweep**. The
> same contamination inflated the full-search anchors by 3–4x (**n=16 read
> 138 s cold against 34.5 s warm**). **Interleave repeats and warm the caches
> first**; a single ordered sweep on this machine measures thermal state as
> much as it measures code.

Three more of the same kind:
- §5i: "Measure it with a **FRESH depth** each time — `pcg_label_curve` is
  file-cached and a repeat run reports a **400x 'speedup' that is just a disk
  read**."
- MPS profiling: "the machine was under **load 24–42 on 8 cores** throughout...
  wall-clock numbers were wildly unstable, so everything below is
  `process_time` with `OMP/MKL/OPENBLAS/VECLIB_NUM_THREADS=1`. **Re-measure on
  a quiet machine before trusting any absolute figure.**" Their "2x wall-clock
  reading" for the QR fix was 1.4x in CPU time.
- §5b: three correct implementations of the same curve agree to 1e-12, "so
  calling the wrong one is invisible in the output and shows up only on the
  clock — and a docstring saying 'reference implementation' does not stop it,
  **as this session demonstrated by benchmarking the reference route for
  several rounds while drawing conclusions about the production route**." Their
  fix is `tools/status.py`: LIVE / REFERENCE / ARCHIVED declared in the first
  line of the entry point's docstring **and enforced by a raise**.

Given that our box has been over load average 200, and that Anna's own note
records a suite going 24 s → 138 s under contention: **`process_time`,
interleaved repeats, threads pinned to 1, and `uptime` recorded next to every
number.** Otherwise the measurement is of the other agents.

## 7. My shortlist for `OPTIMIZATIONS.md` (your call, your file)

Ordered by how likely each is to help a *second* family, which is the criterion
our file states. I have not promoted any of them.

1. **The dense-kernel byte table and the "which resource binds" reporting
   template** (§1, §3.4). Family-independent; it is arithmetic.
2. **Parity-block restriction, 2x in time and memory** (§4.3). Applies to every
   parity-conserving layer, which is every family we have. Also worth ~1 site
   of reach on any dense eigensolve, measured.
3. **The float32 preconditions** (§4.2) — specifically "0.67x at L=8" and "a
   fixed byte budget halves the width per site". These are the conditions under
   which a shared optimization silently becomes a pessimization.
4. **The measurement-hygiene paragraph** (§6). Not a trick, but it is the
   thing that makes every entry in the file trustworthy, and this repo has more
   concurrent load than theirs did.
5. **`log_matmul`'s 62x is at N=2000; at PM sizes it is 8–45x** (§4.1). Our
   `shared/numerics.py` currently carries the headline number. Whatever you
   conclude, that docstring should carry the size it was measured at.

## 8. Two things I am flagging rather than importing

**UNCLEAR — is their spectral route our exact route?** Their
`spectral_history` diagonalizes the symmetrized transfer matrix on `2^n` labels
per parity block. Our exact kernel route's dimension I did not verify to be the
same object; if ours is `4^n` or `q^{4n}`, every number in §1 shifts by sites
and the comparison is invalid. **Settle this before quoting their n=14 as
corroboration.** It is one `assert K.shape` away.

**Route-abandonment records, kept but not brought over.** Three routes upstream
were built, measured, and rejected on cost, each with an explicit revive
condition. They are worth knowing exist but none is ours to import today:
- **MPS** (`tools/mps_t2.py`, ARCHIVED): cost `~n^2` with an **O(1) bond (max
  bond 36 at rtol=1e-10, flat in n past n~16)** against CSR's `2^n`. *Revive
  if:* one known label at `n >= 20`. Relevant to a path family if a
  dominant-label claim ever pins a single label.
- **The Krawtchouk/Walsh reformulation** (§5f, §5g): genuinely faster (2.3x at
  N=40) and unusable — the basis change has `cond = 1.9e6 at k=24`, **0.26
  digits lost per site**, and conjugating by a `3^N` diagonal loses 13 digits
  by N=40. Their conclusion, after it cost them two attempts: **"in this
  problem the conditioning always lives in the basis change, never in the
  arithmetic."**
- **Krylov/Lanczos for the curve** (§6): break-even (60 matvecs vs 58–90), and
  convergence in `m` is non-monotone, "so there is no way to know you have
  converged without the reference you were trying to avoid."

One positive that is *not* a rejection and that the path Implementer should
see: **their `OPTIMIZATIONS.md` §8, "Linear graph: free fermions".** Per parity sector
the spectrum of the linear (path) graph is exactly the subset sums
`{sum_{k in S} eps_k}` with `eps_k = [1 + 2c cos(k pi/N)]/(N-1)`, **verified
exhaustively N=3..10, every eigenvalue, both sectors**, giving `lam_1` in closed
form as `[(N-2) + 2c cos(pi/N)]/(N-1)`. "Determinant-formula label curves would
make linear graphs exact and polynomial at any N" — unimplemented upstream.
**Loops kill it** (the 4-ring's spectrum is provably not additive), so it is a
path-only gift. If it holds for our layer rule it is not a speedup, it is a
different asymptotic class, and it belongs to the path family rather than here.
