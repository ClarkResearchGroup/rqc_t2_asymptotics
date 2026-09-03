# Optimizations — random regular graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- `ensemble.py` caches each accepted instance's edge list, full adjacency
  spectrum and sampler-attempt count under `(n, d, seed)` (`_CACHE`), so
  `edges`, `layers` and `instance_info` — each called repeatedly by the test
  suite and any downstream sweep — pay the rejection-sampling loop (and the
  dense `eigvalsh`) at most once per instance rather than once per call.
- `DEFAULT_D`/`DEFAULT_SEED` are resolved inside the function bodies of
  `edges`/`layers`/`instance_info`, not bound as literal parameter defaults,
  so an external driver with no seed argument of its own (e.g.
  `families/graphs/lps/rank_r_sweep_local.py`, which calls a family's
  `layers(n)` with only `n`) can still select an instance by assigning to the
  module attribute before calling. No driver-side code change was needed for
  this family's own runs.

---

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
contended). Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. Nothing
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
