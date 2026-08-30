# Working notes — Complete graph

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Detailed records go here: what was tried, what failed and why, parameter sweeps
that went nowhere, half-finished derivations, reasoning that was superseded.
Dead ends are worth writing down precisely because they are dead ends — the next
agent should not re-walk them.

Discipline, so this stays useful rather than becoming a swamp:
- **Append; never rewrite.** Correct an earlier entry with a later one.
- **Timestamp and sign every entry** (`## 2026-08-29 — Iggy Implementer`).
- **Nothing here is authoritative.** When something settles, promote it into
  `theory.tex`, `optimizations.md`, or `README.md`, and leave the raw record
  here. A reader must never need this file to understand the family.
- **Don't summarise.** The short docs are the summary; that's their job.

---

## 2026-08-30 — Iggy Implementer (complete) — Phase 0 + 0b, PASSED

Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. Cap 600 s tonight
(temporary, per `CONVENTIONS.md`). Script `phase0.py`, one run, **26.31 s**
against a **predicted 7.9 s** — the cost model (borrowed from `graphs/path`'s
`SEC_PER_TWIRL_MB = 8.6e-3`) runs **3.3x low** here. Recorded rather than
retuned: the path calibration was made on a mixture of size `n-1` and this
family's is `C(n,2)`, so per-twirl overhead that path amortised over 3 edges is
amortised over 6..28 here. Not a wrong prediction about what it modelled; a
prediction transplanted across families without re-measuring.

**Ensemble.** `LAYER_RULE = edge_averaged`; `layers(n) = [[e] for e in
combinations(range(n), 2)]` — one uniformly random EDGE per layer, i.i.d. across
depth, so `K_T = K^T`. One layer is ONE gate, so `s = T` for this family
(`PATTERN.md` 0.7) and any comparison against `perfect_matching` at equal `T` is
`T` gates against `Tn/2`.

**Phase 0 gate** — production (`shared.kernels.apply_layer`) vs the independent
construction (`tests/test_independent_kernel.py`, invariant-theory twirl on the
full `q^{4n}` two-copy operator). Entrywise `|dK|_max`, both sectors:

| n | q | depths | worst `|dK|_max` | tol |
|---|---|---|---|---|
| 3 | 2 | 1,2,3 | 2.22e-16 | 1.1e-13 |
| 4 | 2 | 1,2,3 | 4.44e-16 | 2.3e-13 |
| 3 | 3 | 1,2 | 7.11e-15 | 1.1e-13 |

**Assert-oracles**, both sectors, `n=3,4 q=2` and `n=3 q=3`: `rank K_Haar = 2`
(A7) exactly; `K_Haar^2 - K_Haar <= 1.7e-16`; `K K_Haar - K_Haar <= 2.2e-16`;
`|K^Tmix - K_Haar| <= 2.8e-14` against a mixing-time-derived power; detailed
balance of `K^5` against **both** parity stationary measures `<= 4.2e-17` (so
**A6 holds for this family at every depth** — the layer word is a single
repeated layer, trivially a palindrome).

`lam_1` (subdominant, `PATTERN.md` 0.6 item 7 indexing, **unrestricted** kernel
so this is the max over the two closed classes): n=3 q=2 **0.600000**, n=4 q=2
**0.753729**, n=3 q=3 **0.533333** — identical in the two sectors at every
instance, as G2's similarity theorem requires.

**S_n-invariance measured here, not inherited.** `max_s ||P_s^T K P_s - K||`
over adjacent transpositions: **0.0e+00 to 1.1e-16** at every instance. This is
the fact every reduction in this family rests on, so it is a gate in `phase0.py`
rather than a sentence.

### Phase 0b — the teeth. Both corruptions caught; the second column is the finding

Corruption 1 is **not** the one `PATTERN.md` names. "An edge-averaged mixture
over the same edges" IS this family, so that corruption is a no-op here — the
same defect (PLAN-D7) the `graphs/path` implementer filed, now on a **second**
family and for the opposite reason. The live wrong rule on `K_n` is
`uniform_random_matching` (= `perfect_matching`): same graph, same edges, one
matching per layer.

`q=2`, margins as `full / diagonal`:

| n | sector | T | wrong layer rule | transposed applier |
|---|---|---|---|---|
| 4 | same | 2 | 5.78e-01 / 2.18e-01 | 2.31e-01 / **4.44e-16** |
| 4 | same | 4 | 2.97e-01 / 1.04e-01 | 3.60e-01 / **4.44e-16** |
| 4 | mixed | 2 | 2.80e-01 / 2.80e-01 | 2.20e-01 / **1.67e-16** |
| 6 | same | 2 | 5.72e-01 / 3.83e-01 | 9.60e-02 / **0.0e+00** |
| 6 | mixed | 4 | 2.86e-01 / 2.86e-01 | 1.46e-01 / **0.0e+00** |
| 8 | same | 4 | 3.87e-01 / 3.87e-01 | 8.67e-02 / **0.0e+00** |
| 8 | mixed | 2 | 5.79e-01 / 5.79e-01 | 1.15e-01 / **0.0e+00** |

(n=4 against the independent oracle; n=6, 8 against the already-gated production
route, labelled as such in `reference/phase0.json`.)

Two things worth reading off:
1. **`PATTERN.md` 0.6 item 1's blindness is now a number for this family, and it
   is `0.0e+00`** at n=6 and n=8 — not merely "at machine epsilon" but bit-exact.
   No tolerance will ever catch a transposed applier on a diagonal readout here.
   The transposed applier moves the full kernel by `9.6e-2 .. 3.6e-1`.
2. **The transposed margin SHRINKS with n** (2.3e-1 at n=4 -> 5.2e-2 at n=8,
   same sector, T=2) while the wrong-layer-rule margin does not. Worth knowing
   before anyone picks a fixed absolute tolerance for a large-`n` gate.

Third tooth, for the *other* gate in the file (`T -> infinity` gives Haar):
fed the auditor's C1 Class 3 corruption — the stationary/trace measure standing
in for the Haar row. Residual against the wrong reference **2.98e-01** (same) and
**1.00e+00** (mixed), against a `4.5e-13` tolerance, and the wrong reference has
**rank 1** where Haar has rank 2. Caught on both.

Record: `families/graphs/complete/reference/phase0.json`.
