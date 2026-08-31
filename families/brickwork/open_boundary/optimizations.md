# Optimizations — Brickwork — open boundary

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

**Family-specific tricks only.** Anything that would help another family is in
the wrong file: promote it to the shared optimization notes and leave a pointer,
or the same trick gets independently rediscovered in seven folders and
re-audited seven times.

Entry format — keep each to a few lines:

> ### <name of the trick>
> **What:** one line.
> **Why it works:** the structural fact it exploits (usually a symmetry).
> **Speedup:** measured, with the instance it was measured on.
> **Costs:** what it gives up — precision, generality, readability.

Nothing recorded yet.

### The depth-cycle driver, not a dense propagator
**What:** carry `2^n` label columns in a `(2,)*n + (2^n,)` array and apply each
half-layer gate-by-gate, indexing the layer by `t % 2`; never form a
`2^n x 2^n` propagator and multiply.
**Why it works:** a gate touches two site axes, so one layer is `O(n 4^n)`
against a dense matmul's `O(8^n)`. The alternation is expressed by the depth
index rather than by a matrix product.
**Speedup:** upstream's dense route caps at `MAX_N = 12`; this reaches `n = 12`
in 39 s for 51 layers and `n = 13` in ~2 min. The cap upstream is a fact about
its representation, not about the family.
**Costs:** nothing. `families/brickwork/cycle_driver.py`, proposed for
`shared.kernels.apply_cycle`.

### Read the gap off the PERIOD, not off a layer and not off `K^T`
**What:** `subdominant_modulus` of the two-layer period operator, restricted to
one parity block of `|b|`.
**Why it works:** the depth-`T` kernel is an alternating product, so `K^T` has
no per-layer eigenvalue to read, and reading the gap off `K^T` returns
`lambda_1^T`. The two cycle phases are conjugate, so the answer does not depend
on which layer you start with — asserted, `|spec(K_e K_o) - spec(K_o K_e)| <=
2.0e-15`.
**Speedup:** not a speedup; a correctness constraint that would otherwise cost a
whole re-derivation.
**Costs:** the reported gap is per period. Halve the exponent for a per-layer
rate, and say which you mean.

### The local rate and the depth-to-reach must be taken per PERIOD
**What:** `rho(T) = eps(T+2)/eps(T)`, and interpolate depth-to-reach within one
depth parity.
**Why it works:** the two half-layers have different gate counts at even `n`
(`n/2` and `n/2 - 1`), so the exact curve is a two-phase geometric. The
per-layer ratio alternates between two values whose product is the period rate.
**Speedup:** none. Measured cost of getting it wrong: per-layer local-rate
spread `4.9e-1` at `n=4` falling to `9.4e-2` at `n=12`, against a per-period
spread of `2e-13` to `3e-3`; and a depth-to-reach bias of up to `0.71` layers.
**Costs:** halves the number of usable points in a local-rate fit.

### Stop the depth sweep two decades below the smallest target
**What:** `EPS_STOP = 1e-5` for targets down to `1e-3`.
**Why it works:** below the asymptotic window every notion is pure
`lambda_1^T` and carries no information; the roundoff floor is another nine
orders below and is only worth visiting once, at one small `n`, to show it is
ragged.
**Speedup:** the `n=12` sweep is 51 layers rather than the ~110 needed to reach
the floor — a factor of 2 on the dominant cost.
**Costs:** the deep tail is unavailable for an amplitude fit. That is fine here
because §2.4 rules out the amplitude-times-eigenvalue shape anyway.

### The MPS route, and the fact that its bond SATURATES
**What:** carry the label deviation as a matrix product state, apply each
half-layer as `floor(n/2)` two-site gates with one SVD each
(`families/brickwork/tn.py`).
**Why it works:** a half-layer is a product of DISJOINT nearest-neighbour gates,
i.e. a bond-1 MPO — there is nothing to sum over, so there is no per-edge
recompression. And the Schmidt rank of the deviation **peaks at `T ~ 4` and then
decays**, because the state is relaxing to a product measure; the depths that
matter (`eps = 1e-2 .. 1e-8`, `T = 26..100`) are all on the cheap side of that
peak. The peak itself stops growing: bond 26 at `n=16`, 38 at `n=32`, **37 at
`n=96` and at `n=128`.** A saturating bond and a depth growing like `ln n` make
the cost **linear in `n`**.
**Speedup:** 0.15 s at `n=16`, 0.48 s at `n=32`, 1.35 s at `n=64`, 3.13 s at
`n=128` — for the ~100 layers that reach `eps = 1e-8`. The exact
`all_labels_cycle` route binds at `n=13` and only to `eps=1e-5`. This is a
factor of ~10 in `n` and three decades in `eps`, in less wall clock.
**Costs:** truncated, so every number carries its `rtol` and its measured bond;
and `max_a`/`sum_a |.|` over labels are unavailable, so this route gives
`eps_diag` and not the additive notions. See the shared entry for the deviation
gauge and the reprojection, which are what make the tolerance mean anything.

### Do not run the exhaustive max at large `n` — it is the one stage that gets worse
**What:** `tn_all_labels` runs `2^n` curves.
**Why it works — and where it stops:** one curve is milliseconds, so the max is
free at `n <= 10` (56 s for 1024 labels) and out of reach by `n = 16`. Every
other stage gets *cheaper* per unit of `n` as `n` grows; this one doubles.
**Speedup:** it extends the exhaustive leader test from the dense route's `n=12`
to `n=12` at far greater DEPTH (57 layers rather than the dense route's usable
~50), which is where the claim was weakest, not to larger `n`.
**Costs:** above `n=10` the max becomes a lower bound over
`tn_curves.competitor_labels`, and the record must say so — it does.
