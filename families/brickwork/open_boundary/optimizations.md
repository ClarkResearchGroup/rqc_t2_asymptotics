# Implementation notes: brickwork, open boundary

Timings are approximate and machine dependent.

### Apply gates, do not build propagators
**What:** carry the `2^n` label columns in a `(2,)*n + (2^n,)` array and apply
each layer gate by gate, choosing the layer by `t % 2`.
**Why it works:** a gate touches two site axes, so one layer costs `O(n 4^n)`
against `O(8^n)` for a dense matrix product.
**Speed:** `n = 12` in 39 s for 51 layers; `n = 13` in about 2 min.
**Code:** `../cycle_driver.py`.

### Read the gap from the two-layer period operator
**What:** `subdominant_modulus` of the period operator, restricted to one parity
block of `|b|`.
**Why it works:** the depth-`T` kernel is an alternating product, so it has no
per-layer eigenvalue. The two orderings of the period are conjugate, so the
result does not depend on the starting layer
(`|spec(K_e K_o) - spec(K_o K_e)| <= 2.0e-15`).
**Note:** the reported gap is per period.

### Take local rates and depths per period
**What:** use `rho(T) = eps(T+2)/eps(T)`, and interpolate the depth at which a
target error is reached within one depth parity.
**Why it works:** at even `n` the two layers have `n/2` and `n/2 - 1` gates, so
the exact curve alternates between two decay factors.
**Effect:** per-layer ratios spread by `4.9e-1` at `n = 4` and `9.4e-2` at
`n = 12`, against `2e-13` to `3e-3` per period; per-layer interpolation is biased
by up to 0.71 layers.

### Stop the depth sweep two decades below the smallest target
**What:** `EPS_STOP = 1e-5` for targets down to `1e-3`.
**Effect:** the `n = 12` sweep is 51 layers instead of about 110 to reach the
roundoff floor.

### Matrix product states
**What:** carry the deviation from Haar as a matrix product state and apply each
layer as two-site gates with one SVD each (`../tn.py`).
**Why it works:** a layer is a product of disjoint nearest-neighbour gates, so
there is nothing to sum and recompress. The bond dimension peaks at depth about 4
and then decays as the state relaxes to a product measure, and the peak
saturates: 26 at `n = 16`, 38 at `n = 32`, 37 at `n = 96` and `n = 128`. With a
depth growing like `ln n`, the cost is linear in `n`.
**Speed:** about 0.15 s at `n = 16`, 1.35 s at `n = 64`, 3.13 s at `n = 128`
for about 100 layers, reaching `eps = 1e-8`.
**Costs:** truncated, so each result carries its `rtol` and measured bond
dimension. Maxima and `L1` sums over labels are not available, so this route
gives the diagonal error and not the additive ones.

### The exhaustive maximum over labels is the expensive stage
`tn_leader.py` runs `2^n` curves: cheap up to `n = 10`, out of reach by
`n = 16`. Above `n = 10` the maximum is taken over a set of competing labels and
is a lower bound.
