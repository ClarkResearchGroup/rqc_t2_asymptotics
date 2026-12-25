# Implementation notes: brickwork, periodic boundary

The methods in [the open-boundary notes](../open_boundary/optimizations.md) apply
here too. Two things are specific to the ring. Timings are approximate and
machine dependent.

### Local rates are constant per layer
**What:** both layers have `n/2` gates and are related by a one-site rotation.
**Effect:** the per-layer local-rate spread is `2.2e-14` to `1.5e-4` over
`n = 4..12`, about the same as per period, and there is no parity bias in the
interpolated depth. This does not carry over to the open chain.

### A one-row reference computation for the `q = 3` check
**What:** `_oracle_cycle_curve(..., lean=True)` builds the readout projectors one
at a time and reads out at every requested depth in a single propagation.
**Why:** the reference state is `q^(4n)` doubles per operator (344 MB at `n = 4`,
`q = 3`), so holding all `2^n` projectors would take 5.5 GB. This holds two
operators (688 MB) at 0.38 s per projector rebuild.
**Costs:** one row rather than sixteen, so the `q = 3` check is weaker than the
all-rows `n = 3` check on the open chain. Even `n` leaves no cheaper size.

### The wraparound gate in the matrix-product route
**What:** apply the gate `(n-1, 0)` by a swap network: move site `n-1` next to
site 0, apply the gate, and move it back (`../tn.py`).
**Why:** this needs `2(n-2)` extra SVDs per period, and the intermediate bond
never exceeds the bond at the end of the layer (checked at `n = 12..32`). A
long-range matrix product operator for that gate has rank 4 (singular values
`1.140, 1.140, 0.140, 0.140` at `q = 2`) and would multiply every bond by 4
before recompression.

### The bond dimension on a ring does not saturate
A cut of the matrix product state cuts the ring twice. Measured peak bond
dimension (`rtol = 1e-11`): 16 at `n = 12`, 32 at `n = 16`, 63 at `n = 20`, 109
at `n = 24`, 187 at `n = 32`, 239 at `n = 40`, against 37 for the open chain at
any `n >= 32`. Cost grows roughly as the cube of the bond dimension: 0.21 s at
`n = 16`, 1.22 s at `n = 24`, 5.8 s at `n = 32`, 17 s at `n = 40`. The bond
peaks at depth about 4 and then decays, so the cost is in the shallow layers.
