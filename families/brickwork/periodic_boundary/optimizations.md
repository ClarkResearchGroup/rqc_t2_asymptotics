# Optimizations — Brickwork — periodic boundary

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

The three tricks in `families/brickwork/open_boundary/optimizations.md` apply
here unchanged — the depth-cycle driver, reading the gap off the period, and
stopping the sweep two decades below the target. They are not repeated. Two
things are specific to the ring:

### The per-period local rate is not needed here, and measuring that is the point
**What:** both layers are perfect matchings of `n/2` gates related by the
one-site shift, so the per-layer local rate is already constant.
**Why it works:** the open chain's sawtooth comes from its two half-layers
having different gate counts. The ring has no such asymmetry.
**Speedup:** none — it is a licence. Measured: per-layer local-rate spread
`2.2e-14` to `1.5e-4` over `n=4..12`, essentially equal to the per-period
spread, and the depth-to-reach sawtooth bias is exactly `0.0` at every `n`.
**Costs:** none, but do not carry the licence back to the open cell.

### A memory-lean, one-row oracle for the `q = 3` gate
**What:** `_oracle_cycle_curve(..., lean=True)` builds the readout projectors one
at a time and reads out at every requested depth in a single propagation.
**Why it works:** the oracle's state is `q^(4n)` float64 per operator — `344 MB`
at `n=4, q=3` — so the eager list of `2^n` projectors is `5.5 GB`. Lean holds
two operators, `688 MB`, and pays `0.38 s` per projector rebuild.
**Speedup:** it is the difference between running and swapping. Also halves the
work for a two-depth gate by reading out mid-propagation.
**Costs:** one row rather than sixteen, so the `q=3` gate here is weaker than the
open cell's all-rows `n=3, q=3` gate. Recorded in `routes()` and in the README,
because the even-`n` restriction is what removes the cheap `n=3` rung.

### The MPS route on a ring: the wrap bond is cheap, the ring itself is not
**What:** the same TEBD route as the open cell (`families/brickwork/tn.py`),
with the odd layer's wraparound gate `(0, n-1)` applied by a SWAP network —
walk site `n-1` down beside site `0`, apply, walk it back.
**Why it works:** `2(n-2)` extra factorisations per odd layer, and — measured —
**the transient bond during the swap network never exceeds the bond the state
already has at the end of the layer** (`transient max == natural max` at
`n = 12, 16, 20, 24, 28, 32`). So the obvious worry about the swap network is
not the problem. The alternative, applying the end-to-end gate as a long-range
MPO, is worse: that gate has MPO rank **4** (singular values
`1.140, 1.140, 0.140, 0.140` at `q=2`), so it multiplies every bond by 4 before
recompression, against the swap network's transient factor of 2 on one bond at
a time.
**Speedup:** none over the alternative worth quoting; it is the cheaper of two
correct implementations, and the measurement is here so nobody re-derives it.
**Costs:** `O(n)` extra SVDs per period.

### The ring's bond does NOT saturate, and that is the whole open/periodic cost gap
**What:** budget the ring at roughly `chi^3` with `chi` still growing in `n`,
not at the chain's linear cost.
**Why it works:** an MPS cut of a ring is **two** cuts of the physical system,
so the ring pays for both arcs. Measured peak bond (deviation gauge,
`rtol=1e-11`): 16 at `n=12`, 32 at `n=16`, 63 at `n=20`, 109 at `n=24`, 187 at
`n=32`, 239 at `n=40` — against the chain's flat 37 at every `n >= 32`.
**Speedup:** it is a cost model, not a speedup: 0.21 s at `n=16`, 1.22 s at
`n=24`, 5.8 s at `n=32`, 17.2 s at `n=40`. Putting `n=40` in the default sweep
took the whole file from 90 s to 176 s and broke the cap with a single point.
`tn_phase.curve_cost` carries this and the open cell's is a different function.
**Costs:** the ring stops around `n = 40..48` inside the 120 s cap where the
chain reaches `n = 128` — a genuine asymmetry, not a missing optimisation. The
bond peaks at `T ~ 4` and decays here too, so it is the SHALLOW depths that
cost; a route that only wanted `T >= 15` would be much cheaper and does not
exist because the shallow depths are how you get to the deep ones.
