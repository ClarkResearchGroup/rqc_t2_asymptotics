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
