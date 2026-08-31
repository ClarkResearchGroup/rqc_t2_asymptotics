# Optimizations — Perfect matching (PM / PCG)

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

### The `(j,i)` stabiliser chain, built by one-vertex conditioning
**What:** the mixed sector's exact per-label diagonal and row `l1` functional
at Pauli support `h`, in `(h+1)(n-h+1)` states instead of `2^n`, with the layer
built by memoising on a four-colour vertex census rather than by summing the
four-block pairing profile of a uniform perfect matching.
**Why it works:** `Stab(b) = S_h x S_{n-h}` orbits are strongly lumpable
(`S_n`-invariance of the uniform PM measure), and `b`'s own orbit is a
SINGLETON, so the per-label diagonal is a lumped entry with multiplicity 1. The
build then uses only that a distinguished vertex's partner is uniform over the
other `N-1` and the rest is a uniform PM on `N-2`.
**Speedup:** `n = 14` all-`h`, both strong notions: 12.7 s against a 2.00 GiB
dense layer; `n = 64` all-`h` to `T = 256` in 71 s where the dense route needs
`8*4^64` bytes. `h <= 6` reaches `n = 1024`, `T = 3276`, in 81 s.
**Costs:** the memo is `O(n^4)` states, which is what caps the all-`h` sweep at
`n = 64`; sharing it across `h` would be 11x faster and needs 1.5 GB, so it is
not done. `base='weight_chain'` trades self-containedness for a per-row memo
and is what reaches `n = 1024`.
