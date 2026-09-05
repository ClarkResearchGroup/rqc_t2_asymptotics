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
**Costs:** `base='weight_chain'` trades self-containedness for a per-row memo
and is what reaches `n = 1024`.

*Correction 2026-08-31 (audit SF10). The line that used to sit here — "sharing
the memo across `h` would be 11x faster and needs 1.5 GB, so it is not done" —
was **wrong about the resource** and is withdrawn. See the next entry.*

### Sharing the census memo across the `h` sweep, with interval eviction
**What:** one `_census_law` memo for the whole ascending all-`h` sweep, with
each key retired the moment `h` passes the end of its interval
(`stab_chain.census_memo`).
**Why it works:** the key `(a,b,c,d)` does not mention `h`; `h` enters only
through which top-level keys are requested, so key `(a,b,c,d)` is used by
**exactly the `h` in `[a+b, n-c-d]`** — a contiguous interval. The live set at
`h` is then `{a+b <= h, c+d <= n-h}`, which is exactly what the per-`h` memo
already held.
**Speedup:** all-`h` argmax, `q=2`, `T<=40`, load 3-7: `n=32` 1.74 -> 0.50 s,
`n=48` 12.46 -> 2.67 s, **`n=64` 54.21 -> 9.36 s (5.8x)**; the recorded
`argmax64` stage went 53.20 s -> 8.58 s. `n = 100` now runs in 70.5 s.
**Costs:** **none measured.** Peak live memo is identical to the byte
(0.008 / 0.070 / 0.351 GiB at `n = 32/48/64`) — the 1.5 GB in the withdrawn
line above is the memo with *no* eviction, i.e. the union over all `h`
(1.87 GiB measured at `n = 64`), which is never needed at once. The layer
matrices are **bit-identical**, not merely close (`array_equal` over 264 of
them, `q=2,3,5`, `n=4..18`, every `h`), and every numeric field of
`reference/stab_chain.json` reproduced unchanged. The eviction is exact only
for an **ascending** `h`; `census_memo.retire` refuses a descending caller
rather than silently losing the speedup.
**What binds now:** memory at `h = n/2`, which grows like `n^6` and is
**96% of the 8.0 GiB ceiling at `n = 100`** (`stab_chain.peak_memo_bytes`).
Not time — `n = 104` would fit the cap at ~92 s and is refused by bytes.
