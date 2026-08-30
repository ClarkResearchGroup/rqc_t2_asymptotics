# Optimizations — Complete graph

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

**Family-specific tricks only.** Anything that would help another family is in
the wrong file: promote it to the shared optimization notes and leave a pointer.

### Orbit lumping by `Stab(b) = S_h x S_{n-h}`
**What:** carry `(k,l) = (|a ∩ b|, |a ∩ b^c|)` class masses instead of `2^n`
label probabilities; only `n+1` distinct query rows.
**Why it works:** the layer averages over all `C(n,2)` edges, so it commutes with
`S_n` (measured `<= 1.1e-16`); `delta_b` is `Stab(b)`-invariant and stays so.
Strong lumpability, hence exact.
**Speedup:** `O(|E| 2^n) -> O(n^3)` per depth for all rows. Reach `n = 12 -> 256`.
**Costs:** the route is only exact for `S_n`-invariant layer rules — it does not
transfer to `graphs/path` or `graphs/cycle`. And it must carry MASSES: dropping
`m(k,l)` moves the TVD by 1.4–3.1x here (measured `n = 6`, both sectors, always
downward *on this family*) and passes every upper-bound assertion. **The
direction is not a guard** — the same corruption over-reports on `graphs/star`
at `n = 8` (0.645 against 0.609, same-sign). Detailed balance is the guard.

### The lumped kernel is sparse with a bound independent of `n`
**What:** build the orbit chain as CSR instead of dense.
**Why it works:** the edge kernel moves one pair, so an orbit moves by
`(0,0), (±2,0), (0,±2), (±1,±1)` (same-sign) or `(0,0), (±1,0), (0,±1), (±1,∓1)`
(mixed) — **at most 9 nonzeros per row at every `n`.**
**Speedup:** measured **100x** at `n = 64` (dense matvec does `1089^2 = 1.2e6`
multiplies for `9*1089 = 1.0e4` of work). The `n <= 64` depth sweep went from a
predicted 3409 s to 7.7 s.
**Costs:** the spectral route still wants the dense array, so the two builders
are separate functions on purpose — a silent `.toarray()` inside one of them is
how a 2.2 GB allocation happens.

### The whole distinct `2^n` spectrum from the `h = n/2` orbit chain
**What:** one `(n/2+1)^2`-state eigensolve instead of a `2^n` one.
**Why it works:** `{0,1}^n` carries only two-row `S_n` irreps and
`(S_n, S_h x S_{n-h})` is a Gelfand pair, so the `Stab(b)`-invariant subspace is
`K`-invariant and holds each block once. At `h = n/2` that is all blocks.
**Speedup:** `n = 8` is `256^3 -> 25^3`; `n = 80` is a second where `2^80` is
nothing. Verified against the dense spectrum at `n = 6, 8`, mismatch `0.0e+00`.
**Costs:** eigenvalue **multiplicities** are lost (recover them as
`C(n,j) - C(n,j-1)`), and it is a set equality, so nothing about eigenvectors of
the full space transfers for free.

### `lambda_1` from the `n+1`-state tridiagonal weight chain
**What:** `eigvalsh_tridiagonal` on the `h = 0` chain instead of any of the above.
**Why it works:** the dominant mode lies in the trivial `S_n`-isotypic (checked
at `n = 6, 12, 24, 48, 64, 80`, `<= 2.7e-15`), and the same-sign chain is
tridiagonal in the weight.
**Speedup:** `O(n^2)`, so `n = 8192` in under a second. This is what made the
`6/5` limit measurable rather than extrapolated.
**Costs:** gives `lambda_1` only, and only in the same-sign parity blocks; it
carries no `lambda_2` for the same-sign `g_out`, which needs the `h = n/2` chain.

### Multiplicities in logs
**What:** `log m + log pi`, exponentiated once, rather than `m * pi`.
**Why it works:** `C(n, n/2)` overflows float64 near `n = 1030` and `pi` underflows
at the same sizes, while their product is an ordinary probability.
**Speedup:** none — it is a correctness measure against the project's unnamed
third binding resource, float64 dynamic range. The failure it prevents is silent:
`inf * 0 = nan`, comparisons go False, crossing detection reports the wrong depth.
**Costs:** one `gammaln` per state.
