# Optimizations — Star graph

*Short. Current. A summary of what was done and why it works.*

### The `Stab(b)` orbit chain
**What:** replace the `2^n` label kernel by, per row `b`, a chain on
`(c, u, v)` = (hub bit, ones among `b`'s `h` marked leaves, ones among the other
`n-1-h`). `2(h+1)(n-h)` states, `2n` distinct rows, `O(n^3)` per depth.
**Why it works:** the layer commutes with `Aut = S_1 x S_{n-1}`, so `R_b` is
constant on `Stab(b)`-orbits at every depth. `reduced.orbit_chain`.
**Speedup:** `n = 448` exact to depth `9000` in `24 s`. The dense route stops at
`n ~ 12`. Not a constant factor — `2^n -> O(n^2)`.
**Costs:** the reduced state does not determine per-label quantities outside
`b`'s orbit structure, so a *different* `b` needs a *different* chain. Class
**masses** must be carried, never per-state probabilities times a multiplicity;
the guard that catches the difference is detailed balance, not normalisation
(measured: `1.5e-1` vs `0.0`).

### The `2n`-state lumped chain is the trivial isotypic block
**What:** `h = 0` collapses the above to `(hub bit, leaf weight)`, `2n` states.
**Why it works:** strong lumpability, residual `3.3e-16` against dense at
`n = 4..12`, both sectors; and `pi` is constant on classes, so relative notions
survive the lumping.
**Speedup:** the whole same-sign spectrum out to `n = 1024` in under a second.
**Costs:** it gives `lambda_1` correctly but **not** `lambda_2` of the full
block — that level lives in the standard representation and is invisible here.
Use it for leaf-symmetric rows and for `lambda_1`; not for a full-block
`g_out`.

### Matrix-free symmetrised eigensolve
**What:** `S v = D^{-1/2}((D^{1/2} v) K)` fed to `eigsh`, using only the
row-carrying applier and never forming a matrix.
**Why it works:** the dense layer has exactly `|E| + 1 = n` nonzeros per column,
and `A6` makes the symmetrised operator real symmetric.
**Speedup:** the top of the spectrum at `n = 18` in `46 s` where the dense layer
would be `2 TB`.
**Costs:** the gauge condition number is `sqrt(pi_max/pi_min) = 3^{n/2}`
(`5.9e4` at `n = 20`) — fine for eigenvalues at the top, not for tail
amplitudes. Above `n ~ 18` use `reduced.py` instead, which has no gauge at all.
Also, ARPACK's `k` truncates the `(n-2)`-fold multiplet, so **multiplicities
reported at `n > 13` with `k = 10` are artifacts, not measurements.**

### Not an optimization: the exact-zero support test
`reduced.orbit_haar` is a closed form with exact structural zeros, so its
support test is `Pi > 0` and **not** a relative tolerance. The relative form
deletes genuine support once `pi_min/pi_max = 3^-n` drops below it — `n > ~25`
at `q = 2` — and produces a plausible wrong answer with nothing raising. See
`working_notes.md`. Recorded here because it looks like a robustness tweak and
is the opposite.
