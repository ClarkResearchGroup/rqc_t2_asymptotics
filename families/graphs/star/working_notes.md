# Working notes — Star graph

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

## 2026-08-30 — Iggy Implementer (star), Phase 0 + Phase 0b

First code in this folder. Written: `ensemble.py`, `phase0.py`. Results
serialised to `results/phase0.json`.

**Definition fixed.** Hub is site `0`; leaves are `1..n-1`; edges are the `n-1`
spokes `(0,i)`. Layer rule `edge_averaged`: one spoke drawn uniformly per layer,
**one gate per layer**, so `s = T` (`PATTERN.md` §0.7) and there is no
gates-per-layer factor to reconcile.

**Phase 0 gate — PASS.** Production `dense_2n` (built through
`shared.kernels.apply_layer`) vs `tests/test_independent_kernel` at `n=4, q=2`,
depths 1,2,3, both sectors. Max abs diff `1.1e-16`–`3.3e-16` against a tolerance
of `64 * 2^n * eps_mach = 2.27e-13`.

**Assert-oracles.** `haar_rank = 2` in both sectors (`A7`'s one-line witness);
`K H - H`, `H K - H`, `H^2 - H` all `<= 1.7e-16`. `assert_conjugation_invariance`,
`assert_sectors_complete`, `assert_inter_layer_local_invariance`,
`assert_haar_structure`, `assert_haar_reference`, `assert_no_leakage_off_support`
all pass at `n=4`, `q=2`, both sectors.

**Phase 0b — both corruptions rejected. Margins, full kernel vs diagonal:**

| n | sector | corruption | full kernel | diagonal | ref |
|---|---|---|---|---|---|
| 4 | same | sweep layer rule | `5.35e-1` | `3.82e-1` | oracle |
| 4 | same | transposed applier | `3.38e-1` | **`3.33e-16`** | oracle |
| 4 | mixed | sweep layer rule | `5.09e-1` | `5.09e-1` | oracle |
| 4 | mixed | transposed applier | `3.47e-1` | **`8.33e-17`** | oracle |
| 6 | same | sweep | `5.38e-1` | `5.38e-1` | production |
| 6 | same | transposed | `2.11e-1` | **`0.0`** | production |
| 6 | mixed | sweep | `6.72e-1` | `6.72e-1` | production |
| 6 | mixed | transposed | `3.36e-1` | **`0.0`** | production |
| 8 | same | sweep | `6.20e-1` | `6.20e-1` | production |
| 8 | same | transposed | `1.53e-1` | **`0.0`** | production |
| 8 | mixed | sweep | `7.48e-1` | `7.48e-1` | production |
| 8 | mixed | transposed | `3.31e-1` | **`0.0`** | production |

So `PATTERN.md` §0.6 item 1's blindness is now a number for this family:
**a transposed applier is invisible on a star diagonal readout at every `n`
tested (exactly `0.0` at `n = 6, 8`), while costing `1.5e-1`–`3.5e-1` on the
full kernel.** No tolerance will ever catch it on a diagonal. Note the margin on
the full kernel *shrinks* with `n` (`3.4e-1 -> 2.1e-1 -> 1.5e-1` same-sign),
which is worth knowing before anyone quotes it as a fixed safety factor.

**PATTERN.md defect #1 (star).** Phase 0b names one corruption — "an
edge-averaged mixture over the same edges". That is this family's *correct* rule,
so the named corruption is a no-op here. `graphs/path` already reported this and
substituted `alternating_disjoint` on the same connectivity. **That substitution
is not available on the star**: a star has matching number 1, so
`alternating_disjoint` on it is a single deterministic gate and
`families/README.md`'s grid has no such cell. I substituted the **sweep** —
all `n-1` spokes as a sequential product in one layer, `n-1` gates per layer —
which is the gates-per-layer hazard of §0.7 in the shape this connectivity makes
available. It is caught at `5.3e-1`–`7.5e-1`. So the general shape the document
should name is "the layer rule from a different cell on the same connectivity,
**or, where no such cell exists, the same edge set under a different
gates-per-layer convention**".

## 2026-08-30 — Iggy Implementer (star), Q1: the `g_out` measurement

Files: `spectrum.py` (matrix-free `2^n` route), `reduced.py` (the `S_{n-1}`
lumping). Data: `results/spectrum.json`, `results/spectrum_large.json`,
`results/lumped_spectrum.json`.

### Route and its gate

Matrix-free symmetrised apply, `S v = D^{-1/2}((D^{1/2} v) K)`, using only the
row-carrying applier. Gated against a **nonsymmetric dense `eig` in the
stochastic gauge with no `pi` anywhere**, at `n = 5, 6, 8, 10`, all three
classes: max eigenvalue difference `1.1e-14` at `n=10`, and the stochastic-gauge
spectrum is real to `3.8e-15` (so `A6` is doing what it should).

Class restrictions asserted, not remembered (`PATTERN.md` A G1): same-sign
Hamming-weight-parity leak `<= 1e-12`; mixed all-ones row off-diagonal
`<= 1e-12`; relative detailed balance per class `<= 1e-12`.

**One false alarm worth recording.** The detailed-balance assertion was first
written on an *absolute* residual and it fired at `n = 10` in the mixed sector
with `1.82e-12`. That was pure scale, not a bug: the mixed support measure is
`~(q^2-1)^{n-|a|}`, so an unnormalised residual grows like `3^n`. Same shape as
`PATTERN.md` Phase 0's "the tolerance is not a constant" but in a *different*
quantity — that paragraph is about `2^n * eps_mach` accumulation and says
nothing about a reference measure whose own dynamic range is exponential. Fixed
by normalising `pi` within the class and dividing by `max|F|`.

### The answer, and it is not the expected one

`q = 2`, same-sign, even-parity block. Full `2^n` block, `n = 4..18`:

| n | `lambda_1` | `lambda_2` (distinct) | mult | `g_out(1)` | `(lam1-lam2)/(1-lam1)` |
|---|---|---|---|---|---|
| 4 | 0.81446604 | 0.71343747 | 2 | 1.240e-1 | 0.545 |
| 6 | 0.88447388 | 0.84191485 | 4 | 4.812e-2 | 0.326 |
| 8 | 0.90986501 | 0.88862578 | 6 | 2.334e-2 | 0.236 |
| 10 | 0.92490441 | 0.91329877 | 8 | 1.255e-2 | 0.155 |
| 13 | 0.94079322 | 0.93462872 | 11 | 6.553e-3 | 0.104 |
| 18 | 0.95719601 | 0.95356654 | >=6 | 3.792e-3 | 0.085 |

(`mult` at `n >= 14` is truncated by `k = 10` in ARPACK and is not a
measurement; below that it is exactly `n - 2`.)

**So `g_out(1)` decays with `n` on the star, just as it does on the path and the
cycle.** `1.24e-1` at `n=4` down to `3.79e-3` at `n=18`.

> **A star is not 1D. So "1D level spacing" cannot be the mechanism, and a
> decaying `g_out(1)` is not diagnostic of low-dimensional connectivity.**
> Verified range: `q=2`, same-sign, both parity blocks, `n = 4..18`.

### What is actually going on — and the mechanism is the automorphism group

`lambda_2` of the full block has multiplicity exactly `n - 2` for `n = 4..13`.
That is the dimension of the **standard representation of `S_{n-1}`**. The star's
automorphism group is `S_1 x S_{n-1}`, so the block decomposes by isotypic
component, and:

- `lambda_1` lives in the **trivial** isotypic — i.e. in the `2n`-state lumped
  chain on `(hub bit, leaf weight)`;
- `lambda_2` (the `(n-2)`-fold level) lives in the **standard** rep, on which
  every leaf-symmetric label has **exactly zero amplitude**.

The full-block `g_out(1)` is therefore measuring a gap to modes that half the
labels of interest cannot see. Within the trivial isotypic, using the lumped
`2n`-state chain (gated below), the same quantities out to `n = 1024`:

| n | `lambda_1` | `n(1-lambda_1)` | `g_out(1)` | `(lam1-lam2)/(1-lam1)` |
|---|---|---|---|---|
| 4 | 0.8144660377 | 0.74214 | 7.722e-1 | 3.390 |
| 8 | 0.9098650102 | 0.72108 | 8.706e-2 | 0.879 |
| 16 | 0.9517772396 | 0.77156 | 4.234e-2 | 0.836 |
| 32 | 0.9761631906 | 0.76278 | 2.353e-2 | 0.963 |
| 64 | 0.9881774987 | 0.75664 | 1.178e-2 | 0.985 |
| 128 | 0.9941142813 | 0.75337 | 5.879e-3 | 0.993 |
| 256 | 0.9970636803 | 0.75170 | 2.935e-3 | 0.9966 |
| 512 | 0.9985334927 | 0.75085 | 1.466e-3 | 0.9983 |
| 1024 | 0.9992671616 | 0.75043 | 7.328e-4 | 0.9992 |

**Two findings, and the second is the one that matters.**

1. **`lambda_1 = 1 - 3/(4n) + O(n^-2)` at `q = 2`.** `n(1-lambda_1)` is
   `0.75043` at `n = 1024` and monotone to `3/4`; the correction fits
   `1 - lambda_1 ~ 3/(4(n - 0.58))` to 4 digits over `n = 32..1024`. Upstream
   records "no closed form for `lam_1`" — this is a candidate. **[FITTED]**,
   `q = 2`, same-sign, trivial isotypic, `n = 4..1024`. The `q` dependence is
   **not** measured; do not quote it off `q = 2`.

2. **The trivial-isotypic spectrum is an equally spaced ladder with spacing
   equal to the gap.** `1 - lambda_2 = 2(1 - lambda_1)` to 4 digits at
   `n = 1024`, so `g_out(1) ~ 3/(4n)` *decays* while
   `(lambda_1 - lambda_2)/(1 - lambda_1) -> 1`.

### PATTERN.md defect #2 (star), and it is the big one

`PATTERN.md` section 0.3 and section 2.4 make `g_out(1)` **the** number that
decides whether rank 1 is legal, and its three-case table is keyed on it
("`0.20`–`0.24` flat in `n`" = isolated; "decays with `n`" = continuum, no legal
rank). On the star those two numbers give **opposite verdicts**:

| | path (from `PATTERN.md`) | star, trivial isotypic (measured here) |
|---|---|---|
| `g_out(1)` | decays, `~n^-3` | decays, `~3/(4n)` |
| `(lam1-lam2)/(1-lam1)` | `~29.6/n^2 -> 0` | `-> 1` |
| verdict on rank 1 | no legal rank | **rank 1 is legal** |

`g_out(1)` is a per-*layer* ratio and the gap itself is `Theta(1/n)`, so *any*
family with a closing gap has a decaying `g_out(1)` — including one whose modes
are perfectly resolved in the only currency the deliverable is quoted in
(layers, i.e. relaxation times). The star's second mode decays **twice as fast
per relaxation time**; the path's decays `1 + 29.6/n^2` times as fast. Those are
not the same situation and `g_out(1)` cannot tell them apart.

`PATTERN.md` already has the right quantity — section 0.3 calls
`(lambda_1 - lambda_2)/(1 - lambda_1)` "the diagnostic ratio to quote" — but
only inside the path paragraph, while the decision table, the three-case
taxonomy, section 2.4's "Done when", and section A G3's "the single number that
decides whether every step below may be taken at rank one" are all on
`g_out(1)`. **Proposed: make the diagnostic ratio the primary number and
demote `g_out(1)` to a companion.** A `g_out(1)` reported without the gap it
sits on is not a fact.

*Caveat on my own claim, stated because it is exactly the shape of thing that
gets over-read:* I have shown the two numbers disagree **qualitatively on the
star's trivial isotypic**. I have **not** re-measured the path, so "the path's
verdict would change too" is not claimed — the path's diagnostic ratio does go
to zero, so its verdict stands. What changes is that `g_out(1)`'s decay is no
longer evidence for that verdict.

### Structural facts recorded

- **The mixed sector's spectrum is the union of the two same-sign parity
  blocks' spectra**, exactly: at `n = 9`, mixed `lambda_1 = 0.91805083` = even
  block's `lambda_1`, mixed `lambda_2 = 0.90899302` = odd block's `lambda_1`.
  Verified `n = 4..18`. This is `PATTERN.md` section 2.4 mechanism (ii) —
  `perfect_matching`'s story — **arriving in a second family**, which the
  document says nobody had looked for. It is the second sighting.
- **But the split is polynomial here, not exponential.** even-minus-odd
  `lambda_1`: `1.478e-1` at `n=4`, `1.558e-2` at `n=8`, `8.125e-6` at `n=20`,
  `4.4e-14` at `n=48`, and at machine noise from `n >= 48`. That is faster than
  any power of `n`; it looks geometric with ratio `~0.53` per unit `n`, i.e.
  `~2^-n`, not the `1/n^2` upstream reports. **Upstream's "gap closing like
  `1/n^2`, measured at `n = 6..11`" does not survive extension to `n = 20`.**
  Verified range for my claim: `q=2`, `n = 4..48`, trivial isotypic.
  *(Consequence: the even block wins at every `n` I measured, so upstream's
  "heaviest even-parity label" leader rule has the right sign — but the margin
  it rests on is `1e-14` by `n = 48`, i.e. below any float64 readout. A leader
  rule decided by a `1e-14` difference is a tie, and `PATTERN.md` section 0.6
  item 6 says a tie count must be reported beside every argmax.)*
- `A7` witness: `lambda_0 = 1` with multiplicity **1** within each restricted
  class, in all three classes, `n = 4..18`. Unrestricted it is 2. The
  restriction is what makes the quantity a gap.
- `G2` (the strong gap is the weak gap) holds numerically: `max` over same-sign
  classes of `lambda_1` equals the mixed sector's `lambda_1` at every `n`, to
  `1e-14`.

### The lumped route and its gate

`reduced.lumped_chain(n, q, sector)` — `2n` states `(hub bit, leaf weight)`,
built analytically from the two-site edge transition, **not** by orbit-summing a
dense matrix. Gated against the dense `2^n` route at `n = 4..12`, both sectors:
strong-lumpability residual `<= 3.3e-16`, `|Q_reduced - Q_from_dense| <=
3.3e-16`, row-stochasticity `<= 2.2e-16`, relative detailed balance `<= 1.4e-16`.

**Teeth on the reduction's own guard** (`PATTERN.md` section 0.8 rule 4).
Dropped the class multiplicity `C(n-1, w)` from the stationary masses — the
`section 0.6 item 3` bug — and checked what fires:

| n | masses | detailed balance | normalisation |
|---|---|---|---|
| 6 | correct | `4.3e-17` | `0.0` |
| 6 | **multiplicity dropped** | **`1.5e-1`** | `1.1e-16` |
| 10 | correct | `3.8e-17` | `0.0` |
| 10 | **multiplicity dropped** | **`1.6e-1`** | `3.3e-16` |

Confirms the speed audit's claim in the direction it was made: **detailed
balance catches it, normalisation does not** (the bad measure is still a
probability vector).

## 2026-08-30 — Iggy Implementer (star), the reduced-route gate

`gate_reduced.py`; data in `results/gate_reduced.json`. Run **before** any
reduced number was recorded, per the speed audit's instruction.

`reduced.orbit_chain(n, q, sector, h)` — the general `Stab(b)` orbit chain,
`2(h+1)(n-h)` states `(c, u, v)` = (hub bit, ones among `b`'s `h` marked leaves,
ones among the other `n-1-h`). `lumped_chain` is its `h = 0` case.

**Gate — PASS. 336 rows**: `n in {6, 8}` x both sectors x all `2n` distinct `b`
x depths `1..6`.

| quantity | worst over all 336 | tolerance |
|---|---|---|
| `TVD` reduced vs dense `2^n` | `5.55e-16` | `9.1e-13` / `3.6e-12` |
| closed-form Haar reference vs `shared.kernels.haar_row` lumped | `1.11e-16` | same |
| class masses, entry by entry, at depth 4 | `5.00e-16` | same |

The entry-by-entry mass comparison is there because a TVD is a scalar and can
agree by cancellation; that one cannot.

**Teeth — three corruptions, all rejected, and the columns are the point.**

| n | sector | corruption | good TVD | corrupted TVD | detailed balance | normalisation |
|---|---|---|---|---|---|---|
| 6 | same | multiplicity dropped from reference | 0.50646 | 0.56429 | `4.4e-2` | **`0.0`** |
| 8 | same | multiplicity dropped | 0.60875 | 0.64477 | `6.3e-2` | **`3.3e-16`** |
| 6 | mixed | multiplicity dropped | 0.46923 | 0.49405 | `1.3e-1` | **`0.0`** |
| 8 | mixed | multiplicity dropped | 0.60169 | 0.57886 | `1.9e-1` | **`0.0`** |
| 6 | same | transposed reduced chain | 0.50646 | 0.41353 | — | `Q^T` row sums off by `0.96` |
| 8 | mixed | transposed reduced chain | 0.60169 | 0.48321 | — | off by `0.69` |
| 6 | mixed | all-ones reference = support measure | **`0.0`** | **`0.999756`** | — | — |

Three things worth carrying out of that table.

1. **Normalisation never fires on the multiplicity bug** (`0.0`, `3.3e-16`) —
   the multiplicity-free measure is still a probability vector. Detailed balance
   fires at `4e-2`–`1.9e-1`. That is the speed audit's claim confirmed in the
   direction it was made.
2. **But "dropping `m(C)` under-reports" is not right in general.** It
   *over*-reports in the same-sign sector (`0.564` vs `0.506` at `n=6`;
   `0.645` vs `0.609` at `n=8`) and under-reports in mixed at `n=8` (`0.579` vs
   `0.602`). The sign depends on whether the measure's mass is being moved
   toward or away from the classes the deviation sits on. So **the direction is
   not a guard** — only detailed balance is. Worth correcting upstream in
   `_agents/speed-auditor/notes.md`, whose wording is "under-reports and passes
   every upper-bound assertion"; the second half is the load-bearing half.
3. **`PATTERN.md` §0.6 item 5 measured on this family.** With the correct
   reference `delta_b`, the mixed sector's all-ones row has `TVD = 0.0` exactly
   at every depth (it is absorbing). Substituting the support measure gives
   `0.999756` at `n=6` and `0.9999847` at `n=8` — i.e. `1 - q^{-n}`, "wrong by
   exactly 1.0" in the limit. Including the row rather than excluding it is what
   makes this a test instead of a masked case, exactly as the document argues.

**A transposed reduced chain is caught for free here**, unlike a transposed
applier on the dense route: `Q^T` is not row-stochastic (row sums off by `0.69`
to `0.96`), so `assert_lumped`'s cheapest check rejects it before any physics.
That is a property of the *reduced* representation, not of the family, and it is
a reason to prefer the reduced route for anything diagonal.

## 2026-08-30 — Iggy Implementer (star), Phase 1, and a bug I nearly reported as a result

`phase1.py`. Data: `results/phase1_full.json` (all `h`, `n = 6..60`).

Route: the orbit chain in the **ratio deviation gauge**, `U -> Q U` with
`U -= <Pi, U>` every step (`PATTERN.md` 0.6 item 6; `A6` gives `u -> K u`).
`relative_weak` here is the **true max over label pairs**, not the diagonal
collapse — the orbit route carries the whole row, so the `4^n` pair max is free
and `A1''` is never invoked.

### Verification at the depths the notion is actually read

Depths `1..6` are not where a Phase 1 curve is read, so the gate was re-run at
the crossing depths. Reduced vs dense `2^n`, same-sign, `q=2`:

| n | T | value | relative difference |
|---|---|---|---|
| 8 | 93 | `1.05e-3` | `6.1e-12` |
| 10 | 120 | `9.73e-4` | `8.3e-12` |
| 12 | 148 | `9.57e-4` | `5.2e-12` |
| 16 | 208 | `9.69e-4` | `5.2e-12` |
| 20 | 269 | `9.81e-4` | `1.8e-11` |

(`n = 12, 16, 20` propagate the single leader row densely rather than the whole
kernel.) All three functionals — pair, diagonal, `TVD` — agree. **The relative
error grows like `~T * eps_mach`, which is what the deviation gauge is supposed
to give and is `1e-11` where a `1e-3` notion is read.**

### THE BUG. I produced a plausible wrong answer and it looked like a result.

First pass used a **relative** support tolerance, `Pi > 1e-12 * Pi.max()`,
citing `PATTERN.md` 0.6 item 2. That is the wrong half of item 2. The item says
to use a relative test *because* "a reference row computed from traces places
its exact zeros at `+/-1e-17`" — and says in the same paragraph that
**"closed-form references have exact zeros and are safe."** `orbit_haar` is a
closed form. The safe case is the one I applied the unsafe-case remedy to.

Consequence: once `pi_min/pi_max ~ ((q-1)/(q+1))^n = 3^-n` falls below `1e-12`,
i.e. `n > ~25` at `q = 2`, the mask deletes **genuine support**. At `n = 40` it
kept 363 of 414 same-parity orbits and the reported pair max was attained at an
orbit with `Pi/Pi_max = 2.4e-12` — sitting *on* the cliff.

What it produced, and why it was so convincing:

| | with the relative mask (WRONG) | with exact zeros (right) |
|---|---|---|
| leader label, `n = 12..60` | drifts: `(0,n-1)` to `(0,21)` to `(0,20)` ... to `(0,0)` at `n>=52` | `(0, n-1)` at every `n`, tie count 1 |
| diagonal collapse ratio | `1.000` to `n=48`, then `1.02`, `1.07` | exactly `1.0` at every `n` |
| gap `T_2design - T_anti` at `1e-2` | rises to `41.2` at `n=30`, then **falls** to `20.4` at `n=60` | rises monotonically to `124.9` at `n=60` |

I was one step from reporting three findings — a leader-rule crossover, a
breakdown of the same-sign diagonal collapse at `n ~ 52`, and a **refutation of
upstream's "the gap widens with n"** — all of which were my own support mask.
Every one of them was a *plausible* shape: crossovers are documented in
`PATTERN.md` 2.1, the collapse is documented as unlicensed, and the refutation
was the thing I had been sent to look for. **Nothing raised, no assertion fired,
and the numbers moved smoothly.**

What caught it was not a check. It was reading the argmax's *location*: the
winning orbit's `Pi/Pi_max` was `2.4e-12`, `2.6e-12`, `3.2e-12` at three
different `n` — i.e. pinned to the tolerance rather than to anything physical. A
constant that equals a tolerance is a bug.

> **Proposed rule, offered upward:** when a max is reported, report **where** it
> was attained in the reference measure (`pi(argmax)/pi_max`), not only the
> label. If that number tracks a tolerance you have set, the max is the
> tolerance's.

**This is also a shared-layer finding.** `shared.notions.row_functionals` uses
`support = H > SUPPORT_TOL * max(H, axis=1)`, the same relative form, so the
**dense route has the same defect above `n ~ 25`** at `q = 2` — invisible below
that, which is exactly where the dense route gets gated. I have not touched
`shared/`. Proposal in the message to `main`.

### The corrected Phase 1 numbers

`q = 2`, same-sign, all `2n` rows evaluated, `n = 6..60`, `eps = 1e-2`:

| n | `T_2design` | `T_anticonc` | gap | argmax `(cb,h)` | ties | pair/diag |
|---|---|---|---|---|---|---|
| 12 | 113.36 | 97.20 | 16.16 | `(0,11)` | 1 | 1.0 |
| 20 | 209.94 | 173.92 | 36.02 | `(0,19)` | 1 | 1.0 |
| 30 | 336.93 | 278.31 | 58.62 | `(0,29)` | 1 | 1.0 |
| 40 | 468.68 | 387.86 | 80.81 | `(0,39)` | 1 | 1.0 |
| 48 | 576.62 | 478.13 | 98.49 | `(0,47)` | 1 | 1.0 |
| 60 | 741.88 | 616.94 | 124.94 | `(0,59)` | 1 | 1.0 |

- **Leader label: `(cb, h) = (0, n-1)`** — hub `0`, every leaf `1`, so
  `|b| = n-1`. Strict (tie count 1) at every `n` from 12 to 60. At `n = 6..11`
  it alternates `(1,n-1)`/`(0,n-1)`, i.e. the heaviest **even**-parity label,
  which is upstream's rule; from `n = 12` it is `(0,n-1)` regardless of parity.
  **[V]** `q=2`, same-sign, curve claim (not amplitude claim), `n = 6..60`,
  `eps = 1e-1..1e-3`.
- **The same-sign diagonal collapse is exact on this family**: pair max equals
  diagonal max to the last bit at every `n = 6..60` and every depth checked. So
  `A1''` is not needed here — but note the collapse being *numerically exact*
  is not a licence (`PATTERN.md` 0.2's brickwork warning), and I did not need to
  take it, since the orbit route gives the pair max for free.
- **The gap widens, linearly in `n`**, `~2.21` layers per site at large `n`.
  Upstream's `star_comparison` claim survives extension from `n<=22` to
  `n = 60`. In *relaxation times* (`1/(1-lambda_1) ~ 4n/3`) it is a constant
  `~1.66`, so "widens" is a statement about layers and not about mixing times —
  worth saying which, since the deliverable's currency is layers.

## 2026-08-30 — Iggy Implementer (star), Q2 and the third wall

Data: `results/phase1_large.json` (`n = 68..224`), `results/phase1_xl.json`
(`n = 256..448`). `h_set = 'subset'` for `n > 60` — the max over rows is taken
over `h in {0,1,2,n/2,n-3,n-2,n-1}`, a **documented restriction of the max**
recorded in every row of the JSON, not a silent default. The full max over all
`n` values of `h` was taken for `n <= 60` and the leader was `(0, n-1)` at every
one of them, which is why the subset contains `n-1`.

### The third wall, located and named

`n = 512` raises `phase1.DynamicRangeExceeded`: the smallest positive reference
mass reaches `1.113e-308`. `n = 448` completes in `24 s`.

| n | min positive `Pi` | `1/Pi` at the leader's own orbit |
|---|---|---|
| 440 | `2.48e-265` | `1.34e+264` |
| 500 | `1.87e-301` | `1.79e+300` |
| 512 | `1.11e-308` | overflow |

`Pi[(cb,h,0)] ~ 2 * 3^-h / (4/3)^n`, so the ratio gauge starts at
`1/Pi ~ 10^(0.6 n)` and float64 runs out near `n ~ 500`.

> **The star's float64 dynamic-range wall is `n ~ 512`, not `n ~ 20`.** The
> archivist's brief carries upstream's "star's orbit route overflows past
> `n ~ 20`"; whatever that route was carrying, it was not this. **Off by 25x**,
> in the same direction and for the same reason as `FIGURE_MAX_N = 22` — a
> recorded stopping point read as a reach.
>
> It is *the same resource*, correctly named. The fix upstream `TODO.md` item 7
> proposes (carry `log(1+error)` end to end) would move this wall and nothing
> else, and it is still unimplemented. **Time is not binding here** (`24 s` at
> `n = 448`) and **memory is not binding** (the largest object is `O(n^2)`
> doubles).

The guard is `phase1.DynamicRangeExceeded`, which subclasses `OverflowError` and
says in its message that the resource is dynamic range and not time or memory.
It fired on its first encounter, which is the only evidence that it is a guard.

### Q2 — upstream's claim survives, and now has a rate

Upstream's `star_comparison` says the anticoncentration/2-design gap **widens**
with `n`, on `n <= 22`. Extended to `n = 448`, `q = 2`, same-sign, `eps = 1e-2`:

| n | `T_2design` | `T_anticonc` | gap | gap/n |
|---|---|---|---|---|
| 40 | 468.68 | 387.86 | 80.81 | 2.0203 |
| 68 | 853.92 | 711.36 | 142.56 | 2.0965 |
| 128 | 1727.54 | 1453.01 | 274.53 | 2.1447 |
| 224 | 3201.35 | 2715.83 | 485.52 | 2.1675 |
| 320 | 4732.11 | 4035.63 | 696.48 | 2.1765 |
| 448 | 6832.26 | 5854.53 | 977.74 | 2.1824 |

**It widens, linearly in `n`, monotonically, over a window 20x theirs.**
`gap/n` is still rising at `n = 448`.

**And the limit is a closed form.** Multiply the gap by `ln(1/lambda_1)` — with
`lambda_1` taken from the independent lumped eigensolve, not from these curves —
and it is the log of an amplitude ratio:

| n | `gap * ln(1/lambda_1)` | `= ln(A_2design / A_anti)` |
|---|---|---|
| 68 | 1.594390 | 4.925 |
| 128 | 1.620563 | 5.056 |
| 256 | 1.634525 | 5.127 |
| 384 | 1.639051 | 5.150 |
| 448 | 1.640332 | 5.157 |

Richardson-extrapolating in `1/n` from `n = 384, 448` gives `1.6480`.
**`(3/2) ln 3 = 1.647918`.** So

```
A_2design / A_anticoncentration  ->  3^{3/2} = 5.19615   [q = 2]
gap = T_2design - T_anticonc     ->  2 n ln 3 = 2.19722 n
```

**[FITTED]**, `q = 2`, same-sign, `eps in [1e-3, 1e-1]`, `n = 68..448`;
measured `2.1824 n` at `n = 448`, i.e. `0.7%` low and converging from below.
`3 = (q+1)/(q-1) = 1/s`, so the natural guess off `q = 2` is
`((q+1)/(q-1))^{3/2}` — **not measured, do not quote it.**

Combined with `1 - lambda_1 -> 3/(4n)`:

```
T(eps) ~ (4n/3) [ ln A(n) + ln(1/eps) ],     A(n) ~ c n
```

so the depth-to-reach grows like `n ln n`, not like `ln n`.

### PATTERN.md defect #4 (star): §1.2's convergence test cannot pass here

§1.2 says: plot depth-to-reach against `ln n`, fit `dT / d ln n` per `eps`, and
**"Done when: the slopes for the three `eps` values agree."** Measured on the
star over `n = 112..448`:

| `eps` | `dT / d ln n` | `dT / dn` |
|---|---|---|
| `1e-1` | 3047.0 | 12.885 |
| `1e-2` | 3762.1 | 15.898 |
| `1e-3` | 4489.5 | 18.962 |

They do not agree and **they never will**, in either variable. That is not a
failure of the family: `T = (4n/3)(ln A + ln(1/eps))`, so the three curves are
separated by an additive `(4n/3) ln 10` that grows with `n`. §1.2's two named
diagnoses ("not asymptotic yet" / "normalisation error") are both wrong, and
the step sends you to §1.3 to reach larger `n`, which makes the disagreement
*worse*.

**The generalisation that does work, and it is the same test:**

> The three `eps` curves must be **parallel with the spacing the eigenvalue
> predicts**: `Delta T` per decade of `eps` `= ln(10) / ln(1/lambda_1)`.

That is family-agnostic — it reduces to §1.2's version exactly when `lambda_1`
is `n`-independent, which is the calibration family — and it uses `lambda_1`
from an independent eigensolve, so it is a real cross-check rather than a
consistency condition on one curve. Measured on the star:

| n | `lambda_1` (lumped eigensolve) | predicted `dT`/decade | measured `1e-1 -> 1e-2` | measured `1e-2 -> 1e-3` | rel err |
|---|---|---|---|---|---|
| 16 | 0.951777240 | 46.588 | 45.583 | 46.373 | `4.6e-3` |
| 32 | 0.976163191 | 95.442 | 93.686 | 95.254 | `2.0e-3` |
| 128 | 0.994114281 | 390.063 | 382.841 | 389.310 | `1.9e-3` |
| 256 | 0.997063680 | 783.022 | 768.458 | 781.505 | `1.9e-3` |
| 448 | 0.998323721 | 1372.477 | 1346.893 | 1369.814 | `1.9e-3` |

`0.19%`, flat in `n`, with nothing fitted. That is the "asymptotic regime has
appeared" evidence §1.2 wants, in a form this family can produce.

### Verified ranges, collected

| claim | status | range |
|---|---|---|
| `1 - lambda_1 = 3/(4n) + O(n^-2)` | [F] | `q=2`, same-sign, trivial isotypic, `n = 4..1024` |
| trivial-isotypic spectrum is a ladder, `1-lambda_2 = 2(1-lambda_1)` | [F] | same, `n = 32..1024` (4 digits at `n=1024`) |
| leader label `(cb,h) = (0, n-1)`, tie count 1 | [V] curve claim | `q=2`, same-sign, `n = 12..60` full max; `n = 68..448` over the documented `h` subset |
| same-sign diagonal collapse is exact | [V] | `q=2`, `n = 6..60`, `eps = 1e-1..1e-3` |
| mixed spectrum = union of the two same-sign parity blocks | [V] | `q=2`, `n = 4..18` |
| even/odd `lambda_1` split is `~2^-n`, not `1/n^2` | [V] | `q=2`, `n = 4..48` |
| `gap -> 2 n ln 3`, amplitude ratio `-> 3^{3/2}` | [F] | `q=2`, same-sign, `eps in [1e-3,1e-1]`, `n = 68..448` |
| float64 dynamic-range wall at `n ~ 512` | [V] | `q=2`, ratio gauge, this route |

**Nothing here is measured off `q = 2`.** Every constant above contains a `3`
that is `(q+1)/(q-1)` or `q^2-1` in disguise, and none of those identifications
has been tested.

## 2026-08-30 — Iggy Implementer (star), the q dependence: both constants close

The `3`s in the two fitted forms were `(q+1)/(q-1)` or `q^2-1` in disguise and
nobody had looked. One lumped-chain run per `q` settles the first; three
restricted depth-curve runs settle the second. `assert_lumped` re-run and passing
at `q = 3, 4, 5` (`n = 7`, residuals `<= 2.2e-16`).

### The gap: `1 - lambda_1 = (1 - q^-2)/n + O(n^-2)`

`n(1 - lambda_1)`, trivial isotypic, even parity block:

| q | n=16 | n=64 | n=256 | n=1024 | Richardson (1/n) from 256,1024 | `(q^2-1)/q^2` |
|---|---|---|---|---|---|---|
| 2 | 0.771564 | 0.756640 | 0.751698 | 0.750427 | **0.750003** | 0.750000 |
| 3 | 0.937778 | 0.900933 | 0.891884 | 0.889637 | **0.888888** | 0.888889 |
| 4 | 0.994486 | 0.951273 | 0.940913 | 0.938351 | **0.937496** | 0.937500 |
| 5 | 1.020561 | 0.974544 | 0.963600 | 0.960898 | **0.960000** | 0.960000 |

Five significant figures at four values of `q`, nothing fitted. **[F], and only
just short of [D]** — the form is exact to the precision of the extrapolation.

```
1 - lambda_1  =  (1 - q^-2)/n  +  O(n^-2)          [F]  q = 2,3,4,5;  n = 16..1024
```

The `O(n^-2)` term reads as a shift, `1 - lambda_1 ~ (1-q^-2)/(n - d)` with
`d = 0.58, 0.86, 0.93, 0.96` at `q = 2,3,4,5` — rising to 1, no form fitted.

The **ladder** is universal in `q`: `(lambda_1 - lambda_2)/(1 - lambda_1)` is
`0.9992, 0.9997, 0.9999, 0.9999` at `n = 1024`, `q = 2,3,4,5`. So rank 1 is legal
at every `q` tested, for leaf-symmetric labels.

### The gap between the two notions: `2n ln((q+1)/(q-1))`

Restricted to `h in {0, n-1}` — **the leader claim `(0, n-1)` is assumed at
`q = 3, 4`, measured only at `q = 2`.** Recorded as an assumption, not a
measurement.

| q | gap/n at n=128 | at n=256 | Richardson | `2 ln((q+1)/(q-1))` | rel err |
|---|---|---|---|---|---|
| 2 | 2.14474 | 2.17125 | **2.19776** | 2.197225 | `2.4e-4` |
| 3 | 1.36158 | 1.37400 | **1.38642** | 1.386294 | `9.4e-5` |
| 4 | 1.00534 | 1.01352 | **1.02170** | 1.021651 | `4.8e-5` |

```
T_2design(eps) - T_anticoncentration(eps)  ->  2 n ln( (q+1)/(q-1) )
                                            =  2 n ln(1/s),   s = (q-1)/(q+1)
```
**[F]**, `eps = 1e-2`, `q = 2,3,4`, `n = 68..448` (`q=2`) / `64..256` (`q=3,4`),
same-sign. Independent of `eps` by construction — the two curves are parallel.

**This resolves the ambiguity I flagged earlier.** At `q = 2` the amplitude
ratio `3^{3/2}` had `3 = (q+1)/(q-1)` and `3 = q^2-1` indistinguishable. It is
the **first**: `(q^2-1)^{3/2}` would be `22.6` at `q = 3` against a measured
`3.43`. The amplitude ratio is then the *derived* quantity,

```
A_2design / A_anticoncentration  =  ((q+1)/(q-1))^{2(1 - q^-2)}
```
`= 3^{3/2} = 5.196` at `q=2`, `2^{16/9} = 3.427` at `q=3` (measured `3.4297`),
`(5/3)^{15/8} = 2.606` at `q=4` (measured `2.6062`).

**Say the depth gap, not the amplitude ratio.** The depth gap has the simpler
form and is the deliverable's currency; the amplitude ratio is its product with
`ln(1/lambda_1)` and inherits the `(1-q^-2)`. Quoting the amplitude ratio as
primary is what made `3^{3/2}` look like a coincidence at `q = 2`.

## 2026-08-30 — Iggy Implementer (star), a test I turned red and did not fix

Activating `('star','edge_averaged')` in `shared.registry.ACTIVE` — my own cell,
and the last of the seven declared ones to come online — turns
`tests/test_registry.py::test_declared_but_unimplemented_raises_its_own_error`
red. Nothing is broken: the test derives its fixture as "every inactive cell"
and asserts the list is non-empty, precisely so that the empty case is **loud
rather than silently vacuous**. Its own message says the two options:

> *"Delete it deliberately, or keep a cell inactive on purpose — do not leave
> it green on an empty list."*

**Neither is mine to take.** `tests/` is shared, deleting a shared test is not a
family decision, and keeping my own family inactive to keep a test green would
misrepresent the family. So this is the three-way block of `PATTERN.md` §0.8
rule 3, in the form where the right response is to report and stop. Reported to
`main`.

`200 passed, 4 skipped, 1 failed` — the failure is this and only this. Full
suite run at `2026-08-30` after the registry change.

Worth noting *why* this is a good failure: the test was written after an earlier
version of itself went red when `perfect_matching` was activated, and the author
deliberately chose to make the terminal case fail loudly rather than pass on an
empty list. It did exactly what it was built to do, on the first occasion it
could. That is the fourth guard on this family to be seen firing rather than
merely passing.

## 2026-08-30 — Iggy Implementer (star), provenance cleanup

`results/phase1.json` was committed in `c7906aa` carrying the **buggy
relative-support-mask** numbers for `n = 6..22` (correct there, since the mask
only bites above `n ~ 25`, but produced by code that is wrong above it and
therefore of a provenance nobody could distinguish later). It has been
regenerated with the fixed code and now holds `n = 6..60` with the **full** max
over all `2n` rows. `phase1_full.json`, an interim duplicate under the fixed
code, is deleted rather than left as a second copy with a different name.

`PATTERN.md` §0.8 rule 2 is the reason this is written down rather than just
done: the numbers in the file did not change for `n <= 22`, so nothing
downstream could have detected the difference — the thing that changed is the
label on them.

Layout now:

| file | `n` | max over rows |
|---|---|---|
| `results/phase1.json` | 6..60 | **all** `2n` rows |
| `results/phase1_large.json` | 68..224 | documented `h` subset, `h_set` in every row |
| `results/phase1_xl.json` | 256..448 | documented `h` subset |
| `reference/reference.json` | 6..12 | pinned values, all rows |

### `PATTERN.md` defects found on this family, collected

1. **Phase 0b's named corruption is inert here**, as it was on the path — and
   the path's substitution (`alternating_disjoint` on the same connectivity) is
   *unavailable* on a star, which has matching number 1 and no such grid cell.
   The general shape the document wants is "a different layer rule on the same
   connectivity, **or, where no such cell exists, the same edge set under a
   different gates-per-layer convention**".
2. **`g_out(1)` is the wrong primary number for the rank decision.** It decays
   for any family with a closing gap, so it cannot separate the star (rank 1
   legal) from the path (no legal rank). The document already names the right
   quantity, `(lambda_1-lambda_2)/(1-lambda_1)`, but only inside the path
   paragraph, while the three-case table, §2.4's "Done when" and §A G3's "the
   single number that decides rank one" are all on `g_out(1)`.
3. **§2.4 asks for a rank per family and per sector.** On a family whose
   automorphism group is not `S_n`, the rank is a property of the **label's
   stabiliser** as well: the star's full-block `lambda_2` is an `(n-2)`-fold
   standard-rep multiplet that leaf-symmetric labels cannot see.
4. **§1.2's "Done when: the three `eps` slopes agree" cannot be satisfied** on a
   family whose gap is `Theta(1/n)`, in either `dT/dn` or `dT/d ln n`, and both
   of its named diagnoses are wrong there. The generalisation that works is the
   same test: the curves must be parallel with spacing
   `ln 10 / ln(1/lambda_1)` per decade — reducing to §1.2's version exactly when
   `lambda_1` is `n`-independent.

Two further things the document is right about and this family confirms with
numbers rather than words: §0.6 item 1 (a transposed applier is `0.0` on a star
diagonal readout at `n = 6, 8` and `1.5e-1`–`3.5e-1` on the full kernel) and
§0.6 item 5 (the mixed all-ones row is `TVD = 0.0` exactly with `delta_b` and
`0.9999847` with the support measure at `n = 8`).
