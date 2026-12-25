> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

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

## 2026-08-30 — Iggy Implementer (star), F37 applied: the normalisation column above was the round-off of a division

Adam's F37 (`auditor_suggestions.md`, review C18; task C18-4). **Correcting the
teeth table two entries above, and conclusion 1 with it.** The finding is right
and the argument is arithmetic rather than empirical, so there was nothing to
re-measure before agreeing: `gate_reduced.py` normalised the corrupted reference
one line before asking whether it summed to one, and `abs((x/x.sum()).sum() - 1)`
is `O(eps_mach)` for every finite non-zero `x`. The `0.0` and `3.3e-16` in that
column are a division's round-off. **No tolerance repairs it.**

Three things changed in `gate_reduced.py`, and one of them is a physics
correction rather than a bookkeeping one.

**(i) The corruption was two corruptions.** It rebuilt the closed form without
multiplicities, which in the **mixed** sector also silently restored the
absorbing all-ones orbit that `orbit_haar` zeroes. So the mixed rows above were
"multiplicity dropped **and** the `PATTERN.md` 0.6 item 5 reference bug", and
the two were not separable in the number. Now built as `Pi/mult` — exactly
`m(C)` forgotten and nothing else — so the mixed `tvd_bad` moved.

**(ii) Two variants, because they are two corruptions.** Dropped-and-not-
renormalised (PM's C1) and dropped-and-renormalised (PM's C3). The old row was
C3, the strictly nastier one, wearing C1's label. Plus a `control_correct_reference`
row, which the table above did not have at these `n`.

**The corrected table.** `q = 2`, `depth = 4`, `h = 2`, `cb = 0`, from
`results/gate_reduced.json`:

| reference | sector | `reference_mass_defect` | detailed balance | `tvd_good` | `tvd_bad` |
|---|---|---|---|---|---|
| control | same | `2.2e-16` | `1.9e-17` | 0.60875 | 0.60875 |
| `m(C)` dropped, raw | same | **`6.7e-01`** | **`6.3e-2`** | 0.60875 | 0.62392 |
| `m(C)` dropped, renormalised | same | `5.6e-16` | **`6.3e-2`** | 0.60875 | 0.64477 |
| control | mixed | `1.1e-16` | `5.7e-17` | 0.60169 | 0.60169 |
| `m(C)` dropped, raw | mixed | **`7.1e-01`** | **`1.9e-1`** | 0.60169 | 0.55158 |
| `m(C)` dropped, renormalised | mixed | `0.0` | **`1.9e-1`** | 0.60169 | 0.57884 |

(`n = 6` reads `4.3e-1` / `4.9e-1` on the raw rows, same shape.)

**Conclusion 1 above is superseded.** It said normalisation never fires on the
multiplicity bug. The correct statement is: *normalisation fires at `6.7e-1`–
`7.1e-1` on a dropped multiplicity that has not been renormalised, and is
`O(eps_mach)` — arithmetically, not marginally — on one that has. Detailed
balance fires at `6.3e-2`–`1.9e-1` on both.* The old sentence's conclusion was
true of the case it named and was not evidenced by the number quoted for it.
Conclusion 2 (the sign of the error is not always an under-report) survives and
is now cleaner: at `n = 8` same-sign the renormalised drop reads `0.645` against
the true `0.609`, an **over**-report.

**(iii) The propagated-mass guard does not exist on this route, and that is a
result rather than a gap.** Adam asked for `abs(w.sum())` taken *before* the
reprojection, on the strength of PM's C3 reading `8.0e-1` there. Measured here
and then derived: `orbit_chain` is row-stochastic in the class-**mass**
coordinate, so `w -> w Q` conserves `w.sum()` exactly, and the reprojection
`w -= w.sum()*ref` multiplies it by `(1 - B)` with `B = ref.sum()`. Hence

```
    |w.sum()|  =  |1 - B|^k        pre-reprojection after k applications
```

**identically** — verified to `3.1e-16` over `n = 6, 8`, both sectors, all three
references, `depth = 4`. Measured instance, `n = 8` same-sign, raw drop:
`0.674, 0.454, 0.306, 0.206`, geometric in `0.674 = |1 - B|`. So the
pre-reprojection mass sum is a **rescaling of the reference's own defect**, not
an independent guard: exactly `0` when `B = 1`, and *decaying* rather than
accumulating when `B != 1`. PM's `8.0e-1` is a ratio-gauge number, whose
invariant is `<pi, u> = 0` rather than a mass sum, and it does not transfer.
Recorded as the blind spot rather than dropped — "this guard is structurally
inert in this gauge" is the half worth keeping.

**(iv) The teeth are now part of the gate**, not a printout beside it. Each
corruption is asserted against the guard that should see it **and** against the
guard that should be blind to it — the renormalised drop is asserted to leave
`reference_mass_defect` below `1e-12`, so that silence is pinned as a property
rather than re-read as a pass. Demonstrated able to fail: swapping the two
multiplicity labels takes the classifier from `18/18` to `10/18`, rejecting
exactly the eight multiplicity rows.

**Names.** `normalisation_bad` -> `reference_mass_defect` (object: the
reference; placement: as supplied), with
`propagated_mass_{pre,post}_reprojection_max` for the other object and the two
placements. Both distinctions decide the value, and the old name carried
neither.

**Not changed, and it is not mine:** the `3.3e-16` inherited into `PATTERN.md`
§0.6 item 3 and §2.8/§C. That figure came from this file; its replacement is the
table above. Reported upward rather than edited — `PATTERN.md` is the Planner's
(C18-2).

## 2026-08-30 — Iggy Implementer (star), all nine notions, both sectors

`notions_all.py`; `results/notions_all.json`, `results/notions_all_curves.json`,
`reference/notions_all.json`. **66 s**, well inside the cap. `phase1.py` ran the
same-sign sector only — four of the nine — so the five that need the mixed
sector were ungated and unrecorded. They are both now.

**Gate — PASS.** All nine, orbit route against the dense `2^n` route through
`shared.notions.notions_at_depth`, `n = 6, 8, 10`, `q = 2`, depths `1..6`, both
sectors. Worst relative discrepancy over the whole set: `1.7e-15`. `A1` is run
both ways so the weak notions are visibly unmoved by the declaration.

### The result that is not bookkeeping: `relative_strong` has no memory wall here

`PATTERN.md` §D says the mixed half of `relative_strong` is a max over `4^n`
label **pairs** with no dominant-pair theorem, so the only route is exhaustive
evaluation of the whole `2^n x 2^n` array, and the wall is **memory**.

On the star that array is `S_1 x S_{n-1}`-invariant, so the pair max collapses to
`2n` distinct rows times `2(h+1)(n-h)` orbits — `O(n^3)` numbers, not `4^n`. The
reduction is legal **for a ratio readout** because `pi` is constant on orbits
(`PATTERN.md` 1.3: kernel lumpability alone is not sufficient), so `R_b/pi_b` is
orbit-constant and the ratio of class masses equals the ratio of per-label
values with the multiplicities cancelling. **So this family computes
`relative_strong` exactly at `n = 40`, against §D's `n ~ 12`-ish memory wall, and
without any dominant-pair claim** — the max is taken over every orbit pair, not
assumed to sit anywhere.

Generalisation, stated so it is not over-read: this is not a solution to §D. It
works because the star has a large automorphism group. `graphs/path` and
`graphs/cycle` have `O(1)` and `O(n)` automorphisms and get nothing like it;
`graphs/complete` and `perfect_matching` have `S_n` and should get **more**.
The right statement is *the §D wall is a wall for families with small
automorphism groups*, and nobody has checked that against the `S_n` families.

### The nine, at `q = 2` — depth to reach `1e-2`

| n | anti | rel_weak | add_weak | rel_strong | add_strong |
|---|---|---|---|---|---|
| 6 | 41.70 | 49.67 | 42.78 | 80.77 | 52.55 |
| 12 | 97.20 | 113.36 | 88.35 | 278.85 | 126.69 |
| 24 | 214.88 | 260.04 | 194.84 | 1063.14 | 283.37 |
| 40 | 387.86 | 468.68 | 343.35 | 2905.79 | 502.05 |

`measurable_* = additive_*` at `k = 2`; `spectral_gap_strong = spectral_gap_weak`
by §A G2. The mixed sector attains **both** strong notions at every `n = 6..40`.

**The strong and weak relative errors have different exponents, and that is the
headline.** Fitted over `n = 20..40`:

```
relative_weak    T(1e-2) = 12.94 n - 49.97      r = 0.99995   (linear)
relative_strong  T(1e-2) =  1.800 n^2 + 25.9    r = 0.9999998 (quadratic)
additive_strong  T(1e-2) = 13.59 n - 42.3       r = 0.99997   (linear)
```

So on this family `relative_strong` is not `relative_weak` with a sector max
tacked on: it is a **different power of `n`**. Everything else on the list is
`Theta(n)`.

**Leading-order derivation of the `n^2`, with nothing fitted.** The mixed
sector's reference is the support measure, so the depth-0 deviation at the
worst row is `1/pi_min - 1` with `pi_min = (q^2-1)/(q^{2n}-1)`, i.e.
`~q^{2n}/(q^2-1)`; the gap is `1 - lambda_1 = (1 - q^-2)/n`. Hence

```
T(eps)  ~  n [ 2n ln q - ln(q^2 - 1) + ln(1/eps) ] / (1 - q^-2)
        =  1.848 n^2 + 4.68 n            at q = 2, eps = 1e-2      [D]
```

against the measured `1.800 n^2 + 25.9`. The **ratio measured/predicted rises
monotonically `0.854 -> 0.924` over `n = 6..40`** — converging towards 1 from
below, which is the sign a leading-order form should have here, and it is
recorded rather than fitted. `PATTERN.md` 2.6 says slope before amplitude and
2.8 says ablate before fitting; the residual is a *finite-`n` gap correction*
plus an *amplitude* and those have not been separated. **No constant fitted.**
This is the Phase 2 entry point for the strong notions and it is open.

### Two things I got wrong first, both of the "plausible wrong answer" kind

**(1) A common read depth manufactured a finding.** The first version read every
diagnostic at `relative_strong`'s `1e-2` crossing. At `n = 24` that is depth
`1063`, where the **additive** error has decayed to `~1e-100`; `_winning_sector`'s
`max(|m|, |s|, 1.0)` tolerance then calls the two sectors a `tie`, and the table
read *"the sectors tie from `n = 24`"*. Nothing was below a floor check, because
nothing was checked against a floor — the value was simply read at the wrong
depth. `PATTERN.md` rule 11 covers argmax **labels**; a strong notion's winner is
an argmax over **sectors** and inherits the rule verbatim. Fixed: every
diagnostic is now read at its own notion's crossing depth, and the value at that
depth is recorded beside it so the read is auditable. With that, the winner is
`mixed` for both strong notions at every `n`.

**(2) The depth budget was the weak notion's.** `phase1.py` uses `Tmax = 20n + 40`,
right for a notion starting at `O(1)`. `relative_*` starts at `~q^{2n}`, so its
crossing is `O(n^2)`, and `20n + 40` returned `None` for `relative_strong` from
`n = 14` — which reads as *"the notion does not converge"* rather than *"the scan
was too short"*. `PATTERN.md` rule 10 ("don't scan deep") is right and is about
the *asymptotic* regime; it does not say how far the pre-asymptotic regime
reaches, and on this family the two notions' answers differ by a factor of `n`.

### PATTERN.md defect: Phase 0's tolerance is on the wrong scale for a ratio notion

Phase 0 says *"use a small multiple of `shared.notions.row_functional_floor(n) =
2^n * eps_mach`"*, and justifies it with measured **entrywise kernel** residuals
(`3.0e-15` at `n = 4`, `1.9e-14` at `n = 6`). That is the right scale for a
kernel entry or a TVD — both `O(1)`. **It is the wrong scale for the
relative-error notions, whose size in the pre-asymptotic regime is `~1/pi_min ~
q^{2n}`.**

Measured, and it is a rejection of two correct routes rather than a near miss:

| n | T | `relative_strong` | abs diff | rel diff | prescribed abs tol | verdict |
|---|---|---|---|---|---|---|
| 8 | 5 | `1.217e4` | `3.64e-12` | `3.0e-16` | `3.64e-12` | exactly on the line |
| 10 | 1 | `3.185e5` | `5.82e-11` | `1.8e-16` | `1.46e-11` | **REJECTED** |
| 10 | 5 | `1.947e5` | `2.91e-11` | `1.1e-15` | `1.46e-11` | **REJECTED** |
| 10 | 6 | `1.840e5` | `2.91e-11` | `8.4e-16` | `1.46e-11` | **REJECTED** |

Under two ULP, on both routes, and the rule rejects it. **This is not the
accumulation Phase 0 already warns about** ("a fixed `1e-12` starts failing
around `n = 12` for reasons that are pure accumulation"): that mechanism makes
the absolute residual *grow*, and it is quoted as arriving at `n ~ 12`. This one
arrives at `n = 10` and is the absolute residual staying at a few ULP **of a
number that is itself exponentially large**. Scaling the tolerance with `2^n`
does not help, because the object grows like `q^{2n}`.

The fix here is a two-armed tolerance,
`d <= max(64 * 2^n * eps_mach, 64 * eps_mach * |value|)` — the absolute floor
where the notion is `O(1)` (every `l1` notion), the relative arm where it is not
(every ratio notion). Worst relative discrepancy over `n = 6, 8, 10`, both
sectors, depths `1..6`, all seven depth-dependent notions: **`1.7e-15`**, so the
relative arm carries ~8x headroom. `notions_all.py` records
`rejected_by_absolute_rule` on every row, so the defect stays visible in the data
and not only in prose. **Reported for `PATTERN.md`; not edited — that file is the
Planner's.**

### The diagonal collapse is numerically EXACT in the mixed sector here

`max over pairs / max over diagonal = 1.0` — **bit-exact, difference `0.0e+00`** —
at **every** depth `T = 1..1.6n^2+20n+60`, both sectors, `n = 6, 8, 12, 16, 20`,
`q = 2`.

**This is a measurement and not a licence, and the distinction is the whole
point.** `PATTERN.md` 0.2 says the collapse needs `A1'' + A6 + A7` and that "in
the mixed sector it genuinely fails" (5.7x on a non-PCG witness ensemble); §D
records that at even brickwork depth the collapse is numerically exact exactly
where it is *unlicensed*, and calls a small-`n` verification of it "actively
misleading". This family is a third instance of that shape. Nothing here is
computed **using** the collapse — `relative_weak` and `relative_strong` are both
full orbit-pair maxima and `A1''` is never invoked — so the equality is an
output, which is the only way it is safe to have.

**The mechanism, which makes it unsurprising rather than deep.** The pair max is
attained at `b`'s own orbit `(cb, h, 0)`, which is a **singleton** (multiplicity
`C(h,h) C(n-1-h,0) = 1`) and therefore carries the smallest reference mass of any
orbit in the row. The deviation ratio `|R_b/pi_b - 1|` is largest where `pi_b` is
smallest, and that is the diagonal. So on the star the collapse is a statement
about **orbit sizes**, not about `A1''`, and it would survive `A1''` failing.
That also predicts where it would break: a family whose worst label does not sit
in a singleton orbit.

`tie_count_pair` is `1` throughout, so this is not an argmax read off a tie.

## 2026-08-30 — Iggy Implementer (star), F39 lands on the F37 entry above

Adam took star's over-report (`0.645` against `0.609`, `n = 8` same-sign) and
measured both corruptions separately on `perfect_matching`. The direction is a
property of the **coordinate**, not of the family:

- **density** coordinates (per-representative values, every class term divided
  by `m(C)`): **under**-reports, 21/21 at `n = 4, 6, 8`, every `h`;
- **mass** coordinates (`m(C)` dropped from the reference and renormalised —
  **what `gate_reduced.py` builds and what the table above measured**):
  **over**-reports, 21/21.

So the star row is the mass-coordinate case and its over-report is the rule
there, not an anomaly of this family. Filed by him as F39 / `WC1`. Recorded
here in `gate_reduced.py::_carry`'s docstring with the coordinate named, since
the previous wording said "on this family" where the truth is "in this
coordinate" — a family attribution for a coordinate fact is exactly the kind of
claim that outlives its evidence.

The reason the `chi^2` bridge passes under both, per his measurement: it is
Cauchy–Schwarz between two quantities formed from the **same `(P, Pi)` pair**,
so it holds for every normalised `Pi > 0` and never uses `Pi` being correct.
That covers this family's row without needing a direction argument at all.

## 2026-08-30 — Iggy Implementer (star): the amplitude, measured. `A ~ c n`, and the star stays in the `O(log n)` class

New file `amplitude.py`, results in `results/amplitude.json`. This fills the one
`?` in `theory/all_families.tex`'s anticoncentration column and retires this
family's *"No amplitude claim is recorded"*.

**The question I was sent to answer**, stated as it was put to me: the star's
leader label `(0, n-1)` sits at the **smallest** per-label reference mass in the
row (`pi(b*)/pi_max = 3^-(n-1)`), and on `perfect_matching`'s `relative_strong`
an argmax in that position has amplitude `1/pi~`, exponential in `n`, which is
what makes that row `Theta(n)` gates per site. **If the star's amplitude were
`1/pi(b*)` the star would be a second `Theta(n)` cell.** It is not.

### The numbers

`A(b) = c_1(b) = u_1(b)^2`, the dominant eigenvector squared at the label, with
`u` in **density** (per-label function) coordinates and the eigenbasis
orthonormal in `L2(pi)` **of `b`'s own parity block** (`A7` — the two blocks have
different `lambda_1`, `0.93613` and `0.93460` at `n = 12`, and using the wrong
one is a silent error). Both labels read here sit in **singleton** classes
(`m = C(n-1,0) = C(n-1,n-1) = 1`), so for these two labels the per-label and
class-mass coordinates coincide numerically — a property of these two labels,
not a general permission.

```
A_anticoncentration(n)  =  0.4082 n + 0.56       [FITTED]  q=2, n=16..448
A_relative_weak(n)      =  2.1214 n - 4.37       [FITTED]  q=2, n=16..448
```

`A/n`, and its Richardson extrapolation in `1/n` (consecutive pairs):

| n | 16 | 32 | 64 | 128 | 256 | 384 | 448 |
|---|---|---|---|---|---|---|---|
| `A_anti/n` | 0.476602 | 0.430987 | 0.417922 | 0.412745 | 0.410420 | 0.409679 | 0.409471 |
| one Richardson step | | 0.403496 | 0.407323 | 0.408040 | 0.408199 | 0.408220 | 0.408220 |
| `A_lead/n` | 1.809270 | 1.974752 | 2.051178 | 2.086930 | 2.104285 | 2.109998 | 2.111624 |
| one Richardson step | | 2.129967 | 2.123164 | 2.121749 | 2.121424 | 2.121379 | 2.121379 |

At the other `q`, `n = 16..256`:

| q | `c_anti` | `c_leader` | `c_leader/c_anti` | `((q+1)/(q-1))^{2(1-q^-2)}` |
|---|---|---|---|---|
| 2 | 0.40822 | 2.12138 | 5.19651 | 5.196152 |
| 3 | 0.53295 | 1.82772 | 3.42946 | 3.428976 |
| 4 | 0.61706 | 1.60778 | 2.60614 | 2.605952 |

**The last two columns are the check that matters and it was not available
before.** The amplitude *ratio* was previously obtained only as
`(depth gap) x ln(1/lambda_1)` from crossing depths at `n = 68..448`
(`theory_working_notes.tex`, "Depth to reach, and the anticoncentration/2-design
gap"). Here it comes out of two eigenvector components
at one depth-free eigensolve, sharing no arithmetic with that route, and the two
agree to `7e-5`, `1.4e-4`, `6e-5` relative at `q = 2, 3, 4`. **Two independent
routes to `3^{3/2}`.**

### The scaling, which is the actual deliverable

```
ln A(n) / n :  0.127 (n=16)  0.0514 (64)  0.0182 (256)  0.0116 (448)   -> 0
```

`ln A = ln n + ln c + o(1)`, so `ln A = Theta(log n)` and **gates per site is**

```
T(eps)/n  =  1.333 [ ln(0.408 n) + ln(1/eps) ]        anticoncentration
          =  1.333 [ ln(2.121 n) + ln(1/eps) ]        relative_weak
```

both `O(log n)`. **The star is NOT a second `relative_strong`.**

### The discriminating form, since `ln A / n -> 0` alone is the weak statement

`ln A/n -> 0` rules out `A = e^{Theta(n)}` but the strong-sector agent's
discipline on `perfect_matching` is the right one: quote `A * pi(argmax)`,
because that is what separates `1/pi` from `n/pi` and from anything polynomial.
Measured, `q = 2`, same-sign, both coordinates equal here (singleton classes):

| n | 16 | 64 | 128 | 256 | 448 |
|---|---|---|---|---|---|
| `A_anti * pi(0)` | `1.53e-1` | `5.40e-7` | `1.08e-14` | `2.18e-30` | `3.91e-54` |
| `A_lead * pi(b*)` | `4.04e-8` | `2.32e-36` | `1.38e-74` | `2.41e-151` | `1.07e-266` |

Both go to **zero**, geometrically — `10^{-0.125 n}` and `10^{-0.60 n}`, which
are exactly `pi(0) ~ 2 (3/4)^n` and `pi(b*) ~ 2 (1/4)^n` times a linear factor.
So the amplitude is **not** `1/pi(argmax)` and not `n/pi(argmax)`: it is
`Theta(n)` outright, and `A * pi` inherits the whole of `pi`. On PM's
`relative_strong` the same quantity tends to `1`. **Same shaped question, opposite
answer, and the star's answer is the one that keeps it in the `O(log n)` class.**

### Why `A` is linear in `n` — mechanism, measured, not proved

Under `pi(a) ~ s^|a|` the `n` bits are i.i.d. Bernoulli(`p`), `p = s/(1+s)`, so
the **centred Hamming weight** `f(a) = |a| - np` normalised in `L2(pi)` has
`f(0)^2 = np/(1-p) = n s` and `f(b*)^2 -> n/s`. Those are `A_lin`, and they are
linear in `n` for the elementary reason that a centred weight is `O(sqrt n)` from
the mean at a typical label and `O(n)` at an extreme one, over a standard
deviation of `O(sqrt n)`.

Measured overlap `|<u_1, f>_pi|` and `A/A_lin`:

| q | overlap, n=64 | overlap, n=256 | `A_anti/A_lin`, n=64 | n=256 |
|---|---|---|---|---|
| 2 | 0.995261 | 0.998819 | 1.25377 | 1.23126 |
| 3 | 0.993815 | 0.998451 | 1.06891 | 1.06654 |
| 4 | 0.993127 | 0.998282 | 1.02428 | 1.02718 |
| 8 | 0.992407 | 0.998106 | 0.99277 | 1.00092 |
| 16 | 0.992220 | 0.998060 | 0.98701 | 0.99709 |

So `c(q) -> s = (q-1)/(q+1)` from above as `q -> infinity`, and the linear mode
is the exact leading term only there. At `q = 2` it is 23% off.

> **This table is `PATTERN.md` 0.3's amplitude warning, made quantitative on a
> label that is NOT in the tail.** `1 - overlap` falls like `0.3/n` — the
> eigenvector converges to `f` in `L2(pi)` — while `A/A_lin` converges to
> `1.231`, not to `1`. **A `1.2e-3` `L2` error and a `23%` amplitude error, at
> `pi_max`.** The document's statement of the hazard is about the *tail* label,
> where `sigma(b)` is exponentially small; this instance says the hazard does not
> need the tail. It is worth carrying because the tail version is easy to read as
> "so use a label with heavy `pi`", which does not help.

### The elbow — where `A lambda_1^T` is actually usable, and what it costs in band

Signed residual `r(T) = (eps_exact(T) - A lambda_1^T)/eps_exact(T)`, positive
everywhere (`PATTERN.md` 0.4: a rank-1 truncation of a non-negative spectral sum
cannot exceed the truth — `resid_min > 0` at every depth of every row run, worst
`1.1e-7`, so the free check passes rather than being skipped).

`T_handover(eta)` is **measured**: the largest depth at which `|r| > eta`, plus
one. Deliverable band `eps in [1e-3, 1e-1]`.

| n | label | `T_hand@1e-1` | `T_reach@1e-1` | `T_hand@1e-2` | `T_reach@1e-2` | `T_hand@1e-3` | `T_reach@1e-3` |
|---|---|---|---|---|---|---|---|
| 16 | `(0,0)` | 81 | 89.2 | 136 | 134.5 | 189 | 180.9 |
| 32 | `(0,0)` | 178 | 206.4 | 275 | 299.9 | 372 | 395.1 |
| 64 | `(0,0)` | 410 | 474.0 | 607 | 664.0 | 801 | 857.2 |
| 128 | `(0,0)` | 939 | 1070.3 | 1335 | 1453.0 | 1726 | 1842.3 |
| 256 | `(0,0)` | 2119 | 2382.2 | 2913 | 3150.6 | 3697 | 3932.1 |

**The whole deliverable band sits above the handover at every `n >= 32`.**
`n = 16` is the exception and it is a real one: at the tight end the target
`1e-2` is reached at `T = 134.5` against a handover of `136`, and `1e-3` at
`180.9` against `189` — **the `n = 16` in-band targets sit inside the elbow**, by
about 5%. Say `n >= 32` when quoting the form.

Signed residual at the two targets asked for, `q = 2`, label `(0,0)`:

| n | `r` at `T_reach(1e-2)` (in band) | `r` at `1.2 T_hand(1e-3)` (above handover) |
|---|---|---|
| 16 | `+1.063e-2` | `+1.91e-4` |
| 32 | `+5.466e-3` | `+1.65e-4` |
| 64 | `+5.061e-3` | `+1.48e-4` |
| 128 | `+4.988e-3` | `+1.30e-4` |
| 256 | `+4.966e-3` | `+1.14e-4` |

Positive means the rank-1 form **under**-reports, which is the certifying
direction. In band it under-reports by `0.50%`, flat in `n` from `n = 32`. In
layers that is

```
T_reach_exact - T_reach_rank1  =  +0.21, +0.23, +0.43, +0.85, +1.69 layers
                                  at n = 16, 32, 64, 128, 256   (eps = 1e-2)
```

which **grows linearly in `n` and is therefore constant in the deliverable's own
unit**: `+0.0066` gates per site at `1e-2`, `+0.064` at `1e-1`, `+0.0007` at
`1e-3`, flat to three digits over `n = 32..256`. Against `1.333 ln(A/eps) ~ 12.3`
gates per site at `n = 256`, that is `0.05%`. **The `A lambda^T` form is quotable
in band; the correction is a constant and it is negligible.**

### `PATTERN.md` defect #5 (star): 0.3's handover formula is not usable here

0.3 gives `s >~ ln(R_r/eta)/ln(lambda_1/lambda_{r+1})`. Measured against the
measured handover, `q = 2`, `eta = 1e-2`:

| n | label | formula | measured | ratio |
|---|---|---|---|---|
| 16 | `(0,0)` | 145 | 136 | 1.07 |
| 64 | `(0,0)` | 1606 | 607 | 2.6 |
| 256 | `(0,0)` | 24803 | 2913 | 8.5 |
| 256 | `(0,n-1)` | 119556 | 3467 | 34.5 |

The formula is right at `n = 16` and **diverges from the truth as `n` grows**,
by a factor that is itself growing. Mechanism: `R_1 = (1/pi(b) - 1 - c_1)/c_1` is
`2.6e53` at `n = 448` — it is dominated by modes with **tiny** eigenvalues, which
are gone after `O(1)` layers, and the formula charges the entire tail at
`lambda_2`'s decay rate. So it is an upper bound whose looseness is exponential
in `n` on any family whose `R_1` is exponential, which is any family whose worst
label sits in the tail of `pi` — i.e. most of this grid.

**Not proposing a replacement formula**; proposing that the handover be
**measured** (it costs one propagation you have already run) and that 0.3 say the
formula is an upper bound that degrades, rather than the thing to quote. As
written, 0.3 asks for the handover depth "in a deliverable", and on this family
following it would have reported `24803` where the truth is `2913`, and would
have declared the deliverable band unreachable when the band is comfortably
inside it.

### What gates this

`amplitude.py` runs in `3.7 s` (once measured at `37 s` under machine load; both
far inside the cap). Six guards, each asserting a **known value of the object**
rather than a property of the numbers:

- **G1** `sum_C m(C) == 2^n`, exact.
- **G2** the two home masses against closed forms
  `1/pi_par(a) = Z_par/s^{c+w}` with `Z_even/odd = ((1+s)^n +- (1-s)^n)/2` —
  `6.8e-16` relative. This is the guard that hits `A7`.
- **G3** detailed balance, row-stochasticity and normalisation on the restricted
  block: `2.2e-17`, `2.2e-16`, `1.1e-16`.
- **G4** route E (eigensolve) against route P (propagation, no eigenvector
  anywhere): `2e-6` to `5e-5`, limited by route P's own plateau drift, over
  `n = 16..448`, both labels.
- **G5** the sign rule at every depth.
- **G6** both diagonal curves against the **dense `2^n` route** at `n = 6, 8`,
  depths `1..6`: worst `1.7e-15` over 24 points. Independent construction — no
  lumping, no closed-form reference, no parity restriction.

**The teeth.** `stage_teeth` plants `A7` itself: the whole sector's stationary
measure used as the reference in place of the parity block's. G2 goes
`6.8e-16 -> 1.0` and the reported amplitude moves by exactly `2.0000` at both
labels — the factor the correctness auditor's C1 class 3 predicts at `q = 2`. The
propagation oracles are all blind to it, which is the point.

**And one independent tie-in I did not plan.** `stage_reach` reproduces
`phase1.py`'s crossing depths exactly — `1453.01` and `1727.54` at `n = 128`,
`eps = 1e-2` — from the parity-restricted lumped chain, where `phase1.py` uses
the `Stab(b)` orbit chain. Different reduction, different gauge bookkeeping, same
six digits on both labels.

### What I could not check

- **`q = 3, 4` reach only `n = 256`**, and the leader label at those `q` is still
  *assumed*, not measured (unchanged from section 3.4 — `amplitude.py` reads the
  amplitude at `(0, n-1)`, it does not re-establish that `(0, n-1)` is the
  argmax at `q != 2`). The amplitude *argmax* it does compute over both parity
  blocks agrees, `(0, n-1)` with label tie count `1`, at `q = 2, 3, 4` and every
  `n` run — but that is the **amplitude** claim, not the **curve** claim, and
  `PATTERN.md` 0.5 says a range for one does not transfer to the other.
- **No `n > 448`.** Route E's block carries a minimum class mass `~10^{-0.6n}`,
  so the float64 dynamic-range wall at `n ~ 512` is the same wall this family
  already records, and `amplitude.py` refuses above it rather than returning a
  number. A log-space route would go further; nothing here needs it.
- **No closed form for `c(q)`.** `c(2) = 0.40822` and `1/sqrt 6 = 0.4082483`
  agree to `7e-5`, and the paired guess `c_lead = 3/sqrt 2 = 2.1213203` against a
  measured `2.12138` is equally close and **exactly consistent** with them, since
  their ratio is `3^{3/2}` identically. It is still not promoted: at `q = 3, 4`
  the same construction gives `1/c^2 = 3.5208, 2.6274`, which fit no companion
  form I tried, and `theory_working_notes.tex`'s depth-to-reach subsection
  already had to spend a second `q`
  to kill a base-3 ambiguity on this exact family. **A two-constant coincidence
  at one `q` is the shape of thing this family has been wrong about before.**

## 2026-08-30 — Iggy Implementer (star): the dominant EIGENVECTOR, `PATTERN.md` 2.5b. It is a Krawtchouk mode times a tilt, and the amplitude falls out

New file `eigenvector.py`, results in `results/eigenvector.json`, figure
`figures/star_tilt.png`. Runs in **13.2 s**. Promoted into the explicit-forms
section now in `theory_working_notes.tex` ("The ingredients, as explicit forms").

**The form.** `y = |a|/n`, `ybar = (q-1)/(2q)`, `S(y) = y p + (1-y) r` with
`(p,r) = shared.kernels.gate_weights(q)`, `c_b` the hub bit:

```
u_1(a) = sqrt(n) [ G(y) + c_b H(y)/(n-1) ] (1 + O(1/n))

G(y) = (y - ybar)/sqrt(ybar(1-ybar))  x  [1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}
H(y) = -2 S(y) G'(y) / (1/2 + S(y))
```

Derived from the `2n` lumped chain, not fitted. **One approximation** (`G` smooth
on scale `1/n`), **no free constant**: the normalisation is fixed by
`int G^2 dpi = 1` and the exponent by requiring `G` smooth at the node.

### How it was found, which is the part that transfers

The hub is a **fast** coordinate (every gate touches it) and the leaf weight is
**slow** (moves by `<=1` out of a range `n`). Write `u(0,k) = F(y)`,
`u(1,k) = F + H/m`, insert into `Qu = lam u` with `lam = 1 - theta/n`, expand to
`O(1/n)`. Two rows, two unknowns `(H, F')`. Their **sum** kills `F` and gives `H`
— that is the adiabatic elimination — and substituting back leaves a first-order
ODE

```
F'/F = theta N(y)/D(y),   N = 1/2 + S,   D = y^2 p - (1-y)^2 r
```

`D` factorises as `[2qy-q+1][2y+q-1]/(2(q^2+1))` and vanishes at `y = ybar`,
which is the equilibrium point where `F` must vanish. Partial fractions give
`ln F = ln[2qy-q+1] - (1/q^2) ln[2y+q-1]`.

**The eigenvalue is not an input, it is quantised out.** For `F` to be smooth at
`ybar` the exponent `theta N(ybar)/D'(ybar)` must be a positive integer, and
`N(ybar) = q^2/(q^2+1)`, `D'(ybar) = (q^2-1)/(q^2+1)`, so
`theta_j = j(q^2-1)/q^2 = j(1-q^-2)`. **That derives §3.1's gap constant and
§3.2's ladder, both of which were `[F]`.**

### The three constraints, in the order asked for

**1. The eigenvalue equation at every component.** Local rate
`[(Qu)-u]/u` against the exact `lambda_1`, every state away from the node:

| | n=32 | 64 | 128 | 256 |
|---|---|---|---|---|
| two-component form, q=2 | 3.2e-1 | 2.0e-1 | 1.0e-1 | 5.2e-2 |
| `n x` that | 10.3 | 12.6 | 13.1 | 13.4 |
| **hub-free** form, q=2 | **5.57** | **5.76** | **6.53** | **7.00** |

So the two-component form passes at `O(1/n)` and **the hub-free one fails by a
factor of ~7, flat in `n`** — at `q=2,3,4,5` alike.

> **This is the finding I would carry to the other six cells.** The hub term is
> `O(1/n)` in the eigenvector and `O(1)` in the *equation*, because the rate
> itself is `O(1/n)`. So a form that omits a fast coordinate's back-reaction
> **fails the componentwise eigenvalue test while still being the correct
> pointwise amplitude form** — the two tests are not testing the same thing, and
> the coordinator's ordering (equation first) would have rejected a correct
> amplitude form if I had stopped at the scalar profile. Run the equation test
> at the order the eigenvalue lives at, and if it fails by an `O(1)` factor that
> does not move with `n`, suspect a missing fast coordinate before suspecting
> the profile.

**2. The ratio.** `u_1(0,n-1)/u_1(0,0) -> -s^{-(1-q^-2)}`, i.e. `-3^{3/4}` at
`q=2`. Measured at `n=448`: `-2.270893` vs `-2.279507` (`3.8e-3`); `1.3e-3` at
`q=3`, `6.8e-4` at `q=4`. Note the two labels are in **different parity blocks**,
so this is an A7 statement as much as a ratio statement.

**3. Pointwise residual `|u_exact/u_form - 1|`.** Never an L2 distance.

| q | label | n=16 | 32 | 64 | 128 | 256 | 448 |
|---|---|---|---|---|---|---|---|
| 2 | `(0,0)` | 8.1e-2 | 2.8e-2 | 1.2e-2 | 5.5e-3 | 2.7e-3 | 1.5e-3 |
| 2 | `(0,n-1)` | 3.2e-3 | 1.5e-3 | 1.6e-3 | 9.9e-4 | 5.4e-4 | 3.2e-4 |
| 2 | max over ALL states | 1.9e-1 | 1.1e-1 | 4.6e-2 | 2.4e-2 | 1.2e-2 | 6.9e-3 |
| 3 | `(0,0)` / `(0,n-1)` | | | | | | 1.3e-4 / 2.1e-3 |
| 4 | `(0,0)` / `(0,n-1)` | | | | | | 3.1e-4 / 2.5e-3 |
| 5 | `(0,0)` / `(0,n-1)` | | | | | | 5.3e-4 / 2.8e-3 |

All `1/n`, **uniformly down to the extremal label** — the asymptotic does not
degrade at `y = 0` or `y = 1`, and it does not need to, because the chain's
transition rates already vanish at the boundary (`w/m` and `(m-w)/m`), so there
is no boundary layer to match.

### What falls out with nothing fitted

```
A(a)/n -> G(|a|/n)^2
c_anti(q)   = s ((q+1)/q)^{2/q^2}      = 1/sqrt6 (q=2), 0.5330085, 0.6169714
c_leader(q) = (1/s) ((q-1)/q)^{2/q^2}  = 3/sqrt2 (q=2), 1.8276735, 1.6077977
ratio       = s^{-2(1-q^-2)}
```

against measured `0.409471 / 0.533151 / 0.616588` and
`2.111624 / 1.823341 / 1.604623` at `n = 448`, `q = 2,3,4` — agreeing to `1/n`.

**So `1/sqrt6` was right, and it was right by luck.** The point is not that the
decimal is confirmed; it is that it is now a *consequence* of an object with
`q`-dependence in it, checked at four `q` and at every label rather than at one
label at one `q`. Percy's correction lands: `3/sqrt2` was never independent
corroboration, because `c_lead/c_anti = 3^{3/2}` identically and `3^{3/2}` is the
`q=2` reading of `s^{-2(1-q^-2)}`. One coincidence seen twice.

**And the tilt exponent is exactly where a `q=2` collision was waiting.**
`1/q^2 = 1/4` at `q=2` and the plausible alternative `1-q^-2 = 3/4` is a
different number there — but both are "an exponent built from `q^2`", and only
varying `q` distinguishes the *pair* `(1/q^2, 2/q^2)` from `(theta, 2 theta)`.
Tooth (c) in `eigenvector.py` plants the wrong one: it is off by `8.5%`, `10.9%`
and `9.6%` in `c_anti` at `q = 2,3,4`. Recorded because this family has now hit
the same shape three times (§3.4's base-3, the `1/sqrt6`, this).

### The leader label, derived rather than measured

Expanding the two candidates one step apart in `|a|`:

```
A(0,n-1) - A(1,n-1) -> (4/q) ((q-1)/q)^{2/q^2}  =  sqrt2 (q=2), 1.2184, 0.9647
```

measured `1.412203 / 1.220931 / 0.967532` at `n = 448` (`1.4e-3`, `2.0e-3`,
`3.0e-3`). Positive, so **the argmax is `(0,n-1)` and not the heavier all-ones
label `(1,n-1)`**, and the dominant-label subsection's (`sec:leader`)
`[V]`-by-measurement claim now has a
mechanism. **The hub-free form gets the sign wrong** (`-4.94`): the margin is
`2 G(1) G'(1) q/(q^2+q+1)` and `q/(q^2+q+1)` is exactly the excess of `H`'s
coefficient over `1`. This is the sharpest test in the file — a difference of two
nearly equal measured numbers, which is precisely what an `O(1/n)` term has to
get right to predict at all.

### The even-odd effect: what the paper says, and what we have

The user flagged a subtle even-odd effect discussed in the Belkin paper, and
warned not to assume ours is the same one. **What upstream records**
(`_agents/archivist/graph-families-upstream-2026-08-30.md`): *"Leader is the
heaviest even-parity label, which one set by n's parity, driven by
`lam_1(even) > lam_1(odd)` at n=6..11 with the gap closing like `1/n^2`."*

Three separate statements there, and they do not all survive:

- **`lam_1(even) > lam_1(odd)`: confirmed**, `n = 4..48` (already in
  `theory_working_notes.tex`).
- **"closing like `1/n^2`": refuted**, already, and now with a closed form for the
  replacement. `pi` makes the `n` label bits i.i.d. Bernoulli(`ybar`); a parity
  block is that product measure **conditioned on the parity of `|a|`**, and
  conditioning a product measure on a parity perturbs it by
  `(1-2 ybar)^n = q^{-n}`. So the two blocks are the same chain to `O(q^-n)` —
  which is *why one `G` serves both* — and the splitting must decay like `q^-n`.
  Measured ratio per two units of `n`, at `n = 24`: `0.2590 / 0.1129 / 0.0639`
  against `q^-2 = 0.25 / 0.1111 / 0.0625`, converging from above, `q = 2,3,4`.
  **`theory_working_notes.tex`'s "geometric with ratio ~0.53" is `q^{-1}` at `q=2`**, and the
  new content is the `q`-dependence, which one `q` could not have shown.
- **"the heaviest even-parity label" as the leader rule: this is where ours and
  the paper's differ, and I would not merge them.** Upstream's rule selects by
  *parity of `n`*; ours selects `(0,n-1)` at every `n >= 12` by an amplitude
  margin that is a positive **constant**. Both are consistent with `n = 6..11`
  because at those `n` the margin `sqrt2` is not yet large against the `O(1/n)`
  corrections — `A ~ 0.4 n` is `2.4` at `n = 6`, so a margin of `1.41` is a
  *large* relative perturbation there and the ordering can and does flip. **So
  our alternation at `n = 6..11` is a small-`n` artefact of two competitors whose
  amplitudes differ at `O(1)` against amplitudes of size `O(n)`, and the paper's
  parity rule is a description of that regime.** It is not a distinct effect and
  it is not asymptotic. The `q^-n` block splitting is a *third* thing again and
  is not what sets the leader.

### The whole top of the spectrum, free

`stage_ladder`: `n(1-lam_j) -> j(1-q^-2)` and `u_j -> He_j(sqrt(n) G(y))/sqrt(j!)`,
`He` the probabilists' Hermite polynomial. Verified `j = 1,2,3`, `q = 2,3,4,5`,
`n = 128..448`: `0.75097, 1.50052, 2.24861` at `q=2, n=448`, and pointwise
`1.2e-2 / 1.5e-2 / 1.6e-2` against the Hermite forms, `~1/n`.

So `G` is the **Koenigs/Schröder linearizer** `PATTERN.md` §0.5 names: every mode
at the top is a polynomial in the same coordinate `sqrt(n) G(y)`, and `j=1` is
the one the amplitude reads. The eigensolver is retired for this block.

### Guards, and the teeth

- **gate**: `reduced.assert_lumped` at `n = 6, 8` — the dense `2^n` route, which
  shares no lumping, no closed-form reference and no parity restriction.
  `2.2e-16`.
- **tooth (a), A7**: normalise `u_1` against the whole sector's stationary
  measure instead of the parity block's own. `A` moves by `2.0000` and the
  pointwise residual goes `9.9e-4 -> 0.414`. Caught.
- **tooth (b), tilt dropped** (i.e. the plain degree-1 Krawtchouk mode, which is
  the natural guess and is `L2`-accurate to `1.2e-3`): pointwise error `0.183`
  at `n=64`, `0.183` at `n=128`, `0.183` at `n=256` — **does not decay**. Caught,
  and it is the tooth that distinguishes this form from the obvious one.
- **tooth (c), wrong tilt exponent**: above.

### What I could not do

- **No `1/n` correction.** Everything here is leading order; the residual is
  `O(1/n)` everywhere and the coefficient is not derived. `A(n) = cn + O(1)` with
  `c` closed form and the `O(1)` still `[F]` (`+0.56`, `-4.37`), and §3.1's
  `d(q)` is the same missing order.
- **Trivial isotypic only.** The `(n-2)`-fold standard-representation multiplet
  is invisible to the `2n` chain; nothing here touches the rank for labels that
  are not leaf-symmetric.
- **Same-sign only.** The mixed sector's eigen*values* transfer (they are the
  union of the two same-sign blocks) but the eigenvectors do not, and
  `relative_strong`'s `1.800 n^2` vs the derived `1.848 n^2` is untouched.
- **Not proved.** The smoothness ansatz is an ansatz. What is established is that
  one form with no free constant reproduces the eigenvalue equation
  componentwise, the eigenvalue ladder, both amplitudes, their ratio, the leader
  margin and its sign, at `q = 2,3,4,5` over `n = 16..448`.

### `PATTERN.md` note (not a defect — a suggestion for 2.5b)

2.5b's constraint order (equation, ratio, pointwise) is right, but on this family
the *first* constraint is the one that needs a caveat: a form can fail it by an
`O(1)` factor and still be the correct amplitude form, if the family has a fast
coordinate whose back-reaction is `O(1/n)`. The star's hub is one; a family with
a hub, a boundary, or any site of degree `Theta(n)` will have the same structure.
Worth one sentence in the step: **"if the componentwise rate is off by a constant
factor that does not move with `n`, look for a fast coordinate before you doubt
the profile."**

## 2026-08-30 — Iggy Implementer (star): F40/F41 land mid-task, and the eigenvector form predicts the auditor's crossover

Adam filed F40 and F41 while I was working 2.5b, both on the dominant-label
subsection (`sec:leader`) — the
paragraph I had just edited. Applied the parts that are corrections of fact;
recorded here what is not applied and why.

**They do not conflict with the derived leader margin, and it took a minute to
see why.** My `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} > 0` is the
**amplitude** claim, depth-independent. F40/F41 are about the **curve** claim.
`PATTERN.md` §0.5 says a range for one does not transfer to the other; on this
family the two **select different labels at large depth**, which is a stronger
statement than the document's and is worth having as an instance.

**And the two objects I derived today predict the crossover the auditor
measured**, which is the check that made me confident both are right:

```
T_cross = ln[A(0,n-1)/A(1,n-1)] / ln[lam_even/lam_odd]
predicted   87.8   139.7   245.8   533.9      n = 10, 12, 14, 16
measured     83     138     246     534       (F40, dense 2^n)
```

Both inputs closed form: numerator `-> (4/q)((q-1)/q)^{2/q^2}/A = Theta(1/n)`,
denominator `= Theta(q^-n)` (today's parity-splitting result). So
`T_cross = Theta(q^n/n)` — inside the band at `n = 10, 12`, out of it by `n = 14`,
never back. That is F41(b)'s "roughly `1.9^n`" with the base identified as `q`.

**Applied to the dominant-label subsection** (rewritten as §\ref{sec:leader}):
- F41(a): the alternating coordinate at `n=6..11` is `c_b`, not the parity; `|b|`
  is constantly even there and the *parity* alternation **starts** at `n=12`.
  The old sentence said the reverse.
- F41(c): `belkin_2designs.tex:587` states the **odd** rule; "which is upstream's
  rule" is deleted from the even-parity band, and the rule's actual range is
  recorded (even `n >= 12` only, false at `n = 5..11` and at odd `n >= 13`).
- F41(b) + F40: the crossover is stated with its mechanism, its closed form, and
  the predicted-vs-measured table above; the curve claim now carries
  "**at `eps = 1e-2`**" rather than a two-decade band it was not measured over.

**Not applied, and left OPEN for whoever takes it:** F40's suggested fix 1
(`phase1.py:244-251` recording the runner-up label and its ratio at all three
`eps` targets) and fix 3 (`T_cross(n)` as a recorded quantity). Both are right
and both are instrumentation changes to a different file than the one this task
was scoped to. Note that fix 3 is now **cheaper than the auditor costed it**: it
does not need a scan, because `T_cross` is the closed-form ratio above, needing
two amplitudes and two eigenvalues from one `2n` eigensolve per parity.

**One thing worth flagging about F40's tie-count point, because it generalises.**
`tie_count_pair` reads 1 while the runner-up is at `0.99937` of the leader.
`TIE_TOL = 1e-12` is answering "are these bitwise equal", and the question the
argmax needs answered is "is this argmax robust". That is the same shape as this
file's own remark that the even/odd `lambda_1` margin is `1e-14` by `n=48` and
the tie count is still 1. **A tie count at a fixed absolute tolerance is not a
robustness statement about an argmax**, and on this family there are now two
independent places where it reads 1 next to a near-degeneracy. The number that
would say the useful thing is the runner-up ratio, which is F40's fix 1.

**And the paper asked for exactly this.** `belkin_2designs.tex:587`, last
sentence of the paragraph: *"It may be possible to understand these results more
clearly by determining the dominant eigenvectors of the star graph."* Recorded
because it says the step the user inserted today was the source's own open
question, not an invention of the playbook.

---

## 2026-08-30 (evening) — `additive_weak` / `measurable_weak`, from the eigenvector

`PATTERN.md` 2.5b's payoff claim, cashed a second time on this family: the
2.5b eigenvector gives the amplitude at any label, so the additive readout's
amplitude follows from it rather than being fitted off the depth curve.

**The derivation, in one paragraph.** `PATTERN.md` §C's rank-`r` `l1` estimate is
`eps_a(T) = 2 lam_1^T max_b ||(sum_{i<=r} u_i(b) u_i)^+||_{L1(pi)}`, which at
`r = 1` is `2 lam_1^T |u_1(b)| E_pi[(u_1)^+]`. Both factors are values of the
closed-form eigenvector: `|u_1(b*)| -> sqrt(c_lead n)` is the *same* constant
`relative_weak` uses at the *same* label, and `E_pi[(u_1)^+] -> 1/sqrt(2 pi)`
because `|a| ~ Binomial(n, ybar)` under the same-sign `pi` and
`u_1 = sqrt(n) G(|a|/n)` with `G(ybar) = 0`, `G'(ybar) = 1/sqrt(ybar(1-ybar))`,
`Psi(ybar) = 1` — so `u_1 -> N(0,1)` and `E[Z^+] = 1/sqrt(2 pi)`. Hence
`eps_a -> sqrt(2 c_lead n/pi) lam_1^T`. Nothing fitted, `q`-dependence carried
structurally, checked at `q = 2,3,4,5`.

**The `erf` closure is a second route to the same constant and I used it as a
check, not as an input.** `PATTERN.md` §C's closure gives
`sqrt(2A/pi) lam^T` with `A = u_1(b)^2`; the rank-1 `l1` truncation gives
`2|u_1(b)| E_pi[(u_1)^+] lam^T`. The two agree **iff** `E_pi[(u_1)^+] =
1/sqrt(2 pi)`, i.e. iff `u_1` is asymptotically standard normal under `pi` —
which is exactly the concentration hypothesis the closure rests on. So §2.8's
"third approximation" is here a *measurement*: `0.399568/0.398394/0.399261/
0.398862` at `n = 448`, `q = 2,3,4,5`, against `0.3989423`.

**What the ablation says, and it is the reason not to fit anything.** Layers
moved in `T_a(1e-2)`, `q = 2`, one approximation at a time:

| n | exact | +rank 1 | +Gaussian | +amplitude | +eigenvalue |
|---|---|---|---|---|---|
| 32 | 268.4 | -0.01 | -0.92 | +1.48 | +7.90 |
| 256 | 2559.5 | +0.01 | -0.94 | +1.37 | +9.57 |

Rank 1 costs nothing (`<= 0.11` layers at every `q` and `n` at `eps <= 1e-2`).
The Gaussian and amplitude terms are **flat in `n`** — they are the `O(1/n)`
corrections to two quantities times a depth `~ n` — and they partly cancel, so
a single fitted constant would have absorbed both *and* looked good. Only the
eigenvalue term grows, like `ln n`, and it is the known `O(n^-2)` shift `d(q)`.
That is why the residual is not a calibration.

**Two things I nearly got wrong.**

1. *The additive argmax is not the relative argmax and I checked rather than
   assumed.* It is `h = n-1` at every `(q, n, eps)` with `n >= 8`; the hub bit
   oscillates, and it oscillates because the two candidates sit in different
   parity blocks. The additive crossover is at `T_cross/2` — the `l1` readout at
   depth `T` reads the family at `2T` — and the recorded `n = 10` argmax does
   flip from `(0,9)` to `(1,9)` between `eps = 1e-2` and `1e-3`, at a predicted
   `43.9`. The hub bit does not matter for the form: the two differ by
   `<0.5` layers at every `n`, in closed form.
2. *A plausible wrong number, caught by a residual gate.* Computing `C` for
   `PATTERN.md` §C 2.3b needs the deep modes of the `2n` chain. Above `n ~ 32`
   the stochastic-gauge dense solve returns noise there — eigen-residual
   `5e-4` at `n = 40`, `1.6e12` at `n = 64` — and at `n = 64` the *recomputed*
   `A` came back `21.08` against a true `4.62`. Nothing raised. `C/A` is now
   reported for `n <= 32` and refused above it. The symmetrised `eigh` gauge is
   no better: `sym_res = 1.1e-16` and the eigenvectors are still garbage,
   because the conditioning is `sqrt(pi_max/pi_min) = 3^(n/2)` and not the
   symmetry (`PATTERN.md` 0.6 item 4 — this is that item's measured crossover
   for this family, `n ~ 32`, on the *tail-reading* route; the propagation
   route's dynamic-range wall at `n ~ 512` is a different resource and a
   different number).

**`C/A` where it is computable is enormous and the bound is loose**:
`2.56e3 / 2.80e5 / 3.99e7` at `n = 16, 24, 32`. Taken literally it would demand
`T >~ ln(C/A)/g_out`, far past `T_a`, while the measured rank-1 cost is `0.01`
layers. `C` sums absolute values over modes whose eigenvalues sit far below
`lambda_2`, so it charges the whole tail at `lambda_2`'s rate. Recorded as a
family-side datum on that open item, not as a resolution of it.

**F40 fixed in the instrument.** `phase1.py` now records, at each of the three
`eps` and for both readouts, the argmax, the runner-up label, the runner-up's
ratio to the leader, and the depth it was read at. Regenerated
`results/phase1.json` (`n = 6..60`, `26 s`); every previously recorded value is
bit-identical, and the `n = 12` crossover is now visible in the file.
`phase1_large.json` / `phase1_xl.json` were not regenerated — `T_cross ~ 2^68`
there.

**`PATTERN.md` defects found this session: none.** §2.5b and §C between them
carried every fact I needed — the `l1` rank-`r` formula, the `2T` doubling, the
`eps_a = 2 max TVD` normalisation, the warning that the additive argmax is a
different claim, and the `C/A` step's own pending note. I did not open
`theory/`. The one place §C could be sharper is that its `erf` closure and its
rank-1 `l1` formula are given in different subsections without saying they are
the same statement under the CLT — writing that down is what turned a closure
(a third approximation, §2.8) into a check.

**What would settle more.** The depth form is `q = 2` only above `n = 24`,
because `phase1*.json` is `q = 2` only; `q = 3,4,5` are verified on the
*amplitude* to `n = 448` but on the *depth* only through the ablation at
`n <= 256`. A `q = 3` and `q = 4` run of `phase1.py` over `n = 6..60` (about
`30 s` each on the orbit route) would give the depth form a second and third `q`
over the full-max range and close that asymmetry.

---

## 2026-09-01 — `additive_strong` / `measurable_strong`, closed. And the new `PATTERN.md`, bullet by bullet

Task: the last two open cells on this family, working from the `PATTERN.md`
rewritten today (985 words, 25 bullets), and reporting where it is too thin.
`additive_strong.py`, `results/additive_strong.json`, `16.3 s`.

### The result

Mixed sector, at `b* = (hub bit 1, leaf weight n-2)` — one leaf-flip from the
absorbing all-ones label:

```
eps_a^strong(T) = alpha(n,q) * (T - T_0(n,q)) * lam_1^T
alpha(n,q)      = sqrt(2(q^2-1)/(pi n)) * n^{1/q^2} * h(q)
T_0(n,q)        = c(q) n ln n
1 - lam_1       = (1-q^-2)/n + O(n^-2)      [the same rate as every other row]
T(eps)          = [ln(1/eps) + ln(alpha (T-T_0))] / ln(1/lam_1)   (self-consistent)
                ~ (n/(1-q^-2)) [ (1/2 + q^-2) ln n + ln(1/eps) + O(ln ln n) ]
```

so **`Theta(n ln n)` layers, and one layer is one gate here**, with leading
coefficient `(1/2+q^-2)/(1-q^-2) = 1` at `q=2`. Predicted/measured on the
recorded exact curves: `1.0115, 1.0025, 1.0002, 0.9991` at `n = 16, 24, 32, 40`,
`q=2`, `eps=1e-2`, using the measured `lam_1`; `0.968..0.986` with the
closed-form rate as well.

**The amplitude is affine in the depth, and that is the whole content.** The
prefactor grows like `T` because the mixed sector's top two eigenvalues are the
same-sign sector's even- and odd-parity `lam_1`, `Theta(q^-n)` apart, and the
`l1` readout sees `c_1 lam_1^T u_1 + c_2 lam_2^T u_2` with `c_1 = c_2(1+O(q^-n))`
and `u_1 = -u_2` off the trap. The two terms cancel to
`c_1 delta T lam_1^T u_1`, `delta = 1-lam_2/lam_1`. `c_1 = Theta(q^n/sqrt n)` is
exponentially large for the *same* reason `delta` is exponentially small — `b*`
sits in the near-all-ones trap, `pi_{b*} = (q^2-1)/(q^{2n}-1)` — and the two
exponentials cancel. **This is `graphs/complete`'s structure arriving in a
second family, and the route transferred while no constant did.**

### Verified ranges, and what is fitted

| object | status | verified on |
|---|---|---|
| argmax `= (1,n-2)`, additive readout | **[V]** | `q=2,3,4`, `n=6..40`, all three `eps`, **no exceptions**; runner-up ratio `0.34..0.51`, so not a near-tie |
| strong sector `= mixed` | **[V]** | `q=2`, `n=6..40` (recorded) |
| rate `1-lam_1 = (1-q^-2)/(n-1)` | **[D]** | re-derived for the mixed sector here, independently of the same-sign result |
| shape `(alpha T + beta) lam_1^T` | **[D]** + **[V]** | affine fit residual `<= 2e-4` over `T in [90n,140n]`, `q=2..7`, `n=48..256` |
| exponent `alpha ~ n^{1/q^2 - 1/2}` | **[V]** | free-exponent fit `0.238/0.387/0.434/0.470/0.454` vs `1/2-q^-2 = 0.250/0.389/0.4375/0.460/0.480` at `q=2,3,4,5,7` |
| `h(q) -> 1` | **[V]** | `0.772, 0.928, 0.965, 0.988, 0.995` at `q=2,3,4,5,7` |
| `h(q)` at finite `q` | **[F]** | one constant per `q` |
| `c(q)` | **[F]**, `q=2,3` only | window-unstable above `q=3` — see below |

**Two fitted constants per `q`, and both sit inside a logarithm.** A `10%` error
in `h` costs `0.13 n` layers out of `~13.6 n`. The ablation (stage E, `q=2`,
`eps=1e-2`, layers) is why neither is a calibration of the other:

| n | exact | +shape | +alpha form | +T_0 form | +rate form |
|---|---|---|---|---|---|
| 24 | 283.37 | -1.34 | +3.30 | -1.24 | -6.97 |
| 40 | 502.05 | -2.36 | +2.66 | -0.75 | -6.81 |

Only `d_eigenvalue` is flat and large (`-6.8`), and it is the known `O(n^-2)`
gap shift `d(q)` that `theory.tex` §3.1 already carries as missing. The other
three shrink.

### The rate, re-derived from the mixed layer rule (this was free and is worth having)

The mixed two-site transfer is **a resampler with one frozen state**: rows `00`,
`01`, `10` all go to `(00: Q/(Q+2), 01: 1/(Q+2), 10: 1/(Q+2))` with
`Q = q^2-1`, and `11 -> 11`. So one layer picks a leaf and, unless
`(hub, leaf) = (1,1)`, resamples that pair from `pi` restricted to the non-`11`
block. Marginalising the hub (which is refreshed every non-frozen step) gives
the leaf-weight drift `D(y) = B - y(1-uy-uB)/(1-uy)`, `B = 1/(q^2+1)`,
`u = q^2/(q^2+1)`, whose fixed point is `y* = 1/q^2` — matching `pi`'s mean,
which is the check — and whose linearisation is `-D'(y*) = 1 - q^-2`. Rate
`(1-q^-2)/(n-1)` per layer. **[D]**, and it needed nothing from the same-sign
sector.

Two structural facts fell out and are recorded because they are not obvious:

- **The all-ones label is absorbing AND unreachable.** From `(1,n-2)` the only
  productive pick is the zero-leaf, whose pair is `(1,0)`, which cannot resample
  to `11`. So `pi`'s support is the complement and the `delta_b` reference row
  at all-ones is never exercised dynamically.
- **The lumped `2n` chains of the two sectors are exactly ISOSPECTRAL**, at
  every `n = 6,8,10` and `q = 2,3` checked — not merely "the mixed spectrum is
  the union of the two same-sign parity blocks" (which is the `2^n` statement
  already in `theory_working_notes.tex` §5), but the same statement one level
  down. The two symmetrised matrices are **not** related by a permutation or a
  sign gauge — they look nothing alike; entrywise `max| |S_same| - |S_mixed| |
  = 0.8`. **Open, and it is the shortest road to `h(q)`:** a similarity would
  carry the closed-form same-sign eigenvector into the mixed sector, which is
  the open item `theory_working_notes.tex` §"Same-sign only" names.

### Where the top of the spectrum actually is (`PATTERN` 15, 16, 17)

The `Stab(b*)` orbit chain's spectrum — which is exactly the part of the mixed
spectrum with amplitude at `b*` — is a **sequence of near-degenerate pairs**:

```
n(1-lam)  q=2, n=128:  0.7534  0.7534 | 0.805  0.805
          q=4, n=128:  0.9443  0.9443 | 0.9481 0.9481
```

- `D` with `lam_next = lam_2` (inside the cluster) is `~ n q^-n`: `2.5e-3` at
  `n=16`, `1.0e-7` at `n=32`, `2.6e-12` at `n=48`. **Rank 1 is not marginal, it
  is geometrically dead.**
- `D` with `lam_next = lam_3` (at the cluster boundary, `PATTERN` 16) is
  `Theta(1)` in `n` but **`~ q^-4` in `q`**: `D q^4 = 1.16..1.86` measured at
  `q = 2,3,4`, `n = 12..48`. So rank 2 is legal at every `q`, and the handover
  depth grows like `q^4 n`: at `q=2` the second cluster is `5%` of the gap away
  and is not dead until `T ~ 60n`; at `q=4` it is `0.4%` away and is never dead
  in any reachable window. **This is why `alpha` is window-stable everywhere
  (drift `<= 7e-3`) but `T_0` is not above `q=3`** (at `q=4, n=48` it moves
  `0.60 -> 0.32` between `[90n,140n]` and `[200n,260n]`).

**`kappa_C` is the wrong diagnostic here and the file records both.**
`PATTERN` 17 says to check `kappa_C = sum|c_i|/|sum c_i|` first. It reads
**exactly `1.0000`** at every `(q,n)` — the members' coefficients are equal and
same-signed, so the *sum* is perfectly conditioned. The combination the additive
readout forms is the **difference** `c_1 lam_1^T - c_2 lam_2^T`, whose
conditioning `(|c_1|+|c_2|)/|c_1-c_2|` is `4.2e3 / 4.5e5 / 1.1e7` at
`n = 16,24,32`. A `kappa_C` of `1` here would have been read as "the cluster is
benign, rank 1 is fine", which is the opposite of the truth.

### `lem:cutbasis`, and a number that looked reasonable

Once `(lam_1-lam_2)/lam_1` drops below `~1e-12`, the pair is a numerically exact
multiplet and `eigh` returns an arbitrary basis of the plane. Every per-member
quantity is then basis-dependent — **and still prints**. At `q=4, n=32` the
dressed-trap ratio reads `1.0159` against a true `~0.72`, and at `q=3, n=48` one
member's `E_pi|psi|` comes back `0.0000` with `c = -1.6e14`. Nothing raises.
`MULTIPLET_TOL` now sets those fields to `None` and stamps
`unresolved_multiplet` on the row. The plane-level quantities (`lam_1`, the
cluster gap, `D_rank2`, the exact curve) are untouched: a cut inside a multiplet
gives no information, but the multiplet is still there.

### The trap is dressed, and the factor is `sqrt(n)`

`|u_1(b*)| sqrt(n pi_{b*})` measured `0.7269, 0.7248, 0.7220, 0.7197, 0.7167` at
`n = 12,16,20,24,32`, `q=2`, against `1/sqrt2 = 0.70711` — the trap mode spreads
over the `~n` orbits of weight `>= n-2`, so its value at `b*` is
`1/sqrt(n pi_b)`, not `1/sqrt(pi_b)`. The bare indicator inflates `alpha` by
`sqrt n` (tooth (a), `0.75` decades at `n=32`). On `graphs/complete` this same
distinction was four decades at `n=32`; here it is half a decade, because the
star's trap is `n`-fold degenerate rather than exponentially so.

### `E_pi|g| -> sqrt(2/pi)`, priced as its own approximation (`PATTERN` 21)

Measured `E_pi|g|/sqrt(2/pi) = 0.9652, 0.9814, 0.9877, 0.9908, 0.9940` at
`n = 12..32`, `q=2` — approached **from below**, i.e. substituting the Gaussian
value **over**-reports the amplitude here, the opposite sign to
`sec:l1l2ratio`'s warning. It is inside `ln(alpha ...)`, so a `1%` error is
`0.013 n` layers.

### Teeth (`q=2`, `n=32`, `T=12n`), all firing

| tooth | `log10(wrong/exact)` |
|---|---|
| bare indicator for the trap | `+0.75` (`= log10 sqrt n`) |
| **rank 1 / projector amplitude, no cancellation** | `+6.45` |
| constant amplitude (drop the `T`) | `-2.44` |
| the *weak* row's amplitude used for the strong row | `-1.27` |

The rank-1 tooth is `PATTERN` 17's warning measured: it is `6.45` decades at
`n=32` and grows like `q^n/n`.

### The gate

`b*`'s row curve against `phase1.family_curve`'s **full** max over every
`(cb,h)` — `6.7e-16` max absolute difference at `n = 6..24` — and the crossing
depths against the `results/notions_all.json` written before this file existed:
`<= 1.4e-14` layers at every `n` and `eps`. Nothing is padded;
`argmax_valid_to_T` is recorded and is the whole scanned window in every row.

### What I could not do

- **`h(q)` in closed form.** It needs the *constant* of the same-sign parity
  splitting `delta`, which this family has as a **rate** (`q^-n`) only. The
  splitting is unresolvable in float64 past `n ~ 48` at `q=2` and `n ~ 24` at
  `q=4`, so it cannot be measured further without extended precision. The
  isospectrality above is the promising route.
- **`c(q)` above `q=3`**, for the `q^-4` cluster-separation reason.
- **The `O(n^-2)` gap shift `d(q)`**, which the ablation isolates as the one
  residual that does not shrink. Same missing order as every other row here.
- **`q >= 3` depth data below `n = 48`.** `notions_all.json` is `q=2` only, so
  the predicted-vs-measured table is `q=2`; `q=3..7` are verified on the
  amplitude and the exponent, not on a recorded crossing depth.
- The mixed reference overflows float64 at `n = 384/295/256/218/160` for
  `q = 2/3/4/5/7` (`(q^2-1)^n`). A **dynamic-range** wall, named, and it is a
  different one from `phase1.py`'s `PI_MIN_FLOOR` (that one is the same-sign
  ratio gauge at `n ~ 510`).

### `PATTERN.md` (the 2026-09-01 rewrite): where it worked and where it was thin

**It got me to the answer, and the two bullets that did the work are 15 and 17.**
I did not open `theory/` at any point. Bullet-by-bullet:

- **1–4 (the method).** 3 is the one that paid: it told me to expect the two
  orders of limits to differ *in shape*, so when the prefactor came out linear
  in `T` I recognised it as a known shape rather than a bug. 4 is why `T(eps)`
  is solved self-consistently instead of evaluated at `T ~ n`, which is worth
  `~2%`.
- **5–8 (set up).** Fine, and mostly already done in this family. 6 ("say which
  `pi` you mean") is load-bearing here and the family already had it.
- **9–12 (exact data).** 11 earned its place: the asymptotic regime does **not**
  appear until `T ~ 60n` at `q=2` and never at `q=4`, and fitting at `T ~ 13n`
  (where `eps = 1e-2` is crossed) would have returned an `alpha` contaminated by
  the second cluster. **12 is where the rewrite lost something**: it says carry
  the deviation, and gives the *ratio* gauge's floor (`1e-30`). The additive
  readout needs the **unconditional** deviation gauge, whose floor is different,
  and the sentence no longer distinguishes them. I had to get that from
  `phase1.py`'s existing code, not from the document.
- **13–21 (build the formula).** 15 and 17 are the two that closed the cell, and
  17's phrasing "one rate is loose on a quadratic readout, fatal on an `l1` one"
  is exactly right. **Three thin spots:**
  1. **17's `kappa_C` is the wrong statistic for this cluster** and it reads a
     confident `1.0000`. The bullet says "check `kappa_C` first"; here checking
     it first and believing it would have sent me to rank 1. What the `l1`
     readout needs is the conditioning of the **difference**, because the
     cancellation is what the readout sees. Suggested amendment: *"on an `l1`
     readout the members combine as a signed difference; check
     `(sum|c_i|)/|c_1 - c_2|` as well, and expect them to disagree."*
  2. **15's `D` has no branch for a `D` that is `Theta(1)` in `n` but tiny in
     `q`.** Here `D = q^-4`, so rank 2 is legal at every `q` and yet the
     handover is `60n` at `q=2` and unreachable at `q=4`. The bullet's binary —
     `Theta(1)` or "escalate" — does not have a slot for "legal but the handover
     leaves the verified box", which is the case that actually arose. 24 quotes
     the handover depth but does not say to *compare it to the depth you care
     about*.
  3. **Nothing in 13–21 says the amplitude may be a function of depth.** 20's
     "resonant" branch is the only place an affine-in-depth amplitude appears
     and it is attributed to a Koenigs resonance; here it comes from a
     near-degenerate cluster, which is a different mechanism with the same
     shape, and 17 (which owns clusters) does not mention it. That is one
     sentence in 17: *"if the members nearly cancel, the surviving amplitude is
     `T (lam_1-lam_2)/lam_1` times the cancelled one — affine in depth, not
     constant."*
- **16 was exactly right and I needed it twice**: once to cut at the cluster
  boundary rather than between `lam_1` and `lam_2`, and once as the reason to
  refuse to report per-member quantities once the pair is numerically exactly
  degenerate. It would be stronger with the operational form: *"a multiplet is
  whatever `eigh` cannot resolve, so the cut-basis rule has a numerical
  threshold, not only an algebraic one."*
- **19 (`sec:labelsum`) I did not use, and the scope remark saying it gives
  nothing on star is why I did not spend time on it.** That remark was worth
  more than the bullet.
- **21** priced the `E_pi|g|` closure correctly. Its "`2T`" depth argument is
  about the same-sign `l1` readout; in the mixed sector I did not need it, and
  the bullet does not say the argument is sector-specific.
- **22–25 (deliver).** 23's "ablate before you fit" is what kept `h` and `c`
  from absorbing each other. 25's list is what the JSON's top-level fields are.

**One thing I filled in from knowledge the checklist did not give me** (the
measurement the task asked for): the identification of the near-degenerate pair
with the *even/odd parity blocks of the same-sign sector*, and hence
`delta = Theta(q^-n)`, came from this family's own
`theory_working_notes.tex` §5 and `rem:split` — not from `PATTERN.md`. The
checklist told me a cluster was there and how to cut it; it could not tell me
what the two members *were*, and without that the `q^-n` scale (and so the
cancellation) is just a small number.

# Earlier README text (archived)

# Star graph

**Status:** all nine notions have a written-out asymptotic form as of
2026-09-01. Phase 0 gated; Phase 1 exact to `n = 448` (same-sign) and to
`n = 40` for **all nine notions in both sectors**. The dominant **eigenvector**
has a closed form (`PATTERN.md` 2.5b), and the eigenvalue ladder, both
amplitudes, their ratio, the leader label and — as of 2026-08-30 —
**`additive_weak`/`measurable_weak`** follow from it with nothing fitted.
`additive_strong`/`measurable_strong` closed 2026-09-01 from the mixed sector's
**rank-2 near-degenerate cluster** — an amplitude affine in the depth, with two
fitted constants that both sit inside a logarithm.
Active in `shared.registry`.
**Aliases elsewhere:** upstream calls it `star` too.

## Definition

Interaction graph is a star: hub at site `0`, leaves `1..n-1`, the `n-1` spokes
`(0,i)`, no leaf-leaf coupling. Layer rule `edge_averaged` — **one spoke drawn
uniformly per layer, one gate per layer**, so `s = T` and there is no
gates-per-layer factor. The star's `alternating_disjoint`
cell is a different family, `families/spiral_staircase` (spokes swept in fixed
order).

## What is different about this family

It is the only cell with a **non-trivial automorphism group that is not `S_n`**:
`S_1 x S_{n-1}`. Two consequences, and they are separate objects.

- The chain is **strongly lumpable to `(hub bit, leaf weight)`** — `2n` states —
  and that chain is exactly the **trivial `S_{n-1}` isotypic block**.
- The general `Stab(b)` orbit chain has `2(h+1)(n-h) = O(n^2)` states with `2n`
  distinct rows, so `O(n^3)` per depth for the whole family.

**The truncation rank therefore depends on the label's stabiliser, not only on
the sector.** The full `2^n` block's `lambda_2` is an `(n-2)`-fold multiplet in
the *standard* representation, on which every leaf-symmetric label has exactly
zero amplitude. `PATTERN.md` §2.4 has no slot for that; see
`theory_working_notes.tex`, the subsection showing the truncation rank is a
property of the label's stabiliser.

## Headline results

| | | verified at |
|---|---|---|
| **dominant eigenvector** | `u_1(a) = sqrt(n)[G(y) + c_b H(y)/(n-1)]`, `y = \|a\|/n` — the degree-1 Krawtchouk mode times a tilt `[1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}`, plus the hub's back-reaction. **Derived, no fitted constant** | `q = 2,3,4,5`, `n = 16..448`, pointwise |
| **amplitude** | `A(a)/n -> G(\|a\|/n)^2`; `A_anti/n -> s((q+1)/q)^{2/q^2} = 1/sqrt6` and `A_lead/n -> (1/s)((q-1)/q)^{2/q^2} = 3/sqrt2` at `q=2` | `q = 2,3,4`, `n = 16..448` |
| gap | `1 - lambda_1 = (1 - q^-2)/n + O(n^-2)`, and the whole ladder `n(1-lambda_j) -> j(1-q^-2)` — **derived from the eigenvector**. The limit at `j = 1` is **proved two-sided**, no ansatz (`prop:stargap`, 2026-11-02); the `O(n^-2)` and `j >= 2` stay as derived | `q = 2,3,4,5`, `n = 16..1024` |
| top of spectrum | equally spaced ladder; `u_j -> He_j(sqrt(n) G)/sqrt(j!)`, so `G` is the Koenigs linearizer; **rank 1 is legal** | `q = 2,3,4,5`, `n = 32..1024` |
| leader label | `(hub bit, leaf weight) = (0, n-1)`, tie count 1 — and **derived**: `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} > 0` | curve claim **at `eps = 1e-2`**, `q = 2`, `n = 12..60` full max; margin at `q = 2,3,4`, `n = 32..448` |
| anticoncentration/2-design gap | `-> 2 n ln((q+1)/(q-1))` | `q = 2`, `n = 68..448`; `q = 3,4`, `n = 64..256` |
| parity-block splitting | `lambda_1^even - lambda_1^odd` decays like `q^-n` — **derived** (conditioning a product measure on a parity costs `(1-2 ybar)^n = q^-n`) | `q = 2,3,4`, `n = 8..24`; `q = 2` to `n = 48` |
| binding resource | **float64 dynamic range at `n ~ 512`** — not time (`24 s` at `n = 448`), not memory | `q = 2` |
| **`additive_weak` = `measurable_weak`** | `eps_a(T) -> sqrt(2 c_lead n/pi) lambda_1^T`, so `T -> (n/(1-q^-2))[ln(1/eps) + (1/2)ln n + (1/2)ln(2 c_lead/pi)]` — **derived from the eigenvector, nothing fitted**; prefactor `1.162099` at `q=2` | amplitude `q = 2,3,4,5`, `n = 16..448`; depth `q = 2`, `n = 6..448`, `eps in [1e-3,1e-1]` |
| additive label claim | leaf weight `h = n-1`; the hub bit is undetermined and worth `<0.5` layers | `q = 2,3,4`, `n = 8..24`, all three `eps` (one recorded exception at `q=4, n=6`) |
| **`additive_strong` = `measurable_strong`** | `eps_a(T) = alpha (T - T_0) lam_1^T` with `alpha = sqrt(2(q^2-1)/(pi n)) n^{1/q^2} h(q)`, `T_0 = c(q) n ln n`, so `T ~ (n/(1-q^-2))[(1/2+q^-2) ln n + ln(1/eps)]` — **`Theta(n ln n)` layers = gates**, leading coefficient `1` at `q=2`. Shape and rate derived; `h(q)`, `c(q)` fitted (two constants, both inside a log) | form vs recorded exact: `1.0115/1.0025/1.0002/0.9991` at `n = 16,24,32,40`, `q=2`, `eps=1e-2`; amplitude `q = 2,3,4,5,7`, `n = 48..256` |
| additive_strong label claim | mixed sector, `b* = (hub 1, leaf weight n-2)`, tie count 1, runner-up ratio `0.34..0.51` | `q = 2,3,4`, `n = 6..40`, all three `eps`, **no exceptions** |
| `relative_strong` | `Theta(n^2)` layers, against `Theta(n)` for every other notion — **and no `PATTERN.md` §D memory wall here** | `q = 2`, `n = 6..40` |
| strong-notion sector | **mixed** attains both strong notions at every size | `q = 2`, `n = 6..40` |

The two closed forms agree with the measurement to `5e-6` and `2e-4` relative
respectively, with nothing fitted. The leader label is `q = 2` only, and the
depth gap at `q = 3, 4` assumes it.

**The amplitude constants are derived, not recognised.** `1/sqrt6` and `3/sqrt2`
were originally read off the `q = 2` decimals; they now come out of one
`q`-dependent object checked at four `q` and at every label at once. See
`theory.tex`'s "Dominant eigenspace" for the form, and
`theory_working_notes.tex`'s "The ingredients, as explicit forms" for the
derivation and its three checks — the
eigenvalue equation at every component, the ratio `u_1(0,n-1)/u_1(0,0)`, and the
pointwise residual (never `L2`: `PATTERN.md` §0.3). The whole of §4 costs
`13.2 s` in `eigenvector.py`.

**The tilt is why an `L2` check would have passed a wrong form.** It equals `1`
at `y = ybar`, where `pi` puts all its mass, so the exact eigenvector's `L2`
overlap with the *plain* Krawtchouk mode is `1 - 1.2e-3` while its pointwise
value at the anticoncentration label is `23%` off. `figures/star_tilt.png`.

**`relative_strong` escapes §D's memory wall because of the automorphism group,
not because of anything about the notion.** §D's `4^n` pair max collapses under
`S_1 x S_{n-1}` to `O(n^3)` orbit pairs, and the collapse is legal for a *ratio*
readout because `pi` is constant on orbits. Read that as *"the §D wall is a wall
for families with small automorphism groups"* — `graphs/complete` and
`perfect_matching` carry `S_n` and should do at least as well; nobody has
checked. No dominant-pair claim is made or needed: the max is taken over every
orbit pair.

Leading-order form, **derived, nothing fitted**, for the `n^2`:
`T(eps) ~ n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1 - q^-2)`, giving
`1.848 n^2 + 4.68 n` at `q = 2, eps = 1e-2` against a measured
`1.800 n^2 + 25.9`. The measured/predicted ratio rises `0.854 -> 0.924` over
`n = 6..40` — converging from below. Separating the finite-`n` gap correction
from the amplitude is Phase 2 and is **open**.

## Figures

**One plot per written-out formula, sitting beside that formula in
`theory.tex`.** Each plots the exact data against the asymptotic form, scaled so
the form is a *horizontal line* and the correction shows as the approach, with
the form's value and the final relative error in the legend. A figure that
restates a number without testing it is not added.

| figure | script | the formula it tests | final relative error |
|---|---|---|---|
| `figures/form_star_gap.png` | `figures/formfig.py` | `1 - lambda_1 = (1-q^-2)/n + O(n^-2)` (§3.1) | `0.21%` (`q=2`), `0.51%` (`q=3`) at `n = 448` |
| `figures/form_star_depthgap.png` | `figures/form_star_depthgap.py` | `T_2design - T_anticonc -> 2n ln((q+1)/(q-1))` (§3.4) | `0.67%` at `n = 448`, `q = 2`, all three `eps` |
| `figures/star_tilt.png` | `figures/star_tilt.py` | the dominant eigenvector `u_1`, i.e. the tilt `Psi` (§4.2) | `1.03%` (`q=2`), `1.44%` (`q=4`) at `n = 448` |
| `figures/form_star_amplitude.png` | `figures/form_star_amplitude.py` | the two amplitude constants `A/n -> ...` (§4.3) | `0.30%`/`0.46%` (`q=2`), `0.03%`/`0.24%` (`q=3`) at `n = 448` |
| `figures/form_star_additive.png` | `figures/form_star_additive.py` | `additive_weak`'s amplitude and depth form (§3.6, §4.4) | amplitude `0.07%`/`0.15%`/`0.02%`/`0.11%` at `q=2,3,4,5`, `n=448`; depth `0.22%` at `q=2`, `n=448` |

`star_tilt.png` is the one whose horizontal axis is not `n`, and it cannot be:
the eigenvector form is a function of `y = |a|/n`. All four use recorded JSON;
none required a re-run.

## Files

- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md` — the reduction and what it costs.
- `working_notes.md` — the long append-only record, including the four
  `PATTERN.md` defects found and one bug that nearly became a reported result.
- `auditor_suggestions.md` — correctness and speed findings.
- `reference/notions_all.json` — the nine notions, both sectors, at the gated
  sizes and depths only, with the gate residuals beside them.
- `reference/reference.json` — pinned reference values (lumped spectrum, row
  curves, the four same-sign notions with argmax and tie count, the two closed
  forms, the three walls). Regenerate only when the physics changes, never to
  make a test pass.
- `results/eigenvector.json` — the eigenvector form's three checks at
  `q = 2,3,4,5`, `n = 16..448`, plus the derived ladder, the leader margin, the
  parity splitting and the closed forms themselves.
- `results/additive_strong.json` — `additive_strong`/`measurable_strong`: the
  gate against the full row max and against `notions_all.json`, the additive
  label claim at `q = 2,3,4`, the top-cluster diagnostics (`D` at rank 1 and at
  the cluster boundary, `kappa_C` both ways, the dressed-trap constant, the
  multiplet guard), the amplitude at five `q`, the four-rung ablation, four
  teeth, and the form against every recorded exact depth.
- `results/additive.json` — `additive_weak`/`measurable_weak`: the gate, the
  additive label claim with runner-up ratios, the `chi^2` bridge slack, the
  amplitude at four `q`, the four-level ablation, four teeth, and `C/A` with the
  `n` at which it stops being computable.
- `results/` — every number above, as JSON. `phase1.json` is `n = 6..60` with
  the **full** max over all leaf weights; `phase1_large.json` (`68..224`) and
  `phase1_xl.json` (`256..448`) take the max over a documented `h` subset,
  recorded as `h_set` in every row.

## Code

| file | what it is |
|---|---|
| `ensemble.py` | `LAYER_RULE`, `edges`, `layers`, `routes` — the registry's view |
| `phase0.py` | the gate against `tests/test_independent_kernel`, plus Phase 0b's two corruptions with their margins |
| `spectrum.py` | matrix-free `2^n` spectrum per closed class, both sectors |
| `reduced.py` | the `S_{n-1}` lumping and the general `Stab(b)` orbit chain |
| `gate_reduced.py` | the reduced route vs the dense `2^n` route, and three teeth |
| `phase1.py` | exact depth curves in the ratio deviation gauge — **see the F40 warning below before re-running** |
| `qdep.py` | the `q` dependence of both closed forms |
| `notions_all.py` | **all nine notions, both sectors**, gated against dense `2^n` at `n = 6, 8, 10` |
| `amplitude.py` | the amplitude `A = u_1(b)^2`, measured, two independent routes |
| `eigenvector.py` | **`PATTERN.md` 2.5b**: the closed-form eigenvector, its three checks, the derived ladder, the derived leader margin, and four teeth. `13.2 s` |
| `additive.py` | **`PATTERN.md` §C**: `additive_weak`/`measurable_weak` read off the 2.5b eigenvector — label claim, bridge, amplitude, ablation, teeth, `C/A`. `13 s` |
| `additive_strong.py` | **`PATTERN` 15–17**: `additive_strong`/`measurable_strong` from the mixed sector's rank-2 cluster — gate, label claim, cluster diagnostics with the multiplet guard, amplitude, ablation, four teeth, form vs recorded. `16 s` |

**Run order:** `phase0.py`, `gate_reduced.py`, then `spectrum.py` / `phase1.py` /
`notions_all.py`.
Nothing in the last two should be believed without the first two having passed —
this family produced a plausible wrong answer once already (`working_notes.md`,
"a bug I nearly reported as a result").

## Notes

**F40 is now fixed in the instrument as well as in the document
(2026-08-30).** `phase1.py` used to record `argmax_pair`, `tie_count_pair`,
`argmax_diagonal` and `collapse_ratio` at exactly one depth,
`T = round(relative_weak@0.01)`, while `theory_working_notes.tex`'s subsection on
the dominant label (the amplitude claim and the curve claim) states the leader claim
*at `eps = 1e-2`* and says where it is false across the rest of the band — so a
routine re-run regenerated a `results/phase1.json` that could not see what the
document said. It now records, at **each** of the three `eps` and for **both**
readouts, the argmax, the runner-up label, **the runner-up's ratio to the
leader** and the depth it was read at. The old single-depth keys are kept
unchanged so nothing downstream moves. `results/phase1.json` is regenerated
(`n = 6..60`, `26 s`, every previously recorded value bit-identical) and the
crossover is now visible in it: at `n = 12`, `argmax_pair` reads `(0,11)` at
`eps = 1e-1, 1e-2` and `(1,11)` at `1e-3`. **`phase1_large.json` and
`phase1_xl.json` (`n = 68..448`) were not regenerated and carry the old keys
only** — `T_cross ~ 2^68` there, so no argmax in them is at issue.

The **additive** argmax is now recorded too, as its own claim
(`PATTERN.md` §C 2.1–2.2), and it is a different function: its crossover sits at
`T_cross/2`, because the `l1` readout at depth `T` reads the family at `2T`.

The `120 s` project cap is never approached: the longest script here is `66 s`
(`notions_all.py` to `n = 40`, both sectors), then `46 s` (`spectrum.py` to
`n = 18`); `phase1.py` reaches `n = 448` in `24 s`.

**One `PATTERN.md` defect is live and is not ours to fix:** Phase 0's tolerance
rule is an *absolute* `2^n eps_mach`, which is the right scale for a kernel entry
or a TVD and the wrong one for the relative-error notions, whose size is
`~q^{2n}`. It **rejects two correct routes** at `n = 10` on `relative_strong` at
a relative discrepancy of `1.8e-16`. `notions_all.py` uses a two-armed tolerance
and records `rejected_by_absolute_rule` on every row so the defect stays in the
data. Detail in `working_notes.md`.
