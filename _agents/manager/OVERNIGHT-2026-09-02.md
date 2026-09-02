# Overnight 2026-09-02 — Manager

## The headline: geometric locality is confirmed, seven families for seven

`additive_strong` in **gates per site** splits the architectures, and the split
is **locality**, not the layer rule.

| family | layer rule | `additive_strong`, gates/site | |
|---|---|---|---|
| `perfect_matching` | `n/2` gates/layer | `1.34 ln n` | not local → **log** |
| `graphs/star` | 1 gate/layer | `1.00 ln n` | not local → **log** |
| `graphs/complete` | 1 gate/layer | `1.25 ln n` | not local → **log** |
| `graphs/cycle` | 1 gate/layer | `1.73 n` | local → **linear** |
| `graphs/path` | 1 gate/layer | `3.47 n` | local → **linear** |
| `brickwork/open` | `n-1` per period | linear, exponent → `0.994` | local → **linear** |
| `brickwork/periodic` | `n` per period | `~0.70 n` (q=2) | local → **linear** |

**The layer rule is excluded from both directions.** `complete`, `star`, `cycle`
and `path` are all one gate per layer and land on *both* sides. Both brickworks
are *parallel* and land *linear*. Locality is the only hypothesis standing.

`brickwork/open`: local log-log exponent of gates/site, same parity,
`1.226 → 1.087 → 1.064 → 0.994` over `n = 6..11`. Log would be 0.

`brickwork/periodic` has a cleaner argument: `lambda_layer → (p-r)^2`, a
**positive constant**, where `cycle`/`path` decay like `1/n`. So the rate's
convergence settles log-vs-linear **independently of the amplitude's exponent**,
which is still drifting (`0.53 → 0.63`, `q=2`, `n=6..16`).

## Board

**44/56 forms, 42/56 writeups.** Unchanged in count — the brickwork cells moved
`no → partial`, not to `done`, deliberately: both families have measured
amplitudes and gated argmaxes but **no closed-form amplitude and no boxed
`T(n,q,eps)`**, which is the standard the other five families' `done` cells meet.
`periodic` reports every cell `[V]`, explicitly none `[D]`.

## Defects found, one of them mine

1. **A parity-mixing bug in `brickwork/open`'s rescued `forms.py`.** Even and odd
   `n` have different mixed argmax structure (`0^2 1^{n-2}` vs `1^{n-1} 0`), and
   the slope stage differenced consecutive `n` regardless — `4.30, 2.05, 3.88,
   1.76, 3.69` layers/site, a sawtooth with no trend. By parity it is monotone.
2. **An unverified asymptote that I propagated.** The rescued code pinned
   `slope_asymptote = 2 ln q / ln((q^2+1)/2q) = 6.2126` with no assert and no
   derivation anywhere; **I relayed it into the Grand Table's provenance.** The
   measured sequence is `6.50 → 5.91`, still falling at `n=16`; naive `1/n`
   extrapolation lands near `5.4`. Field deleted.
3. **My own check of the brickwork verdict was wrong before it was right.** I
   read `depth_T_additive` as a depth-to-reach; it is the working depth of the
   amplitude sweep. Recomputing from `ln(A/eps)/r` reproduced the agent's numbers
   and confirmed its verdict. Recorded because the first answer contradicted the
   agent and I nearly reported that.

## Also landed

- `graphs/complete` strong-additive leading coefficient **confirmed against exact
  data to `n=4096`**: `1.25 ln n` gates/site. `(C - 1.25) ln n` is flat at `1.64`
  over six doublings and the slope of `C ln n` vs `ln n` reads `1.254` against the
  derived `1.25`. In `working_notes.md`; **board deliberately not flipped** — the
  family's own code does not yet produce the number.
- **Rank ablation on `complete`** (`rank_ablation.py`): a numerically exact rank-2
  object tracks exact to `0.002%-0.06%` in depth; rank-1 is 244% high at `n=48`
  and diverging. So the closed-form route's 22–36% overshoot is **downstream** of
  the rank truncation — in the eigenvector or `T_0`.
- **Star's ablation** charges its largest error to the **eigenvalue**, flat at
  `-6.8` layers over `n = 24..40` — the opposite of complete. And star's
  `alpha ~ n^{-1/4}` is confirmed (slope → `-0.247`), which is why star beats
  complete on this one row despite a worse gap: identical amplitudes on all four
  other closed rows, `ln A` = 1.0, 0.5, 1.0, ln 4.
- `graphs/complete` and `graphs/cycle` `theory.tex` written; `path` table filled.

## `PATTERN.md` gaps reported by implementers, none yet written

1. A family's **gates-per-layer can itself scale with `n`**, so a layers/site
   slope and a gates/site slope are not the same claim up to a constant.
2. The **`n`-parity** hazard in a finite-difference slope is unnamed, though
   depth-parity is.
3. A **translation-tied argmax** can correctly fail an exact-label gate while
   passing a value gate.
4. When the rate's convergence is **independent of the amplitude's**, a
   log-vs-linear claim can close even though the amplitude's regime has not.

## Needs Daniel

- Whether the brickwork cells should be `done` on measured-and-gated evidence, or
  stay `partial` until there is a closed-form amplitude. I chose `partial`.
- Whether `complete`'s two strong cells go green on the `1.25 ln n` confirmation
  before an implementer lands it in the family's code.
