# Complete graph

**Status:** Phases 0, 0b, 1 done and gated; section A (spectral gap) complete;
Phase 2.1–2.9 complete for `relative_weak`/`anticoncentration` in the same-sign
sector. Open: a closed form for the amplitude, the mixed sector's rank-2 scheme,
and `relative_strong`.
**Aliases elsewhere:** upstream calls it `complete` too. **Do not read
`figure_common.FIGURE_MAX_N['complete'] = 20` as a reach** — it is where an old
cluster run stopped, and it is wrong by more than an order of magnitude.

## Definition

Interaction graph is `K_n`. **One layer draws a single edge uniformly from the
`C(n,2)` edges and applies one Haar two-site gate to it**, i.i.d. across depth,
so the depth-`T` kernel is the `T`-th power of the one-layer kernel. Layer rule
`edge_averaged`.

**The family this is not: `perfect_matching`.** Same graph, same edges; it draws
a whole matching per layer and applies `n/2` gates together. Substituting that
rule moves the kernel by `0.18`–`0.58` (`reference/phase0.json`).

**One layer is one gate**, so `s = T` here and a `perfect_matching` layer is
`n/2` of ours. That single fact drives most of what follows.

## This family is polynomial, not `2^n`

The layer commutes with `S_n` (measured `<= 1.1e-16`), so:

| object | cost | reach demonstrated | what stops it |
|---|---|---|---|
| all `n+1` rows, label-resolved, per depth | `O(n^3)` | `n = 200`, 68 s | time: `n = 250` is 136 s |
| one row (the dominant label) per depth | `O(n)` states | `n = 256`, 30 s | **dynamic range** at `n = 2471` |
| every **distinct** eigenvalue of the `2^n` kernel | one `O(n^2)`-state solve | `n = 80`, 1.5 s | memory |
| `lambda_1` alone (tridiagonal weight chain) | `O(n^2)` | `n = 12000`, 0.9 s | memory: 2.4 GiB there, `n^2` |

The dense `2^n` route exists to **gate** the reduced one, not to produce numbers.

**The last two rows are different routes off the same chain and they do not
share a wall.** The depth-propagated curve is stopped by the representability of
its own answer — `eps_r ~ 10^(0.125 n)` leaves float64 at `n = 2471` — while the
eigensolve builds its gauge from the kernel (`sqrt(W_ij W_ji)`) and never forms
a reference measure at all, so no support test and no reference dynamic range
enters it. They were one entry in `routes()` under one name until 2026-08-30,
and that ambiguity is what made it a question rather than a lookup whether the
`n = 8192` result below sat past a wall found in the curve. It does not.

## The three results

1. **`n(1 - lambda_1) = 6/5 - (4/5)/n + O(n^-2)`**, verified `n = 32..8192`. With
   the measured amplitude `A(n) = (3/4)(n+2)`, this makes upstream's conjectured
   gates-per-site slope **`s_inf = 5/6` exactly `1/lim n(1-lambda_1)`** rather
   than an extrapolated fit.

   **Certified, not just computed** (2026-08-30). For a real symmetric `S` the
   nearest true eigenvalue to the Rayleigh quotient of any unit `u` is within
   `||Su - rho u||`, so that residual is a certificate rather than an estimate:
   measured `5.7e-16 / 3.8e-16 / 4.3e-16` at `n = 256 / 4096 / 8192`, which pins
   `n(1-lambda_1)` at `n = 8192` to `3.6e-12`. A second solve in the **other
   gauge and a different solver** — ARPACK on the unsymmetrised stochastic block
   — agrees to `1.6e-12` there. And the third term is resolved: writing
   `n(1-lambda_1) = 6/5 - (4/5)/n + c/n^2`, the fitted `c` runs
   `-3.461, -3.168, -3.045, -2.988, -2.960, -2.947, -2.940, -2.937, -2.936` over
   `n = 32..8192`, converging to `~-2.935`. **Quote the two-term form knowing
   there is a real `-2.94/n^2` under it**, not as a residual of unknown origin.
2. **The `graphs/path` continuum is about connectivity, not the layer rule.**
   Complete's raw `g_out(1)` decays like `0.42/n`, but so does its gap, and the
   scale-free diagnostic `(lam_1-lam_2)/(1-lam_1)` is a **constant** ~0.35 where
   the path's is `~29.6/n^2 -> 0`. In PM's gate units complete's `g_out` is
   `0.19` against PM's `0.20`–`0.24`.
3. **The mixed sector has an exponentially tight top pair**, `g_out(1) =
   Theta(q^-n)` (verified `n <= 48`), because `lambda_1(mixed)` and
   `lambda_2(mixed)` are the two same-sign parity blocks' `lambda_1`. `r = 2`
   required there; `r = 1` same-sign. This is `perfect_matching`'s mechanism (ii)
   confirmed in a second family.

## Files

- `ensemble.py` — `LAYER_RULE`, `layers(n)`, `routes()`. The registry entry point.
- `chains.py` — **the production route.** The `Stab(b)`-orbit lumped chains,
  carrying class masses, dense and sparse.
- `gate.py` — reduced vs dense `2^n`, plus the multiplicity-dropping corruption.
  **Nothing in `chains.py` may be quoted before this passes.**
- `phase0.py` — Phase 0 / 0b: production vs the independent oracle, and two
  deliberate corruptions with their margins.
- `spectral.py` — section A: gaps within each ergodic class, `g_out(1)`, the
  parity split, and `n(1-lambda_1)` to `n = 8192`.
- `phase1.py` — exact depth curves, the argmax table with tie counts, the
  reprojection and all-ones guards, floor-and-plateau and the amplitude.
- `readouts.py` — `PATTERN.md` §0.7's three-part self-check (all three run; the
  third had never been run anywhere), §C's `chi^2` bridge, and a gate proving
  this family's `eps_r`/`eps_a` are `shared.notions`' definitions.
- `amplitude.py` — Phase 2.5–2.9: the amplitude from the dominant eigenvector,
  the amplitude-vs-curve argmax check, and the composed semi-empirical formula
  with its residual in layers.
- `theory.tex` — the claims, with status tags and verified ranges.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`,
  `reference/*.json`.

Scope rule: family-specific only. Anything that generalises goes up to `theory/`
or the shared `OPTIMIZATIONS.md`, with a pointer left behind rather than a copy.

## Reproducing

    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/phase0.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/gate.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/spectral.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/phase1.py 4 6 8 12 16 20 24 32 40 48 64
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/amplitude.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/readouts.py

Longest is `phase1.py` at 37 s; the rest are seconds. Every one prints a cost
prediction covering every stage before it runs anything.

## The deliverable

    eps_r(T) = A(n) lambda_1(n)^T,   A = (3/4)(n+2),   lambda_1 = 1 - 6/(5n) + 4/(5n^2)

same-sign sector, all-zeros label. Residual against exact, **in layers**:
`-0.264` at `eps = 1e-3` and `-0.241` at `1e-8`, at `n = 256`, shrinking in `n`
from `-3.9` at `n = 16`. **The sign is negative at every `n`** — the truncation
is a lower bound, so the formula under-reports the depth required, which is the
direction that certifies a design which has not been certified.

Box: `q = 2`; `n = 32..256` (amplitude) and `n = 32..8192` (eigenvalue);
`eps` in `[1e-8, 1e-3]`. Nothing was fitted on `n <= 20`, which is inside the
pre-asymptotic plateau.

## Two defects found in `PATTERN.md` §0.7, reported not worked around

1. **`Err` (§0.7) and `eps_a` (§C) differ by exactly 2.** Measured here:
   `eps_r/eps_a` is flat in `T` to `7.2e-9` and equals `sqrt(2 pi A)/2`, not
   `sqrt(2 pi A)`. Residual against the halved form is `O(1/n)`.
2. **§0.7 reading 3 (the slope ratio of exactly 2) has no valid instance on any
   one-gate-per-layer family**, because it needs `lambda_*` to have stopped
   moving with `n` and `graphs/*` gaps decay like `1/n` forever. Measured ratio
   1.31, drifting up. A replacement that survives an `n`-dependent `lambda_*` is
   in `working_notes.md` and is `eps`-independent across three decades.

## What is not done

- No closed form for the amplitude; `(3/4)(n+2)` is fitted.
- The mixed sector's rank-2 scheme: the rank is settled (`r = 2`) and the pair's
  splitting is measured, but no projector-based amplitude has been built.
- `relative_strong` (the `4^n` pair max) is untouched.
- `C/A` for the additive notions is not computed — `PATTERN.md` §C 2.3b says the
  theory does not yet license a route to `C`.
