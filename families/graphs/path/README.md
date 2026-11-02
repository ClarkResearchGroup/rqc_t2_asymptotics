# Path graph

**Status:** all nine notions closed. Spectrum exact; dominant eigenvector exact
and pointwise in both sectors; every amplitude derived (`[D]`) and gated against
the exact curve, **and every amplitude now also has a closed large-`n` form**
(`asymptotics.py`) — the seven summary-table cells are fillable.
**Aliases elsewhere:** `linear`

## Definition

Interaction graph is a path — a 1D open chain of nearest-neighbour couplings. Distinct from brickwork in how gates are scheduled, not in the underlying graph; keep the distinction explicit when porting.

## Files

- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md` — short summary of what the code does cleverly, and why.
- `working_notes.md` — the long append-only record. Detail goes here, so the
  files above can stay short.
- `auditor_suggestions.md` — correctness and speed findings.
- `results/` — plots and the data behind them; created with the first result.

Scope rule for all of them: family-specific only. Anything that generalises goes
up to `theory/` or the shared `OPTIMIZATIONS.md`, with a pointer left behind
rather than a copy.

## Code

- `ensemble.py` — `LAYER_RULE = 'edge_averaged'`, `layers(n)`, `routes()`. The
  registry cell `('path', 'edge_averaged')` is active.
- `phase0.py` — Phase 0 and Phase 0b. Gates production against
  `tests/test_independent_kernel.py` (family-general, so no second oracle was
  written), then corrupts it on purpose and records the margins. Record in
  `reference/phase0.json`.
- `phase1.py` — the exact `relative_weak` curve, its reach, floor and plateau.
- `spectrum.py` — the closed-form spectrum, the rank step, and which cuts are
  legal in which sector.
- `eigenvector.py` — the dense `2^n` eigensolve, and the three scalars every
  notion reads off it. It is now the **gate** for `wall_form.py` rather than the
  production route.
- **`wall_form.py` — the exact pointwise dominant eigenvector**, same-sign, and
  the three weak amplitudes. `O(n)` per label, no `2^n` array.
- **`mixed_form.py` — its transport into the mixed sector**, the `r = 2` plane's
  canonical basis, and the two strong amplitudes. `O(n^2)`.
- `additive.py` — the exact `additive_*` / `measurable_*` curves, the `chi^2`
  bridge, and the rank step for an `l1` readout.
- `deliverables.py` — Phase 3: the seven non-`spectral_gap` cells as depth laws,
  one `results/path__<notion>__<sector>__formula.json` each.
  `amplitudes(n, q, weak_only=True)` returns the four weak cells without
  entering the mixed sector.
- **`asymptotics.py` — the large-`n` closed form of all five distinct
  amplitudes**, each derived and then ablated against the exact value.
  Writes `reference/asymptotics.json`.

## What is settled

Details and verified ranges in `theory.tex`; the record is `working_notes.md`.

- **The dominant eigenvector is exact and pointwise, and every amplitude
  follows from it.** With `sigma_j(a) = (a_0 + ... + a_j) mod 2` the prefix
  parity of the label,

  ```
    u_k(a) ~ sum_{j=0}^{n-2} sin(k pi (j+1)/n) (1 - 2 sigma_j(a))  +  w,
    w = -2c sin(k pi/n)/(1 - 2c cos(k pi/n))  if (k+p) odd, else 0
  ```

  is **exactly** the parity-`p` block's eigenvector at `lambda_k = 1 - e_k`.
  Componentwise eigenvalue-equation residual `<= 4.4e-16` at every one-wall `k`,
  `q = 2,3,5`, `n = 4..10`, both parities; pointwise agreement with the dense
  eigensolve `<= 2.7e-14`, and `<= 9.3e-15` **at the argmax label**. Not a
  profile and not a continuum limit — exact at finite `n`. This is
  `PATTERN.md` 2.5b's done-when, met.
- **The mixed sector is its transport, and depends on the label through two
  integers.** `u^mix ~ (-1)^{k+1} F(R) + (-1)^p [F(L) + w]` with `L`, `R` the
  numbers of leading and trailing ones and `F(t) = sum_i sin(k pi i/n) q^i`.
  The `r = 2` plane's canonical basis is the **reflection-parity** split — a
  third mechanism beside 2.5b's localized member and its two-smooth-profiles
  case, and one that needs no solver.
- **Every notion has the same rate and differs only in the amplitude**, so
  `T_reach(eps) = ln(A/eps)/(-ln lambda_1)`. Local log-log exponent of
  `T_reach(1e-3)` over `n = 48..128`, `q = 2` and `3`:
  **`1.07`–`1.14` for the three weak cells (`n ln n`) and `1.91`–`2.03` for the
  four strong ones (`n^2`).** The strong/weak gap here is a power of `n`, not a
  constant factor, because the mixed eigenvector grows like `q^{leading ones}`.
- **Rank 1 is `16%` wrong in the amplitude at `n = 128` and `1.4%` wrong in the
  depth.** The residual at the dominant label is computed, not modelled:
  `4.2e-2` at `n=32`, `1.07e-1` at `n=64`, `1.59e-1` at `n=128` (`q=2`), and
  the multi-wall part of it dies with `n` (`exact/one-wall` = `81x, 5.1x, 1.5x,
  1.1x` at `n = 6,8,10,12`). Priced in the deliverable's currency that is `93`
  layers out of `6626`, because `T_reach` is a **logarithm** of the amplitude.
  So the continuum hazard this family was the worked example of is real in the
  amplitude and small in the depth — carry the `1.4%` with any `n >= 32` row.
- **The band sits inside the elbow, and the elbow wins the race.** The handover
  depth (`1%`, against the true competitor `k = 3`) is `57, 2788, 160294` at
  `n = 8, 32, 128` against `T_reach(1e-3)` of `220, 1382, 6625` — a ratio of
  `0.26, 2.0, 24`, growing like `n^2/ln n`, because handover is `Theta(n^3)`
  and `T_reach` is `Theta(n ln n)`. The saving grace is that the residual then
  **saturates** rather than growing: `(e_3-e_1) T_reach -> 0`, so it tends to
  `R = (u_3(b*)/u_1(b*))^2 ~ 0.34` in the amplitude and `~3.4%` in the depth.
  Neither "rank 1 is fine" nor "rank 1 is vacuous" is the right summary; both
  numbers, in their named currencies, are.
- **Every amplitude is gated against the exact curve.** `exact/estimate` reaches
  `1.000000` for all five distinct readouts at `n = 4,6,8`, `q = 2,3`, above the
  elbow and below the roundoff floor.
- **`anticoncentration / relative_weak -> 1` like `n^-2`**, in closed form:
  `((S+w)/(S+|w|))^2` with `S = cot(pi/2n)`. It is `0.386` at `n=8` and `0.995`
  at `n=128` (`q=2`), and matches the exact ratio to six digits. Auditor F44
  measured this climbing and correctly declined to say where it went; this is
  where it goes. It is a **strict lower bound at every finite `n`**, so F44's
  safe direction stands.
- **The spectrum is exact and in closed form at any `n`.** With
  `c = q/(q^2+1)` and the single-particle band
  `e_k = (1 - 2c cos(k*pi/n))/(n-1)`, one same-sign parity block's spectrum is
  exactly the `2^(n-1)` subset sums `1 - sum_{k in S} e_k` — a free-fermion
  spectrum over domain walls. Proved at every `n`, `q` for both blocks (2026-11-02,
  `theory_working_notes.tex`, from the wall grading of the Walsh block of
  `theory/gap_lower_bound.tex`). Verified as a whole-multiset match to `2.9e-14`
  for `q in {2,3}`, `n = 4..12`, and to `1.4e-14` for `q in {4,5,7}` at
  `n = 6,8,10`. So `lambda_1 = 1 - e_1` needs **no eigensolve at any `n`**.
- **The top of the spectrum is a continuum, not an isolated mode.**
  `g_out(1) ~ 3*pi^2*c/(n^2(n-1))` — decaying, against `perfect_matching`'s
  `0.20`–`0.24` flat in `n`. There is no cluster boundary at any rank, so no
  rank floor travels here from PM.
  **But read, in `theory_working_notes.tex`, the remark "The hazard is that the
  family looks well behaved where it can be checked" (`rem:invisible`) before
  acting on that.** Rank 1's *measured*
  residual at the dominant label is `1.8e-5` at `n=10` and `1.7e-4` at `n=12` —
  fine at every size reachable now — because the dominant label is
  reflection-symmetric and the `k=2` mode vanishes there exactly. The competitor
  is `k=3`, and the modelled crossover is `n ~ 20`–`32`. An earlier version of
  this file quoted `1.7%` at `n=10`; that was a ratio of decay *rates* with the
  amplitudes discarded and was wrong by `1e3`.
- **The trap this family is a worked example of:** the residual is invisible at
  every size Phase 1 can reach and reaches `10%` by `n ~ 32`. A rank-1 fit
  validated on `n <= 12` would pass every check available and be wrong later.
  Recorded before any fit exists.
- **`A6` holds at every depth** (i.i.d. layers), which is what licenses the
  relative-error readout on any lumped route here — not the constancy of `pi`
  on classes.
- **Every eigenvalue has even multiplicity, both sectors**, at every `n`, `q`
  (proved with the spectrum; measured at `n = 4..10`, `q = 2,3`). The two parity
  blocks are isospectral because site 0's bit is conserved at fixed wall number.
  Path-only: it fails on the cycle.

## The amplitudes in closed form at large `n`

Derived, not fitted (`asymptotics.py`; `working_notes.md` 2026-09-01 for the
route). Write `s = (q-1)/(q+1)`. Every row is `n -> infinity` at **fixed `q`**,
with no `eps` and no depth limit taken.

| notion | `A(n, q)` | at `q = 2` |
|---|---|---|
| `anticoncentration` | `(8/pi^2) s n [1 - pi^2(q/(q-1)^2 + 1/6)/n^2]` | `0.2701898 n` |
| `relative_weak` | `(8/pi^2) s n [1 + pi^2(3q/(q-1)^2 - 1/6)/n^2]` | `0.2701898 n` |
| `additive_weak` = `measurable_weak` | `(4/pi) sqrt(s n/pi) [1 + (3-s^2)/(16 s n)]` | `0.4147387 sqrt(n)` |
| `relative_strong` | `2 pi^2 q^(2n+2) / ((q-1)^3 (q+1) n^3)` | `26.31894 * 4^n/n^3` |
| `additive_strong` = `measurable_strong` | `4 pi^2 q^n / ((q-1)^2 n^3)` | `39.47842 * 2^n/n^3` |

Depth is `T_reach(eps) = ln(A/eps)/(-ln lambda_1)` with `lambda_1` **exact** —
the rate needs no asymptotics on this family, so only the amplitude is expanded.

- **The weak amplitudes are not only asymptotic — they are closed at finite
  `n`.** With `theta = pi/n`, `Delta = q^2 - 2q cos theta + 1`,
  `kappa = (q^2-1)/Delta`, `S = cot(pi/2n)`, `|w| = 2q sin(theta)/Delta`,
  `nu = q^-n`:

  ```
    E_pi[raw_1^2] = (n/2) kappa (1-nu)/(1+nu)   even block (w != 0)
                  = (n/2) kappa (1+nu)/(1-nu)   odd  block (w  = 0)
    A_rw = (S+|w|)^2 / [even norm] ,   A_ac = (S-|w|)^2 / [even norm]
  ```

  The even block wins at every `(n, q)` **for a reason and not by a sweep**:
  larger numerator, smaller normaliser. Derived independently by the theorist
  from the exact eigenvector and confirmed against this family's own
  transfer-matrix route to `1.4e-14` over `q in {2,3,5,7,11}`, `n = 4..199`,
  both parities. Every `1/n^2` coefficient in the table above is therefore an
  expansion of an exact expression, not an estimate of a discarded term.
- **All of it reduces to one fact, and that fact is a theorem.** In
  `wall_form.py`'s prefix-parity coordinates `pi` is an Ising chain with
  transfer matrix `[[1,s],[s,1]]`, whose eigenvalue ratio is
  `rho = (1-s)/(1+s) = 1/q`. So `E_pi[s_j s_l] = (rho^d + (-1)^p rho^{n-d})/
  (1 + (-1)^p rho^n)`, `d = |j-l|`, **exactly at finite `n`** — no
  extrapolation and no eigenvector in it. `s -> (1-s)/(1+s)` is an involution,
  which is why `s` comes back out of `(1-rho)/(1+rho)` and lands in every
  weak amplitude. Gated against the dense `2^n` measure to `1.4e-14`
  (`q = 2,3,5,7`, `n <= 10`, both parities) and against an independent transfer
  matrix to `1.0e-15` (`n = 4..40`).
- **The `sqrt(2/pi)` in the additive row is no longer an unpriced closure.**
  `E_pi|u_1| = sqrt(2/pi)[1 + (3-s^2)/(16 s n) + O(n^-2)]`, the `1/n` term
  being `-kappa_4/24` with `kappa_4` read off the chain's cumulant generating
  function `Lambda(t) = ln[(cosh t + sqrt(s^2 + sinh^2 t))/(1+s)]`
  (`Lambda''''(0) = (s^2-3)/s^3`). It dominates the `O(n^-2)` of
  `sqrt(A_rw)`, so this row's error term is one order worse than the
  relative row's, which is a fact about the readout and not about the fit.
- **Verified by flatness, not by the constant.** `n^2(A/A_leading - 1)`
  approaches the *derived* subleading constant and is flat — `57.5736 /
  20.5617 / 7.6078 / 4.1123` at `q = 2,3,5,7` against predicted `57.5727 /
  20.5617 / 7.6078 / 4.1123`. Checking `A/n -> (8/pi^2)s` instead would pass
  on a form with a wrong `1/n` term, which is how `graphs/complete`'s `b(n)`
  went wrong. **Range: `q = 2,3,5,7`, `n = 32..512` (weak), `n = 32..192`
  (strong; `q=7` to `n=128`, a float64 dynamic-range wall, not a time wall).**
- **The two strong rows stand in an exact finite-`n` ratio**,
  `A_add_strong/A_rel_strong = 2(q^2-1) q^{-(n+2)}/(1 - q^{-2n})` — worst
  relative deviation `6.2e-15` over `q in {2,3,4,5,7,11}`, `n = 4..64`.
  Measured, **not** derived; the derivation gives it only to leading order, so
  the exactness is an open structural question. Its consequence is that
  `T_reach` for `relative_strong` is asymptotically **exactly twice**
  `T_reach` for `additive_strong` (`10 ln q` vs `5 ln q` times `n^2` at
  `q = 2`) — a `2x` that "all four strong cells are `Theta(n^2)`" hides.
- **What these rows are asymptotics OF.** The rank-1 (weak) and rank-2
  (strong) amplitudes, which is what all seven cells of this family are built
  on — not the exact amplitude. The truncation deficit is a separate and
  already-recorded number: `~34%` in the weak amplitude, saturating, and
  `Theta(n)` and **not** saturating in the strong one (`auditor_suggestions.md`
  F82, OPEN). In the depth it is `3.4%` and `0.2-0.34%` respectively. Quote a
  strong *amplitude* row without F82 beside it and it is wrong by a growing
  factor; quote the *depth* row and it is right to a third of a percent.

## Dominant labels, with their tie units

Derived from the sign of `w`, not swept, and re-gated against a sweep at
`n = 4..10`, `q = 2,3`.

| notion | argmax | ties | unit |
|---|---|---|---|
| `relative_weak`, `additive_weak` | `10...01` (even parity) | 1 | labels in one parity class |
| the same, odd parity | `0...01` / `10...0` | 2 | labels in one parity class (reflection pair) |
| `anticoncentration` | all-zeros, fixed by definition | — | — |
| `relative_strong`, `additive_strong` | `01...1` / `1...10` — the single-zero labels at the **ends** | 2 | labels; the `(l,r)` class count is also 2 here **only because the extremal classes are singletons** |

The additive argmax was measured on the additive readout, not inherited: it
coincides with the relative one on this family, which is not the general case.

## Not settled

- **`A1`** is declared, not verified — no orientation-word sweep exists to
  measure it against. The strong notions' *reduction* still rests on it; their
  *amplitudes* are `[D]` and gated.
- The subleading structure past rank 1 in the same-sign sector. The closed form
  gives every one-wall mode, but the two-wall sector interleaves from `k ~ 3`
  and no closed form for a multi-wall eigenvector is written (the spectrum is
  known; the vectors are Slater determinants and only the one-particle ones are
  written out here).
- ~~Whether the `n ln n` / `n^2` split survives at `q >= 5`.~~ **Settled.**
  Every amplitude's closed form is verified at `q = 2, 3, 5, 7`
  (`asymptotics.py`), and the split is visible in the forms themselves: the
  weak amplitudes are `Theta(n)` and `Theta(sqrt n)`, the strong ones
  `Theta(q^{2n}/n^3)` and `Theta(q^n/n^3)`.
- Why `A_add_strong/A_rel_strong = 2(q^2-1)q^{-(n+2)}/(1-q^{-2n})` is exact at
  finite `n` rather than only asymptotically. Measured over `q in
  {2,3,4,5,7,11}`, `n = 4..64`; no derivation.

## Notes

