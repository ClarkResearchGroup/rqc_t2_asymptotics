# Path graph

**Status:** Phase 0 + 0b passed; spectrum solved exactly; Phase 1 next.
**Aliases elsewhere:** `linear`

## Definition

Interaction graph is a path — a 1D open chain of nearest-neighbour couplings. Distinct from brickwork in how gates are scheduled, not in the underlying graph; keep the distinction explicit when porting.

## Files

- `theory.tex` — this family's empirical formulas, symmetries, and assumptions.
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

## What is settled

Details and verified ranges in `theory.tex`; the record is `working_notes.md`.

- **The spectrum is exact and in closed form at any `n`.** With
  `c = q/(q^2+1)` and the single-particle band
  `e_k = (1 - 2c cos(k*pi/n))/(n-1)`, one same-sign parity block's spectrum is
  exactly the `2^(n-1)` subset sums `1 - sum_{k in S} e_k` — a free-fermion
  spectrum over domain walls. Verified as a whole-multiset match to `2.9e-14`
  for `q in {2,3}`, `n = 4..12`, and to `1.4e-14` for `q in {4,5,7}` at
  `n = 6,8,10`. So `lambda_1 = 1 - e_1` needs **no eigensolve at any `n`**.
- **The top of the spectrum is a continuum, not an isolated mode.**
  `g_out(1) ~ 3*pi^2*c/(n^2(n-1))` — decaying, against `perfect_matching`'s
  `0.20`–`0.24` flat in `n`. There is no cluster boundary at any rank, so no
  rank floor travels here from PM and `PATTERN.md` §2.7's
  `amplitude x lambda_1^T` shape does not apply to this family.
- **`A6` holds at every depth** (i.i.d. layers), which is what licenses the
  relative-error readout on any lumped route here — not the constancy of `pi`
  on classes.
- **Every eigenvalue has even multiplicity, both sectors** (`n = 4..10`,
  `q = 2,3`). Path-only: it fails on the cycle.

## Not settled

- The **amplitude**. Eigenvectors are Slater determinants over the one-wall
  modes; the pointwise determinant formula at the extremal label is unwritten
  (upstream notes it would make this family exact and polynomial at any `n`, and
  that they never implemented it).
- What functional form replaces `amplitude x lambda_1^T` when the top is a
  continuum. Nobody has written one.
- **`A1`** is declared, not verified — no orientation-word sweep exists to
  measure it against, so the four strong notions carry `[D]` rather than `[V]`.

## Notes

