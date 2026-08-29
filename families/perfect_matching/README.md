# Perfect matching (PM / PCG)

**Status:** **active — current phase (brief §2)**
**Aliases elsewhere:** `PM`, `PCG`, `pm_ensemble`

## Definition

Gates placed on a uniformly random perfect matching each layer. TODO: pin down
the exact ensemble — in particular the underlying graph the matching is drawn
from, and the gate distribution.

`PM` and `PCG` are synonyms for this ensemble; Perfect Matching is the name the
literature currently prefers. This family is a sibling of `graphs/complete/`,
not nested in it — the `PCG` abbreviation invites that misreading.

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

Not yet written. Family-specific code only: symmetry exploitation to reach
larger system sizes, the family's asymptotic functional-form guess, and
family-specific auditing on top of the shared harness. Anything
family-independent goes in shared tooling.

## Notes

