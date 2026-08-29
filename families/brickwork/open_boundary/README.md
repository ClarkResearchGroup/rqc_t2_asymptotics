# Brickwork — open boundary

**Status:** not started
**Aliases elsewhere:** —

## Definition

Brickwork circuit architecture with open boundary conditions: alternating layers of nearest-neighbour gates on a 1D chain whose ends are not joined. TODO: state the layer convention and gate placement precisely.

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

