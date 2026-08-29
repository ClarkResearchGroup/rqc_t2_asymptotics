# Path graph

**Status:** not started
**Aliases elsewhere:** `linear`

## Definition

Interaction graph is a path — a 1D open chain of nearest-neighbour couplings. Distinct from brickwork in how gates are scheduled, not in the underlying graph; keep the distinction explicit when porting.

## Theory / assumptions / algebra

Not yet written. Per brief §6 every family needs its own doc here, covering
what is specific to *this* family's derivations — distinct from the shared
theory in `theory/`. Anything that turns out to generalize across families
belongs in `theory/` instead, not duplicated here.

## Code

Not yet written. Family-specific code only: symmetry exploitation to reach
larger system sizes, the family's asymptotic functional-form guess, and
family-specific auditing on top of the shared harness. Anything
family-independent goes in shared tooling.

## Notes

