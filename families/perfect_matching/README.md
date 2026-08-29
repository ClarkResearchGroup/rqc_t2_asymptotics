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

