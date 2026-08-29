# Perfect matching (PM / PCG)

**Status:** **active — current phase (brief §2)**
**Aliases elsewhere:** `PM`, `PCG`, `pm_ensemble`

## Definition

One layer draws a perfect matching **uniformly from all $(n-1)!!$ perfect
matchings of the complete graph $K_n$** ($n$ even) and applies a gate to every
pair simultaneously. Gates are independent Haar-random two-qubit gates on
$U(d)$, $d=q^2$; work is done at $q=2$, with $q=3$ (and some $q=5$) as
cross-checks.

**Layers are i.i.d. across depth**, so the depth-$T$ kernel is the $T$-th power
of the one-layer kernel. This is a property of *this* family, not a general one
— it is false for permuted brickwork — so state it rather than assume it. It
also delivers time-reversal symmetry for free (see `theory/` assumption A2).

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

