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

| file | what |
|---|---|
| `ensemble.py` | the layer rule and the route table. `LAYER_RULE` lives here. |
| `oracle.py` | the definitions-only kernel, the Phase 0 gate's independent side |
| `dense.py` | the generic `2^n` route — **family-independent, marked for promotion** to `shared/solvers.py` |
| `deviation.py` | the additive-gauge deviation route — **family-independent, marked for promotion** to `shared/numerics.py` |
| `lumped.py` | the two lumped chains: the `O(n^2)` pair chain (`n <= 40`) and the `O(n)` shell chain (`n <= 200`). Family-specific by construction. |
| `ladder.py` | the ablation ladder, same-sign: one rung per approximation |
| `phase0.py` / `phase1.py` / `phase13.py` / `all_notions.py` | the staged harnesses; every number in `reference/*.json` names the stage that made it |

**Reach, measured, all inside the 120 s cap:**

| route | reach | what binds |
|---|---|---|
| dense `2^n`, all nine notions, both sectors | `n = 8` | `(n-1)!!` matchings times `4^n` |
| dense `2^n`, one notion, weight-reduced rows | `n = 10` | same |
| pair chain (exact `eps_r`, every row) | **`n = 40`** | the `O(n^4)` DP |
| shell chain (extremal row only) | **`n = 200`** tested | nothing yet |

The lumped routes are stated in **mass coordinates** — class multiplicities
appear only in the Haar reference, never in a readout. For a ratio readout the
`sum_C Pi[C] = 1` guard is *not* sufficient; **detailed balance is the guard
that catches a renormalised wrong reference**, and both are asserted before any
number is read. See `working_notes.md` for the corruption table that
demonstrates each guard firing.

## Notes

