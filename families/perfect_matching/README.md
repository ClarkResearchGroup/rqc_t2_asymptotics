# Perfect matching (`perfect_matching`)

One layer draws a perfect matching of the `n` sites (`n` even) uniformly from
all `(n-1)!!` perfect matchings of the complete graph and applies an independent
Haar two-site gate to every pair: `n/2` gates per layer. Layers are independent,
so the depth-`T` moment operator is the `T`-th power of one layer. Sites have
local dimension `q` (`q = 2` below). This architecture is also called the
parallel complete graph. It differs from [`graphs/complete`](../graphs/complete/),
which applies one gate per layer.

## Results

Leading depth to reach error `eps`, in gates per site at `q = 2`
(layers = 2 x gates per site). Full formulas, with subleading terms, are in
[`docs/theory/theory.tex`](docs/theory/theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `lambda_* = 0.4 + 1/(n-1)` per layer; rate `r = 2 ln(5/2) = 1.83` per gate per site | derived; two inputs checked numerically |
| anticoncentration | `0.55 ln n` | derived; argument not rigorous |
| weak additive, measurable | `0.27 ln n` | derived; argument not rigorous |
| weak relative | `0.55 ln n` | as anticoncentration; worst label found numerically |
| strong additive, measurable | `1.34 ln n` | derived asymptotically; no fitted constant |
| strong relative | `0.76 n` | leading term derived; one fitted constant at order `1/n` |

"Derived" means an asymptotic argument, not a proof.

## Assumptions and range

- The formulas rest on a dominant eigenvector (or a resummed set of modes) and a
  worst-case label. The label is found by exhaustive numerical search, not proved.
- Anticoncentration: amplitude checked for `n = 64` to `1024`, decay rate to
  `n = 200`. The local slope in `ln n` is still rising at `n = 200` (0.92 against
  the predicted 1.09 at `eps = 1e-2`).
- Weak additive: checked for `n = 8` to `1024`; worst label searched for every
  even `n` from 4 to 80 (`n = 4` is an exception).
- Weak relative: anticoncentration equals the relative error beyond a few layers,
  checked for `n = 6` to `64` (`n = 4` is an exception).
- Strong additive: worst label searched over all Pauli supports to `n = 100`
  (`T <= 40`). The exact chain for the worst label reaches `n = 4096`. The
  closed form has been compared with its implicit depth equation to `n = 1e6`.
- Strong relative: worst label searched over all label pairs for `n <= 12`;
  formula checked for `n = 128` to `1024`, `q = 2, 3`.

## Prior work

Dalzell, Hunter-Jones and Brandao, "Random quantum circuits anti-concentrate in
log depth" (arXiv:2011.12277), suggested the parallel complete graph as a
candidate for the fastest anticoncentration.

## Files

Documents, in `docs/`:

- `theory/theory.tex`: the formulas, their derivations and their accuracy.
- `theory_working_notes/theory_working_notes.tex`: further derivations,
  structure and open questions.
- `formulas.md`, `addstrong_T_equation_notes.md`: working compilations of the formulas.
- `optimizations.md`: how the exact computations are made fast.
- `working_notes.md`: the research log.
- `old_pcg_theory_notes/`: an earlier write-up, kept for its derivations.

Code:

- `ensemble.py`: definition of the layer. `oracle.py`: independent small-`n` check.
- `dense.py`, `recursion.py`, `rows.py`, `deviation.py`, `spectral.py`: exact
  computations on all `2^n` labels (to `n = 14`) and the gap.
- `lumped.py`: exact reduced chains, same-sign sector.
- `mixed_chain.py`, `stab_chain.py`, `block_chain.py`: exact reduced chains,
  mixed sector (strong measures).
- `anticon.py`, `ladder.py`, `lamstar.py`, `addstrong_deep.py`, `residuals.py`:
  comparison of the formulas with exact data.
- `phase0.py`, `phase1.py`, `phase13.py`, `all_notions.py`, `crosssector.py`,
  `extremal_row.py`: validation and worst-label searches.
- `support_audit.py`, `figures.py`, `cap.py`: a numerical-threshold check, a
  plot, and the run-time cap.
- `reference/*.json`: recorded results. `figures/`: the figures in `theory.tex`.

## Running

From the repository root. Each script takes a stage name and prints the list if
it is missing. Stages rewrite the corresponding files in `reference/` or `results/`.

```
python -m families.perfect_matching.phase0 asserts
python -m families.perfect_matching.anticon depth
python -m families.perfect_matching.ladder table
python -m families.perfect_matching.mixed_chain additive_strong
python -m families.perfect_matching.addstrong_deep gate
python figures/form_pm.py
python -m pytest tests/test_pm_depth_series.py
```
