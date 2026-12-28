# Incomplete d-ary trees (`graphs/tree`)

`n` sites of local dimension `q` on the nodes of a `d`-ary tree filled in
breadth-first order (default `d = 2`): site 0 is the root, and each parent in
turn receives up to `d` children until `n` sites are placed, so every `n >= 2`
is defined. One step draws one of the `n-1` edges uniformly at random and
applies a Haar-random two-site gate to it: one step is one gate, and `T` steps
are `T/n` gates per site. We study how fast the second moment of this ensemble
converges to that of a global Haar unitary.

The second moment reduces to a Markov chain on labels in `{0,1}^n`, in two
sectors. *Weak* measures use the *same-sign* sector alone; *strong* measures
take the worse of that and the *mixed* sector
(`theory/convergence_notions.tex`). The tree is not vertex-transitive, so the
worst query depends on the site: for strong additive error it is at a leaf.

## Results

Leading depth in gates per site at `q = 2`, as `n -> infinity` at fixed error
`eps`. "Numerical" means the constant is computed, with no closed form and no
proof. These are the entries of `summary_table/table_data.json`; formulas and
their derivations are in [theory.tex](theory.tex).

| measure | leading depth | status |
|---|---|---|
| spectral gap | `1 - lambda_1 = 0.33777/(n-1)` | numerical |
| anticoncentration | `2.46 ln n` | numerical |
| weak additive, measurable | `1.23 ln n` | numerical |
| weak relative | `2.46 ln n` | numerical |
| strong additive, measurable | `10.65 ln n` | derived given a model of the front; constant numerical |
| strong relative | `3.41 n` for complete trees, `n = 2^k - 1` | best guess between bounds `3.412 n` and `4.104 n` |

`10.65 ln n` is `T/(n-1) = 7.380 log2 n` for a deepest leaf, the
`eps = n^(-y/ln 2)` law of theory.tex at `y -> 0`, extrapolated in the bath
depth of the window chain (the root probe gives `8.05 ln n`).

At `n` other than `2^k - 1` the strong relative coefficient depends on `n`: a
slow mode sits where the last level stops, and the lower bound applied there
runs from 3.41 (`n = 7 mod 8`) to about 3.67 (`n = 1 mod 8`). The upper bound
is the same. For `ln(1/eps) > 2.73 n` (complete trees) strong relative depth is
instead set by the slowest mode.

## Assumptions and range

- Spectral gap: exact small-`p` series (`p = q/(q^2+1)`) through `p^16`, and
  exact or tensor-network values up to `n = 255`.
- Anticoncentration and weak measures: two classes of modes, with rates and
  weights computed numerically and one weight (`omega_inf`) extrapolated.
  Within 3.5% of exact data for `eps <= 1e-3`, `n <= 31`. The additive `ln
  sqrt(n)` growth sets in beyond the exact data (near `n = 126` at
  `eps = 1e-3`).
- Strong additive: exact data for every `n = 4..31` in both sectors at
  `eps = 1e-3`, maximised over single-zero labels. The constant rests on a
  window-chain model of the spreading front. The logarithmic correction is
  unknown but subleading, so it does not affect the coefficient.
  Monte Carlo to tree height 11 (`n = 4095`) gives slopes 4-7% (cover time) and
  9-14% (total variation) below the constant, and rising.
- Strong relative: the lower bound confines the chain to a 31-site subtree. All
  exact data (`n <= 24`) lie in the slowest-mode regime.

## Files

- `theory.tex`: asymptotic formulas, derivations and accuracy.
- `theory_working_notes.tex`, `working_notes.md`: further material and research log.
- `*_tight.md`: compact notes on single topics. `ensemble.py`: definition of one step.
- `shape_lumped.py`, `run_shape.py`: exact strong additive depths by symmetry lumping.
- `mu_gap.py`, `mu_series_exact.py`, `ttn_dmrg.py`: spectral gap.
- `simple/tree_constants.py`, `fast/`: the constants behind the weak-measure formulas.
- `prediction_s.py`, `cwD_lib.py`: window-chain model and its `c(y)`.
- `cover_mc.py`, `count_tv.py`, `count_tv2.py`, `leaf_mc.py`: Monte Carlo checks.
- `subtree_rate.py`: lower bound on strong relative depth. `reference/`, `figures/`: stored output.
- `exploration/`: unmaintained scripts and notes. `../../../notes/audits/tree.md`: review findings.

## Running

From the repository root, with the environment of `environment.yml`. Output goes
to the untracked `results/`.

```sh
python families/graphs/tree/run_shape.py --n 15 --sector mixed   # exact strong additive depth
python families/graphs/tree/mu_gap.py 2 1e-3                     # gap, about 1 s
python families/graphs/tree/mu_series_exact.py 8 inf             # series to p^8
python families/graphs/tree/subtree_rate.py 3                    # strong relative lower bound
python families/graphs/tree/simple/tree_constants.py 3 30 100000 # weak-measure constants, q=3
python -m pytest tests/test_tree_ensemble.py tests/test_tree_shape_lumped.py tests/test_tree_ttn_dmrg.py
```
