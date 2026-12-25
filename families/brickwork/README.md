# Brickwork circuits

Alternating layers of two-site Haar gates on a line. Two families:

- [open_boundary](open_boundary/README.md): open chain.
- [periodic_boundary](periodic_boundary/README.md): ring, even `n`.

This folder holds the code and data that both use.

## Exact computation

- `compressed.py`: exact propagation for even `n`, using the fact that a covering
  layer leaves each gated pair in one of two fixed distributions.
- `compressed_run.py`, `compressed_agg.py`: maximum over all labels in chunks,
  and merging of the chunks.
- `exact_push.py`, `exact_push_agg.py`: dense exact data at larger sizes, run in
  chunks, and merging.
- `cycle_driver.py`: applies the alternating layers to a dense state.
- `curves.py`, `_phase1_driver.py`: depth curves for small `n`.

## Matrix-product-state route (truncated, not exact)

- `tn.py`: the propagation engine.
- `tn_curves.py`: depth curves, and comparison with the closed form of Belkin,
  Allen and Clark (arXiv:2510.23726).
- `_tn_driver.py`: the runner behind each family's `tn_phase.py`.

## Data and figures

- `exact_results/compressed/`: merged exact curves, maximum over all labels, for
  both families (`merged_<boundary>_n<n>_<sector>.json`), and single-label runs
  at `n = 44, 48, 52`. "same" and "mixed" name the two sectors (weak measures use
  the first; strong measures use both).
- `exact_results/cal/`, `exact_results/val/`: calibration and validation runs.
- `figures/`: figure comparing the error measures for both families.

## Mathematica notebooks

Both derive the leading (`j = 1`) one-domain-wall mode on the open chain:

- `m01_08_alpha_simplification.nb`: its amplitude at the label `[1 0 ... 0 1]`
  (weak relative error).
- `m01_08_alpha_simplification_collisions.nb`: its amplitude for the collision
  probability (anticoncentration).

The sum over all modes is in
[open_boundary/wall_band_notes.md](open_boundary/wall_band_notes.md).
