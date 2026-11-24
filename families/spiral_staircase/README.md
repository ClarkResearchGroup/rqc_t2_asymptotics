# spiral_staircase

Star graph with the spokes swept in a fixed cyclic order: one Haar two-site gate per layer, layer `t` on spoke `(0, 1 + t mod (n-1))`. The random star (`graphs/star`) with the randomness in gate placement removed.

**Cell:** `('star', 'alternating_disjoint')` in `shared.registry`. A star has matching number 1, so a disjoint layer is one spoke; the deterministic cycle of single-spoke layers is this family. **Aliases:** `spiral_staircase`, `star_sweep`.

## Definition

Hub = site 0, leaves `1..n-1`. Layer `t` applies one Haar gate on `(0, 1 + (t mod (n-1)))`. One layer is one gate (`s = T`); the schedule has period `n-1`. `layers(n)` returns the cycle `[[[(0,1)]], ..., [[(0,n-1)]]]` (drive it with `families.brickwork.cycle_driver.apply_cycle`). The depth-`T` kernel is an ordered product, not a power. The random star's leaf symmetry `S_{n-1}` is broken to the cyclic `Z_{n-1}`, so the star's orbit/lumped routes do not apply.

## Two exact identities (headline structural facts)

Identity 1 follows from swap absorption: a Haar gate's moment kernel satisfies `G_{ij} = Sigma_{ij} G_{ij} = G_{ij} Sigma_{ij}`. Identity 2 only uses that gate `s` is the rotation of gate 0, `G_(s) = R^s G_{0,1} R^{-s}`.

1. **Helix equivalence.** The depth-`t` spiral kernel equals the depth-`t` kernel of the helical staircase on the `n`-cycle (gate `t` on bond `(t mod n, (t+1) mod n)`) after swapping site axes `(0,1), (1,2), ..., (t-2,t-1)` (mod `n`), in that order.
2. **Co-moving operator.** With `R` the leaf rotation and `K = G_{0,1} R` (`comoving_step`), the depth-`t` kernel is `K^t R^{-t}`. `K` is one fixed per-gate operator; `K^{n-1}` is the period operator.

Verified at `n = 4..7`, both sectors, all `t <= 2(n-1)n`, to 1e-12 (`tests/test_spiral_staircase_ensemble.py`).

## Status

Set up; no PATTERN steps yet. Routes declared: `dense_2n`, `matrix_free_2n`, `definitions_oracle_cycle` (checked at n=4), `helix`. No `LABEL_CLAIM`.

## Files

- `ensemble.py` -- definition, `layers`, `apply_gates`, `helix_apply_gates`, `apply_helix_relabeling`, `comoving_step`, `routes`
- `theory.tex` -- definition and the two identities (stub)
- `theory_working_notes.tex`, `working_notes.md` -- notes
- `optimizations.md`, `auditor_suggestions.md` -- stubs
