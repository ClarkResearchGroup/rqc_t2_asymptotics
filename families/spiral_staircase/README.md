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

PATTERN S2 done (exact dense, `n = 4..12`, both sectors, `q = 2`); S5 gap rate derived and checked. No `LABEL_CLAIM` yet; amplitudes (S5), truncation (S6) and depth forms (S7) open.

| | | status / verified at |
|---|---|---|
| **gap** | per gate, `n ln(1/mu_1) -> c(q) = 2 ln((q^2-q+1)/q)` (`0.8109` at `q=2`; random star `1-q^-2 = 0.75`), with `1/n` coefficient `c (q-1)^2/(q^2-q+1)` | formal (domain-wall renewal, `theory.tex`); fit to exact spectra `n <= 20-22`: `c = 0.8114(5), 1.6946(2), 2.3570(3)` at `q = 2,3,4` |
| `1/n^2` term | walls annihilating on contact; coefficient `-> pi^2 w/(1-w)^2`, `w = q/(q^2+1)` | heuristic; measured coefficient `8-20%` above it at `n <= 22`, decreasing |
| sectors | `same` and `mixed` spectra identical | to `1.4e-10`, `n <= 18` |
| A1 | holds (transposed word = spiral relabeled by a leaf reflection) | oracle, `n = 4, 5` only |
| strong-notion sector | mixed, every `n` and `eps` | `n = 4..12` |
| vs random star | depths `10-25%` shorter at `n <= 12` (`T_spiral/T_star` at `eps=1e-2`, `n=12`: `0.76-0.91` by notion), ratio rising with `n` | exact dense |
| argmax labels | weak notions: label 0 (`n >= 9`); `additive_strong`: hub 1, leaves `1...10` (weight-1 Pauli on the last leaf), tie count 1; `relative_strong` row moves between leaves | measured, `n <= 12` |
| local rate (S2) | flat for the four weak notions; slow drift for `additive_strong`, clear drift for `relative_strong` at `eps >= 1e-3` | `n = 12` |

## Files

- `notions_all.py` -- S2 exact dense data, all nine notions (`results/notions_all*.json`, gated `reference/notions_all.json`)
- `spectrum.py` -- per-gate spectrum of `K`, both sectors, `q = 2,3,4` (`results/spectrum.json`)
- `ensemble.py` -- definition, `layers`, `apply_gates`, `helix_apply_gates`, `apply_helix_relabeling`, `comoving_step`, `routes`
- `theory.tex` -- definition, the two identities, the gap derivation
- `theory_working_notes.tex`, `working_notes.md` -- notes
- `optimizations.md`, `auditor_suggestions.md` -- stubs
