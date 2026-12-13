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

PATTERN S2 done (exact dense, `n = 4..12`, both sectors); S5 gap derived; amplitudes and S7 depth forms for the weak notions written out and compared with exact single-row data to `n = 30`. Walked step by step in `pattern_walk_tight.md`. Every cell's leading term is also checked at `q = 3` against exact rows `n = 13..24` (rank-1 forms within 1.5 gates or 4%; strong additive via the cover time, converging to `n^2/v` by `n = 480`). Open: proofs of `s = (q-1)/(q+1)` and of the front speeds. Numbers are `q = 2` unless stated.

| | form | status / verified at |
|---|---|---|
| **gap** | exact: `lambda_1 = |mu*|^2`, `mu*` the top root of `mu^(n-2)(mu-w) = -w`; `n ln(1/lambda_1) = c + c delta/n + A/n^2 + O(n^-3)`, `c(q) = 2 ln((q^2-q+1)/q)` (`0.8109`; random star `0.75`), `delta = (q-1)^2/(q^2-q+1)`, `A = c delta^2 + w(pi^2 - gamma0^2)/(1-w)^2` | [D] free fermions (PATTERN S4(a)); equals dense/Arnoldi to `1e-14`, `q = 2,3,4` |
| **anticoncentration = relative_weak** | `T ~ (n/c)[2 ln n + ln(1/eps) + ln(s^2/2)]`, `s = (q-1)/(q+1)`; amplitude power 2 (two walls) | power [D]; `c_1 ~ n^2` from exact eigenvectors at `q = 2, 3`; `s` numerical (column transfer matrix); rank-1 form with exact `c_1`, `lambda_1` matches exact `T` to `< 0.35` gates (`q = 2`, `n = 10..20`) |
| **additive_weak = measurable_weak** | `T ~ (n/c)[ln n + ln(1/eps) + K]`: rank-1 additive amplitude `|R_1(0)| E_pi|L_1/pi|` is linear in `n` | power [D] (`sqrt(c_1)` times an `O(1)` mean); slope numerical (`0.142` at `q = 2`, `0.227` at `q = 3`); rank-1 matches exact `T` to `< 0.35` gates |
| **additive_strong = measurable_strong** | `T = n^2/v + z_eps sqrt(D/v^3) n^(3/2) + O(n)`, `v = (q^4-1)/q^2` (`15/4`), so `T ~ q^2 n^2/(q^4-1) = 0.267 n^2`; `z_eps = Phi^-1(1-eps)`, `D ~ 20.3`. Mechanism: the readout is P(operator support has not yet covered the ring); the right front rides the sweep (`v_R = q^2-1`), the left front creeps (`v_L = 1-q^-2`) | `v` numerical (front-window MC, `3e-4`, `q = 2,3`), closed form conjectured; P(not covered) quantiles match exact `T` at `n = 12, 20` (and `30` to MC noise); `D` MC; argmax row measured `n <= 12`, assumed above |
| **relative_strong** | `T ~ (2 ln q/c) n^2 - (4/c) n ln n + O(n)`, `1.71 n^2` at `q = 2` | base `q^2` from exact eigenvectors at the extreme labels (`q = 2, 3`); `n^-4` prefactor [F]; rank-1 within `3%` of exact `T`, `n = 10..20` |
| sectors | `same` and `mixed` spectra identical; strong notions set by mixed | `1.4e-10`, `n <= 18`; `n <= 12` |
| A1 | holds (transposed word = spiral relabeled by a leaf reflection) | oracle, `n = 4, 5` |
| **vs random star** | spiral faster at small `n`, slower asymptotically: `ln n` coefficients `2/c = 2.47` vs `1.33` (anticoncentration), `1/c = 1.23` vs `0.67` (additive_weak); `n^2` vs `n ln n` (additive_strong). Exact crossover (`eps = 1e-2`): anticoncentration `n ~ 19`, additive_strong `n ~ 14`; additive_weak predicted `n ~ 140` (`~200` at `1e-3`) | exact rows `n <= 28` both families; additive_weak crossover extrapolates the [F] form |

Why the spiral loses: its slowest object is a pair of domain walls, which can sit anywhere, giving an `n^2` amplitude where the random star's single-site mode gives `n`. Its rate per gate is better (`0.811` vs `0.75`) because every leaf is hit once per period, so there is no coupon-collector wait. For `additive_strong`, a low-weight operator spreads only from its two fronts, `(q^4-1)/q^2` sites per sweep in total, so covering the ring takes `n/v` sweeps (`n^2/v` gates); in the random star the hub picks the operator up from any infected leaf, giving `n ln n`.

## Files

- `notions_all.py` -- S2 exact dense data, all nine notions (`results/notions_all*.json`, gated `reference/notions_all.json`)
- `row_exact.py` -- exact single-row propagation in the helix picture, `n <= 30` on the group computer (`results/row_exact.json`)
- `column_tm.py` -- infinite-`n` column transfer matrix for the anticoncentration amplitude `a`
- `pattern_walk_tight.md` -- the PATTERN S1-S9 walk, cell by cell (tight)
- `free_fermion.py` -- S4(a): free-fermion check and the exact gap root
- `s5_amplitudes.py` -- S5/S6: left and right eigenvectors at the worst labels (`results/s5_amplitudes.json`)
- `labels_s3.py` -- S3: worst labels over all `2^n` rows
- `front_speed.py`, `cover_time.py` -- front speeds and cover-time quantiles for `additive_strong` (Monte Carlo, light)
- `spectrum.py` -- per-gate spectrum of `K`, both sectors, `q = 2,3,4` (`results/spectrum.json`)
- `ensemble.py` -- definition, `layers`, `apply_gates`, `helix_apply_gates`, `apply_helix_relabeling`, `comoving_step`, `routes`
- `theory.tex` -- definition, the two identities, the gap derivation
- `theory_working_notes.tex`, `working_notes.md` -- notes
- `optimizations.md`, `auditor_suggestions.md` -- stubs
