# Frozen prediction: growth of ln A1(root) on complete binary trees

Frozen 2026-09-24, before any n >= 63 amplitude data exist. Code: `prediction_s.py`,
`prediction_theta.py`.
Labels: **D** derived from a, b, mu; **H** heuristic; **M** measured on exact
small-tree spectra computed from a, b (not amplitude data).

## 1. Per-edge law

The front_bath2 window chain is treated as a Markov-additive process:
E[e^{sT_k}] ~ rho(s)^k, rho = Perron root of (-T-s)^{-1}A. Correlations along a
path are exact within the model. D=1, w=6 (4096 states):

| q | mu | r(w=1..6) | s* | v* | mu v* (D) | Lambda(mu) (D, model) |
|---|---|---|---|---|---|---|
| 2 | .33777 | .446 → .332 | .258 | 5.563 | 1.879 | 1.85, 2.07, 2.30, 2.69, inf |
| 3 | .55231 | .679 → .586 | .423 | 3.703 | 2.045 | 2.352 (converged) |
| 4 | .67173 | .796 → .728 | .501 | 3.218 | 2.161 | 2.494 (converged) |
| 8 | .84971 | .941 → .917 | .592 | 2.806 | 2.384 | 2.995 (converged) |

mu(8) is from ttn_dmrg.py (n=31 and 63 agree to 2e-9). s*, v* and mu v* are
stable to 1e-3 in w and to 0.5% from D=1 to D=2. The tail rate r is not
converged: it falls with w and rises with D.

**The true tail is resonant, r = mu (M).** The exact decay rate of P(v not yet
hit) on complete trees matches mu_n at deep v. At n=15, for a leaf v and q=2/3/4/8, it is
0.33366/0.55182/0.67164/0.84971, against mu_15 = 0.33306/0.55167/0.67161/0.84971.
At n=7, q=2, it is 0.3346, which is below mu_7 = 0.3443. The next Dirichlet
eigenvalue is ν2 = 0.404/0.644/0.771/0.932, the chain's second band. So a stuck
front is the slow mode itself, and E[e^{mu τ}] is not A1: at n=15, E[e^{mu τ_leaf}] = 3260 (q=2) and 4.4e4 (q=3), while exact
A1 = 15.4 and 46. At n=7, q=2, it is infinite.

## 2. Regime

A1 is the prefactor of the resonant tail: P(uncovered at t) ≈ C e^{-mu t}. C
sums, over the places the front can get stuck, a stuck weight times
E[e^{mu T_arrive}] along one path. The sum is linear, so it is a first moment
(the averaged regime), whatever s* is. Time stuck in the resonant mode earns
nothing, since it is slow-mode decay. So the growth is ln2 + ln φ_nr(mu), with
the resonant channel removed from φ.

Bounds on that growth:
- **Upper bound (H):** put all non-resonant weight at ν2 (the stage model), or
  use the window Λ(mu), whichever is smaller.
- **Lower bound (H):** mu v*.

The bracket cannot be narrowed yet: φ_nr has signed spectral weights near ν2,
so dropping the resonant mode gives unstable, even negative, values.

**Typical regime tested:** its Bramson term (coefficient 3mu/(2s*) =
1.96/1.96/2.01/2.15, D) predicts 15→31 increments of 1.31/1.48/1.58, against
exact 2.31/2.13/2.20. Disfavoured. The averaged regime has no log term.

## 3. Prediction (frozen; central = bracket midpoint, H)

The increment is the same at every doubling. Error = ± bracket half-width,
plus 0.1 finite-size drift on 31→63. Absolute values are anchored at exact
n=31 (an anchor, not tuning).

| q | s range [mu v*, upper] | s(q) = per-doubling increment 31→63→127→255 | ln A1 n=63 | 127 | 255 | leaf incr. (H) |
|---|---|---|---|---|---|---|
| 2 | [1.88, 2.50] | 2.19 ± 0.31 | 7.23 ± .41 | 9.42 ± .72 | 11.61 ± 1.03 | 3.4 ± 0.9 |
| 3 | [2.05, 2.35] | 2.20 ± 0.15 | 8.16 ± .25 | 10.36 ± .41 | 12.56 ± .56 | 3.4 ± 0.6 |
| 4 | [2.16, 2.49] | 2.33 ± 0.17 | 9.08 ± .27 | 11.41 ± .44 | 13.74 ± .61 | 3.6 ± 0.7 |
| 8 | [2.38, 3.00] | 2.69 ± 0.31 | no trusted n=31 anchor | – | – | 4.3 ± 1.0 |

Leaf = root + climb term in [mu/speed, upper − ln2]. Bracket ends are not
rigorous; add ±0.1 for a 90% band.

## 4. θ (exact, q=2, n=7/15)

θ = P_tilt(Z>φ0) − π(Z>φ0), with π(Z>φ0) = 0.18/0.21.
Whether Z > φ0 depends mostly on how many zeros the label has:
- **Count part.** The tilt shifts that binomial by the QSD hole size
  (E_Q|H| = 2.18/2.56): 0.40/0.28 of θ = 0.54/0.47, decaying like E|H|/√n.
- **Position part** (where the zeros sit): 0.14 → 0.20, and growing.

**Scenarios for s(q):**
- If the position part saturates, θ stays bounded and adds nothing to s.
- If θ decays like e^{−κh}, s is reduced by κ, which is ≤ 0.35 (the pure count
  mechanism). The measured κ is 0.13–0.26.

No front-configuration identification fit.

## 5. Sanity checks (n ≤ 31, not used for tuning)

| q | exact incr. 7→15, 15→31 | inside the bracket? |
|---|---|---|
| 2 | 1.87, 2.31 | 2.31 yes; 1.87 is 0.01 below |
| 3 | 2.28, 2.13 | yes, yes |
| 4 | 2.39, 2.20 | yes, yes |

Disclosure: I had read ttn_dmrg_tight.md's unconverged q=2, n=63 range
(7.02–7.13). It was not used.

## 6. What would close it

- The non-resonant crossing law's weight near ν2 on a large tree
  (Aut-lumped Dirichlet problems, n=31, depth ≥ 2).
- Whether θ's position part saturates (QSD at n=31).

Word count: 628 (tables excluded, headings included), after two editing passes.
