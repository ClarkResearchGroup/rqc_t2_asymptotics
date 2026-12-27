# Sketch: the hypercube's strong additive coefficient is at least 1.2756

**Status: proof sketch, 2026-12-27. Not written out in full and not reviewed.** No table
entry or status relies on it. Two AI agents, each asked to refute the claim, found the two
versions below separately. A third pass checked only step 4 of version A.

## Claim

Take `n = 2^m` qubits on the hypercube, `q = 2`, one Haar gate per step on a uniformly
random edge. For any fixed `eps < 2` (L1 distance), strong additive error needs at least
`(1.2756 - o(1)) ln n` gates per site. The complete graph has `1.25 ln n`, so the two
coefficients differ. The bound proved so far is `0.979` (`thm:hcsandwich`(iv) in
`theory_working_notes.tex`).

The sketch gives no upper bound, and does not give the table's `1.282`.

## Setting

Time `t` is gates per site. Each site is empty (identity) or occupied. A gate on a pair
that is not all empty leaves it as 11, 10, 01 with probabilities 3/5, 1/5, 1/5. The
stationary law is close to independent sites occupied with probability 3/4. The run
starts from one occupied site `v`. One starting label is enough, since strong additive
error is a maximum over labels.

## Where the number comes from

By linear domination, a site at distance `k` from `v` is occupied at time `t` with
probability at most

    u_k(t) = exp(1.2 t) p^k (1-p)^(m-k),    p = (1 - exp(-3.2 t/m)) / 2.

Let `t1(xi)` be the time, in units of `ln n`, at which `u_k = 1` for `k = xi m`, and let
`h` be the binary entropy in bits. That shell has about `n^h(xi)` sites, almost all still
empty just before `t1`. The excess of empty sites then decays at rate at most 1.2, and
stays visible until it falls to `sqrt(n)`. So

    K >= max over xi of  t1(xi) + (h(xi) - 1/2) / 1.2.

The maximum is at `xi = 0.5656`: `t1 = 0.86929`, `h = 0.98754`, `K >= 1.27557`. The shell
`xi = 1/2` alone gives `0.8475 + 0.4167 = 1.2642`, already above 1.25. The complete graph
gives `0.8333 + 0.4167 = 1.25` by the same count.

The difficulty is that rare slow starts inflate the mean excess, so a bound on the mean
does not by itself bound the L1 distance. Both versions control typical runs instead.

## Version A: coupling and duality

1. **Coupling.** Use the same edge and the same output pattern in every copy whose pair is
   non-empty. This preserves inclusion of occupied sets.
2. **Comparison run.** Let `S` start from `{v}` and `S'` from the stationary law
   conditioned on `v` being occupied. Then `S` stays inside `S'`, and the law of `S'` is
   at most 4/3 times stationary at all times. So `|S'| = 3n/4 + O(sqrt n)`, and the
   deficit of `|S|` is `Z = |S' \ S|` up to `O(sqrt n)`.
3. **Start.** Just before `t1`, Markov's inequality applied to the number of occupied
   sites in the far shell gives `Z >= (3/4 - o(1)) n^h`, up to powers of `m`, with high
   probability.
4. **Decay.** Trace a site `x` backwards for a time `s`: it is occupied exactly when its
   set of ancestors meets the earlier occupied set. That ancestor set is a biased voter
   process, in which each member adds a neighbour at rate 1.6 and is removed at rate 0.4.
   If the ancestor set is a single site `y` in `S' \ S`, then `x` is in `S' \ S`. Summing
   over `x`, by translation invariance, for any earlier configuration,

       E[Z(t+s)] >= Z(t) Q(s),    Q(s) = P(ancestor set has size exactly 1).

   For fixed `s` and `m -> infinity`, `Q(s)` tends to the birth-death value, which
   behaves like `(9/16) exp(-1.2 s)` for large `s`.
5. **Variance.** Given the configuration at `t`, two sites are independent unless their
   ancestries meet, so `Var Z(t+s) <= m exp(C s) n`. While `Z >= n^(1/2+delta)`,
   Chebyshev's inequality fails with probability `O(m n^(-2 delta))` per step of length
   `s`, and there are `O(ln n)` steps.
6. **Conclusion.** With high probability `Z >= n^(1/2+delta)` up to
   `t = (1.2756 - O(delta) - O(1/s)) ln n`. Counting occupied sites then separates the two
   laws, so the L1 distance tends to 2. Let `delta -> 0` and `s -> infinity`.

**Check first:** the variance bound in step 5, and that `Q(s)` converges as `m` grows.

## Version B: domination by a product law

1. At `t1` the run is contained in the run started from all sites occupied, which is by
   then within `o(1)` of stationary.
2. Replace it by a larger start: independent sites, density 3/4 inside the ball and
   `3/4 (1 - kappa)` outside, plus the few sites outside that were reached early.
3. Under a gate, the centred correlations of empty sites, `a_x` (one site) and `a_xy`
   (pair), map as `a_xy -> 0.15 (a_x + a_y) + 0.6 a_xy` and
   `a_x -> 0.2 (a_x + a_y) + 0.8 a_xy`. They stay non-negative, so the mean deficit decays
   at rate at most 1.2.
4. By duality the covariances are summable, so the variance of the count is `O(n)` at all
   times.
5. The early arrivals change the deficit only by a smaller power of `n`
   (Cauchy-Schwarz). Chebyshev's inequality then finishes as in version A.

**Check first:** step 5, the least worked out. Weighting sites by their expected deficit
instead of counting them should improve the bound to about `1.282`, but the early arrivals
would then have to be controlled with weights.

## Numerical checks made

- `n = 8`, all subsets: duality and stationarity hold to 1e-14, and the inequality of step
  A4 holds for every nested pair at 1, 5 and 20 gates. The correlations of step B3 are
  never below zero beyond rounding.
- Simulation, `m = 8` to `14`, from the product start of B: variance of the count at most
  `0.26 n`, with no growth in `n`.
- Simulations up to `n = 2^20` are consistent with a coefficient above 1.25 but cannot
  separate 1.25 from 1.28.
