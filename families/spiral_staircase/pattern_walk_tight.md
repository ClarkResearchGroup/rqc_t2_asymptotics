# PATTERN walk -- spiral_staircase (tight)

Family: the star (hub 0, leaves 1..n-1), one Haar gate per layer on spoke (0, 1 + t mod (n-1)).
T counts gates, and a period is n-1 gates. Equivalent up to output relabeling: the helix,
where gate t acts on ring bond t mod n. Steps S1-S9 follow
`notes/process/PATTERN.md`; its assumption labels A1-A7 are used below. Tags: [D] derived (formal), [N] numerical exact, [F] fitted, [H] heuristic, [C] conjectured
closed form. c(q) = 2 ln((q^2-q+1)/q), w = q/(q^2+1), p = q^2/(q^2+1), s = (q-1)/(q+1).

## S1. Set up
- **done.** Kernels in both sectors (shared `edge_kernel`); 1 gate per depth unit; per-gate
  co-moving operator K (`comoving_step`), with M_t = K^t R^-t.
- **done.** A1 holds up to a leaf reflection. Oracle check at q=2, n=4,5 only. At q=3,
  A1 is assumed for the strong notions.
- **open.** A4, A6, A7 are not checked. Same and mixed spectra agree to 1e-10 at n<=18.

## S2. Exact data
- **done.** Dense 2^n, all nine notions: q=2 n<=12, q=3 n<=12. Helix single-row
  propagation: q=2 n<=30 for rows 0 and (1<<n)-2. No symmetry reduction (only Z_{n-1}).
- **done.** Local-rate test. The weak notions are flat. The strong notions drift: a band of
  nearly degenerate modes (mixed sector, mu_2 -> mu_1), treated in S6.
- **done.** q=3 helix rows n=13..24, for row 0 (same sector) and the probe row (mixed sector).

## S3. Worst label [N]
| cell | a* | ties | runner-up | range |
|---|---|---|---|---|
| anticoncentration | label 0 (definition) | - | - | - |
| weak relative | row = col = label 0 (same sector) | 2 | 0.58 -> 0.88 | q=2,3: all labels n<=16, contenders to n=20 |
| weak additive | label 0 (same) | 2 | 0.61 -> 0.85 | same |
| strong additive | (1<<n)-2: hub 1, one non-identity Pauli on the last leaf (mixed) | 1 | 0.64-0.99 (q=3: n mod 3 pattern) | same |
| strong relative | a single-non-identity row (which leaf cycles over a period), paired with a single-non-identity column at another leaf | 1, or up to n-1 exact ties | 0.54-0.96 | same |

- At q=3, row 0 is the weak argmax only at late depth (early-depth deviation up to 3e-2).
- The weak runner-up ratio climbs with n (0.88 at n=20). The margin shrinks, but the winner is unchanged through n=20.
- Strong-relative ties are exact: every row whose non-identity leaf the sweep has not reached since its last pass has the same value. The tie count falls by one per gate across the period.
- Rank-1 argmax read from the eigenvectors (S5) agrees, n<=20: max|R_1| and max|L_1/pi| sit at
  label 0 (same sector) and at the single-non-identity labels (mixed sector).

## S4. Structure
- **done [D].** Free fermions. In the Walsh/permutation basis every gate is
  lim exp(beta X), with X = -n_b + w M c_b quadratic and X^2 = -X, so the helix kernel
  is Gaussian.
- **done [N].** The two-wall block's eigenvalues equal products of distinct single-wall
  eigenvalues with antiperiodic wrap, to 1e-14 (q=2,3, n<=20). Code: `free_fermion.py`.

## S5. Gap, then amplitude
- **gap, done [D].** lambda_1 = |mu*|^2, with mu* the top root of mu^(n-2)(mu-w) = -w;
  exact at every n.
  - Expansion: n ln(1/lambda_1) = c + c delta/n + A/n^2 + O(n^-3), with
    delta = (q-1)^2/(q^2-q+1) and A = c delta^2 + w(pi^2 - gamma0^2)/(1-w)^2.
  - Checked against dense/Arnoldi to 1e-14, q=2,3,4.
- **amplitudes, done [N]** (`s5_amplitudes.py`). Left and right eigenvectors are evaluated at
  a*, both sectors, q=2 n<=20 and q=3 n<=18.
  - anticoncentration: c_1(0) = R_1(0) f(0) proportional to n^2 (q=2: c_1/n^2 = 0.0495 -> 0.0475).
    Power 2 = two walls at independent positions [D].
  - weak relative: rank 1 equals anticoncentration, since max|R_1| = |R_1(0)| and max|f| = |f(0)|.
  - weak additive: A = |R_1(0)| E_pi|f| is linear in n (slope 0.142 at q=2, 0.227 at q=3).
    Power 1 = sqrt(c_1) times E_pi|u| -> const [D, as on the cycle].
  - strong relative: R_1(probe) max|f| ~ q^(2n)/n^4. The fit gives base ln 9 = 2.197 at q=3
    (q=2: 1.42 vs ln 4 = 1.386). The base is 1/pi(extreme column) per site, [D] through the return
    probability (S7). The n^-4 is [F] and describes the slowest mode, i.e. eps -> 0 at fixed n.
  - strong additive: A ~ e^(0.47 n) with an additive readout. This is handled
    through the spreading of the operator front (S7).

## S6. Mode count
- Same sector, label 0. D_2 -> 0 (0.12 at n=20, q=2), but |c_2/c_1| is 1e-3..1e-2
  (selection rule), so rank 1 is accurate at n<=20 (S9).
  - Working order n -> inf at fixed eps: T ~ ln n sweeps << n^2, so the relative-momentum
    band is unresolved. Sum it: free wall pair, rate mu_s^2 (root of mu^(n-2)(mu-w) = +w),
    amplitude C(n,2) s^2.
  - s is [N] by column transfer matrix to 1e-7 at q=3,4; [C] exact.
- Mixed sector, probe row. mu_2 is real with D_2 = 0.03 and |c_2/c_1| ~ 0.8-0.95: a band.
  This affects only the O(n ln n) term of strong relative.
  - n -> inf at fixed eps: m = T/n ~ n sweeps << n^2, so the band is unresolved. Return
    probability of the support: m^-3/2 (length) times m^-1/2 (position), so the amplitude is
    q^(2n)/n^2 [H].

## S7. Assembled T (order: n -> inf at fixed eps, then small eps). Leading T/n:
| cell | T/n | status |
|---|---|---|
| gap r | c(q) | [D] |
| anticoncentration | (2/c) ln n + ln(1/eps)/c + ln(s^2/2)/c | leading [D], constant s [N/C] |
| weak relative | = anticoncentration | [D] at rank 1, argmax [N] q=2,3 |
| weak additive/measurable | (1/c) ln n + ... | power [D], constant [N] (rank-1 A slope) |
| strong additive/measurable | n q^2/(q^4-1): front, T = n^2/v + z_eps sqrt(D/v^3) n^1.5 + O(n) | v, D [D] (MC: v to 3e-4 at q=2,3; D ~ 20.3 at q=2); cover time -> error argued, not proved |
| strong relative | (2 ln q/c) n - (2/c) ln n + ... | leading [D], upper side uses a norm bound [N]; ln n term [H] |

- Fronts [D]. A site of a non-identity pair is non-identity after the gate with probability p,
  whatever the interior is. Per sweep the right end moves G-1, P(G>=k) = p^k, mean v_R = q^2-1; the
  left end moves 1-G' outward, P(G'>=k) = (1-p)^k, mean v_L = 1-q^-2. v = v_R + v_L,
  D = q^2(q^2+1) + (q^2+1)/q^4 = 20.3125 at q=2.
- Strong relative, lower side [D]. min_z E z^(G-G') = p(1-p)/(1-w)^2 = (w/(1-w))^2 = e^-c at z = 1/q:
  return to one site costs e^(-cm) up to a power of m, over pi ~ q^(-2n).
- Strong relative, upper side, all labels. |K/pi-1| <= ||M^m-Pi||_{L2(pi)} / sqrt(pi(x)pi(y)). The norm is
  <= 1.03 e^(-cm) at q=2, n<=14 and <= 1.15 e^(-cm) at q=3, n<=12 [N]. All label pairs, q=2, n=5..10:
  max|K/pi-1| <= 0.150 * 4^n (4/9)^m [N].

## S8. Finite-size
- The gap's 1/n and 1/n^2 terms are [D].
- Anticoncentration: the asymptotic form is 13-16 gates long at n=10..30, i.e. O(1/n) per site [N].

## S9. Compare
- **done (q=2).** The rank-1 top-mode form T = ln(c_1(n)/eps)/ln(1/lambda_1(n)), with exact
  c_1 and lambda_1 and nothing fitted, matches exact T to <0.35 gates at n=10..20,
  eps=1e-2 and 1e-3, for anticoncentration and weak additive.
- Ablations: the band-summed free pair is -8..-13 gates; leading-only is -13..-16 gates.
  Both residuals are flat in n.
- Strong additive: cover-time quantiles match exact T at n=12, 20.
- **done (q=3, n=13..24).** Nothing refitted:
  - Rank 1 with exact eigenvectors: anticoncentration within 0.8 gates; weak additive within 1.5 gates;
    strong relative within 4%.
  - The asymptotic anticoncentration form is within 3.4-5.3 gates.
  - Strong additive: the cover-time quantile equals the exact T to the gate (n=13..24). The mean cover
    time per n^2 goes 0.140, 0.127, 0.119, 0.115 at n=60..480, towards 1/v = 0.1125 (q=2: 0.2695 at
    n=480 vs 4/15). The exact L1 / P(not covered) ratio drifts 1.29 -> 1.61 over n=13..24 at q=3
    (1.15 at q=2); this affects only the n^1.5 term.
- **done (q=2, eps=1e-2).** Strong relative, evolving only the two ends of the support (matches the exact
  probe row to 1 gate at n=14,16,18): T/n^2 = 1.525, 1.564, 1.619, 1.653, 1.669 at n=20, 40, 80, 160, 240.
  With the leading coefficient fixed, n=20 -> 240 gives a term -(2.0/c) ln n in T/n.

## Open
- Proofs: s = (q-1)/(q+1) (no dressing); cover time -> strong additive error; ||M^m-Pi|| = O(1) e^(-cm);
  the strong-relative ln n term.
- The weak-notion winner margin shrinks with n; it is checked only to n=20.
