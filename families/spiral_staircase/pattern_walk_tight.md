# PATTERN walk -- spiral_staircase (tight)

Family: the star (hub 0, leaves 1..n-1), one Haar gate per layer on spoke (0, 1 + t mod (n-1)).
T counts gates, and a period is n-1 gates. Equivalent up to output relabeling: the helix,
where gate t acts on ring bond t mod n. Steps follow `PATTERN.md` S1-S9. Status as of
2026-11-29. Tags: [D] derived (formal), [N] numerical exact, [F] fitted, [C] conjectured
closed form. c(q) = 2 ln((q^2-q+1)/q), w = q/(q^2+1), s = (q-1)/(q+1).

## S1. Set up
- **done.** Kernels in both sectors (shared `edge_kernel`); 1 gate per depth unit; per-gate
  co-moving operator K (`comoving_step`), with M_t = K^t R^-t.
- **done.** A1 holds up to a leaf reflection. Oracle check at q=2, n=4,5 only. At q=3,
  A1 is assumed for the strong notions.
- **open.** A4, A6, A7 are not checked. Same and mixed spectra agree to 1e-10 at n<=18.

## S2. Exact data
- **done.** Dense 2^n, all nine notions: q=2 n<=12, q=3 n<=12. Helix single-row
  propagation: q=2 n<=30 for rows 0 and (1<<n)-2. No symmetry lumping (only Z_{n-1}).
- **done.** Local-rate test. The weak notions are flat. The strong notions drift: a band
  (mixed sector, mu_2 -> mu_1), sent to S6.
- **open (group computer unreachable 2026-11-29).** q=3 rows n=13..24.

## S3. Worst label [N]
| cell | a* | ties | runner-up | range |
|---|---|---|---|---|
| anticoncentration | label 0 (definition) | - | - | - |
| weak relative | row = col = label 0 (same sector) | 2 | 0.58-0.79 | q=2,3, n=8..14, all labels |
| weak additive | label 0 (same) | 2 | 0.61-0.81 | same |
| strong additive | (1<<n)-2: hub 1, one non-identity Pauli on the last leaf (mixed) | 1 | 0.64-0.99 | same |
| strong relative | row (1<<n)-2; column a different single-non-identity label; the column's position cycles over a period | 1, but 9 at q=3 n=14 (unexplained) | 0.92 | same |

- At q=3, row 0 is the weak argmax only at late depth (early-depth deviation up to 3e-2).
- Rank-1 argmax read from the eigenvectors (S5) agrees, n<=20: max|R_1| and max|L_1/pi| sit at
  label 0 (same sector) and at the single-non-identity labels (mixed sector).
- **open.** Contender sets at n=15..20 (group computer).

## S4. Structure
- **done [D].** Branch (a): free fermions. In the Walsh/permutation basis every gate is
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
    (q=2: 1.42 vs ln 4 = 1.386). The base is 1/pi(extreme column) per site; the n^-4 is [F].
  - strong additive: A ~ e^(0.47 n) with an additive readout. PATTERN sends this to the
    front branch.

## S6. Mode count
- Same sector, label 0. D_2 -> 0 (0.12 at n=20, q=2), but |c_2/c_1| is 1e-3..1e-2
  (selection rule), so rank 1 is accurate at n<=20 (S9).
  - Working order n -> inf at fixed eps: T ~ ln n sweeps << n^2, so the relative-momentum
    band is unresolved. Sum it: free wall pair, rate mu_s^2 (root of mu^(n-2)(mu-w) = +w),
    amplitude C(n,2) s^2.
  - s is [N] by column transfer matrix to 1e-7 at q=3,4; [C] exact.
- Mixed sector, probe row. mu_2 is real with D_2 = 0.03 and |c_2/c_1| ~ 0.8-0.95: a band.
  This affects only the O(n ln n) term of strong relative.

## S7. Assembled T (order: n -> inf at fixed eps, then small eps). Leading T/n:
| cell | T/n | status |
|---|---|---|
| gap r | c(q) | [D] |
| anticoncentration | (2/c) ln n + ln(1/eps)/c + ln(s^2/2)/c | leading [D], constant s [N/C] |
| weak relative | = anticoncentration | [D] at rank 1, argmax [N] q=2,3 |
| weak additive/measurable | (1/c) ln n + ... | power [D], constant [N] (rank-1 A slope) |
| strong additive/measurable | n q^2/(q^4-1): front, T = n^2/v + z_eps sqrt(D/v^3) n^1.5 + O(n) | v [C] (MC to 3e-4, q=2,3), D [N] MC |
| strong relative | (2 ln q/c) n - (4/c) ln n + ... | base [N] q=2,3; n^-4 [F] |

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
- **open.** q=3 comparison (needs the S2 q=3 rows); strong relative against exact beyond n=12
  (rows exist for q=2 n<=30; the -4 ln n term is untested).

## Open
- Proofs: s = (q-1)/(q+1) (no dressing); v_R = q^2-1, v_L = 1-q^-2; the strong-relative base.
- q=3 exact rows and the contender search (group computer unreachable).
- The 9-way strong-relative row tie at q=3, n=14.
