# Open brickwork, same-sign sector: the single-wall band

Reconstructed 2026-10-18 from the hand derivation in
`../m01_08_alpha_simplification.nb` (label `[1 0..0 1]`) and
`../m01_08_alpha_simplification_collisions.nb` (collision probability). The
notebooks hold the j=1 term. Summing the band is new here. Check script:
`wall_band.py`.

## Derivation

- Basis A pairs `(2k,2k+1)`; layer 1, 3, ... gates them. After an A layer the
  state lies in the span of pair-product permutation states. The one-wall states are
  `v_k = S^{2k} I^{n-2k} + (I<->S)` for `k = 1..m-1`, `m = n/2`, and `v_0` is the Haar state.
  Gram matrix: `<v_i|v_k> = 2(q^{-2|i-k|} + q^{2|i-k|-n})`.
- A Haar gate on a pair holding a wall gives `q/(q^2+1) (II + SS)`, so the wall
  hops one site left or right. Walls are never created. They are absorbed at
  the ends (sites 0, n-1 idle on B layers). Two layers act on the
  coefficients as `a_k -> h^2 (a_{k-1} + 2a_k + a_{k+1})`, `h = q/(q^2+1)`, with
  Dirichlet ends. So the eigenvectors are exactly `a_k = sin(pi j k/m)`,
  orthogonalised against `v_0`, with `mu_j = 2q/(q^2+1) cos(pi j/n)` per layer.
  This is checked numerically: the modes are G-orthogonal to 1e-15.
- At odd T, `K^T(x,x)/K_Haar - 1 = sum_j mu_j^{T-1} A_j`. Here `A_j` is the normalised
  eigenvector squared at the label (PATTERN 18–19), `(c.a)^2 / (a^T G a) / (c_0^2/G_00)`.
  The readout overlaps are `c_k = 1` for all k (anticoncentration) or `c_0 = 1, c_k = -1`
  (`[1 0..0 1]`: ends antisymmetric). Only odd j contribute.
- Closed form, up to O(q^-n), with `w = 2 pi j/n`:
  `A_j = n N cot^2(w/2) / [m (m(q^8-1) - 2m q^2(q^4-1) cos w - 2q^4(1 - cos 2w))]`.
  Here `N = (q^2-1)^4` (anticoncentration) or `((q^2+1)^2 - 4q^2 cos w)^2` (leader).
  At small w, `A_j -> 4(q^2-1) n / (pi^2 (q^2+1) j^2)`, the same for both labels.
- Multi-wall modes decay as products of `mu`s, so they enter at O(eps^2).

## The two orders of limits (PATTERN 2–3)

- **eps -> 0 at fixed n** (`ln(1/eps) >> n^2`): only j=1 survives. This is the
  paper's form, `T = [ln(n/eps) + ln(2(q^2-1)/(pi^2 q))] / ln(1/mu_1)`, which at q=2 is
  `4.4814 ln(0.30396 n/eps)`.
- **n -> inf first** (`ln(1/eps) << n^2`, which includes `eps = n^-y`): all odd j with
  `j << n/sqrt(T)` are degenerate to `O(T/n^2)`, and `sum 1/j^2 = pi^2/8`:

  `T = [ln(n/eps) + ln((q^2-1)/(4q))] / ln((q^2+1)/(2q)) - 2 sqrt(2/pi) sqrt(T) / (n ln((q^2+1)/(2q))) + O(eps)`

  At q=2 this is `4.4814 ln(0.375 n/eps)`. It lies `ln(pi^2/8)/ln((q^2+1)/(2q))` above
  the paper's form: **0.941 layers at q=2, 0.411 at q=3**. This explains the
  residual that the theory working notes and STATUS item 19 report as growing
  with n and unexplained.

## Verification (q=2 unless stated; exact = compressed float64)

- Exact compressed data, n=18–36, max over all labels, odd T from 41 to about 100:
  the band agrees to ≤3e-4 relative, a gap that scales with eps (two-wall). With
  j=1 alone the error reaches 0.64% at n=36. The match also confirms the argmax
  `[1 0..0 1]` class at these n.
- Single-label exact runs, n=44, 48, 52: these cover anticoncentration and the leader.
  Odd T agrees to 1e-4 at eps ~ 1e-3. Even T is off by 5e-4 (anticoncentration)
  and 7e-3 (leader); the formula is for odd T only.
- Overnight MPS, q=2 n=320–1536 and q=3 n=96–256, eps=1e-6: the band agrees to
  ≤0.006 layers, inside the runs' own rtol error. The closed asymptotic form above
  agrees to ≤0.014 layers.

## additive_weak from the same band (L1 readout)

- Label functions. Every product of I/S is diagonal in the sym/antisym label
  basis. A one-wall state therefore reads `x(a) = 2 P_k(z)` on even-|a| labels,
  where `z_p = +-1` is the parity of A-pair p and `P_k = prod_{p<k} z_p`.
  Odd-|a| labels see nothing in this block. Under the Haar row `pi` (proportional
  to Tr Pi_a on even |a|), P is a ±1 Markov chain. Each z_p flips with weight
  `(q^2-1)/(q^2+1)`; the chain starts at `P_0 = 1` and is bridged to `P_m = +1`.
  So `E_pi[P_i P_k]` is the Gram matrix above.
- Row b deviation, relative to Haar: `f_b(z) = sum_j mu_j^{T-1} phi_j(b) phi_j(z)`.
  Here phi_j is the sine mode as a linear form in P, orthonormal in L2(pi), with its
  offset fixed by `E_pi phi_j = 0` (PATTERN 19). Then
  `eps_add = max_b E_pi|f_b|`, and the diagonal `f_b(b)` is eps_rel.
- `E_pi|f_b|` is computed exactly by meet-in-the-middle over the chain, at cost
  `O(2^{m/2})` (`wall_band.E_abs`).
- **Check.** Exact compressed data, max over all rows: n=18–36, odd T ≥ 41,
  agreement to 1e-6, at both odd T and even T to 3e-3. Single-row runs at
  n=44–52 (leader row and label-0 row) agree to 1e-5. The argmax row is the
  same `[1 0..0 1]` class at every T in the data.
- **Gaussian closure** (PATTERN 21): `E|f| ≈ sqrt(2/pi) ||f||_2`, with
  `||f_b||_2^2 = sum_j A_j mu_j^{2(T-1)}`, which is the relative sum at depth 2T−1:

  `eps_add(T) ≈ sqrt( (2/pi) eps_rel(2T-1) )`, i.e. `T_add(eps) = [T_rel(pi eps^2/2) + 1] / 2`

  The closure error is O(1/n): data run 1.4–3.4% above it at n=18–36 and the gap
  halves as n doubles. In depth that is about `−2.5/n` layers at q=2 and
  `−0.6/n` at q=3, roughly independent of eps.
- **Large n** (`ln(1/eps) << n^2`):
  `T_add = ln( sqrt(n (q^4-1)/(4 pi q^2)) / eps ) / ln((q^2+1)/(2q)) − (2/sqrt(pi)) sqrt(T)/(n ln((q^2+1)/(2q)))`.
  At q=2 this is `4.4814 ln(0.5463 sqrt(n)/eps)`. **The coefficient of ln n is
  half the coefficient of ln(1/eps).** The worst row's deviation is spread
  over n wall positions, so its L1 norm grows like sqrt(n), while its
  value at the worst label grows like n.
  The √T/n term is large at small n: +1.4 layers at n=24, eps=1e-8. Without it
  the error reaches +5 layers at n=18. Use the closure form at small n.

## Recommended paper formula (relative weak, open)

The paper's `f = alpha(ln n − ln eps) + beta` (its eqs. brickwork_alpha/beta) is exactly
the notebook's j=1 term. Its abstract form `log(3n/(pi^2 eps))/log(5/4) + O(1/n^2)` is
the eps → 0-at-fixed-n limit. Measured against the band (q=2, eps = 1e-2..1e-10), its
error is ≤0.01 layers for n ≤ 16, then −0.1 to −0.4 at n=50, −0.67 to −0.79 at n=256,
and it tends to −0.94. Options:

- Headline, large n: `d = log((q^2-1) n/(4q eps)) / log((q^2+1)/(2q))`, i.e. `log(3n/(8 eps))/log(5/4)`
  at q=2, with error `O(sqrt(log(n/eps))/n)` rather than O(1/n^2). Adding the √T/n
  term brings it within 0.04 layers for n ≥ 128.
- Uniform: `f + alpha ln B(n, f)`, with `B = sum_{j odd} j^-2 (cos(j pi/n)/cos(pi/n))^{f-1}`.
  B is 1 at small n and π²/8 at large n. This is within 0.055 layers of the band
  at every n tested (q=2) and within 0.011 at q=3 (`wall_band.T_paper_banded`).
- Exact up to O(eps^2): `eps(d) = sum_{j odd} A_j mu_j^{d-1}` at odd d, with A_j in closed form above.

## Not covered

- Even T, where A1 fails. The band still matches additive at even T to 3e-3, and
  relative to 1–3%.
- A proof of the argmax claim: it holds empirically to n=36 (relative and additive).
- The periodic cell, where walls come in pairs and the leading sector is
  two-wall, with amplitude ~n^2.
- A derivation of the 1/n closure correction to additive (from the kurtosis of the telegraph sum).
- Strong notions: done in `theory.tex` (sections 2.5-2.6, 3.5-3.6). The row 1^(n-1)0 is exactly one wall in the
  mixed sector; relative = return of a symmetric walk to an absorbing end (q^{2n} T^{-3/2} mu^T),
  additive = 2 x survival of a q^2/(q^2+1)-biased walk across n-2 sites (ballistic front, (q^2+1)/(q^2-1) n).
