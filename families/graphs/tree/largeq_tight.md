# Large-q expansion of the rank-1 amplitude (complete binary trees)

Code: `largeq.py` (exact, h = 1..3), `largeq_stage.py` (stage test). Data:
`results/largeq/`. p = q/(q²+1) = √(ab). Labels: **D** derived, **M** exact
numerics, **H** heuristic, **F** fitted.

## 1. Exact increments of ln A1 (M)

| q | p | ln(1/p) | root 3→7 | root 7→15 | ln(2/p) | leaf 3→7 | leaf 7→15 | 2ln(1/p)+ln2 |
|---|---|---|---|---|---|---|---|---|
| 2 | .400 | 0.92 | 0.74 | 1.87 | 1.61 | 1.04 | 2.69 | 2.53 |
| 3 | .300 | 1.20 | 1.09 | 2.28 | 1.90 | 1.88 | 3.68 | 3.10 |
| 4 | .235 | 1.45 | 1.60 | 2.40 | 2.14 | 2.74 | 4.11 | 3.59 |
| 6 | .162 | 1.82 | 2.20 | 2.75 | 2.51 | 3.85 | 4.82 | 4.33 |
| 8 | .123 | 2.10 | 2.58 | 2.99 | 2.79 | 4.56 | 5.29 | 4.88 |
| 16 | .062 | 2.78 | 3.39 | 3.58 | 3.47 | 6.13 | 6.48 | 6.25 |
| 32 | .031 | 3.47 | 4.12 | 4.22 | 4.16 | 7.58 | 7.75 | 7.63 |
| 64 | .016 | 4.16 | 4.84 | 4.89 | 4.85 | 8.99 | 9.07 | 9.01 |
| 256 | .004 | 5.55 | 6.23 | – | 6.24 | 11.78 | – | 11.78 |

The increment grows like ln(1/p) and does not level off: root ln(1/p) + ln 2
per level, leaf 2 ln(1/p) + ln 2. Leaf and antisymmetric sectors agree to
2e-3 at q ≥ 32. Valid to q = 256 (h=2) and q = 64 (h=3); beyond that the
probe label's weight, q^{-2(n-1)}, falls below solver error.

## 2. Analytic form (D, all h)

At q = ∞ the dynamics is SI spread (edge rate 1, no retreat), and the O(p)
coupling √(w0 w1) = p joins two rate-1 ("resonant") states only through the
root's degree-2 vertex, splitting the pair {U=R, U=R∪root} (U = the
uninfected set) to 1 ± p and giving a slow rate mu = 1 − p. A1 sums over
routes of Π(rate)/(λ_j − mu): each non-slow resonant stage contributes 1/p,
the slow pair 1/2 (or 1/(2p) if entered at R∪root), yielding α = h−1 rate-1
stages and P(τ>t) ∝ t^{h−1} e^{−t} for the root — the −2p² term is matched
numerically (within 2p³ at q=64), not derived here:

ln A1(root) = (h−1) ln(1/p) + h ln 2 + O(p),
ln A1(leaf) = (2h−1) ln(1/p) + (h−1) ln 2 + O(p).

Residual/p as q → ∞ (M):

| h | root | leaf |
|---|---|---|
| 1 | 0 | +1 |
| 2 | −1 | 0 |
| 3 | ≈ +1.2 (not converged) | ≈ +4 |

Components (M):

| Quantity | Large-q value |
|---|---|
| θ | 1 − 2^h p² |
| Q(root∉S) | p^h / 2^{h−1} |
| p_n | p^h / 2^h |
| m_n | p^{2h−1} / 4^{h−1} |
| c_n | 4/p |

## 3. Verdict

Large q realises the averaged (first-moment) mechanism with the slow
channel — the stuck root pair — removed: ln A1(root) = h·ln(2/p) − ln(1/p).
The typical regime is ruled out: mu·v* → 2.68, while the exact increment is
6.23 at q = 256.

## 4. θ at large q

1 − θ ≈ 2^h p² = (n+1)p²/2 (M; checked exactly at q=16, h=3: P_tilt(Z>φ0) = 1,
π(Z>φ0) = 0.0308, of which 0.0296 comes from single-identity leaf labels).
This is a crossover in n/q² rather than a per-level rate: q = 2–4 are past
the crossover at every n computed, so the expansion cannot give θ's
large-n rate.

## 5. Extrapolation, not a prediction (F)

Only the leading term s → ln(2/p) is derived. The O(p) coefficient d ∈ [1,3]
is read off the h = 1, 2, 3 increments, and Δln θ is measured, so
s = ln(2/p) + d·p + Δln θ is a fit — none of its outputs are held-out tests.
It gives root increments 4.22/3.60/3.03 at q = 32/16/8, and 2.15/2.21/2.29
at q = 2/3/4 (d = 1.7); the leading term alone gives 1.61/1.90/2.14 at
q = 2/3/4.

## 6. Fit-free stage test: FAIL

Stage rates are the exact fully-symmetric gaps (orbit-lumped: stages = the
h−1 smallest symmetric gaps above mu), with E[e^{mu·max}] evaluated in
closed form; amplitudes serve only as comparison.

| q | h=2 resid (/p) | h=3 resid (/p) | 7→15 incr. resid (/p) |
|---|---|---|---|
| 8 | −.573 (−4.7) | −.078 (−0.6) | +.495 (+4.0) |
| 16 | −.662 (−10.6) | −.425 (−6.8) | +.237 (+3.8) |
| 32 | −.685 (−22.0) | −.571 (−18.3) | +.114 (+3.7) |
| 64 | −.691 (−44.2) | −.639 (−40.9) | +.053 (+3.4) |

The residual tends to −ln 2, the missing TV-norm × two-sides × pair-residue
factor of 2. Adding it, h = 2 passes (residual/p = 0.05 at q = 128), but
h = 3 and the increment keep residual/p ≈ +3.4, so the O(p) term is not
captured.

At large h (TTN, n = 63 and 127 agree to 3e-6): s_stage = ln 2 +
ln(ν2/(ν2−mu)). Its small-p coefficient is d_stage = c − 2 ≈ 2.76, where
ν2 = 1 − c·p² and c → 4.76.

| q | 2 | 3 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|
| ν2 | .40614 | .64970 | .77289 | .93172 | .98190 | .99540 |
| s_stage | 2.475 | 2.591 | 2.727 | 3.123 | 3.642 | 4.246 |

At q = 2/3/4 the exact 15→31 increments are 2.31/2.13/2.20 and the θ
decrements −0.16/−0.20/−0.25, giving s_stage + Δln θ = 2.32/2.39/2.47: this
agrees at q = 2 but is 0.26–0.27 too high at q = 3 and 4.

Word count: 600 (prose, tables excluded)
