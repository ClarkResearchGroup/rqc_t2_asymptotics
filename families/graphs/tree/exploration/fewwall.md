# Amplitude from QSD sums only (fewwall2.py)

Replaces fewwall.py's pi-expectations (exact at n<=15, Monte Carlo at
n>=23 — which fails on exponentially rare labels) with closed-form sums
over the truncated QSD support: hole form `Q^(H) := Q(V\H)` (same numbers
as fewwall's `Qv`, `H = full_mask^S`),

    m_n   = sum_{H,H'} Q^(H) Q^(H') q^{2|H cap H'| - n}
    phi_0 = sum_H Q^(H) q^{-2|H^c|}              (H^c = S)
    N     = sqrt(q^{-n} m_n - phi_0^2)
    f_1(b_v) = (Q(v not in S) - phi_0)/N,  ln A(v) = ln f_1(b_v) + ln(2 theta phi_0/N)

`m_n` is a full double sum (histogram by `popcount(H cap H')`, one dot
product with a `q^{2p-n}` table, avoiding `n^2` transcendental calls).
`phi_0` is reported from the sum as a diagnostic, but the amplitude uses the
closed form `1/(q^n+1)` (exact, topology-independent, dual_qsd.md), far more
reliable than the sum once n grows.

**Restriction dropped.** The suggested speed-up — restrict to `|H|>=n/2-12`
— was tested against the full sum at n=31,k=3 (9050 states) and fails:
dropping the smallest-`|H|` 2% is a no-op, but keeping only the largest
half recovers just 34% of `m_n`. Mass sits in a broad mid-`|H|` band with
no compressible tail, so `fewwall2.py` does the full sum when
`state_count^2 <= 4.5e9` and otherwise reports `m_n = None`.

## Validation (n=7, 15 — where it works)

| n | q | k | N (ours) | N (ref) | m_n (ours) | m_n (ref) | ln A theta | ln A exact | ref |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 2 | 4 | 2.48e-2 | 2.351e-2 | 0.0862 | ~0.070 | 0.63/1.49 | **0.87/1.73** | 0.87/1.74 |
| 15 | 2 | 4 | 2.91e-4 | 2.805e-4 | 0.0028 | ~0.0026 | 2.63/4.35 | **2.65/4.37** | 2.74/4.42 |

(root/leaf.) `ln A exact` uses this module's `m_n`/`N` with the exact
`E_pi|f_1|` (fewwall's zeta-transform enumeration) and reproduces the
literature to ~0.05-0.1 nats. Theta=0.47 alone is short by 0.2-0.9 nats,
growing with `n`, as expected.

## Where it breaks

**n=23** (not `2^h-1`, an incomplete tree): a single wall near the root
excludes ~half the vertices, and the truncated QSD gives that "half-tree"
state real mass (`Q~0.1-0.3`, a tree-shape effect, not a bug) that the
`phi_0`/`m_n` sums don't suppress the way the exact identity assumes. `phi_0`
is off by 2-4 orders of magnitude, `m_n` by ~4 (5.4 vs an expected ~1e-3),
`ln A_theta` comes out negative; k=4 improves `m_n` ~2 orders but doesn't
converge.

**n=31** (complete): `phi_0` matches the closed form to 4 digits at every k.
`m_n`/`N`/`ln A` converge slowly with k, as `mu_k` does (3% off at k=4):
k=3 gives `ln A_theta` 0.26/1.02, k=4 gives 2.99/4.98 (`m_n`: 0.169->9.6e-4),
still short of the `T_reach` reference 4.35/7.00 (scaling_tight.md) —
under-converged, not wrong.

**n=63, 127**: `phi_0`/`m_n` from the sums are float64-precision-floor
artifacts (n=63 `phi_0=2.3e-13` vs `1.08e-19` closed-form; n=127,k=2
`m_n=1.3e24`, nonsense — needs ratios below `q^{-127}`, under machine
epsilon). n=63,k=4 and n=127,k=3 also exceeded the compute budget (>40 min)
in the eigenvector step. Reported: `mu_k` only, n=63 (k=3: 0.369), n=127
(k=2: 0.400); no `ln A` there.

## Per-doubling increments (root/leaf, k=4, theta, n=7->15)

| q | root | leaf |
|---|---|---|
| 2 | 2.00 | 2.86 |
| 3 | 2.50 | 3.92 |
| 4 | 2.65 | 4.37 |

Matches the increasing-with-q trend in q_sweep.md's `T_reach` numbers
(root 1.85/2.18/2.32, leaf 2.67/3.29/3.68) to ~15-20%. n=15->31 increments
here (0.36/0.63 at q=2) are **not** comparable: k=4 is unconverged at n=31.

## Part 3: structure (n=31, 63; q=2, 4; k=3)

`rho_j = Q^(H_{j+1})/Q^(H_j)` along the deepest leaf's ancestor chain
resolves only j=0->1 (`Q(H_1)~0.19-0.20`, q=2 and 4); j>=2 is 12+ orders
smaller and under-resolved (non-monotone `rho_prev`), not a geometric
sequence at this k. `Q(v in H)`: root 0.232, leaf 0.500 (q=2, both n),
n-independent at fixed q. `m_n`'s dominant contributions by `|H|` (n=31, 63,
q=2): mass peaks within 2-3 of `n/2` (n=31: sizes 13-16 carry 99%; n=63:
29-34) — confirms working_notes.md's "half-tree" claim, and is why the
restriction above fails.

**Bottom line:** `ln A ~ a log2(n)` is supported by the one clean doubling
(n=7->15) resolved here, `a` growing with `q` (root 2.0/2.5/2.65, leaf
2.9/3.9/4.4 for q=2/3/4), consistent with the existing `T_reach` estimate.
It doesn't extend to n>=23: incompleteness, slow k-convergence, and float64
precision each break a different piece before n=63.
