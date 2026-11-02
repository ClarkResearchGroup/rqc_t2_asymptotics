# Eigenfunction anatomy of the tree layer operator

Exact, full `2^n` label space (`families/graphs/tree/eigfn_anatomy.py`).
`M = (1/(n-1)) sum_e k_e`, sparse CSR; both sectors reversible w.r.t. `pi`
(`max|pi_b M_ba - pi_a M_ab| <= 1.1e-18`, every n); top eigenpairs of
`D^{1/2} M D^{-1/2}` via `eigsh`. Raw output: `results/eigfn_anatomy/*.json`.

## 1. Spectrum

| n | lam_1 | mixed lam_2, lam_3 | same lam_2, lam_3 | (n-1)(1-lam_1) |
|---|---|---|---|---|
| 7  | 0.942623 | 0.942319, 0.887779 | 0.887779, 0.882553 | 0.34426 |
| 11 | 0.966152 | 0.966067, 0.957928 | 0.957522, 0.956355 | 0.33848 |
| 15 | 0.976210 | 0.976203, 0.969537 | 0.969537, 0.969396 | 0.33306 |

Matches stored spectral values (0.942623 at n=7, 0.976210 at n=15) to 6
digits. Same-sector parity-1 `lam_1` equals the MIXED `lam_2` at every n
(0.942319/0.966067/0.976203), because the mixed spectrum is the union of the two
parity blocks. Corrected 2026-11-02: this file said "parity-0's `lam_2`" and "the
parity blocks share one spectrum", which is false, as the table above already shows
(parity-0 `lam_2` = 0.887779 at n=7; exact tops of both blocks in
`families/graphs/walsh_consequences.py`, stage `tree`).

## 2. Mixed slow mode: amplitude at single-zero (weight-1) labels

`A(v) = |f_1(b_v)| * E_pi|f_1|`. n=7,15: complete trees. n=11: not (asymmetric
subtrees; same-depth v's differ, omitted here).

| n | depth | ln A(v) here | ln A, scaling_tight.md |
|---|---|---|---|
| 7  | 0/1/2 | 0.87 / 1.27 / 1.74 | 0.44 / 0.88 / 1.33 |
| 15 | 0/1/2/3 | 2.74 / 3.21 / 3.95 / 4.42 | 2.55 / 3.09 / 3.83 / 4.30 |

Per-depth increments match closely (n=7: 0.40, 0.47 vs 0.44, 0.45; n=15: 0.48,
0.73, 0.48 vs 0.54, 0.74, 0.47) despite a normalization offset between routes.
All-zero label: f_1 = -0.330/-0.221/-0.109 (n=7/11/15), smaller than any
single-zero value. Weight-2 (n=15): adjacent depth-1 pair f_1=20.3; root+deep
leaf f_1=62.1; two leaves, different subtrees, f_1=4.7 -- 1-2 orders above
weight-1.

## 3. Mass/sign of u_1 = pi f_1 by Pauli weight W (n=15 mixed)

| W | 1 | 3 | 6 | 8 | 10 | 13 | 15 |
|---|---|---|---|---|---|---|---|
| E_pi[\|f1\|;W] | ~0 | 0.0004 | 0.0055 | 0.0103 | 0.0125 | 0.0128 | 0.0015 |
| sign | + | + | + | +/-(.54) | +/-(-.29) | - | - |

f_1 is uniformly + for `W<=5`, uniformly - for `W>=13`, flipping near
`W~8-9 ~ n/2`. Mass is small/flat at low W, peaks mid-to-high W, falls at the
extremes (where `pi` is small).

## 4. f_1 as a function of W alone

Fraction of `E_pi[f_1^2]` explained by `E_pi[f_1|W]`: **0.50 (n=7), 0.24
(n=11), 0.10 (n=15)** -- falling fast; f_1 carries growing shape information
beyond weight as n grows.

## 5. Walsh/degree decomposition (product-measure basis, mixed)

Fraction of `E_pi[f_1^2]` at Walsh degree `|S|` (totals 0.9999-1.0000;
degree-0 exactly 0, as required for a non-stationary mode):

| n | deg1 | deg2 | deg3 | deg4 | deg>=5 |
|---|---|---|---|---|---|
| 7  | 0.231 | 0.328 | 0.305 | 0.089 | 0.047 |
| 11 | 0.116 | 0.183 | 0.204 | 0.138 | 0.358 |
| 15 | 0.018 | 0.037 | 0.080 | 0.158 | 0.707 |

Weight shifts hard toward high degree as n grows: 71% of variance at n=15 is
degree >=5. Degree-1 g(v) at n=15 is flat for shallow v (0.043, depths 0-3),
tapers for deep v (0.027/0.013/0.008, depths 3-6): A(v) grows for deep v even
as first-order weight shrinks -- signal moves to multi-site terms.

## 6. Local ratio structure (mixed)

`r(v)=f_1(b_v)/f_1(b_parent)` and the weight-2/weight-1 ratio at the same
edge are roughly depth-independent within a complete tree: ~1.5-2.1 and
~0.32-0.57 (n=15 weight-2/weight-1 by depth: 0.32, 0.37, 0.57).

## 7. Same-sector comparison

| n | all-zero f_1 | root single-zero f_1 | E_pi\|f_1\| | ln A (all-zero) |
|---|---|---|---|---|
| 7  | 1.182 | -1.407 | 0.888 | 0.05 |
| 11 | 1.553 | -1.185 | 0.879 | 0.31 |
| 15 | 1.858 | -0.959 | 0.884 | 0.49 |

Same-sector `f_1`'s argmax is the all-zero label; `ln A` grows only mildly
(0.05->0.49) vs mixed's 0.87->4.42, confirming `scaling_tight.md`'s "same
sector: ln A~0, flat T/n" directly.

## Plain-language summary

The mixed-sector slow mode is small on low-weight labels, grows through
mid-weight, and is large and sign-flipped on high-weight labels, sign
reversing around half the qubits. As the tree grows it depends increasingly
on *which* sites are marked rather than how many, while the same-sector mode
stays an almost purely weight-dependent, near-constant-amplitude object.
