# `graphs/tree`: depth-to-eps for every convergence notion

A1 (sector collapse, strong notions): licensed True, `[D]`, same argument as every `edge_averaged` graphs/* cell -- one random edge per layer i.i.d., so the layer word is trivially a palindrome.

## 1. Dense route (n = 4..10, q = 2), [V]

Full `2^n x 2^n` propagation, both sectors, `notions_at_depth` every depth. `n = 11..14` **not attempted**: row/pair functionals cost `O(4^n)`/depth and the strong notions need `O(n^2)` extra depth, projected an order of magnitude past the 600s cap (n=13,14 also cost 1.1-4.3 GB/sector). Lumped route substitutes at these n (§3).

### T(eps) at q=2, dense route (full T(1e-1/1e-2/1e-3) in `results/notions/notions_n{n}_q2.json`)

| n | anticoncentration(1e-3) | additive_weak(1e-3) | additive_strong(1e-3) | relative_weak(1e-3) | relative_strong(1e-3) |
|---|---|---|---|---|---|
| 4 | 39.8 | 48.7 | 52.5 | 55.3 | 67.6 |
| 5 | 59.3 | 65.2 | 73.9 | 72.2 | 104.8 |
| 6 | 96.3 | 102.5 | 119.7 | 113.0 | 179.5 |
| 7 | 122.6 | 122.4 | 147.6 | 132.0 | 221.4 |
| 8 | 155.8 | 153.8 | 196.7 | 169.5 | 307.5 |
| 9 | 182.7 | 174.8 | 228.4 | 190.6 | 375.3 |
| 10 | 206.4 | 192.2 | 265.0 | 210.4 | 452.1 |

Sector (both strong notions, every n above): **mixed**. Weak notions are same-sign only (no sector choice). `additive_weak` argmax label by n: n=4:3, n=5:6, n=6:3, n=7:6, n=8:5, n=9:6, n=10:8.

### Gate vs `results/shape_lumped_merged.json`

| n | additive_strong dense | max-over-single-zero (lumped) | match | additive_weak dense | all-zero row (lumped) | match |
|---|---|---|---|---|---|---|
| 8 | 196.68 | 196.68 | True | 153.76 | 147.00 | False |
| 12 | -- | 363.17 | None | -- | 242.82 | None |
| 14 | -- | 434.43 | None | -- | 287.33 | None |

Where `additive_weak_match` is False: the weak notion is a same-sector max over ALL query rows, and is not the all-zero row at small n -- the argmax label it actually reads is above.

## 2. Rate and amplitude

`1-lambda_1` (one-period subdominant modulus) vs `mu_n/(n-1)` (`gap_mu_n` in `results/pattern_series.json`) -- exact match at every n below to 4 digits. `ln A(n) = ln(eps) + T(eps)*ln(1/lambda_1)`, eps=1e-3.

| n | 1-lambda_1 | mu_n/(n-1) | anticoncentration | additive_weak | additive_strong | relative_weak | relative_strong |
|---|---|---|---|---|---|---|---|
| 4 | 0.1448 | 0.1448 | -0.679 | 0.703 | 1.304 | 1.735 | 3.667 |
| 5 | 0.1071 | 0.1071 | -0.188 | 0.483 | 1.460 | 1.273 | 4.967 |
| 6 | 0.0696 | 0.0696 | 0.047 | 0.492 | 1.734 | 1.253 | 6.048 |
| 7 | 0.0574 | 0.0574 | 0.335 | 0.327 | 1.815 | 0.893 | 6.177 |
| 8 | 0.0468 | 0.0468 | 0.565 | 0.465 | 2.523 | 1.218 | 7.838 |
| 9 | 0.0408 | 0.0408 | 0.708 | 0.382 | 2.614 | 1.040 | 8.739 |
| 10 | 0.0372 | 0.0372 | 0.911 | 0.375 | 3.133 | 1.066 | 10.220 |

ln A per doubling (n -> 2n): 4->8: anticoncentration=1.24, additive_weak=-0.24, additive_strong=1.22, relative_weak=-0.52, relative_strong=4.17; 5->10: anticoncentration=1.10, additive_weak=-0.11, additive_strong=1.67, relative_weak=-0.21, relative_strong=5.25

## 3. Lumped route: n up to 31, q = 2, [V]

Exact via `shape_lumped.py`'s `Stab(v)`-orbit lumping (same-sign, all-zero query row). `additive_weak`/the strong-additive gate target reuse `results/shape_lumped_merged.json` (n=4..33 already on disk). `anticoncentration` and `relative_weak` (orbit-max readout `mass(o)/pi_mass(o)-1`, orbit size cancels so this is the exact label ratio) are new, added this task, cross-checked against dense n<=10 above.

| n | additive_weak(1e-3) | anticoncentration(1e-3) | relative_weak(1e-3) |
|---|---|---|---|
| 16 | 330.87 | 372.13 | 372.13 |
| 20 | 416.36 | 475.99 | 475.99 |
| 24 | 503.77 | 582.57 | 582.57 |
| 28 | 586.98 | 688.72 | 688.72 |
| 31 (timed out, 550s) | -- | -- | -- |

Not run: q=3,4 at n=15,23,31; n=17..31 besides the 5 above.

## Skipped runs

- dense route, q=2, n=[11, 12, 13, 14]: not attempted, cost projected past the 600s cap (row/pair functionals O(4^n)/depth, O(n^2) extra depth for the strong notions; n=13,14 also 1.1-4.3 GB/sector). Lumped route (§3) substitutes for the same-sign all-zero-row notions.

<!-- word count: 696 -->
