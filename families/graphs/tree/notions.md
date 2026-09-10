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

### Effective amplitude, extended (n = 11..31, q = 2)

`ln A_eff(n) = mu_n*T(1e-3)/(n-1) - ln(1e3)`, `mu_n` = `gap_mu_n` from `pattern_series.json` (n=29-31 linearly extrapolated from n=21..28, where `mu_n` plateaus near 0.335-0.337). anticoncentration/additive_weak by n: 11:0.84/0.18 15:1.23/0.40 20:1.48/0.43 25:1.61/0.44 28:1.68/0.41 31:1.68/0.36.

ln A_eff per doubling: 11->22: anti=0.66 addw=0.22; 15->30: anti=0.46 addw=-0.03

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

## 4. Same-sign all-zero-row notions, extended (lumped route, n up to 31)

Same route as §3, extending q=2 to every n and adding q=3,4 at n=7,11,15,23,31. `relative_weak_argmax_is_query_orbit`: True except n=12,q=2.

T(1e-3), q=2, n=11..31 (additive_weak/anticoncentration/relative_weak; n=30 timed out at 560s, crossing still valid):

11:209.44/228.77/228.77 12:242.82/265.81/266.24 13:268.22/294.86/294.86 14:287.33/318.78/318.78 15:307.17/341.95/341.95 16:330.87/372.13/372.13 17:353.26/398.97/398.97 18:374.13/423.34/423.34 19:395.39/447.35/447.35 20:416.36/475.99/475.99 21:437.49/502.24/502.24 22:457.96/526.56/526.56 23:479.04/550.65/550.65 24:503.77/582.57/582.57 25:526.21/610.23/610.23 26:545.77/634.81/634.81 27:566.25/659.02/659.02 28:586.98/688.72/688.72 29:607.79/715.55/715.55 30*:626.93/740.10/740.10 31:647.18/764.43/764.43

q=3,4 at n=7,11,15,23,31 (same order):

q=3: 7:75.37/81.60/81.60 11:128.90/144.48/144.48 15:182.77/209.65/209.65 23:289.76/342.50/342.50 31:397.60/479.42/479.42

q=4: 7:61.72/67.66/67.66 11:105.53/119.83/119.83 15:149.41/173.91/173.91 23:239.19/286.02/286.02 31:330.40/401.78/401.78

## 5. Relative_strong orbit-max, mixed sector (n=11..24, q=2)

Mixed-sector, argmax single-zero query row. argmax_orbit_is_all_zero is constant (False); argmax_orbit_is_query_row_orbit is constant (True); argmax_site_role is always leaf. argmax_site_depth by n (does not track log2(n) cleanly, non-monotonic, mostly 3): 11:2 12:3 13:3 14:3 15:3 16:4 17:4 18:4 19:3 20:3 21:3 22:3 23:3 24:4.

T(1e-3), n=11..24 (additive_strong/relative_strong_orbit_max):

11:298.20/539.71 12:363.17/677.92 13:400.43/748.87 14:434.43/809.84 15:468.40/874.90 16:545.13/1065.79 17:586.37/1149.51 18:624.07/1220.77 19:664.04/1419.15 20:711.37/1574.50 21:754.99/1739.24 22:798.96/1912.31 23:842.10/2093.99 24:944.32/2370.34

## Skipped runs

- dense route, q=2, n=[11, 12, 13, 14]: not attempted, cost projected past the 600s cap (row/pair functionals O(4^n)/depth, O(n^2) extra depth for the strong notions; n=13,14 also 1.1-4.3 GB/sector). Lumped route (§3) substitutes for the same-sign all-zero-row notions.

<!-- word count: 893 -->
