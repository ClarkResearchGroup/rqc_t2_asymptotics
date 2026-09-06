# Tree q-sweep: mu(q,n), T_reach, tail rate, ln A, lightcone model

Source: `results/q_sweep/analyze.py` (exact, ARPACK-matched) and `lightcone_model.py`
(exact vs FPP/hole heuristic). q in {2,3,4,8}, n in {7,11,15,23,31}.

## 1. mu(q,n) = (n-1)(1-lambda_1), lambda_2, lambda_3 (exact, ARPACK)

| q | n | mu_1 | lambda_2 | lambda_3 |
|---|---|------|----------|----------|
| 2 | 7  | 0.3443 | 0.8858 | 0.8736 |
| 2 | 15 | 0.3331 | 0.9695 | 0.9689 |
| 2 | 23 | 0.3353 | 0.9848 | 0.9817 |
| 3 | 7  | 0.5448 | 0.8649 | 0.8557 |
| 3 | 15 | 0.5517 | 0.9535 | 0.9534 |
| 3 | 23 | 0.5520 | 0.9749 | 0.9705 |
| 4 | 7  | 0.6645 | 0.8533 | 0.8476 |
| 4 | 15 | 0.6716 | 0.9448 | 0.9448 |
| 4 | 23 | 0.6717 | 0.9695 | 0.9649 |
| 8 | 7  | 0.8475 | 0.8388 | 0.8377 |
| 8 | 15 | 0.8497 | 0.9335 | 0.9335 |
| 8 | 23 | 0.8497 | 0.9577 | 0.9576 |

## 2. T_reach(1e-3)/(n-1) by (q, n, site) — root, leaf, same-sector all-zero (n=7/11/15/23/31)

| q | root | leaf | allzero |
|---|---|---|---|
| 2 | 21.94/26.02/28.23/31.85/33.62 | 24.60/28.82/33.46/37.19/41.52 | 19.62/20.94/21.94/21.77/21.57 |
| 3 | 14.81/17.53/18.58/21.13/22.07 | 17.89/20.68/23.64/26.13/**TO** | 12.56/12.89/13.06/13.17/13.25 |
| 4 | 12.89/15.42/16.20/18.47/19.24 | 15.89/18.40/21.20/23.40/**TO** | 10.29/10.55/10.67/10.87/11.01 |
| 8 | 11.10/13.55/14.43/16.56/17.33 | 14.14/16.52/19.03/21.14/23.48 | 7.99/8.34/8.54/8.81/8.99 |

TO = timed out at the 590s cap (q=3,4 leaf, n=31).

## 3. Tail rate * (n-1) between the two eps crossings

| q | n | root | leaf |
|---|---|---|---|
| 2 | 7/15/23/31 | 0.355/0.329/0.323/0.318 | 0.355/0.326/0.321/-- |
| 3 | 7/15/23/31 | 0.572/0.544/0.528/0.526 | 0.567/0.518/0.506/-- |
| 4 | 7/15/23/31 | 0.706/0.665/0.639/0.640 | 0.687/0.617/0.595/-- |
| 8 | 7/15/23/31 | 0.910/0.832/0.789/0.786 | 0.836/0.735/0.710/0.679 |

(n=11 rows omitted for space; see analyze.py output.)

## 4. ln A_eff = mu*T/(n-1) - ln(1e3), root/leaf, per-doubling increments

mu known only at spectral n = 7,15,23 (no n=31 ARPACK run), so increments use
7->15 and 15->23, not a true n=31 doubling.

| q | root 7->15 | root 15->23 | leaf 7->15 | leaf 15->23 |
|---|---|---|---|---|
| 2 | 1.851 | 1.277 | 2.673 | 1.326 |
| 3 | 2.176 | 1.419 | 3.292 | 1.385 |
| 4 | 2.315 | 1.529 | 3.677 | 1.479 |
| 8 | 2.849 | 1.818 | 4.193 | 1.786 |

## 5. Lightcone model: exact vs FPP-only vs kappa=1/q^2 vs kappa_needed

Full table (T/(n-1)) is in `lightcone_model.py` output; kappa_needed and FPP
share by (q,n,site):

| q | n | site | kappa_needed | FPP share |
|---|---|---|---|---|
| 2 | 7/15/31 | leaf | 0.188/0.611/1.540 | 0.01/0.00/0.00 |
| 3 | 7/15/23 | leaf | 0.192/0.382/0.460 | 0.17/0.11/0.09 |
| 4 | 7/15/23 | leaf | 0.124/0.270/0.299 | 0.44/0.30/0.29 |
| 8 | 7/15/23 | leaf | -0.006/0.083/0.107 | 1.03/0.77/0.73 |

Pure first passage (FPP-only) reproduces exact T within 2% at q=8 (e.g. leaf
n=7: 14.17 vs 14.14 exact). At q=2 the FPP share of the deviation budget is 0
at every n — the hole-relaxation term carries the entire threshold crossing.
At q<=4 the required hole weight kappa_needed grows with n; per doubling
(n=7->15) at the leaf it grows about x3.3 for q=2, x2.0 for q=3, x2.2 for q=4.
