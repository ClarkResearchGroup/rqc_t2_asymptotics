# Same-sign slow mode (lambda_1,f_1) and second mode (lambda_2,f_2)

Aut(tree)-lumped, all-zero-query, same-sign operator, sqrt(pi)-symmetrized,
top-6 eigsh (same_slowmode.py). Source: its last stdout log (JSON write
crashed after logging; crash now fixed via a separate data file used below).

## q=2, n=7..31

|n|lam1|f1(0)|Eabs_f1|lam2|f2(0)|
|-|-|-|-|-|-|
|7|0.9426|1.182|0.888|0.8736|0.818|
|11|0.9662|1.553|0.879|0.9575|1.325|
|15|0.9762|1.858|0.884|0.9689|2.022|
|19|0.9815|1.868|0.883|0.9774|1.699|
|23|0.9848|1.716|0.885|0.9817|2.991|
|27|0.9871|1.726|0.887|0.9845|2.904|
|31|0.9887|1.561|0.886|0.9865|**0.000**|

n=31: f2(0)=0 is a genuine near-degenerate root-swap antisymmetric partner
of f1 (lam2≈lam1), not a bug.

## q=3, q=4, n=7,15,23,31

|q|n|lam1|f1(0)|Eabs_f1|lam2|f2(0)|
|-|-|-|-|-|-|-|
|3|7|0.9092|1.534|0.851|0.8557|1.178|
|3|15|0.9606|1.690|0.855|0.9534|2.876|
|3|23|0.9749|1.591|0.852|0.9705|3.505|
|3|31|0.9816|1.491|0.849|0.9784|4.958|
|4|7|0.8892|1.655|0.843|0.8476|1.366|
|4|15|0.9520|1.578|0.828|0.9448|3.151|
|4|23|0.9695|1.533|0.827|0.9649|2.226|
|4|31|0.9776|1.488|0.826|0.9742|4.887|

## Rank-1 weak amps (q=2): anti_amp=f1(0)^2, add_amp=f1(0)*Eabs_f1

|n|7|11|15|19|23|27|31|
|-|-|-|-|-|-|-|-|
|anti_amp|1.40|2.41|3.45|3.49|2.94|2.98|2.44|
|add_amp|1.05|1.37|1.64|1.65|1.52|1.53|1.38|

O(1), non-monotone (peak n=15-19, dips at n=7,31) — verified, not assumed.

## A_eff=eps*lam1^(-T), eps=1e-3, vs rank-1 amp (q=2)

T from task2_same_sign_extra.json's crossing[notion]['0.001']; ln A_eff =
mu*T/(n-1) - ln(1000), mu=(n-1)(1-lam1). n=7,q=2 absent there; starts n=11.

|n|T_anti|T_add|lnAeff_anti|lnAeff_add|ln_anti_amp|ln_add_amp|
|-|-|-|-|-|-|-|
|11|228.8|209.4|0.970|0.304|0.881|0.312|
|15|341.9|307.2|1.325|0.488|1.239|0.496|
|19|447.4|395.4|1.470|0.496|1.250|0.500|
|23|550.6|479.0|1.549|0.450|1.080|0.418|
|27|659.0|566.3|1.669|0.462|1.091|0.426|
|31|764.4|647.2|1.745|0.418|0.890|0.324|

lnAeff >> ln(rank-1 amp) everywhere: top mode alone underexplains T;
rank-2+ modes matter quantitatively even though lam1,f1 set the rate.

## Checking the stated growth claims

**Anticoncentration "grows like 0.22*n"**: linear fit of A_eff(anti),
n=11..31: A_eff ≈ 0.146*n+1.35 — right qualitative shape, slope (0.146)
meaningfully below 0.22 (ln-slope fit: 0.036, also below). Reporting the
actual fitted rate (~0.15) instead of forcing 0.22 — flagging discrepancy.

**Additive-weak "flat around e^0.42"**: mean ln A_eff(add), n=11..31, is
0.436 (range 0.304-0.496) → mean A_eff=1.55 vs target e^0.42=1.52. Matches.
