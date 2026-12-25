# Algebraic-form search for mu(p) on the tree

Code: `mu_algebraic.py`. p in (0, 1/2] is treated as `mu_series_bign.py`'s
wall operator's continuous control parameter, reusing its build-once
structure across p. n=31 uses K=6 (dim 768211); n=63 uses K=4 corrected by
n=31's K4-vs-K6 gap (route 3). Error bar = max(|Aitken-n63|, |n63-n31|).

| p (note) | n=15 | n=31 | n=63c | Aitken | err |
|---|---|---|---|---|---|
| 0.0200 | 0.9792 | 0.9792 | 0.9792 | 0.9792 | 7e-14 |
| 0.0737 | 0.9161 | 0.9161 | 0.9161 | 0.9161 | 2e-9 |
| 0.1231 (8/65) | 0.8497 | 0.8497 | 0.8497 | 0.8497 | 1e-7 |
| 0.1677 | 0.7833 | 0.7833 | 0.7833 | 0.7833 | 1e-6 |
| 0.2214 | 0.6956 | 0.6957 | 0.6957 | 0.6957 | 1e-5 |
| 0.2353 (4/17) | 0.6716 | 0.6717 | 0.6717 | 0.6717 | 2e-5 |
| 0.3000 | 0.5517 | 0.5523 | 0.5524 | 0.5524 | 1e-4 |
| 0.3557 | 0.4360 | 0.4383 | 0.4386 | 0.4387 | 4e-4 |
| 0.4000 | 0.3331 | 0.3381 | 0.3390 | 0.3392 | 9e-4 |
| 0.4900 | 0.0759 | 0.0801 | 0.0857 | 0.0627 | 2e-2 |

At q=2 (p=0.4), n=15,31,63 gives 0.3331/0.3381/0.3390 — monotone here, not
the 0.3443/0.3331/0.3377 non-monotone n=7,15,31 pattern in `mu_series.md`
(different starting n). K6-vs-K5 at n=31 is 1.5e-3 at p=0.4 but 1.7e-2 at
p=0.49: converged to <1e-5 below p~0.25, not trustworthy above p~0.4 —
quoted error bars there are lower bounds.

## Candidate closed forms (fit/test split, 20/20 of the 40 n=31 points)

| form | params | train rms/max | test rms/max |
|---|---|---|---|
| 1-p-2p^2/(1+cp) | c=0.471 | .0084/.025 | .0113/.040 |
| (1-ap-bp^2)/(1-dp) | a=1.76,b=0.32,d=0.66 | .0023/.0051 | .0036/.0135 |
| series to p^4 (fixed) | c3=2,c4=-2.91 | .0037/.017 (all) | — |
| sqrt(A+Bp+Cp^2)+D+Ep | 5 params | .051/.146 | .069/.240 |

Pade[2/2] of the fixed series is worse (rms 0.023) than the bare series,
matching `mu_series.md`. (1-ap-bp^2)/(1-dp) is best tested, but its
residual (up to 1.4%) exceeds the error bars for p<0.35 — a good
approximant, not an exact identity.

A degree<=4 polynomial null-space fit (15 monomials, 40 points) gives a
"relation" with residual ~1e-4, but coefficients (0.42, -1.00, 0.75,
0.62, ...) show no small-integer pattern — a generic overfit, not
evidence of algebraicity.

**c3=2, c4=-2.91 (mu_series.md, n=63):** -2.91 sits close to -35/12=-2.9167
(diff 0.007, within ±0.07) and -29/10=-2.90 (diff 0.01), marginally -3
(diff 0.09) — no single rational preferred; c3=2 is the only clean value.

## p -> 1/2 end (q -> 1)

K-truncation converges badly here: K4/K5/K6 give 0.1095/0.0638/0.0410 at
p=0.5, still dropping ~35-40% per K. Aitken-in-K gives mu(1/2) ~ 0.018,
small and positive — mu does not clearly vanish, but this is unresolved;
K=7+ would be needed to confirm.

## Verdict

No evidence for a degree<=4 algebraic relation with small-height integer
coefficients. Best fit, (1-ap-bp^2)/(1-dp) at ~1%, is a coincidental
Pade-like approximant, not exact. c3=2 is plausibly exact; c4 is close to
several low-height rationals but unpinned.
