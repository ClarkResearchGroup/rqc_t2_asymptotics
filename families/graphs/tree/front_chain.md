# Front first-passage on the path — exact, no Monte Carlo

Code: `front_chain.py`.

**Key reduction (proved, not assumed).** front(t) = max index with z=True can
only change via its two adjacent edges. Because the resample law (w0,w1,w1)
never depends on the pre-ring pair (only on whether it's (0,0)), and front's
own site is always True, the ADVANCE stream (front->front+1) is an
independent Poisson process of rate a=q^2/(q^2+1), and the RECEDE stream
(front -> nearest True site behind, always exactly one step) is independent
Poisson of rate b=1-a=w1. So **front(t) is exactly a birth-death walk** with
up-rate a, down-rate b, reflecting at 0 — no dependence on any site pattern
behind it. Validated against a literal 2^k bit-pattern absorbing chain
(k=8, q=2): survival curves agree to 1e-14. This makes an explicit L=14,
2^14-state chain unnecessary — FPT-to-k lives entirely in a (k+1)-state
tridiagonal generator, solved by eigendecomposition (exact, dense, instant).

## Part 1: FPT to k (mean, 0.999-quantile, tail slope)

| q | k | mean | q999 | tail slope | MC(tree) mean/q999 |
|---|---|------|------|-----------|-----|
|2|4|6.11|25.57|-0.315| — |
|2|8|12.78|40.17|-0.240| 13.55/38.27 |
|2|12|19.44|51.82|-0.220| 20.71/49.71 |
|8|8|8.24|20.54|-0.768| 13.55*/20.33 |
|8|12|12.37|26.73|-0.761| 20.71*/26.46 |

(*tree mean rows are q=2; q=8 MC means are not listed; quantiles match well.)
Per-edge mean (mean(k=12)/12): q=2: 1.62 (MC climb ~1.8); q=8: 1.030 (MC
~1.0) — good agreement, path "climb" reproduces the tree's per-edge rate.

## Part 2/3: per-edge phase-type (busy period of the birth-death walk)

Exact closed form: mean=1/(2a-1); tail rate=(sqrt(a)-sqrt(b))^2; MGF
M(s)=phi(-s), phi solving phi=a/(1+s)+b/(1+s)phi^2 — finite only for
s < tail rate.

| q | a | mean (vs 1/a) | tail rate (vs a, mu(q)) | M(mu) |
|---|---|---|---|---|
|2|0.800|1.667 (1.25)|0.200 (a=.8, mu=.336)|**diverges** (tail<mu)|
|3|0.900|1.250 (1.11)|0.400 (a=.9, mu=.552)|**diverges**|
|4|0.941|1.133 (1.06)|0.529 (a=.94, mu=.672)|**diverges**|
|8|0.985|1.032 (1.02)|0.754 (a=.985, mu=.850)|**diverges**|

Tail rate < mu(q) at every q tested, so M(mu) is infinite everywhere — the
naive Gamma-model target ln(a/(a-mu)) (0.55,0.95,1.25,1.99) is never
realized; the true per-edge tail is heavier than mu(q) at all four q. This
explains `exploration/front_mc.md`'s q=2 sub-Gamma anomaly and predicts the same
divergence (just less visible in mean/quantile stats) at q=8.

**Truncated chain (m recursion levels behind front) convergence**: mean
converges by m=4-5 (matches closed form to 4 digits); tail rate converges
slowly (geometric, still ~10% off at m=20, e.g. q=2: m=5:0.283, m=10:0.228,
m=20:0.208 -> exact 0.200) — deep recede excursions matter for the tail,
not for the mean.

## Part 4: k-fold convolution (== Part 1 exactly, cross-checked)

| q | k=6 | 8 | 10 | 12 | MC q999 |
|---|---|---|---|---|---|
|2|33.51|40.17|46.18|51.82| 31.86/38.27/44.76/49.71 |
|8|17.23|20.54|23.69|26.73| 16.79/20.33/23.56/26.46 |

q=8 matches MC to 2-3%; q=2 runs ~5% above (tree branching adds extra
variance the bare path climb doesn't capture, consistent with `front_mc.md`'s
"q=2 markedly non-Gamma" note — our model already reproduces the heavy tail
qualitatively via divergence of M at mu).
