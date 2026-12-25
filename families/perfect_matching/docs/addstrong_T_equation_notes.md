# The strong-additive T equation: what's wrong, and a more accurate closed form

> Historical note. It analyses an earlier, truncated form of
> `eq:rv-addstrongexplicit` (called equation (13) below). The current
> `theory/theory.tex` uses the resummed closed form derived here.

Scope: this is about equation (13) in
`families/perfect_matching/docs/theory/theory.tex` §2.4
(`eq:rv-addstrongexplicit`), and whether a better closed form exists.
Everything numeric below is q=2, checked against `S.addstrong_zero_depth_form`
("solid" — the fully exact implicit solve) using
`AD.constants(2)` for all constants.

## 1. What (13) actually is, precisely

(12), the implicit relation, is exact:

    eps = 2*beta(q) * tau1 * Lambda(q^2(1-1/n)) * sqrt(n/(2*pi*(q^2-1))) * lambda_*(n,q)^T
    tau1 = T - S*ln(n),   S = (alpha(q)+1/2) / ln(1/lambda_inf)

Two things are approximated to get to (13):

1. **Lambda is replaced by its own boundary power law**: `Lambda(q^2-delta) ~
   beta(q) * delta^(-alpha(q))` as `delta -> 0`, evaluated at `delta = q^2/n`.
   This drops Lambda's own `(1 + g1*delta + O(delta^2))` finite-size
   correction (the boundary blow-up lemma). This error is genuinely
   `O(1/n)` and shrinks as `n` grows, for any fixed `eps`.

2. **The `tau1` self-consistency is NOT solved — it's faked.** `tau1` appears
   on both sides (linearly outside, and its own log doesn't appear at all in
   (13) — instead (13) has an extra explicit `ln(1/eps)` factor multiplying
   `n^(alpha+1/2)` inside the log). That factor is standing in for `ln(tau1)`,
   approximated at its own leading order (`tau1 ~ ln(1/eps)/g`, so
   `ln(tau1) ~ ln(ln(1/eps))`-ish) rather than solved exactly. **This is the
   real defect**, and it's a different kind of error from (1): it does not
   shrink with `n`.

## 2. Is it "arbitrarily wrong at small eps"? — checked, and no, not quite

At fixed n=1024, error vs eps:

    eps=1e-1   diff=+0.399
    eps=1e-3   diff=+0.279
    eps=1e-9   diff=+0.148
    eps=1e-19  diff=+0.089

The error *shrinks* as eps -> 0 (slowly — it's a log-log-type term), not
grows. So "arbitrarily wrong at small epsilon" isn't the right diagnosis.

The actual defect is in **n**, at fixed eps. At eps=0.01:

    n=1024        diff=+0.335224
    n=1e4         diff=+0.324998
    n=1e5         diff=+0.323658
    n=1e6         diff=+0.323495
    n=1e8         diff=+0.323473
    n=1e10        diff=+0.323473
    n=1e14        diff=+0.323473

**It floors.** No matter how large `n` gets, (13) stays ~0.32 layers off at
eps=0.01. This is the same character of bug as the *old* (pre-fix) summary
table row — both drop the `tau1` self-consistency rather than solving it —
though I could not pin down a clean closed-form relationship between the two
floor values when I checked (my first guess at one didn't match numerically,
so I'm not asserting a connection, just noting the family resemblance).

## 3. A more accurate closed form: resum tau1 via Lambert W, keep lambda_*(n,q) exact

The summary table's row 6 (the one already fixed) makes approximation (1)
**and also** sends `lambda_*(n,q) -> lambda_inf`, then resums the resulting
tau1 equation *exactly* via the lower branch of Lambert W. That's why it
converges (verified earlier: error -> 0 as n -> infinity, at any fixed eps) —
unlike (13), it doesn't fake the tau1 term, it solves it.

Question this section is about: can we do the same Lambert-W resummation
**without** also sacrificing the exact `lambda_*(n,q)`? Yes:

Keep `lambda_*(n,q)` exact, only make approximation (1). Substitute
`T = tau1 + S*ln(n)` into the log-linearized implicit equation
(`ln(eps) = C0 + p*ln(n) + ln(tau1) + T*ln(lambda_*(n,q))`, with
`C0 = ln(2*a(q)) + ln(beta(q)) - alpha(q)*ln(q^2) - 0.5*ln(2*pi*(q^2-1))`,
`p = alpha(q)+1/2`), and let `g_n = ln(1/lambda_*(n,q))` (now a *function of
n*, not the constant `g_inf = ln(1/lambda_inf)`):

    tau1*g_n - ln(tau1) = C0 + p*(1 - g_n/g_inf)*ln(n) + ln(1/eps)

**The `p*(1-g_n/g_inf)*ln(n)` term is the price of keeping `lambda_*(n,q)`
exact.** It's there because `tau1`'s own slope `S` is defined using
`lambda_inf`, not `lambda_*(n,q)` — that's a feature of the original exact
equation (12), not something introduced here. When `g_n = g_inf` exactly
(i.e. if we'd also sent `lambda_*(n,q)->lambda_inf`), this term vanishes
identically and `tau1`'s fixed point becomes independent of `n` — which is
exactly why the existing table row 6 has that simpler, purely-eps-dependent
Lambert-W argument. Keeping `lambda_*(n,q)` exact reintroduces genuine
`n`-dependence into the argument of `tau1`'s defining equation.

This is still solvable in closed form (same `x*g - ln(x) = D` shape Lambert W
handles, just with `g` and `D` now n-dependent):

    g(n,q)   = ln(1/lambda_*(n,q))
    D(n,eps) = C0 + (alpha(q)+1/2)*(1 - g(n,q)/g_inf)*ln(n) + ln(1/eps)
    T(n,q,eps) = (alpha(q)+1/2)/g_inf * ln(n)  -  W_{-1}( -g(n,q)*exp(-D(n,eps)) ) / g(n,q)

## 4. Verification

    n      eps    solid       row6(lam_inf, current table)   eq13(current doc)   new(exact lam_*)
    16     0.01   17.4137     14.1718 (-3.242)                --                  17.5730 (-0.159)
    64     0.01   18.7852     17.8779 (-0.907)                --                  18.8194 (-0.034)
    1024   0.01   25.3683     25.2899 (-0.078)                25.0331 (+0.335)    25.3704 (-0.002)
    4096   0.01   29.0184     28.9959 (-0.023)                --                  29.0189 (-0.0005)
    1e10   0.01   68.3153     -- (verified ~0.0000 much earlier)                  67.9919 (+0.323, floors)   68.3153 (-0.0000)

"new" is uniformly the closest to solid at every n checked, and — unlike both
row6 and (13) — its error keeps shrinking as n grows without bound, all the
way to float-precision agreement by n~1e10.

## 5. Problems and uncertainties, not smoothed over

- **It's a real complexity jump.** Row 6's Lambert-W argument is a function
  of eps alone (`-kappa*eps`, one constant `kappa`). "new"'s argument is a
  function of *both* n and eps, and `g_n` and the `(1-g_n/g_inf)` factor have
  to be computed per-n. This is not "the same formula with one more digit" —
  it's a genuinely more involved closed form to state and to read.
- **The remaining error (from approximation (1), Lambda's own finite-size
  correction) is not negligible at the n this document actually plots.**
  At n=16 the residual is still -0.159 layers, at n=64 it's -0.034. The
  dominant-label verification range for this row only reaches n~80-100
  anyway, so "new" doesn't buy much over the plain exact solve in the range
  that's actually certified — its advantage is specifically for quoting a
  closed-form asymptotic *headline* number at large n, same use case row 6
  already serves, just more accurately.
- **I have not attempted to also capture Lambda's `(1+g1*delta+O(delta^2))`
  finite-size correction** for a still-more-accurate form. Might close most
  of the remaining gap at small-to-moderate n; not checked.
- **The apparent numerical similarity between (13)'s floor (~0.32 at
  eps=0.01) and the old buggy table row's floor (also ~0.32 at eps=0.01) —
  I looked for a one-line explanation (both drop the same `ln(tau1)` term)
  and it didn't check out numerically on my first attempt. Not resolved;
  flagging rather than asserting a connection I haven't verified.**
- **Not independently checked by anyone else.** Same caveat as the Lambert-W
  work already in the document — worth a second pair of eyes given how many
  near-miss transcription errors this whole family of formulas has produced
  today (the `2.4495` vs `2.6733` slip, in particular).
