# T23 — the zero-free-parameter strong-additive depth row, and its verification

*2026-08-31. Follow-up to `theory/epsilon_scaling.tex` (T22), at the user's
request: "find a zero-free-parameter formula that correctly captures the
small-eps, large-n limit (any path)." Kept here because the session scratchpad
is lost at session end (same rationale as `_agents/theorist/t20/README.md`).
Interpreter: `/opt/miniconda3/envs/rqc-t2/bin/python`; run scripts from this
directory. Total runtime of everything below: under a minute except the
`n=4096` sweep (17 s) — all inside the 120 s cap.*

## The formula

Perfect matching, mixed-sector strong additive (= measurable at k=2, with the
standing k=2-only caveat), implicit in `T`, **nothing fitted**:

    eps = 2a * tau_1 * Lambda(q^2 (1 - 1/n)) * sqrt(n / (2 pi (q^2-1))) * lam_*(n,q)^T

    tau_1  = T - S ln n,        S = (alpha + 1/2) / ln(1/lam_inf)
    a      = C_kappa (q^2-1)^{-alpha-1} ln(m) / Gamma(alpha)     [prop:resonance]
    lam_*  = 2/(q^2+1) + 1/(n-1)
    Lambda = the Koenigs linearizer of F(v)=(v^2+q^2)/(q^2+1) at v=1

At q=2: `2a = 1.327711`, `S = 2.673321`. At q=3: `2a = 1.861061`,
`S = 1.091421`. Constants re-verified at 50 digits (mpmath, independent of
`_agents/theorist/t20/koenigs.py`, agreeing with it).

Explicit asymptotic solution (same content, worse finite-size error —
`O(lnln^2/ln)` instead of `O(1/tau_1)`):

    T(n, eps) = [ ln(n^{alpha+1/2}/eps) + ln ln(1/eps)
                  + ln( 2a C_kappa q^{-2 alpha} / (sqrt(2 pi (q^2-1)) ln(1/lam_inf)) )
                ] / ln(1/lam_*)  + o(1)

**The path.** n -> infinity and eps -> 0 jointly, with ln(1/eps) small against
the saturation window (T << q^n — trivially satisfied everywhere measurable).
Measured residual `T_form - T_exact` behaves like
`(const_q) ln n / n + O(1/ln(1/eps))` and goes to zero in both directions.
At fixed n it saturates at `~ const_q ln n / n` (0.135 layers at n=256, 0.003
at n=4096); at fixed eps it does not vanish until n grows. Consistent with
T22 `prop:order`: every measurable regime is the divergent branch, and this
formula is exact along it.

## Evidence (all [V], q=2 and q=3 unless said)

Route: the family's own `mixed_chain.marked_layer_matrix` (2n states),
propagated in the **deviation gauge with per-step mass projection**
(`d -= sum(d)*Pi`) and 1e-100 rescaling. This removes the absolute float64
floor that `epsilon_scaling.tex` sec:limits said blocks eps < 1e-12 — the
"raise the precision" route turned out not to need extended precision, only
the right gauge. Crossings at eps = 1e-30 cost the same as at 1e-2.

Gates (`deep_sweep.py --gate`):
- **G1** mpmath dps=60 propagation of the same matrix, n=64: agrees to
  **3.6e-15 layers** over eps = 1e-2..1e-20.
- **G2** the raw positive-part route (`addstrong_curve`) at n=256: agrees
  within *its* floor (disagreement 2.4e-5 layers at 1e-9, tracking
  `3*(floor/eps)/ln10` decade by decade — the raw route is the limited one).
- **G3** reproduces the T22 residual table (n=256/1024/4096 x 1e-1..1e-9) to
  1e-4 layers, except n=4096/1e-9 at 2.8e-3 — which is the T22 route's own
  declared floor margin (411x) in layers.

Findings (`analyse.py`, data `deep_sweep*.json`; n = 256..4096, eps down to
1e-30, i.e. tau_1 up to ~80):

1. **The slope is exactly `2a`.** Deep-window (tau_1 in [~45, 80]) slope of
   sqrt(kappa) vs tau_1, per n, extrapolated in `ln n / n`:
   q=2: 1.32777–1.32847 against 2a = 1.32771 (0.03%);
   q=3: 1.86274–1.86498 against 2a = 1.86106 (0.1–0.2%).
   A `1/n` extrapolation lands at 1.3247 / 1.847 — short. Affine to
   quad-term ~1e-5 over 40-layer windows.
2. **The factor of two is the notion's own 2, and both prior measurements
   were right.** `eps_a = 2*TVD` (`shared/notions.py::additive_error`);
   the branching slope `a` is the **TVD-normalized** amplitude slope (t20's
   `run2.py` records `tvd = 0.5*sum|d|`, and `amp.py`'s U-slope 0.6614 is
   measured on that); T22's `eq:invert` divides the *notion* by the
   *TVD-closure* unit, so its sqrt(kappa) has slope 2a. Two normalizations
   of one object, not a physics discrepancy. T22's refutation of this
   ("the same-sign weak row needs no 2") is a cross-sector comparison and
   does not bear on this row's direct within-chain measurement — but it now
   isolates a real question, see open item 2.
3. **The finite-n slope deficit is `~ const_q ln n / n`, not `1/n`**
   (const ~ 6.5–7 at q=2, ~15.5 at q=3, drifting; not identified [F]).
   This one observation reconciles every prior number: T22's fitted
   a_inf = 1.3125 was a 1/n-extrapolation artifact of exactly this; t20's
   l1 slope 0.6614 at n=16384 is (2a - 7 ln n/n)/2 = 0.6618 predicted.
4. **Zero-parameter residuals** (`T_form - T_exact`, layers): at n=4096:
   -0.014 (1e-9), -0.005 (1e-15), **+0.003 (1e-30)**; at n=2048, eps<=1e-9:
   |res| <= 0.013. Shallow/moderate-eps deficit is the dropped origin
   (O(1/tau_1)); keeping the full erf closure changes nothing (<=0.001),
   confirming the origin, not the closure, is the next-order term.

## What this supersedes / edits it implies (routed, not made)

- T22 sec:fix's two-fitted-constant row `(a, c)`: the slope is now derived
  (`2a`), leaving only the origin `c` non-derived at finite eps — and the
  origin drops out in the limit. The requested edit to
  `families/perfect_matching/theory_revised.tex` eq:rv-addstrongdepth should
  use the zero-parameter row above, with the finite-eps origin as the one
  remaining [F] refinement (beta_G's l1 value is its derived-but-half-
  verified candidate, `approximations.tex` sec:betaG).
- T22 sec:factor2 ("factor 1.977, open"): **settled** as item 2 above,
  and its refutation-of-the-obvious-explanation is now refuted on both
  sectors — the same-sign row also carries the notion's 2 asymptotically
  (see "The same-sign row" below); the n=8 evidence it rested on was a
  finite-size coincidence.

## The same-sign row (open item 2, now RESOLVED — `samesign_chain.py`)

**There is no missing factor of two anywhere: the same-sign weak-additive
row also carries the notion's 2 asymptotically.** T22 sec:factor2's n=8
check, which found the no-2 closure matching to 4%, was a finite-size
coincidence, and the doublet-counting candidate mechanism is refuted along
with it (nothing needs it).

The object: the same-sign sector conserves `|a| mod 2` (`lumped.py`
PARITY), so the weak argmax row `b = 0` lives on the EVEN parity block of
the same-sign weight chain (built here directly from
`edge_kernel(q,'same')`: a touched equal pair resamples to 11 w.p. r
independent of its state, an unequal pair keeps weight; gated against the
full `2^n` route and the recorded `additive_weak` at n=8 to `2.5e-15`).
Its top eigenvalue is the **upper member of the resonance doublet** —
`0.479546` at n=16, bitwise the value in `rem:resonancedoublet` — and
`lam_1 = lam_inf + 1/n` like everything else.

Measured, q=2 and q=3, n = 8..1024, from the deep deviation profile:

- `E_pi|u_1| * sqrt(2pi) -> 2.000` (1.9984 / 1.9967 at n=1024) and
  `corr(u_1, (w-mu)/sigma) -> -1`: the asymptotic mode is the plain
  Gaussian mean-shift, exactly as on the mixed side. Hence
  `eps_w = |u_1(0)| E|u_1| lam_1^T -> 2 sqrt(gamma n / 2pi) lam_1^T`
  — **with** the 2. Verified: `amp / (2 sqrt(gamma n/2pi))` =
  0.479, 0.797, 0.954, 0.974, 0.986, 0.993, **0.9965** at
  n = 8..512 (q=2; q=3 reaches 0.9885), deficit ~ 1/n.
- **Why n=8 lied**: the recorded fit there is clean (rate 0.5736 IS
  lam_1(8) = 0.57361; window T=8..12 is rate-converged since
  (lam_2/lam_1)^8 ~ 1e-4; amplitude 1.586 = the true n=8 asymptotic
  amplitude 1.588). What is not asymptotic at n=8 is the amplitude's
  *content*: `u_1(0)^2/(gamma n) = 0.23` — the interior Koenigs value is
  4.3x under-built — which near-exactly cancels the notion's factor 2^2
  in D-units, landing within 4% of the no-2 closure. The ratio
  amp/no-2-closure is not flat in n: 0.96, 1.59, 1.91, ... 1.99. One
  size, one accident.

Consequence: the family-wide bookkeeping is uniform — notion = 2*TVD, the
TVD closure is the erf/Gaussian one, and every amplitude (`gamma n` same-
sign, `A_fluid (a tau_1)^2` mixed) pairs with the notion by one overall
factor 2. T22 sec:factor2 should be rewritten to say so (routed, not
made). The n=8 entry also belongs in the family's exceptions ledger: the
same-sign weak amplitude has a verified range in n, and n=8 is below it.

## Open

1. The `ln n / n` slope-deficit coefficient: measured, not derived, still
   drifting at n=4096. (Numerology note: ~7.1 ≈ 2a·2S at q=2 — but the q=3
   value 15.5 breaks the pattern; do not quote.)
2. The origin: c(n) here drifts with the slope deficit and was not
   remeasured cleanly; the T22/betaG open item (1/ln n vs 1/n approach)
   stands.
