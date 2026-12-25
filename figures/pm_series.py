"""Data selection and residuals for the perfect_matching form figures.

NO PLOTTING HERE, deliberately.  The figure conventions (scaling, colour,
annotation) are being settled elsewhere and are expected to change; the
content of these figures is the numbers below, and a convention change must
be an edit to a drawing script and not to this file.

Every series selects rows by the explicit `notion` field of
families/perfect_matching/reference/*.json rather than by position, and every
series records the file and section it came from in `src`.

Each function returns a dict with a fixed shape:

    n     ndarray of sizes
    y     ndarray, the quantity SCALED so the asymptotic form is a constant
    form  float, that constant (for residual series it is 0.0)
    ylab, name, status, q, src   strings for the caption

THE FIVE `*_depth` ACCESSORS DEVIATE FROM THAT SHAPE, DELIBERATELY, and they
are the ones `theory.tex`'s "Asymptotic forms in full" is drawn from.  A
depth-to-reach has no scaling that turns it into a constant -- the deliverable
is stated in LAYERS and the comparison is a curve, not a level -- so for them:

    n       ndarray of sizes
    y       ndarray, the EXACT depth in layers, at `epss[0]`
    form    ndarray, the section-2 boxed formula at the same sizes, NOT a float
    curves  {eps: (n, exact)}      forms  {eps: (n, formula)}
    resid   {eps: (n, formula - exact)}   -- positive OVER-reports the depth,
            which is the safe direction; negative certifies a design that is
            not one, so the sign is not decoration.

Every one of them reads a persisted `reference/*.json` section and computes no
physics.  `families/perfect_matching/` owns the numbers; this file selects and
subtracts.

Run this file to print the table of final relative errors.
"""
import os
import json
import math
import sys

import numpy as np
from scipy.special import lambertw

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = f'{ROOT}/families/perfect_matching/reference'

if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
# THE ONE PHYSICS IMPORT IN THIS FILE, and it is deliberate.  `eq:zero`'s
# amplitude needs the BOUNDARY-STABLE Koenigs linearizer at `q^2(1-1/n)`, which
# is a 20-line two-phase recursion with a documented failure mode if the phases
# are merged.  Re-typing it here would be duplicating physics for the sake of a
# rule about self-containment -- `CONVENTIONS.md` section 9 says duplicate
# physics deliberately as a cross-check and never duplicate infrastructure, and
# a second copy of one recursion is the second thing, not the first.  The
# family owns it; this file calls it.
from families.perfect_matching import addstrong_deep as AD   # noqa: E402

#: gamma(q) = Lambda(q)^2/(q^2-1), the Koenigs linearizer read in the
#: interior.  theory.tex "The symbols" table; no closed form is known.
GAMMA = {2: 2.159339733, 3: 5.157079553, 5: 14.310534720}

#: the fitted affine amplitude of theory.tex section 2, q=2, least squares on
#: the exact amplitudes over n = 128..1024.  Only d is a new constant.
AFFINE_C, AFFINE_D = 2.159056, -4.0911


def _load(fname, section):
    return json.load(open(f'{REF}/{fname}.json'))[section]


def lam_form(n, q=2):
    """eq:rate, the two-term form: 2/(q^2+1) + 1/(n-1)."""
    return 2.0 / (q * q + 1) + 1.0 / (n - 1)


# ------------------------------------------------------------------ 1. rate
def rate(q=2):
    """Section 1, eq:rate.  lambda_*(n) = 2/(q^2+1) + 1/(n-1) + O(n^-2).

    Scaled: (lambda_* - 2/(q^2+1)) * (n-1), whose form is the CONSTANT 1.
    The O(n^-2) of the form is then the approach to that line.

    Two independent routes are unioned because neither alone spans the range:
    anticon.py's shell chain (n = 8..1024) and lamstar.py's stochastic shell
    chain (n = 64..1024, which adds n = 200, 400, 800).  They agree to
    1.8e-12 on the five sizes they share -- checked here, not assumed.
    """
    a = {r['n']: r['value'] for r in _load('anticoncentration', 'curve')
         if r['notion'] == 'anticoncentration_lambda_1' and r['q'] == q}
    b = {r['n']: r['value'] for r in _load('lamstar', 'residual')
         if r['notion'] == 'spectral_gap_weak'
         and r['route'] == 'shell_chain/stochastic' and r['q'] == q}
    shared = sorted(set(a) & set(b))
    disagree = max(abs(a[n] - b[n]) for n in shared) if shared else 0.0
    assert disagree < 1e-10, f'the two lambda routes disagree by {disagree}'
    lam = dict(a)
    lam.update(b)
    n = np.array(sorted(lam), float)
    y = (np.array([lam[k] for k in sorted(lam)]) - 2.0 / (q * q + 1)) * (n - 1)
    return dict(n=n, y=y, form=1.0, lam=np.array([lam[k] for k in sorted(lam)]),
                ylab=r'$(\lambda_*-\frac{2}{q^2+1})\,(n-1)$',
                name='spectral gap (weak)', status='[C] form, [V] here',
                q=q, shared_routes_agree_to=disagree,
                src='reference/anticoncentration.json:curve'
                    ' + reference/lamstar.json:residual')


# ------------------------------------------- 2. anticoncentration amplitude
def anticon_amplitude(q=2):
    """Section 2, eq:f-ac.  AC(n,T) ~= gamma(q) n lambda^T.

    Scaled: A(n)/n, whose DERIVED form is the constant gamma(q) [D].  The
    fitted affine amplitude A = c n + d of the same subsection is returned
    alongside as `affine` -- it is a curve, not a line, and the difference
    between the two is the whole content of that subsection's "Finite n"
    paragraph.  Marking which is which matters: gamma is [D], d is [F].
    """
    a = {r['n']: r['value'] for r in _load('anticoncentration', 'curve')
         if r['notion'] == 'anticoncentration_amplitude' and r['q'] == q}
    n = np.array(sorted(a), float)
    y = np.array([a[k] for k in sorted(a)]) / n
    affine = (AFFINE_C * n + AFFINE_D) / n if q == 2 else None
    return dict(n=n, y=y, form=GAMMA[q], affine=affine,
                ylab=r'$A(n)/n$', name='anticoncentration (amplitude)',
                status='[F] finite-$n$ form, [V] here; $\\gamma(q)$ [D]',
                q=q, src='reference/anticoncentration.json:curve'
                        " notion='anticoncentration_amplitude'")


# ---------------------------------------------------- 3. relative weak depth
def _crossing(Ts, vs, eps):
    """First depth at which the curve falls to eps, linear in log eps."""
    ly = np.log(vs)
    t = math.log(eps)
    for i in range(len(ly) - 1):
        if ly[i] >= t >= ly[i + 1]:
            return Ts[i] + (ly[i] - t) / (ly[i] - ly[i + 1])
    return None


def relweak_residual(q=2, epss=(1e-1, 1e-2, 1e-3)):
    """Section 2, eq:f-relweak.  eps_r(t) = exp(gamma(q) n lambda^t) - 1.

    Scaled into the deliverable's own currency: the depth residual
    T_formula - T_exact in layers, whose form is the constant 0.  Positive
    over-reports the depth (safe); negative under-reports it (certifies a
    design that is not one), so the SIGN is not decoration.

    T_formula uses eq:rate's two-term lambda AND ln(1+eps) in place of eps --
    theory.tex section 2 states that pairing is not optional, and mixing the
    halves takes the accuracy of neither.
    """
    rows = [r for r in _load('phase13', 'sweep')
            if r['notion'] == 'relative_weak' and r['q'] == q
            and r['T'] is not None]
    byn = {}
    for r in rows:
        byn.setdefault(r['n'], {})[r['T']] = r['value']
    out = {}
    for eps in epss:
        ns, res = [], []
        for nn in sorted(byn):
            Ts = sorted(byn[nn])
            te = _crossing(Ts, np.array([byn[nn][t] for t in Ts]), eps)
            if te is None:
                continue
            tf = math.log(GAMMA[q] * nn / math.log1p(eps)) / math.log(1 / lam_form(nn, q))
            ns.append(nn)
            res.append(tf - te)
        out[eps] = (np.array(ns, float), np.array(res))
    n = out[epss[0]][0]
    return dict(n=n, y=out[epss[0]][1], form=0.0, curves=out,
                ylab=r'$T_{\rm formula}-T_{\rm exact}$  (layers)',
                name='relative weak (depth)', status='[D] upstream, [V] here',
                q=q, src="reference/phase13.json:sweep notion='relative_weak',"
                        ' route pair_chain')


# --------------------------------------------------- 4. additive weak depth
def addweak_residual(q=2):
    """Section 3, eq:f-addweak / eq:f-addweakX.  X(n) = sqrt(gamma(q) n / 2pi).

    The recorded quantity IS the residual: ladder.py's top rung (the delivered
    formula, E5) against its bottom rung (exact, E0), in layers, at the three
    targets the subsection quotes.  Form is the constant 0.

    UNIT: both rungs are crossed in the NOTION's unit (`2 TVD`, prop:add) as
    of 2026-08-31.  The residual is a DIFFERENCE of two depths so the unit
    nearly cancels out of it -- but not entirely: the move is 0.1124 layers at
    n=8 and 0.0008 at n=1024.  `previous_value` is on every row.  The old
    TVD-unit residuals are kept under `residuals.json:additive_tvd`.

    Measurable weak equals additive weak at k=2 by prop:meas, and the measured
    difference is exactly 0.0 bitwise for every even n <= 8 and every T <= 12,
    so this figure carries the measurable-weak row too -- by a proposition
    plus a bitwise check, which is a different kind of evidence from the
    curve itself and must be said rather than implied.
    """
    rows = [r for r in _load('residuals', 'additive')
            if r['notion'] == 'additive_weak' and r['q'] == q
            and r['n'] is not None and r['eps'] is not None]
    out = {}
    for r in rows:
        out.setdefault(r['eps'], {})[r['n']] = r['value']
    curves = {e: (np.array(sorted(d), float),
                  np.array([d[k] for k in sorted(d)])) for e, d in out.items()}
    n = curves[1e-2][0]
    return dict(n=n, y=curves[1e-2][1], form=0.0, curves=curves,
                ylab=r'$T_{\rm formula}-T_{\rm exact}$  (layers)',
                name='additive / measurable weak (depth)', status='[D, V]',
                q=q, src="reference/residuals.json:additive"
                        " notion='additive_weak', route 'depth residual, E5 - E0'")


# ==========================================================================
# theory.tex, "Asymptotic forms in full" -- the four depth-to-reach series
# ==========================================================================
# Every accessor below reads a persisted reference section and does no
# physics.  The stages that produced them, in order:
#
#   lambda_*            anticon.py stage_curve  + lamstar.py stage_residual
#   anticoncentration   anticon.py stage_depth        -> :depth
#   additive weak       ladder.py  stage_depth        -> :additive_weak_depth
#   relative strong     mixed_chain.py stage_relative_strong -> :relative_strong
#
# Before 2026-08-31 two of the four existed only in a scratch directory, so
# section 2 referenced figures the repo could not rebuild.  That is the defect
# these accessors close; keep them reading `reference/*.json` and nothing else.

#: Lambda(q), from gamma(q) = Lambda(q)^2/(q^2-1).  Derived rather than
#: tabulated a second time: two tables of the same constant drift.
LAMBDA = {q: math.sqrt(g * (q * q - 1)) for q, g in GAMMA.items()}


def ac_depth_form(n, eps, q=2):
    """eq:rv-acdepth.  T = ln( Lambda^2/(q^2-1) * n/eps ) / ln(1/lambda_*).

    NOTE the difference from `relweak_residual`'s formula, and it is not an
    inconsistency: that one carries `ln(1+eps)` in place of `eps`, which is
    the exact relative-error bookkeeping.  Section 2 quotes the simplified
    pairing, and section 2's figure has to be drawn against what section 2
    boxes.  The two differ by `ln(eps/ln(1+eps))/ln(1/lambda_*)`, which is
    0.0055 layers at eps=1e-2 and 5.5e-5 at 1e-4 -- below the plotting
    resolution, but the reason it is small is not the reason to conflate them.
    """
    return math.log(GAMMA[q] * n / eps) / math.log(1.0 / lam_form(n, q))


def addweak_depth_form(n, eps, q=2, unit='diamond'):
    """eq:rv-addweakdepth, IN THE NOTION'S UNIT.

        T = ln( 2 * Lambda/sqrt(2 pi (q^2-1)) * sqrt(n)/eps )
            / ln(1/lambda_*)

    THE FACTOR 2 IS THE NOTION'S, and it was missing here until 2026-08-31.
    `PATTERN.md` section 0.7 writes the additive closure as
    `Err(T) ~ sqrt(A/2pi) lambda_*^T` with `Err = max_b TVD`, and `prop:add`
    makes the additive error `2 max_b TVD`.  So the amplitude of the NOTION is
    `2 sqrt(A/2pi)` and the depth is `ln2/ln(1/lambda_*)` = 0.7565 layers
    deeper asymptotically at q=2 (0.4307 at q=3).  The recorded exact data in
    `ladder.json:additive_weak_depth` moved into notion units in the same
    change, so form and data are in one unit again -- and the RESIDUAL between
    them is almost unchanged, which is why nothing downstream looked wrong.

    `unit='tvd'` returns the old expression.  It is kept, and named, because
    `ladder.json:additive_weak_depth_tvd` is recorded in that unit and a
    residual has to be taken against a form in the same one.

    THE AMPLITUDE'S VERIFIED RANGE IS NOT THE DATA'S RANGE.  The `2 sqrt(gamma
    n / 2 pi)` amplitude is verified over `n = 32..512` at q=2 (ratio 0.954 ->
    0.9965); at `n = 8` it is 52% low and at `n = 16` 20% low.  See
    `ladder.AMPLITUDE_EXCEPTIONS` -- `addweak_depth` puts that ledger on its
    returned dict rather than leaving it in a docstring.
    """
    if unit not in ('diamond', 'tvd'):
        raise ValueError(f'unit={unit!r}: one of "diamond" (the notion, '
                         f'2*TVD) or "tvd" (its half)')
    amp = LAMBDA[q] / math.sqrt(2.0 * math.pi * (q * q - 1))
    if unit == 'diamond':
        amp *= 2.0
    return math.log(amp * math.sqrt(n) / eps) / math.log(1.0 / lam_form(n, q))


def addstrong_zero_form_eps(n, T, q=2):
    """`eq:zero` as an eps: the strong-additive error predicted at depth `T`,
    WITH NO FITTED CONSTANT.  `None` where `tau_1 <= 0`.

        eps = 2a(q) tau_1 Lambda(q^2(1-1/n)) sqrt(n/(2 pi (q^2-1)))
              lambda_*(n,q)^T
        tau_1 = T - S(q) ln n,   S = (alpha + 1/2)/ln(1/lambda_inf)

    Delegates to `families.perfect_matching.addstrong_deep`, which owns the
    boundary-stable Koenigs linearizer and the constants.  `2a = 1.327711` and
    `S = 2.673321` at q=2; `1.861062 / 2.011965` at q=3;
    `2.176762 / 1.724160` at q=5.
    """
    return AD.zero_form_eps(n, T, q)


def addstrong_zero_depth_form(n, eps, q=2):
    """`eq:zero` as a DEPTH -- solve the implicit equation above for `T`.

    THIS SUPERSEDES `addstrong_depth_form`, which implements
    `epsilon_scaling.tex` eq:current.  Two differences that matter to a figure:

    * eq:current has no amplitude at all (it boxes the power `n^{alpha+1/2}`
      with an `O(1)` remainder), so its residual is `O(1)`-sized BY
      CONSTRUCTION -- `-1.31` layers at n=4096, eps=1e-1.  This one's residual
      at the same cell is `-0.27`, and at `eps = 1e-20` it is `-0.0008`.
    * **NEVER add eq:current's `-(q^2+1)/(2(q^2-1) ln m)/n` on top of this
      one.**  The exact `Lambda(q^2(1-1/n))` already contains that finite-`n`
      correction; adding it applies the same term twice.  (Theo, T23.)

    `None` where the row has no content at that `(n, eps)` -- i.e. where the
    solution would sit at `tau_1 <= 0`.  A `None` is better than a number here:
    the row is an asymptotic statement on the divergent branch and returning a
    negative `eps` below the offset is the kind of thing that gets plotted.
    """
    return AD.zero_form_depth(n, eps, q)


def addstrong_omega(q):
    """`omega(q)` of `theory.tex` \\S2.4, the row's one `q`-only constant.

        omega(q) = sqrt(2 pi) q^{2 alpha} (q^2-1)^{alpha+3/2} Gamma(alpha)
                   / ( 2 beta(q)^2 ln(2q^2/(q^2+1)) )

    Written as the document prints it rather than as `exp(-C0)`, so the code
    implements the equation a reader sees; the two are asserted equal below, to
    `1e-13` relative, which is what makes the transcription checked rather than
    trusted.  `1.3801661 / 0.2607110 / 0.0304283` at `q = 2 / 3 / 5`.

    **NOT `kappa(q)`.**  `theory.tex` binds that name to the family's one
    FITTED constant; this one is derived and the row's headline is that nothing
    in it is fitted.
    """
    c = AD.constants(q)
    a = c['alpha']
    om = (math.sqrt(2.0 * math.pi) * q ** (2.0 * a) * (q * q - 1.0) ** (a + 1.5)
          * math.gamma(a)
          / (2.0 * c['C_kappa'] ** 2 * math.log(2.0 * q * q / (q * q + 1.0))))
    C0 = (math.log(c['two_a']) + math.log(c['C_kappa']) - a * math.log(q * q)
          - 0.5 * math.log(2.0 * math.pi * (q * q - 1.0)))
    ref = math.exp(-C0)
    if abs(om / ref - 1.0) > 1e-13:
        raise AssertionError(
            f'omega({q}) transcription: printed form gives {om!r}, '
            f'exp(-C0) from addstrong_deep.constants gives {ref!r}')
    return om


def addstrong_e3_depth_form(n, eps, q=2):
    """**`theory.tex` `eq:rv-addstrongexplicit`** -- the boxed row of \\S2.4.

        T = [ W_{-1}(omega(q) eps ln lam_*(n,q)) - (alpha(q)+1/2) ln n ]
            / ln lam_*(n,q)

    `eq:rv-addstrongdepth` with `Lambda` replaced by its own boundary power law
    -- the only approximation -- and the `tau_1` self-consistency resummed
    exactly through `W_{-1}` rather than truncated.  Nothing fitted.

    It differs from `addstrong_zero_depth_form` by `O(1/n)` UNIFORMLY in `eps`:
    at `q=2`, at most `0.131` layers at `n=80` over `eps = 1e-1..1e-20`,
    `0.019` at `n=1024`, `0.006` at `n=4096`.  That is the whole difference
    between the two, and it is why this row and not the implicit solve is what
    the figure draws: the figure's job is to show how the ROW differs from the
    data, so the row has to be the line.

    `None` where the `W_{-1}` argument leaves `[-1/e, 0)`, which is where the
    row has no content -- `n = 2`, where `lam_*(2,q) > 1` and the chain does
    not contract, and the large-`eps` end where the solution would sit at
    `tau_1 <= 0`.  The superseded `eq:rv-addstrongexplicit` was a bare
    logarithm with no branch structure and returned a plausible positive number
    at every `eps > 0.223` at `n = 1024`; returning `None` is the point.
    """
    lam = AD.lam_star(n, q)
    if not 0.0 < lam < 1.0:
        return None
    L = math.log(lam)
    z = addstrong_omega(q) * eps * L
    if not -1.0 / math.e <= z < 0.0:
        return None
    a = AD.constants(q)['alpha']
    return (lambertw(z, k=-1).real - (a + 0.5) * math.log(n)) / L


def addstrong_lambertw_depth_form(n, eps, q=2):
    """theory.tex summary table, row 6 (strong / additive): the closed form.

        T = (alpha+1/2)/g * ln(n)  -  W_{-1}(-kappa eps) / g
        kappa = g * exp(-C0)
        C0 = ln(2a) + ln(C_kappa) - alpha*ln(q^2) - 0.5*ln(2 pi (q^2-1))
        g = ln(1/lambda_inf)

    `eq:zero`'s (`addstrong_zero_depth_form`'s) own $n\\to\\infty$ limit --
    `lambda_*(n,q) -> lambda_inf` and `Lambda(q^2(1-1/n))` to its own
    boundary power-law limit -- solved EXACTLY for `T` via the lower real
    branch of the Lambert W function rather than truncated. A first attempt
    truncated this same expansion at its leading term (`W_{-1}(z) ~ ln(-z)`)
    and never closed the gap to `addstrong_zero_depth_form` at any `n`,
    because the dropped `ln(-ln(-z))` term does not depend on `n`; this one
    matches it to float precision by `n ~ 1e8`-`1e10`. All constants from
    `families.perfect_matching.addstrong_deep.constants`, no fitting.
    """
    c = AD.constants(q)
    g = math.log(1.0 / c['lam_inf'])
    p = c['alpha'] + 0.5
    C0 = (math.log(c['two_a']) + math.log(c['C_kappa'])
          - c['alpha'] * math.log(q * q)
          - 0.5 * math.log(2.0 * math.pi * (q * q - 1.0)))
    kappa = g * math.exp(-C0)
    W = lambertw(-kappa * eps, k=-1).real
    return (p / g) * math.log(n) - W / g


def addstrong_depth_form(n, eps, q=2):
    """eq:rv-addstrongdepth.
    T = ln( n^{alpha(q)+1/2} / eps ) / ln(1/lambda_*(n,q))
        - (q^2+1) / (2 (q^2-1) ln(2q^2/(q^2+1))) / n,
    with alpha(q) = ln((q^2+1)/2) / ln(2q^2/(q^2+1)).

    TWO THINGS THIS FORM DOES NOT HAVE, and both matter for reading the
    residual it is subtracted from.

    It has NO amplitude constant.  `sec:f-addstrong` carries a fitted
    kappa(q) inside c = 2.4458 at q=2; eq:rv-addstrongdepth boxes the power
    n^{alpha+1/2} alone with an O(1) remainder, so the residual below is
    O(1)-sized BY CONSTRUCTION and its size is not evidence against the form.
    What the residual is for is its DEPENDENCE, and the sweep at nine targets
    is where that lives.

    `n**(alpha+0.5)` is never formed.  It is 10^8.85 at n=4096 and would
    overflow float64 by about n = 10^126; the exponent multiplies a log
    instead, the same reason `relstrong_depth_form` sums logs.
    """
    lg = math.log(2.0 * q * q / (q * q + 1))
    alpha = math.log((q * q + 1) / 2.0) / lg
    corr = (q * q + 1) / (2.0 * (q * q - 1) * lg)
    return ((alpha + 0.5) * math.log(n) - math.log(eps)) \
        / math.log(1.0 / lam_form(n, q)) - corr / n


def relstrong_depth_form(n, eps, q=2):
    """eq:rv-relstrongdepth.
    T = ln( q^{(q^2+1)/ln((q^2+1)/2)} / (q^2-1) * q^{2n}/(n eps) )
        / ln( (q^2+1)/2 ).

    Written as a sum of logs, never as a ratio of the quantities themselves:
    `q^{2n}` is `10^616` at n=1024, q=2, and forming it before taking the log
    overflows float64 at about n=512.  The same reason `mixed_chain.py` keeps
    an exact log10 of the stationary mass instead of the mass.
    """
    lg = math.log((q * q + 1) / 2.0)
    kappa = (q * q + 1) / lg
    return (kappa * math.log(q) - math.log(q * q - 1)
            + 2 * n * math.log(q) - math.log(n) - math.log(eps)) / lg


def _depth_series(byeps, form_fn, q, name, status, src, ylab=None,
                  epss=(1e-2, 1e-4)):
    """Assemble the deviant depth shape documented at the top of this file."""
    curves, forms, resid = {}, {}, {}
    for eps in epss:
        d = byeps.get(eps, {})
        ns = sorted(k for k, v in d.items() if v is not None)
        if not ns:
            continue
        n = np.array(ns, float)
        ex = np.array([d[k] for k in ns])
        fo = np.array([form_fn(k, eps, q) for k in ns])
        curves[eps] = (n, ex)
        forms[eps] = (n, fo)
        resid[eps] = (n, fo - ex)
    if not curves:
        raise ValueError(f'{name}: no rows at any of eps={epss} -- the '
                         f'reference section is present but empty at these '
                         f'targets, which is a stage that did not run')
    n0, y0 = curves[epss[0]]
    return dict(n=n0, y=y0, form=forms[epss[0]][1], curves=curves,
                forms=forms, resid=resid, epss=tuple(curves),
                ylab=ylab or r'depth to reach $\varepsilon$  (layers)',
                name=name, status=status, q=q, src=src)


def anticon_depth(q=2, epss=(1e-2, 1e-4)):
    """Section 2, eq:rv-acdepth.  Exact anticoncentration depth-to-reach on
    43 sizes, n = 4..1024, from the same-sign shell chain.

    VERIFIED RANGE of the form, and it is not the range of the data: the
    residual `T_form - T_exact` is +14.87 layers at n=4 and -0.0043 at n=1024
    (eps=1e-2), so the form is an asymptotic statement and the small-n points
    are there to show where it starts holding, not to be scored by it.

    Provenance: `anticon.py stage_depth`, gated on the 7-size overlap with
    `anticoncentration.json:ladder`'s E0 rung -- 6 of 7 bitwise identical, one
    ULP at n=64 (`working_notes.md`, 2026-08-31).
    """
    byeps = {}
    for r in _load('anticoncentration', 'depth'):
        if r['notion'] == 'anticoncentration' and r['q'] == q:
            byeps.setdefault(r['eps'], {})[r['n']] = r['value']
    return _depth_series(
        byeps, ac_depth_form, q, 'anticoncentration (depth)',
        '[V] exact; form [D]',
        "reference/anticoncentration.json:depth notion='anticoncentration',"
        ' route shell_chain', epss=epss)


def relweak_depth(q=2, epss=(1e-2, 1e-4)):
    """The `relative_weak` companion series of the SAME figure, 39 sizes,
    n = 4..80, from the pair chain.

    Not a second formula: section 2 states that relative weak and
    anticoncentration have the same depth-to-reach, and this series is what
    that claim is checked against.  `agrees_to` on the returned dict is the
    worst gap against `anticon_depth` over the overlap EXCLUDING n=4, and
    `n4_gap` is n=4 on its own -- the one size at which the argmax label is
    never (0,0), so it is a documented exception and must not be averaged into
    a single "they agree to X" number.

    Right of n=80 there is no relative-error evidence at all; a caption that
    lets the anticoncentration dots stand for both notions past that point is
    claiming something no row here supports.
    """
    rows = [r for r in _load('phase13', 'sweep')
            if r['notion'] == 'relative_weak' and r['q'] == q
            and r['T'] is not None]
    byn = {}
    for r in rows:
        byn.setdefault(r['n'], {})[r['T']] = r['value']
    byeps = {}
    for eps in epss:
        for nn in sorted(byn):
            Ts = sorted(byn[nn])
            te = _crossing(Ts, np.array([byn[nn][t] for t in Ts]), eps)
            if te is not None:
                byeps.setdefault(eps, {})[nn] = float(te)
    out = _depth_series(
        byeps, ac_depth_form, q, 'relative weak (depth)', '[V] exact; form [D]',
        "reference/phase13.json:sweep notion='relative_weak', route pair_chain",
        epss=epss)
    ac = anticon_depth(q, epss)
    gaps, n4 = {}, {}
    for eps in out['curves']:
        an, av = ac['curves'][eps]
        rn, rv = out['curves'][eps]
        a = dict(zip(an.astype(int), av))
        r = dict(zip(rn.astype(int), rv))
        both = sorted(set(a) & set(r))
        n4[eps] = abs(a[4] - r[4]) if 4 in both else None
        rest = [abs(a[k] - r[k]) for k in both if k != 4]
        gaps[eps] = max(rest) if rest else None
    out['agrees_to'] = gaps
    out['n4_gap'] = n4
    return out


def addweak_depth(q=2, epss=(1e-2, 1e-4), unit='diamond'):
    """Section 2, eq:rv-addweakdepth.  Exact additive-weak depth-to-reach on
    19 sizes, n = 4..1024, from the same-sign shell chain's exact law.

    ONE SERIES, TWO NOTIONS.  Measurable weak IS this quantity at k=2 by
    prop:meas -- an equality, not an approximation -- so the reference section
    carries both notions on one curve and this accessor selects
    `additive_weak`.  A figure that drew two lines here would be drawing one
    number twice and inviting the reader to see agreement as evidence.

    THE UNIT.  Both the data and the form are the NOTION, `eps_a = 2 max_b
    TVD` (`prop:add`).  Before 2026-08-31 both were the TVD while the data was
    labelled `additive_weak`; the residual was therefore right and the level
    was `ln2/ln(1/lambda_*)` = 0.76 layers low.  `unit='tvd'` selects the
    kept-as-recorded TVD rows and the TVD form, for anyone reconciling against
    a number quoted before that date.

    TWO THINGS ON THE RETURNED DICT THAT THE CAPTION NEEDS.

    `label_claim_exceptions` -- `n = 4` is in the sweep and its curve is a
    LOWER BOUND, not the notion: the ladder is evaluated at the extremal row
    `h = 0`, which at `n = 4` is not the argmax.  It is swept because `n <= 12`
    is where the dense route can check anything at all, and flagged rather than
    cropped.

    `amplitude_exceptions` / `amplitude_verified_range` -- the FORM's
    amplitude, `2 sqrt(gamma n/2pi)`, is verified over `n = 32..512` at q=2.
    At `n = 8` it is 52% low (ratio 0.479) because the interior Koenigs value
    is 4.3x under-built there.  So the small-`n` residual is not the form being
    scored badly by good data; it is the form making no claim.

    VERIFIED RANGE, REMEASURED in notion units (eps=1e-2): residual `+0.3825`
    layers at n=8, `+0.0026` at n=1024, and `+10.35` at n=4.  The n=4 number
    is not a score of the form twice over -- it is a lower-bound point AND it
    is far below the amplitude's verified range -- so read the panel from
    n = 32 rightwards and read n = 4..16 as the range's left edge.
    """
    if unit not in ('diamond', 'tvd'):
        raise ValueError(f'unit={unit!r}: "diamond" (the notion) or "tvd"')
    from families.perfect_matching import ladder as LD
    section, notion = (('additive_weak_depth', 'additive_weak')
                       if unit == 'diamond' else
                       ('additive_weak_depth_tvd', 'additive_weak_tvd'))
    byeps, excepted = {}, []
    for r in _load('ladder', section):
        if r['notion'] == notion and r['q'] == q:
            byeps.setdefault(r['eps'], {})[r['n']] = r['value']
            if r.get('label_claim_holds') is False:
                excepted.append(r['n'])
    out = _depth_series(
        byeps, lambda n, e, qq: addweak_depth_form(n, e, qq, unit=unit), q,
        'additive / measurable weak (depth)', '[V] exact; form [D]',
        f"reference/ladder.json:{section} notion='{notion}'"
        " (measurable_weak is the same rows, equal by prop:meas)", epss=epss)
    out['unit'] = (LD.NOTION_UNIT if unit == 'diamond' else LD.TVD_UNIT)
    out['label_claim_exceptions'] = sorted(set(excepted))
    out['label_claim_sizes'] = _addweak_claim_sizes()
    out['label_claim_route'] = (
        "reference/phase13.json:addsweep -- exhaustive over all n+1 query "
        "weights, q=2, T=1..96, gated against the dense 2^n route "
        "(all_notions.json) at n=4..14, T=1..12")
    out['amplitude_exceptions'] = LD.AMPLITUDE_EXCEPTIONS
    out['amplitude_verified_range'] = LD.AMPLITUDE_VERIFIED_RANGE
    return out


def _addweak_claim_sizes():
    """The n at which the additive-weak dominant ROW is verified, READ FROM
    THE DATA rather than hard-coded.

    Until 2026-08-31 this set was `(4, 6, 8, 10, 12, 14)` -- the reach of the
    dense `2^n` route -- and it was hard-coded in `figures/form_pm.py`.  The
    same-sign pair chain propagates the whole row from every query weight, so
    the additive row functional is the same propagation with a different
    reduction, and `phase13.py::addsweep` now searches all `n+1` weights out
    to `n = 80`.  The dense sizes are still in the set: they are where the
    reduced route is GATED, not where the claim stops.

    `n = 4` is excluded here because it is a verified FAILURE -- the argmax
    there is the weight-2 class, all six labels of it -- and it travels
    separately on `label_claim_exceptions` so a figure can draw "checked and
    false" differently from "not checked".
    """
    return tuple(sorted(
        r['n'] for r in _load('phase13', 'addsweep')
        if r['notion'] == 'label_claim_holds' and r['value'] == 1))


def _strong_claim(notion, q=2):
    """**The range on which a mixed-sector strong-notion series IS the notion**,
    read from the records by `crosssector.identified_range`.

    ONE ACCESSOR, because the number was being maintained in four places and
    had drifted in three of them (audits F55, F57, and the coordinator's third
    sighting on `addstrong_depth`'s `label_claim_sizes`, which still returned
    `(4, 6, 8, 10, 12, 14)` while its sibling read the record and
    `form_pm.py` read the record).

    It is the intersection of TWO independent steps and neither implies the
    other:

      **label**         `h = 1` attains the mixed sector's max -- exhaustive
                        over all `h`, `stab_chain.json`;
      **cross-sector**  the mixed sector attains the max over BOTH sectors --
                        `crosssector.json`, and it is the SHORTER of the two
                        in `n` (`80` against `100`), because the same-sign
                        side is capped by `lumped.matching_dp`'s memory.

    `q != 2` returns an empty size set: both steps are `q = 2` only, so every
    `q = 3` / `q = 5` value is a lower bound on the notion and there is
    nothing partial to report.

    Returns the fields every caller should read instead of holding a literal:
    `label_claim_sizes`, `cross_sector_sizes`, `cross_sector_range`.
    """
    from families.perfect_matching import crosssector as XS
    if q != 2:
        return dict(label_claim_sizes=(), cross_sector_sizes=(),
                    cross_sector_range=dict(
                        n_max=None, T_max_by_n={}, mixed_only_sizes=(),
                        note=f'both steps are q=2 only; every q={q} value is '
                             f'a LOWER BOUND on the notion'))
    r = XS.identified_range(notion)
    return dict(
        label_claim_sizes=r['sizes'],
        cross_sector_sizes=r['cross_sector']['sizes'],
        cross_sector_range=dict(
            n_max=r['n_max'], T_max_by_n=r['T_max_by_n'],
            label_step_T_max_by_n=r['label']['T_max_by_n'],
            mixed_only_sizes=r['cross_sector']['mixed_only_sizes'],
            same_route=XS.SOURCES[notion]['same_route'],
            mixed_route=XS.SOURCES[notion]['mixed_route'],
            note=r['note']))


def _attach_strong_claim(out, notion, q=2):
    """ Put `_strong_claim`'s three fields on a depth series, plus the
    per-`eps` boolean mask a figure marks its points with. """
    c = _strong_claim(notion, q)
    out.update(c)
    out['label_claim_verified'] = {
        eps: (out['curves'][eps][0],
              np.array([int(k) in c['label_claim_sizes']
                        for k in out['curves'][eps][0]]))
        for eps in out['curves']}
    return out


def relstrong_depth(q=2, epss=(1e-2, 1e-4), coordinate='class'):
    """Section 2, eq:rv-relstrongdepth.  Exact relative-strong depth-to-reach
    on 18 sizes, n = 4..1024, from the mixed-sector weight chain.

    THE ONLY ROW IN A DIFFERENT COMPLEXITY CLASS: T = Theta(n), not
    Theta(ln n), so this is the one of the four that wants log-log axes.

    TWO THINGS THE OTHER THREE DO NOT HAVE.

    `floored_from` -- `mixed_chain.diagonal_curve` reports the depth at which
    the ratio gauge stopped moving, and past it the curve is a flat, plausible,
    wrong constant.  Rows at or past it are recorded as null, not as numbers.
    `refusals` on the returned dict lists them; it is EMPTY on the current
    sweep (every crossing is below its floor at every size and target), and an
    empty list is the claim, not the absence of one.

    `coordinate` -- 'class' (weight chain at k=1, class mass) or 'label'
    (marked chain at (1,1), per-label mass).  They differ by the multiplicity
    m(1)=n and sec:f-relstrong says it cancels; measured, they agree to
    3.2e-9 layers for n >= 24 and differ by 2.9e-1 / 3.6e-2 / 5.1e-3 layers at
    eps=1 for n = 4 / 6 / 8.  **The n=4 gap is 0.29 LAYERS**, so the "both
    coordinates agree" claim has a left edge and it is inside this panel.
    The default is 'class' because that is the coordinate the amplitude
    1/pi~(1) is stated in.

    The `corruption` control row (the transposed applier at n=128) is filtered
    out here.  It is in the file on purpose and must never reach a figure.

    VERIFIED RANGE: residual -2.93 layers at n=8, +0.0023 at n=1024
    (eps=1e-2).  n = 4, 6, 10 joined the sweep on 2026-08-31; 18 sizes now.
    """
    rows = [r for r in _load('mixed_chain', 'relative_strong')
            if r['notion'] == 'relative_strong' and r['q'] == q
            and r.get('corruption') is None
            and r['coordinate'] == coordinate]
    byeps, refusals = {}, []
    for r in rows:
        byeps.setdefault(r['eps'], {})[r['n']] = r['value']
        if r['value'] is None and r['eps'] in epss:
            refusals.append((r['n'], r['eps'], r['floored_from']))
    out = _depth_series(
        byeps, relstrong_depth_form, q, 'relative strong (depth)',
        '[V] exact; form [D]',
        "reference/mixed_chain.json:relative_strong notion='relative_strong',"
        f" coordinate='{coordinate}'", epss=epss)
    out['refusals'] = sorted(refusals)
    out['coordinate'] = coordinate
    out['floored_from'] = {r['n']: r['floored_from'] for r in rows}
    # F55: this series had NO recorded range at all -- it is a mixed-sector
    # curve and `relative_strong` is the max over both sectors.  It has one
    # now, and it is the same accessor the two additive-strong series use.
    _attach_strong_claim(out, 'relative_strong', q)
    out['label_claim_range'] = (
        f'q=2, n in {out["label_claim_sizes"]}, T <= '
        f'{max(out["cross_sector_range"]["T_max_by_n"].values(), default=0)}; '
        f'LOWER BOUND outside it. The cross-sector step is UNCHECKED at n = '
        f'{list(out["cross_sector_range"]["mixed_only_sizes"])}, and this '
        f'series is quoted at depths well past its T -- see the margin rows '
        f'in crosssector.json, which record that the mixed/same-sign ratio '
        f'DECREASES in T toward a plateau (not increases) on this notion')
    return out


def addstrong_depth(q=2, epss=(1e-2, 1e-4), section='additive_strong'):
    """Section 2, eq:rv-addstrongdepth.  Exact additive-strong depth-to-reach
    on 20 sizes, n = 4..4096, from the mixed sector's marked (k,s) chain.

    **THE FORM THIS IS SUBTRACTED FROM IS SUPERSEDED.**  `addstrong_depth_form`
    is `epsilon_scaling.tex` eq:current; the current box is eq:zero and the
    accessor for it is `addstrong_zero_depth` below.  This one is kept because
    the numbers quoted in `sec:f-addstrong` are against eq:current and a
    residual has to be taken against the form it was quoted against.

    ONE SERIES, TWO NOTIONS, as with `addweak_depth`: measurable strong IS
    this quantity at k=2 by prop:meas, recorded under its own notion name in
    the same section (bitwise identical rows, gated against
    `all_notions.json` where both were computed independently).  This
    accessor selects `additive_strong`.

    `section` -- 'additive_strong' is the 16-size, two-target sweep; pass
    'additive_strong_eps' with epss = (1e-1, ..., 1e-9) for the nine-target
    sweep at n = 256, 1024, 4096.  Same rows, same shape, different cut.

    WHAT THE eps SWEEP SAYS, and it is easy to over-read.  The residual
    T_form - T_exact plateaus in n and keeps moving in eps: at n = 4096 it
    runs -1.311 -> -3.211 over eps = 1e-1 .. 1e-9, a spread of 1.90 layers
    over eight decades, while the same target moves by at most 0.18 layers
    from n = 256 to n = 4096.  **It does not settle over the measured range.
    That is the claim.**  It is NOT a measurement of divergence: a convergent
    3-parameter fit matches the same nine points as well as a divergent
    2-parameter one (rms 0.0256 vs 0.0247), so the data does not discriminate.

    THE LABEL CLAIM IS PART OF THE NUMBER.  The route propagates one label,
    the weight-one mixed Pauli.  It equals `additive_strong` only inside that
    label claim's verified range -- q=2, **n = 4, 6, 8, 10, 12, 14**,
    T = 1..12, checked against `all_notions.json`'s argmax, tie count and
    winning sector -- and is a LOWER BOUND outside it.  n = 2 is a recorded
    exception (the argmax there has Pauli support 2 and the two sectors tie).
    `n = 10, 12` joined the range on 2026-08-31: they were always inside the
    dense route's reach and were being erased from `all_notions.json` by a
    stage that replaced its section instead of merging.

    `refusals` lists any crossing the floor guard declined, with the floor it
    was measured against.  It is EMPTY on both sweeps; the emptiness is the
    claim, and the stage carries a deliberate in-band probe so the refusal is
    demonstrated rather than assumed capable.
    """
    rows = [r for r in _load('mixed_chain', section)
            if r['notion'] == 'additive_strong' and r['q'] == q
            and r.get('corruption') is None and r.get('control') is None
            and r['readout'] == 'depth_to_reach_exact']
    byeps, refusals = {}, []
    for r in rows:
        byeps.setdefault(r['eps'], {})[r['n']] = r['value']
        if r['value'] is None and r['eps'] in epss:
            refusals.append((r['n'], r['eps'], r['floor']))
    out = _depth_series(
        byeps, addstrong_depth_form, q,
        'additive / measurable strong (depth)', '[V] exact; form [D]',
        f"reference/mixed_chain.json:{section} notion='additive_strong'"
        " (measurable_strong is the same rows, equal by prop:meas)",
        epss=epss)
    out['refusals'] = sorted(refusals)
    out['floor'] = {r['n']: r['floor'] for r in rows}
    out['floored_from'] = {r['n']: r['floored_from'] for r in rows}
    out['label'] = 'weight-one mixed Pauli, (k,s) = (1,1)'
    # F57, third sighting: this was the literal `(4, 6, 8, 10, 12, 14)` while
    # `addstrong_zero_depth` and `form_pm.py` both read the record -- three
    # artefacts, two answers. All three now go through `_strong_claim`.
    _attach_strong_claim(out, 'additive_strong', q)
    out['label_claim_range'] = (
        f'q=2, n in {out["label_claim_sizes"]}, T <= '
        f'{max(out["cross_sector_range"]["T_max_by_n"].values(), default=0)}; '
        f'LOWER BOUND outside it. Two steps: the dominant-label claim AND the '
        f'cross-sector step, the latter UNCHECKED at n = '
        f'{list(out["cross_sector_range"]["mixed_only_sizes"])}. n=2 is a '
        f'recorded exception (argmax has Pauli support 2, sectors tie)')
    out['form'] = 'eq:current (SUPERSEDED by eq:zero -- see ' \
                  'addstrong_zero_depth)'
    return out


# ---------------------------- the zero-free-parameter strong-additive row ---
def addstrong_zero_depth(q=2, epss=(1e-2, 1e-4), section=None):
    """**The zero-free-parameter strong-additive depth row** (`eq:zero`),
    exact data against the form, `q = 2, 3, 5`, `eps` down to `1e-20`,
    `n = 4..4096`.

    Source: `reference/addstrong_deep.json:deep_q{2,3,5}`, written by
    `families/perfect_matching/addstrong_deep.py`.  Same chain and same label
    as `addstrong_depth`, in the DEVIATION gauge with a per-step mass
    projection, so the accuracy is relative rather than absolute and a crossing
    at `1e-20` costs what a crossing at `1e-2` costs.  Gated against
    `addstrong_depth`'s own route on their overlap (`n = 32..1024`,
    `eps = 1e-1..1e-9`): worst gap `3.4e-5` layers, `1.21x` the OLD route's own
    floor-implied uncertainty, i.e. the disagreement is the old route's floor.

    SHAPE: the standard `*_depth` shape (`n`, `y`, `form`, `curves`, `forms`,
    `resid`, `epss`), plus:

      `tau1`        {eps: (n, T - S ln n)} -- the row's own variable
      `scored`      {eps: (n, bool)} -- is `n >= FORM_MIN_N = 32`?  Below it
                    the row is an `n -> infinity` statement that makes no
                    claim, and its residual is +97 layers at n=4, eps=1e-20 (the worst
                    cell in the record; +55 at eps=1e-9).  A figure
                    that plots the unscored sizes as though they were scores
                    of the form is reporting an asymptotic range as an error.
      `label_claim_verified`  {eps: (n, bool)} -- `q == 2 and n in
                    {4,6,8,10,12,14}`.  **At `q = 3` and `q = 5` this is FALSE
                    everywhere**: the `2^n` route never recorded those `q`, so
                    nothing has checked that the weight-one mixed Pauli is the
                    additive argmax there and every `q != 2` value is a LOWER
                    BOUND on the notion.  That is the sharpest open gap in the
                    multi-`q` panel and it must be in the caption.
      `unit`        the notion, `2 max_b TVD`, at every `q`.

    MEASURED RESIDUALS (`T_form - T_exact`, layers), nothing fitted:

        q=2   n=4096:  -0.2742 (1e-1)  -0.0144 (1e-9)  -0.0008 (1e-20)
        q=3   n=4096:  +0.0732 (1e-1)  +0.0230 (1e-9)  +0.0166 (1e-20)
        q=5   n=4096:  +0.1822 (1e-1)  +0.0482 (1e-9)  +0.0314 (1e-20)

    and at fixed `eps = 1e-20` the residual falls monotonically in `n` from
    `+0.947 -> -0.001` (q=2), `+0.942 -> +0.017` (q=3), `+1.310 -> +0.031`
    (q=5) over `n = 32..4096`.
    """
    section = f'deep_q{q}' if section is None else section
    rows = [r for r in _load('addstrong_deep', section)
            if r['notion'] == 'additive_strong' and r['q'] == q
            and r.get('corruption') is None
            and r['readout'] == 'depth_to_reach_exact']
    if not rows:
        raise ValueError(
            f'reference/addstrong_deep.json:{section} has no additive_strong '
            f'rows at q={q}. The stage that writes it is '
            f'`addstrong_deep.py sweep{q}`; an empty cut is a stage that did '
            f'not run, not a figure with no data.')
    byeps = {}
    for r in rows:
        byeps.setdefault(r['eps'], {})[r['n']] = r['value']
    out = _depth_series(
        byeps, addstrong_zero_depth_form, q,
        'additive / measurable strong (depth), zero-parameter row',
        '[V] exact; form [D], nothing fitted',
        f"reference/addstrong_deep.json:{section} notion='additive_strong' "
        f"(measurable_strong is the same rows, equal by prop:meas)",
        epss=epss)
    tau1, scored = {}, {}
    by = {(r['n'], r['eps']): r for r in rows}
    # F57: this was a literal while the sibling accessor read the record, so
    # the two additive-strong figures marked the SAME q=2 points differently.
    # It then became an inline read of `stab_chain.json` capped at `n <= 80`
    # BY HAND, which is the cross-sector range written down a fourth time.
    # `_strong_claim` is the one accessor; the `80` is now a consequence of
    # `crosssector.json` and moves when the same-sign sweep moves.
    _attach_strong_claim(out, 'additive_strong', q)
    for eps in out['curves']:
        ns = out['curves'][eps][0]
        tau1[eps] = (ns, np.array([by[(int(k), eps)]['tau1'] for k in ns]))
        scored[eps] = (ns, np.array([by[(int(k), eps)]['form_scored']
                                     for k in ns]))
    out['tau1'] = tau1
    out['scored'] = scored
    out['form_min_n'] = AD.FORM_MIN_N
    out['unit'] = AD.UNIT
    out['label'] = 'weight-one mixed Pauli, (k,s) = (1,1)'
    out['label_claim_range'] = (
        (f'q=2, n in {out["label_claim_sizes"]}; LOWER BOUND everywhere else, '
         f'and that includes EVERY q=3 and q=5 row. TWO steps: the dominant-'
         f'label claim (stab_chain, all h) AND the cross-sector step '
         f'(crosssector.py), the latter UNCHECKED at n = '
         f'{list(out["cross_sector_range"]["mixed_only_sizes"])}')
        if q == 2 else
        f'NONE at q={q}: the 2^n route recorded additive_strong only at q=2, '
        f'so every value here is a LOWER BOUND on the notion')
    out['consts'] = AD.constants(q)
    return out


ALL = {'rate': rate, 'anticon_amplitude': anticon_amplitude,
       'relweak_residual': relweak_residual, 'addweak_residual': addweak_residual,
       'anticon_depth': anticon_depth, 'relweak_depth': relweak_depth,
       'addweak_depth': addweak_depth, 'relstrong_depth': relstrong_depth,
       'addstrong_depth': addstrong_depth,
       'addstrong_zero_depth': addstrong_zero_depth}

#: The five depth series the figures of `theory.tex`'s "Asymptotic forms in full"
#: are drawn from, in the order that section presents them, plus the
#: `lambda_*` panel.
SECTION2 = ('rate', 'anticon_depth', 'relweak_depth', 'addweak_depth',
            'addstrong_depth', 'relstrong_depth')


def _report():
    print('perfect_matching: exact against the written-out forms\n')
    d = rate()
    print(f"1. {d['name']}  {d['status']}  q={d['q']}  "
          f"n={d['n'][0]:.0f}..{d['n'][-1]:.0f} ({len(d['n'])} pts)")
    print(f"   form = {d['form']:.10g}   exact = {d['y'][-1]:.10g}   "
          f"rel err = {abs(d['y'][-1]-d['form'])/d['form']:.3e}"
          f"   one-signed: {'yes (+)' if (d['y']>d['form']).all() else 'no'}")
    print(f"   the two routes agree to {d['shared_routes_agree_to']:.2e}")
    print(f"   src {d['src']}\n")

    d = anticon_amplitude()
    e_g = abs(d['y'][-1] - d['form']) / d['form']
    e_a = abs(d['y'][-1] - d['affine'][-1]) / d['affine'][-1]
    print(f"2. {d['name']}  q={d['q']}  n={d['n'][0]:.0f}..{d['n'][-1]:.0f} "
          f"({len(d['n'])} pts)")
    print(f"   derived form gamma(2) = {d['form']:.10g}   exact = {d['y'][-1]:.10g}"
          f"   rel err = {e_g:.3e}")
    print(f"   fitted affine at n=1024 = {d['affine'][-1]:.10g}   rel err = {e_a:.3e}")
    for k in (16, 32, 64):
        i = int(np.where(d['n'] == k)[0][0])
        print(f"   affine vs exact at n={k}: "
              f"{abs(d['affine'][i]-d['y'][i])/d['y'][i]*100:.2f}%")
    print(f"   src {d['src']}\n")

    for j, fn in ((3, relweak_residual), (4, addweak_residual)):
        d = fn()
        print(f"{j}. {d['name']}  {d['status']}  q={d['q']}")
        for eps in sorted(d['curves']):
            nn, rr = d['curves'][eps]
            k = int(np.argmax(np.abs(rr[nn >= 32]))) if (nn >= 32).any() else 0
            worst = np.abs(rr[nn >= 32])[k] if (nn >= 32).any() else float('nan')
            print(f"   eps={eps:<8g} n={nn[0]:.0f}..{nn[-1]:.0f} ({len(nn)} pts)"
                  f"  final {rr[-1]:+.4f} layers   worst |.| over n>=32: {worst:.4f}"
                  f"   smallest n {rr[0]:+.4f}")
        print(f"   src {d['src']}\n")


def _report_section2():
    """The section-2 depth-to-reach panels, in layers, against their forms."""
    print('\nperfect_matching, theory.tex "Asymptotic forms in full": '
          'depth-to-reach against the boxed forms\n')
    for j, name in enumerate(('anticon_depth', 'relweak_depth',
                              'addweak_depth', 'addstrong_depth',
                              'relstrong_depth'), 1):
        d = ALL[name]()
        print(f"{j}. {d['name']}  {d['status']}  q={d['q']}  "
              f"n={d['n'][0]:.0f}..{d['n'][-1]:.0f} ({len(d['n'])} pts)")
        for eps in sorted(d['resid'], reverse=True):
            n, r = d['resid'][eps]
            big = np.abs(r[n >= 64])
            print(f'   eps={eps:<8g} T_exact {d["curves"][eps][1][0]:9.4f}'
                  f' .. {d["curves"][eps][1][-1]:9.4f} layers   '
                  f'resid (form-exact) {r[0]:+8.4f} at n={n[0]:.0f}, '
                  f'{r[-1]:+8.4f} at n={n[-1]:.0f}, '
                  f'worst over n>=64 {big.max() if big.size else float("nan"):.4f}')
        if 'agrees_to' in d:
            print(f"   vs anticoncentration, worst gap excluding n=4: "
                  f"{ {k: float(v) for k, v in d['agrees_to'].items()} }")
            print(f"   n=4 alone (argmax label is never (0,0)): "
                  f"{ {k: round(float(v), 4) for k, v in d['n4_gap'].items()} }")
        if 'refusals' in d:
            print(f"   coordinate={d.get('coordinate', d.get('label'))}; "
                  f"crossings refused at or past the round-off floor: "
                  f"{d['refusals'] or 'none'}")
        print(f"   src {d['src']}\n")


def _report_zero_row():
    """The zero-free-parameter strong-additive row, all three q, deep in eps.

    Printed separately from `_report_section2` because it is a DIFFERENT FORM
    for a row that section already has: `addstrong_depth` is eq:current and
    this is eq:zero, and putting them in one list invites reading two residuals
    against one box.
    """
    print('\nperfect_matching: the ZERO-FREE-PARAMETER strong-additive row '
          '(eq:zero), q = 2, 3, 5\n')
    for q in (2, 3, 5):
        d = addstrong_zero_depth(q, epss=(1e-2, 1e-5, 1e-10, 1e-20))
        c = d['consts']
        print(f"q={q}  2a={c['two_a']:.6f}  S={c['S']:.6f}  "
              f"alpha={c['alpha']:.6f}   n={d['n'][0]:.0f}..{d['n'][-1]:.0f} "
              f"({len(d['n'])} pts)   {d['status']}")
        print(f"   unit: {d['unit']}")
        print(f"   label claim: {d['label_claim_range']}")
        for eps in sorted(d['resid'], reverse=True):
            n, r = d['resid'][eps]
            sc = dict(zip(d['scored'][eps][0], d['scored'][eps][1]))
            big = np.array([v for k, v in zip(n, r) if sc[k]])
            print(f'   eps={eps:<8g} T_exact {d["curves"][eps][1][0]:8.4f} .. '
                  f'{d["curves"][eps][1][-1]:8.4f}   resid {r[0]:+9.4f} at '
                  f'n={n[0]:.0f} (UNSCORED), {r[-1]:+8.4f} at n={n[-1]:.0f}, '
                  f'worst over n>={d["form_min_n"]} {np.abs(big).max():.4f}')
        print(f"   src {d['src']}\n")


if __name__ == '__main__':
    _report()
    _report_section2()
    _report_zero_row()
