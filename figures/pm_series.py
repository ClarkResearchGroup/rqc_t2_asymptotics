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
are the ones section 2 of `theory_revised.tex` is drawn from.  A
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
import json
import math

import numpy as np

ROOT = '/Users/danielbelkin/vibecoding/rqc_t2_asymptotics'
REF = f'{ROOT}/families/perfect_matching/reference'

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
# theory_revised.tex section 2 -- the four depth-to-reach series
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


def addweak_depth_form(n, eps, q=2):
    """eq:rv-addweakdepth.
    T = ln( Lambda/sqrt(2 pi (q^2-1)) * sqrt(n)/eps ) / ln(1/lambda_*)."""
    amp = LAMBDA[q] / math.sqrt(2.0 * math.pi * (q * q - 1))
    return math.log(amp * math.sqrt(n) / eps) / math.log(1.0 / lam_form(n, q))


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


def addweak_depth(q=2, epss=(1e-2, 1e-4)):
    """Section 2, eq:rv-addweakdepth.  Exact additive-weak depth-to-reach on
    15 sizes, n = 8..1024, from the same-sign shell chain's exact law.

    ONE SERIES, TWO NOTIONS.  Measurable weak IS this quantity at k=2 by
    prop:meas -- an equality, not an approximation -- so the reference section
    carries both notions on one curve and this accessor selects
    `additive_weak`.  A figure that drew two lines here would be drawing one
    number twice and inviting the reader to see agreement as evidence.

    VERIFIED RANGE: residual +0.495 layers at n=8, +0.0035 at n=1024
    (eps=1e-2); worst |residual| over the whole sweep 0.495 layers.
    """
    byeps = {}
    for r in _load('ladder', 'additive_weak_depth'):
        if r['notion'] == 'additive_weak' and r['q'] == q:
            byeps.setdefault(r['eps'], {})[r['n']] = r['value']
    return _depth_series(
        byeps, addweak_depth_form, q,
        'additive / measurable weak (depth)', '[V] exact; form [D]',
        "reference/ladder.json:additive_weak_depth notion='additive_weak'"
        " (measurable_weak is the same rows, equal by prop:meas)", epss=epss)


def relstrong_depth(q=2, epss=(1e-2, 1e-4), coordinate='class'):
    """Section 2, eq:rv-relstrongdepth.  Exact relative-strong depth-to-reach
    on 15 sizes, n = 8..1024, from the mixed-sector weight chain.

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
    3.2e-9 layers for n >= 24 and differ by 5.1e-3 layers at n=8, eps=1.
    The default is 'class' because that is the coordinate the amplitude
    1/pi~(1) is stated in.

    The `corruption` control row (the transposed applier at n=128) is filtered
    out here.  It is in the file on purpose and must never reach a figure.

    VERIFIED RANGE: residual -2.93 layers at n=8, +0.0023 at n=1024
    (eps=1e-2).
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
    return out


def addstrong_depth(q=2, epss=(1e-2, 1e-4), section='additive_strong'):
    """Section 2, eq:rv-addstrongdepth.  Exact additive-strong depth-to-reach
    on 16 sizes, n = 8..4096, from the mixed sector's marked (k,s) chain.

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
    label claim's verified range -- q=2, n = 4, 6, 8, 14, T = 1..12, checked
    against `all_notions.json`'s argmax, tie count and winning sector -- and
    is a LOWER BOUND outside it.  n = 2 is a recorded exception (the argmax
    there has Pauli support 2 and the two sectors tie).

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
    out['label_claim_range'] = 'q=2, n in {4,6,8,14}, T=1..12; ' \
                               'lower bound outside it; n=2 is an exception'
    return out


ALL = {'rate': rate, 'anticon_amplitude': anticon_amplitude,
       'relweak_residual': relweak_residual, 'addweak_residual': addweak_residual,
       'anticon_depth': anticon_depth, 'relweak_depth': relweak_depth,
       'addweak_depth': addweak_depth, 'relstrong_depth': relstrong_depth,
       'addstrong_depth': addstrong_depth}

#: The five depth series `theory_revised.tex` section 2's figures are drawn
#: from, in the order the section presents them, plus the `lambda_*` panel.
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
    print('\nperfect_matching, theory_revised.tex section 2: '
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


if __name__ == '__main__':
    _report()
    _report_section2()
