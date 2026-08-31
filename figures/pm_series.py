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


ALL = {'rate': rate, 'anticon_amplitude': anticon_amplitude,
       'relweak_residual': relweak_residual, 'addweak_residual': addweak_residual}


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


if __name__ == '__main__':
    _report()
