"""Data selection and residuals for the `graphs/complete` \\S2 form figures.

Built on the `perfect_matching` split (`pm_series.py`/`form_pm.py`): NO
PLOTTING HERE.  Every accessor reads a persisted `families/graphs/complete/
reference/*.json` section, or -- for the two POINTWISE eigenvector rows,
where the JSON keeps only reduced deviation statistics and no raw per-label
array -- calls the family's own closed-form / exact-chain FUNCTIONS (never
re-derives them) and computes no physics beyond that call. Every series
records `src`.

WHY THIS FAMILY'S FORM FUNCTIONS DIFFER FROM `perfect_matching`'s.  There,
`lambda_*` itself needed a two-term ASYMPTOTIC approximation inside every
form, because the exact eigenvalue was not cheaply available at the sizes
the forms are quoted at.  Here it is: `spectral.weight_chain_gap(n,q,0)` is
an `O(n)`-state tridiagonal solve, exact at `n` in the thousands, and
`theory.tex`'s \\S2 boxes all write `lambda_1(n,q)` meaning that EXACT value
-- `additive_strong.py`'s own module docstring is explicit that only the
AMPLITUDE is asymptotic, "lambda_1 alone is EXACT ... that is the only the
amplitude expanded half of the task".  So every `*_form` function below
substitutes the exact solve for `ln(1/lambda_1(n,q))` and keeps the
approximation where the family's own theory keeps it: in the amplitude.

Each function returns a dict with a fixed shape:

    n     ndarray of sizes (or, for the two pointwise rows, of labels)
    y     ndarray, the plotted quantity
    form  the boxed formula evaluated the same way
    ylab, name, status, q, src   strings for the caption

THE FOUR `*_depth` ACCESSORS (`antidepth`, `addweak`, `relstrong`,
`addstrong`) follow `pm_series.py`'s DEVIANT depth shape verbatim: `curves`,
`forms`, `resid`, keyed by `eps`.  See that file's header for why.

`addstrong` is the one row with a fifth field, `flat`: `{eps: (n, (C-K) ln
n)}`, the diagnostic `working_notes.md` (2026-09-02) and `additive_strong.py`
use to certify `K(q)` -- NOT closeness of `T_form` to `T_exact` at any one
`n`, but FLATNESS of this quantity across six doublings.  See `addstrong`'s
own docstring before drawing anything else from this row.

Run this file to print the table of residuals against the boxed forms.
"""
import os
import json
import math
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = f'{ROOT}/families/graphs/complete/reference'

if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
# THE PHYSICS IMPORTS.  `pm_series.py` allows itself ONE, for an amplitude
# with no closed form.  Every one of these is instead a closed-form utility
# function (`theta_1`, `kappa`, `G`, `G_bulk`, ...) or the family's one exact
# eigensolve (`weight_chain_gap`) -- nothing here is re-derived, and each is a
# single line in its own file.  Importing all of them, rather than
# transcribing any one, is what keeps every number on this file's side of the
# door in sync with the family's, which owns them.
from families.graphs.complete import spectral                       # noqa: E402
from families.graphs.complete import eigenvector as EV               # noqa: E402
from families.graphs.complete import mixed_eigenvector as MEV        # noqa: E402
from families.graphs.complete import additive_strong as ADS          # noqa: E402


def _load(fname, section):
    return json.load(open(f'{REF}/{fname}.json'))[section]


#: exact same-sign-even lambda_1, cached -- the one call this file makes
#: often enough (every point of every dense form line) to be worth not
#: re-solving.  `README.md` item 3(b): mixed sector's lambda_1 is this value
#: too, identically, so ONE cache serves both.
_LAM_CACHE = {}


def lambda1_exact(n, q=2):
    key = (int(round(n)), q)
    v = _LAM_CACHE.get(key)
    if v is None:
        v = spectral.weight_chain_gap(int(round(n)), q, 0)
        _LAM_CACHE[key] = v
    return v


# ============================================================ 1. eigenvalue
def rate(q=2, js=(1, 2, 3)):
    """\\S2.1.3, eq:rate.  `n(1-lambda_j(n,q)) = j * theta_1(q) + O(1/n)`.

    Two independent routes are unioned, exactly as `pm_series.rate` unions
    two, and their overlap is checked rather than assumed: `spectral.json:
    gap_scaling` (j=1 only, n=32..8192, the deepest reach this family has for
    any eigenvalue check) and `eigenvector.json:eigenvalue` (j=1,2,3,
    n=32..1024). They agree to `<4e-13` at every shared `n` (float roundoff
    on the same underlying tridiagonal solve, not two measurements).
    """
    theta1 = EV.theta_1(q)
    a = {r['n']: r['n_times_gap'] for r in _load('spectral', 'gap_scaling')
         if r['q'] == q}
    ev_rows = [r for r in _load('eigenvector', 'eigenvalue') if r['q'] == q]
    shared = sorted(set(a) & {r['n'] for r in ev_rows})
    disagree = 0.0
    ev_by_n = {r['n']: r for r in ev_rows}
    for nn in shared:
        disagree = max(disagree, abs(a[nn] - ev_by_n[nn]['n_gap'][0]))
    assert disagree < 1e-10, f'the two n(1-lambda_1) routes disagree by {disagree}'

    curves = {}
    for j in js:
        if j == 1:
            ngap = dict(a)
            for r in ev_rows:
                ngap.setdefault(r['n'], r['n_gap'][0])
        else:
            ngap = {r['n']: r['n_gap'][j - 1] for r in ev_rows
                    if len(r['n_gap']) >= j}
        n = np.array(sorted(ngap), float)
        y = np.array([ngap[k] for k in sorted(ngap)])
        curves[j] = (n, y)
    n0, y0 = curves[js[0]]
    return dict(n=n0, y=y0, form={j: j * theta1 for j in js}, curves=curves,
                theta1=theta1, js=js,
                ylab=r'$n\,(1-\lambda_j)$', name='eigenvalue', status='[D]',
                q=q, shared_routes_agree_to=disagree,
                src='reference/spectral.json:gap_scaling (j=1, n<=8192) + '
                    'reference/eigenvector.json:eigenvalue (j=1,2,3, n<=1024)')


# ================================================== 2. eigenvector (same-sign)
def eigenvector_same(q=2, ns=(32, 128, 512)):
    """\\S2.1.1.  `u_1(a) = sqrt(n) G(y)`, `y=|a|/n`, pointwise.

    `eigenvector.json` keeps only REDUCED deviation statistics (`form_max_dev`
    etc.), not the raw profile, so this calls the family's own
    `eigenvector.exact_mode` (the two-sided shooting recurrence, no tail
    wall -- see that function's docstring) at each `n` in `ns`, and its
    closed form `eigenvector.G`. Nothing here is a fit: `G` takes no data.

    `n = 32` is INCLUDED deliberately, not just the largest sizes -- \\S2.1.1's
    remainder is `O(1/n)` and the smallest size in the family's own verified
    range (`README.md` item 4, `n = 32..1024`) is where that remainder is
    largest and most visible; it is a floor stated in the record, not a
    small-size figure hiding behind large ones.
    """
    profiles = {}
    for n in ns:
        lam, v, h, lp, mm = EV.exact_mode(n, q, 0, 1)
        y = h / n
        u = np.sqrt(n) * EV.G(y, q)
        profiles[n] = dict(y=y, exact=v, form=u, mismatch=mm)
    ydense = np.linspace(0.0, 1.0, 600)
    return dict(ns=ns, ydense=ydense, Gdense=EV.G(ydense, q), profiles=profiles,
                ylab=r'$u_1(a)/\sqrt{n}$', name='eigenvector (same-sign)',
                status='[D] no fitted constant', q=q,
                src='families/graphs/complete/eigenvector.py exact_mode(n,q,0,1)'
                    ' (shooting recurrence, no tail wall) vs closed form G(y,q)')


# ================================================== 3. eigenvector (mixed)
def eigenvector_mixed(q=2, ns=(32, 128, 512)):
    """\\S2.1.2.  `u_bulk(a) = sqrt(n) c_q (q^2 y -1) n/(n-|a|-1)`, pointwise,
    `h = 0..n-2` (the LIVE shell -- `h=n-1` is the trap, off this profile by
    construction: `G_bulk` has a pole there).

    `u_trap` is NOT drawn pointwise alongside it: it is the exact normalised
    indicator of one shell (`mixed_eigenvector.trap_log_mass`, measured
    `log_pi_shell_diff = 0.0` to the bit, `reference/mixed_eigenvector.json:
    trap`) and has no profile to compare against a form -- there is nothing
    approximate in it to plot. Its one approximate property, the angle to the
    cluster plane (`sqrt(kappa_q/n)`), is a scalar-in-n statement and belongs
    beside \\S2.1.2's box, not on this row's own axes; the caption states the
    checked value rather than this file plotting a second, incommensurate
    quantity on the same panel.
    """
    profiles = {}
    for n in ns:
        lam, v, lp, mm = MEV.exact_bulk(n, q)
        h = np.arange(n - 1, dtype=float)   # v has n-1 entries, h=0..n-2
        y = h / n
        u = MEV.G_bulk(n, h, q)
        # `v` (from `exact_bulk`) and `u=G_bulk(...)` (which already carries
        # its own `sqrt(n)` prefactor) are ALREADY on the same scale --
        # `mixed_eigenvector.stage_pointwise` compares them directly, `v/u`,
        # with no second `sqrt(n)`.  A first version of this file added one
        # and read a "deviation" that GREW with `n` (5.5 -> 27 over
        # n=32..512), which is `sqrt(n)` in disguise, not the family's own
        # `n x deviation -> flat` result.
        profiles[n] = dict(y=y, exact=v, form=u, mismatch=mm)
    ydense = np.linspace(0.0, 0.995, 600)
    return dict(ns=ns, ydense=ydense, profiles=profiles,
                ylab=r'$u_{\rm bulk}(a)/\sqrt{n}$', name='eigenvector (mixed, bulk)',
                status='[D] no fitted constant', q=q,
                src='families/graphs/complete/mixed_eigenvector.py exact_bulk(n,q)'
                    ' (Dirichlet solve + recurrence) vs closed form G_bulk(n,h,q); '
                    'trap: reference/mixed_eigenvector.json:trap (exact, not pointwise)')


# ============================================== the depth-to-reach machinery
def _depth_series(byeps, form_fn, q, name, status, src, ylab, epss):
    curves, forms, resid = {}, {}, {}
    for eps in epss:
        d = byeps.get(eps, {})
        ns = sorted(d)
        if not ns:
            continue
        n = np.array(ns, float)
        ex = np.array([d[k] for k in ns])
        fo = np.array([form_fn(k, eps, q) for k in ns])
        curves[eps] = (n, ex)
        forms[eps] = (n, fo)
        resid[eps] = (n, fo - ex)
    if not curves:
        raise ValueError(f'{name}: no rows at any of eps={epss}')
    n0, y0 = curves[epss[0]]
    return dict(n=n0, y=y0, form=forms[epss[0]][1], curves=curves, forms=forms,
                resid=resid, epss=tuple(curves), ylab=ylab, name=name,
                status=status, q=q, src=src)


# ============================================= 4. anticoncentration / relweak
def antidepth_form(n, eps, q=2):
    """eq:antidepth.  `T = ln((1-q^-2) n/eps) / ln(1/lambda_1(n,q))`, EXACT
    `lambda_1` (see module docstring)."""
    amp = EV.amplitude_constant(q)
    return math.log(amp * n / eps) / math.log(1.0 / lambda1_exact(n, q))


def antidepth(q=2, epss=(1e-1, 1e-2, 1e-3)):
    """\\S2.2. Same-sign sector, `n = 4..64` (`reference/phase1.json`'s own
    reach for this family -- there is no deeper exact route for the argmax
    sweep this notion needs; `README.md`'s `O(n^3)` row).

    TWO NOTIONS ON ONE CURVE, AND THEY ARE NOT IDENTICAL AT SMALL n.  The
    summary table (\\S1) states relative error (weak) "same as
    anticoncentration"; the underlying arrays (`eps_r` vs `anticon_eps_r`)
    are DIFFERENT functionals (one unbounded-relative, one the notion's own
    bounded readout) that happen to cross every `eps` target at close to the
    same depth. Checked here, not assumed: `depth_to_eps_relative` and
    `depth_to_eps_anticon` agree to `<0.5` layers for `n >= 8` and differ by
    `2.48` layers at `n=4` (`eps=0.1`) -- a real, small exception, not a
    rounding artefact, and it must be visible rather than averaged away.
    Anticoncentration is drawn as the primary series (its amplitude is what
    \\S2.1.1's `G(0)^2 = 1-q^-2` derives); relative weak is a second marker,
    same colour, not a halo -- neither series is a subset of the other's `n`
    range here, so the halo's two established meanings (`figstyle.py`) do
    not apply and reusing the marker for a third one would blur it for every
    other figure that relies on it meaning one of those two things.
    """
    same = [r for r in _load('phase1', 'curves') if r['sector'] == 'same'
            and r['q'] == q]
    byeps_an = {eps: {r['n']: r[f'depth_to_{eps:g}_anticon'] for r in same}
                for eps in epss}
    byeps_rel = {eps: {r['n']: r[f'depth_to_{eps:g}_relative'] for r in same}
                 for eps in epss}
    out = _depth_series(
        byeps_an, antidepth_form, q, 'anticoncentration (depth)', '[V] exact; form [D]',
        "reference/phase1.json:curves sector='same', field "
        "'depth_to_{eps}_anticon'",
        r'$T$   (layers)', epss)
    out['relweak_curves'] = {
        eps: (np.array(sorted(byeps_rel[eps]), float),
              np.array([byeps_rel[eps][k] for k in sorted(byeps_rel[eps])]))
        for eps in epss}
    gaps = {}
    for eps in epss:
        an = dict(zip(*out['curves'][eps]))
        rl = dict(zip(*out['relweak_curves'][eps]))
        both = sorted(set(an) & set(rl))
        gaps[eps] = {int(k): abs(an[k] - rl[k]) for k in both}
    out['anticon_vs_relweak_gap'] = gaps
    return out


# ==================================================== 5. additive / measurable weak
def addweak_form(n, eps, q=2):
    """eq:addweakdepth.  `A_aw = sqrt(2(1-q^-2) n/pi)`, EXACT `lambda_1`."""
    amp = math.sqrt(2.0 * EV.amplitude_constant(q) * n / math.pi)
    return math.log(amp / eps) / math.log(1.0 / lambda1_exact(n, q))


def addweak(q=2, epss=(1e-1, 1e-2, 1e-3)):
    """\\S2.3.  Same-sign sector, `n = 4..64`.  `eps_a` in `phase1.json` is
    already the EXACT max over weight classes (this family's labels partition
    into `S_n`-orbits and `TVD_b` is constant on an orbit, so the class-lumped
    max loses nothing) -- unlike `perfect_matching`'s additive-weak row, there
    is no separate dominant-ROW claim to verify here and no big/translucent
    marker is drawn. `argmax_h_additive` moves around with `n` and `T`
    (informational, on the source rows) but `depth_to_eps_additive` is exact
    regardless of which weight class currently wins.
    """
    same = [r for r in _load('phase1', 'curves') if r['sector'] == 'same'
            and r['q'] == q]
    byeps = {eps: {r['n']: r[f'depth_to_{eps:g}_additive'] for r in same}
             for eps in epss}
    return _depth_series(
        byeps, addweak_form, q, 'additive / measurable weak (depth)',
        '[V] exact; form [D]',
        "reference/phase1.json:curves sector='same', field "
        "'depth_to_{eps}_additive' (measurable_weak equal by prop:meas)",
        r'$T$   (layers)', epss)


# ===================================================== 6. relative strong
def relstrong_form(n, eps, q=2):
    """eq:relstrongdepth.  `A_mix(n) = (1/(n pi_b(b)))(1-kappa_q/n)`, EXACT
    `lambda_1` (\\S2.1.2's mixed-sector value, identical to the same-sign-even
    one -- README item 3(b)).  `pi_b` in LOG form
    (`mixed_eigenvector.trap_log_mass` returns `log(n pi_b(b))`): `q^{2n}`
    overflows float64 past `n ~ 512` at `q=2` and this form is drawn on a
    dense grid that reaches past that.
    """
    kappa_q = MEV.kappa(q)
    inv_n_pib = math.exp(-MEV.trap_log_mass(n, q))   # = 1/(n*pi_b(b))
    A_mix = inv_n_pib * (1.0 - kappa_q / n)
    return math.log(A_mix / eps) / math.log(1.0 / lambda1_exact(n, q))


def relstrong(q=2, epss=(1e-1, 1e-2, 1e-3)):
    """\\S2.5.  Mixed sector, `n = 16,24,32,48,64` (`reference/
    relative_strong.json:depth` -- five sizes only; this is what that stage's
    own dynamic-range wall at `n=518` and its `phase1.row_curve` sweep have
    reached, not a figure choice).

    `depth`'s OWN `predicted` field is NOT what `form` draws here: it comes
    from `log_A` MEASURED off the numeric eigenvector (`cluster_amplitude`,
    `relative_strong.py`), a tighter but not-closed-form cross-check, and
    matching it would be scoring against a different, better-informed route
    than the one \\S2.5 boxes. `relstrong_form` is the CLOSED form
    (`kappa_q`, `pi_b(b)`, nothing fitted) and differs from `predicted` by
    `0.48` layers at `n=16` shrinking to `0.07` at `n=64` -- both derived, in
    different senses, and the residual panel here scores the boxed one.
    """
    rows = _load('relative_strong', 'depth')
    rows = [r for r in rows if r['q'] == q]
    byeps = {}
    for r in rows:
        for at in r['at']:
            if at['eps'] in epss:
                byeps.setdefault(at['eps'], {})[r['n']] = at['measured']
    return _depth_series(
        byeps, relstrong_form, q, 'relative strong (depth)', '[V] exact; form [D]',
        "reference/relative_strong.json:depth (field 'measured'; 'predicted' "
        "is a separate, numerically-measured-amplitude cross-check, not drawn)",
        r'$T$   (layers)', epss)


# ===================================================== 7. additive strong
def addstrong(q=2, epss=(0.1, 0.01, 0.001)):
    """\\S2.4 (new row, 2026-09-02).  Mixed sector,
    `n = 64,128,256,512,1024,2048,4096` -- SIX DOUBLINGS, and that count
    matters: the row's evidence is FLATNESS of a diagnostic across them, not
    closeness at the last one. `reference/additive_strong.json:depth_law`.

        gates/site(n,q,eps) -> K(q) ln n + O1(q,eps) + ln(1/eps)/theta_1(q)
        K(q) = 0.75(q^2+1)/(q^2-1)                                     [D]

    **THIS ROW'S CONVERGENCE IS GENUINELY SLOW, AND THE RAW NUMBERS LOOK LIKE
    A FAILURE.** The `ln n`-coefficient implied by inverting the EXACT curve
    (`C`, `additive_strong.implied_C`) is `30%` above `K(2)=1.25` at `n=64`
    and still `18%` above at `n=4096` (`eps=0.01`) -- a figure of `C` against
    `n` alone would read as a form that has not found its constant.  What
    ESTABLISHES `K(q)` is `flat`, below: `(C-K) ln n` stays within a narrow
    band across all six doublings rather than drifting to `+-infinity`, and
    the SUCCESSIVE-DOUBLING SLOPE of `C(n) ln(n)` -- which extracts the
    coefficient from the data's own local trend rather than its absolute
    level -- lands at `1.2537` by `n=2048->4096`, `0.3%` off the derived
    `1.25`. Both are on the returned dict (`flat`, `slopes`); the residual
    panel this row's figure draws is `flat`, deliberately, not `|T_form -
    T_exact|` -- see `complete_series.py`'s and `additive_strong.py`'s module
    docstrings for why a figure of the raw gap would misrepresent this row.

    `y`/`form`/`curves`/`resid` still carry `T` itself (layers), CALIBRATED:
    the boxed row has no closed form for `O1` (`[F]`, and NOT one clean
    constant across `eps` -- `additive_strong.py`'s module docstring), so
    `form` here is `predict_T` with `o1` = `measured_o1_at_max_n[eps]`
    (`additive_strong.stage_forward_check`'s own calibration: fit at the
    largest `n`, check back down the grid) -- ONE `o1` PER `eps`, never one
    number for all three, which is the mistake this row's own doc warns
    against. That calibrated line is what the LEFT panel of the figure
    should draw; a zero-parameter line (`o1=0`) undershoots `T_exact` by
    `9%-14%` uniformly across this whole `n` range and is not what \\S2.4
    is stating.
    """
    q_rows = [r for r in _load('additive_strong', 'depth_law') if r['q'] == q]
    if not q_rows:
        raise ValueError(f'additive_strong.json:depth_law has no q={q} rows')
    rec = q_rows[0]
    K = rec['K']
    o1_at_max = rec['measured_o1_at_max_n']   # {str(eps): value}

    byeps_T, byeps_C, byeps_flat = {}, {}, {}
    for row in rec['rows']:
        n = row['n']
        for er in row['eps_rows']:
            eps = er['eps']
            if eps not in epss:
                continue
            byeps_T.setdefault(eps, {})[n] = er['T_exact']
            byeps_C.setdefault(eps, {})[n] = er['C']
            byeps_flat.setdefault(eps, {})[n] = er['residual']   # (C-K) ln n

    def form_fn(n, eps, qq):
        o1 = o1_at_max[f'{eps:g}'] if f'{eps:g}' in o1_at_max else o1_at_max[str(eps)]
        return float(ADS.predict_T(n, qq, eps, o1=o1))

    out = _depth_series(
        byeps_T, form_fn, q, 'additive / measurable strong (depth)',
        '[V] exact; form [D]+[F] (K derived, O1 calibrated per eps)',
        "reference/additive_strong.json:depth_law (field 'T_exact'; form = "
        "predict_T with o1 = measured_o1_at_max_n[eps], additive_strong.py's "
        "own forward-check calibration)",
        r'$T$   (layers)', epss)

    out['C'] = {eps: (np.array(sorted(byeps_C[eps]), float),
                      np.array([byeps_C[eps][k] for k in sorted(byeps_C[eps])]))
                for eps in byeps_C}
    out['flat'] = {eps: (np.array(sorted(byeps_flat[eps]), float),
                         np.array([byeps_flat[eps][k]
                                   for k in sorted(byeps_flat[eps])]))
                   for eps in byeps_flat}
    out['K'] = K
    out['theta_1'] = rec['theta_1']
    out['slopes'] = rec['successive_doubling_slopes']
    out['slope_vs_K_reldiff'] = rec['slope_vs_K_reldiff']
    out['o1_at_max_n'] = o1_at_max
    out['o1_status'] = rec['o1_status']
    return out


ALL = dict(rate=rate, eigenvector_same=eigenvector_same,
           eigenvector_mixed=eigenvector_mixed, antidepth=antidepth,
           addweak=addweak, relstrong=relstrong, addstrong=addstrong)
SECTION2 = ('rate', 'eigenvector_same', 'eigenvector_mixed', 'antidepth',
            'addweak', 'addstrong', 'relstrong')


def _report():
    print('graphs/complete: exact against the written-out \\S2 forms (q=2)\n')

    d = rate()
    print(f"1. {d['name']}  {d['status']}  n={d['n'][0]:.0f}..{d['n'][-1]:.0f} "
          f"({len(d['n'])} pts, j=1); two routes agree to "
          f"{d['shared_routes_agree_to']:.2e}")
    for j in d['js']:
        n, y = d['curves'][j]
        print(f"   j={j}: form={d['form'][j]:.6f}  final n(1-lam)={y[-1]:.6f}  "
              f"n={n[0]:.0f}..{n[-1]:.0f} ({len(n)} pts)")
    print(f"   src {d['src']}\n")

    for j, fn, yb in ((2, eigenvector_same, EV.ybar(2)), (3, eigenvector_mixed, 1.0/4.0)):
        d = fn()
        print(f"{j}. {d['name']}  {d['status']}")
        for n in d['ns']:
            p = d['profiles'][n]
            far = np.abs(p['y'] - yb) >= 0.1
            rel = np.abs(p['exact'][far] / p['form'][far] - 1.0)
            print(f"   n={n:>5}: max rel dev, |y-ybar|>=0.1: {rel.max():.3e} "
                  f"(n x {rel.max()*n:6.2f})  (shoot mismatch {p['mismatch']:.2e})")
        print(f"   src {d['src']}\n")

    for j, fn in ((4, antidepth), (5, addweak), (6, relstrong)):
        d = fn()
        print(f"{j}. {d['name']}  {d['status']}  n={d['n'][0]:.0f}.."
              f"{d['n'][-1]:.0f} ({len(d['n'])} pts)")
        for eps in sorted(d['resid'], reverse=True):
            n, r = d['resid'][eps]
            print(f"   eps={eps:<8g}: resid(form-exact) {r[0]:+.4f} at "
                  f"n={n[0]:.0f}, {r[-1]:+.4f} at n={n[-1]:.0f}")
        print(f"   src {d['src']}\n")

    d = addstrong()
    print(f"7. {d['name']}  {d['status']}  n={d['n'][0]:.0f}..{d['n'][-1]:.0f} "
          f"({len(d['n'])} pts, six doublings)")
    print(f"   K(2)={d['K']:.4f}  successive-doubling slopes: "
          + ' '.join(f'{s:.4f}' for s in d['slopes'])
          + f'  (final {d["slope_vs_K_reldiff"]:.2%} off K)')
    for eps in sorted(d['C'], reverse=True):
        n, C = d['C'][eps]
        nf, f = d['flat'][eps]
        print(f"   eps={eps:<8g}: C {C[0]:.4f}->{C[-1]:.4f}  "
              f"(C-K)ln n {f[0]:+.4f}->{f[-1]:+.4f}  o1_at_max_n="
              f"{d['o1_at_max_n'].get(f'{eps:g}', d['o1_at_max_n'].get(str(eps))):.4f}")
    print(f"   src {d['src']}\n")


if __name__ == '__main__':
    _report()
