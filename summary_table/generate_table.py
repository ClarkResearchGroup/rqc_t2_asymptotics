#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Build the cross-family summary table: ten circuit families, eight convergence
measures, one common unit.

UNIT.  Gates per site (circuit size / n) at local dimension q = 2.  The family
documents state depths in layers or periods, and these hold different numbers
of gates: n/2 per layer for perfect matching, 1 per layer for the graph
families and the spiral staircase, n-1 per period for the open brickwork and
n per period for the periodic brickwork.

METHOD.  Each depth is, at leading order, ln(A(n)/eps) / r, where A(n) is the
amplitude of the error measure and r the rate of the slowest relevant mode per
gate per site.  r is defined by the spectral gap: lambda_1 = exp(-r g/n) as
n -> infinity, for a step of g gates.  An amplitude A ~ n^p gives
(p/r) ln n; an amplitude A ~ b^n gives (ln b / r) n.  Exceptions:
  - binary tree, all rows but the gap: the depth is set by modes with rates
    other than r;
  - strong additive (and measurable) error on the path, cycle and brickwork
    families: at fixed eps it is the time of a ballistic front, not
    ln(A/eps)/r.

SOURCES.  Most constants are transcribed from each family's theory document
(families/<family>/theory.tex; for perfect matching
families/perfect_matching/docs/theory/theory.tex) and cross-checked here:
run_checks() compares each quoted coefficient that has an amplitude form
against p/r or ln(b)/r and fails on a disagreement above 1%.  The strong
additive coefficients of the path and cycle families are read from
families/graphs/path/reference/asymptotics.json and
families/graphs/cycle/reference/front.json.

Every entry is a best guess at the leading term for n -> infinity at fixed
eps; none is a bound.  STATUS records what each entry rests on.

Run from the repository root:
    python summary_table/generate_table.py
It writes, in summary_table/:
    table.tex        the grid, \\input by summary_table.tex
    table_data.json  values, sources, status and basis of every entry
    TABLE.md         the grid in Markdown, families as rows
    STATUS.md        the status of every entry and what it rests on
and rewrites the table in the main README.md, between its 'table' markers.
"""

import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# (section title, families); the order here is the order in every table
SECTIONS = [
    ('Graphs, random edges', [
        'graphs/path', 'graphs/cycle', 'graphs/complete', 'graphs/hypercube',
        'graphs/star', 'graphs/tree']),
    ('Other gate patterns', [
        'brickwork/open_boundary', 'brickwork/periodic_boundary',
        'spiral_staircase',       # star with the spokes in a fixed cyclic order
        'perfect_matching']),
]
FAMILY_ORDER = [f for _, families in SECTIONS for f in families]
FAMILY_LABEL = {
    'perfect_matching': 'perfect matching',
    'graphs/complete': 'complete graph',
    'graphs/hypercube': 'hypercube',
    'graphs/star': 'star',
    'spiral_staircase': 'spiral staircase',
    'graphs/cycle': 'cycle',
    'graphs/path': 'path',
    'brickwork/open_boundary': 'brickwork, open',
    'brickwork/periodic_boundary': 'brickwork, periodic',
    'graphs/tree': 'binary tree',
}
MEASURES = [
    'spectral_gap', 'anticoncentration',
    'weak_additive', 'weak_measurable', 'weak_relative',
    'strong_additive', 'strong_measurable', 'strong_relative',
]
# (group, name) as used in the LaTeX table
MEASURE_LABEL = {
    'spectral_gap': ('', r'spectral gap, as $r$'),
    'anticoncentration': ('', 'anticoncentration'),
    'weak_additive': ('weak', 'additive'),
    'weak_measurable': ('weak', 'measurable'),
    'weak_relative': ('weak', 'relative'),
    'strong_additive': ('strong', 'additive'),
    'strong_measurable': ('strong', 'measurable'),
    'strong_relative': ('strong', 'relative'),
}
# column headers of the Markdown tables
MEASURE_HEADER = {
    'spectral_gap': 'gap r',
    'anticoncentration': 'anticoncentration',
    'weak_additive': 'weak additive',
    'weak_measurable': 'weak measurable',
    'weak_relative': 'weak relative',
    'strong_additive': 'strong additive',
    'strong_measurable': 'strong measurable',
    'strong_relative': 'strong relative',
}

# ---------------------------------------------------------------------------
# r = (n/g) ln(1/lambda_1) as n -> infinity, from each family's spectral gap.
# g is the number of gates in the step to which lambda_1 refers: a layer, or a
# period for the two brickwork families.
# ---------------------------------------------------------------------------
R_FAMILY = {
    'perfect_matching': 2 * sp.log(sp.Rational(5, 2)),            # g = n/2, lambda_1 -> 2/5
    'graphs/complete': sp.Rational(6, 5),                          # g = 1, n(1-lambda_1) -> 6/5
    'graphs/hypercube': sp.Rational(6, 5),                         # g = 1, n(1-lambda_1) -> 6/5
    'graphs/star': sp.Rational(3, 4),                              # g = 1, n(1-lambda_1) -> 3/4
    'spiral_staircase': 2 * sp.log(sp.Rational(3, 2)),             # g = 1, n(1-lambda_1) -> 2 ln(3/2)
    'graphs/cycle': sp.Rational(2, 5),                             # g = 1, n(1-lambda_1) -> 2/5
    'graphs/path': sp.Rational(1, 5),                              # g = 1, n(1-lambda_1) -> 1/5
    'brickwork/open_boundary': sp.log(sp.Rational(25, 16)),        # g = n-1, lambda_1 -> 16/25
    'brickwork/periodic_boundary': sp.log(sp.Rational(625, 256)),  # g = n, lambda_1 -> 256/625
    'graphs/tree': sp.Float('0.3377740476307'),                    # g = 1, n(1-lambda_1) -> mu(2)
}
GAP_NATIVE = {
    'perfect_matching': (r'\lambda_*=0.4+O(1/n)', 'per layer'),
    'graphs/complete': (r'1{-}\lambda_1=\tfrac{18}{5(3n+2)}+O(n^{-3})', 'per layer'),
    'graphs/hypercube': (r'1{-}\lambda_1=\tfrac1n\big(\tfrac65-\tfrac{12}{25\log_2 n}+O(\log^{-2}n)\big)',
                         'per layer'),
    'graphs/star': (r'1{-}\lambda_1=\tfrac{3}{4n}', 'per layer'),
    'spiral_staircase': (r'1{-}\mu_1=\tfrac{2\ln(3/2)}{n}', 'per layer'),
    'graphs/cycle': (r'1{-}\lambda_1=\tfrac{2(1-2c)}{n},c=\tfrac{q}{q^2+1}', 'per layer'),
    'graphs/path': (r'1{-}\lambda_1=\tfrac{1}{5(n-1)}', 'per layer'),
    'brickwork/open_boundary': (r'\lambda_1=\tfrac{16}{25}\cos^2\tfrac{\pi}{n}',
                                'per period, $n{-}1$ gates'),
    'brickwork/periodic_boundary': (r'\lambda_1=\tfrac{256}{625}\cos^4\tfrac{\pi}{n}',
                                    'per period, $n$ gates'),
    'graphs/tree': (r'1{-}\lambda_1=\tfrac{\mu}{n-1},\ \mu(2)=0.33777', 'per layer'),
}

# Entries that involve curve fits or uncontrolled approximations: marked * in the tables,
# with the reason under 'unsure' in table_data.json.  Keyed (family, measure).
UNSURE = {
    ('graphs/tree', 'strong_additive'):
        'The depth law T/(n-1) = c(y) log2 n holds along eps = n^(-y/ln2). The entry takes '
        'y -> 0 (fixed eps) for the deepest leaf, c_leaf(0) = 7.392; the root gives '
        '5.577, that is 8.05 ln n. It assumes the window chain, and the logarithmic '
        'correction is open.',
    ('graphs/tree', 'strong_relative'):
        'ln 4 / nu_2 at fixed eps, set by modes localised near one leaf. The limit is only '
        'shown to lie between 3.412 n (chain confined to a 31-site subtree, rate evaluated '
        'numerically) and ln 4 / mu = 4.104 n. For ln(1/eps) > 2.73 n the slowest mode takes '
        'over (rate mu, amplitude 2^n); that regime describes all exact data (n <= 24 at '
        'eps = 1e-3).',
    ('spiral_staircase', 'strong_relative'):
        'The rate is derived, but the base q^(2n) of the amplitude is read from fits to '
        'exact eigenvectors (n <= 20), not derived.',
    ('graphs/hypercube', 'strong_additive'):
        'Large-n form at fixed eps, for depths well below the tunnelling time between the '
        'even and odd sectors. The constant 1.282 = (1 + p_b + q)/r, with r = 6/5, '
        'p_b = 0.5307 and q = 0.0076 (not the local dimension), rests on a mean-field '
        'estimate and is not tested at reachable n.',
}
for (_f, _m) in [k for k in UNSURE if k[1] == 'strong_additive']:
    UNSURE[(_f, 'strong_measurable')] = UNSURE[(_f, _m)]

R = {k: float(v) for k, v in R_FAMILY.items()}


def poly(p, provenance, remark=''):
    """Amplitude ~ n^p: coefficient p/r, form ln n."""
    return {'kind': 'poly', 'p': sp.nsimplify(p), 'provenance': provenance,
            'remark': remark}


def expo(base, provenance, remark=''):
    """Amplitude ~ base^n: coefficient ln(base)/r, form n."""
    return {'kind': 'expo', 'base': sp.nsimplify(base), 'provenance': provenance,
            'remark': remark}


def given(value, form, provenance, remark='', check=None):
    """A gates-per-site coefficient quoted from a source.  `check`, if given, is
    a (kind, p_or_base) pair from which run_checks() recomputes it."""
    return {'kind': 'given', 'value': sp.nsimplify(value), 'form': form,
            'provenance': provenance, 'remark': remark, 'check': check}


def same_as(key):
    return {'kind': 'same_as', 'ref': key}


# ---------------------------------------------------------------------------
# Leading depths, q = 2.
# ---------------------------------------------------------------------------
DATA = {}
with open(os.path.join(ROOT, 'families/graphs/path/reference/asymptotics.json')) as _fh:
    _PATH_SR = json.load(_fh)['summary_rows']['2']
with open(os.path.join(ROOT, 'families/graphs/cycle/reference/front.json')) as _fh:
    _CYCLE_FRONT = json.load(_fh)

# === perfect matching =======================================================
_PM = 'families/perfect_matching/docs/theory/theory.tex'
DATA['perfect_matching'] = {
    'anticoncentration': poly(1, _PM + ", section 'Summary': 1.0914 ln(2.159 n/eps) layers"),
    'weak_additive': poly(
        sp.Rational(1, 2), _PM + ", section 'Summary': 1.0914 ln(1.172 sqrt(n)/eps) layers"),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    # The exponent has no simple closed form, so the coefficient is quoted.
    'strong_additive': given(
        sp.Float(1.3367), 'ln n',
        _PM + ", section 'Summary': 2.6733 ln n - 1.0914 W_{-1}(-1.2646 eps) layers. "
        'The entry is 2.6733/2 gates per site per ln n; the eps-dependent Lambert W term '
        'is not shown. eq:rv-addstrongexplicit has the same leading 2.6733 ln n with '
        'different subleading terms.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, _PM + ", section 'Summary': 1.0914 ln(14.64 4^n/(n eps)) layers"),
}

# === complete graph =========================================================
_KN = 'families/graphs/complete/theory.tex'
DATA['graphs/complete'] = {
    'anticoncentration': poly(1, _KN + ', sec:anti (amplitude 0.75 n)'),
    'weak_additive': poly(
        sp.Rational(1, 2), _KN + ", section 'Summary' (amplitude 0.690988 sqrt(n))"),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Float(1.25), 'ln n',
        'families/graphs/complete/reference/additive_strong.json, depth_law at q = 2: '
        'gates per site -> K(q) ln n + O1(q,eps) + ln(1/eps)/theta_1(q), with K = 1.25 '
        'and theta_1 = 1.2; ' + _KN + ', sec:addstrong',
        remark='O1(q,eps), which depends on eps, is not shown.',
        check=('poly', sp.Rational(3, 2))),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, _KN + ", section 'Summary' (amplitude (1/3) 4^n/n)"),
}

# === star ===================================================================
_STAR = 'families/graphs/star/theory.tex'
DATA['graphs/star'] = {
    'anticoncentration': poly(1, _STAR + ", section 'Summary' (amplitude 0.40825 n)"),
    'weak_additive': poly(
        sp.Rational(1, 2), _STAR + ", section 'Summary' (amplitude 1.16210 sqrt(n))"),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(1, _STAR + ", section 'Summary' (amplitude 2.12132 n)"),
    'strong_additive': given(
        1, 'ln n',
        _STAR + ', sec:addstrong: T = n (K(q) ln n + ln(1/eps)/(1-q^-2)) + O(n), '
        'K(q) = (q^2+2)/(2(q^2-1)), equal to 1 at q = 2',
        remark='Two fitted constants sit inside logarithms of the finite-size form.',
        check=('poly', sp.Rational(3, 4))),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, _STAR + ", section 'Summary' (amplitude 4^n/3)"),
}

# === spiral staircase =======================================================
_SP = "families/spiral_staircase/theory.tex, section 'Amplitudes and depth forms'"
DATA['spiral_staircase'] = {
    'anticoncentration': poly(2, _SP + ': amplitude n(n-1) a^2/2'),
    'weak_additive': poly(1, _SP + ': amplitude linear in n'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(
        2, _SP + ': same depth as anticoncentration at every n <= 30',
        remark='Equals anticoncentration at leading order.'),
    'strong_additive': given(
        sp.Rational(4, 15), 'n',
        _SP + ': cover time n^2/(v_R+v_L) layers, so gates per site '
        'q^2 n/(q^4-1) = 4n/15',
        remark='A correction of order n^(3/2) is as large as the leading term at n <= 30.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, _SP + ': amplitude ~ q^(2n)/n^4, depth (2 ln q / r) n^2 layers'),
}

# === cycle ==================================================================
_CY = 'families/graphs/cycle/theory.tex'
DATA['graphs/cycle'] = {
    'anticoncentration': given(
        5, 'ln n', _CY + ", section 'Summary' and sec:anti", check=('poly', 2)),
    'weak_additive': given(
        sp.Rational(5, 2), 'ln n', _CY + ", section 'Summary' and sec:addweak",
        check=('poly', 1)),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.nsimplify(_CYCLE_FRONT['2']['a_n2']), 'n',
        'families/graphs/cycle/reference/front.json, a_n2 = (q^2+1)/(2(q^2-1)) = 5/6; '
        + _CY + ', sec:addstrong: at fixed eps, T = (5/6) n^2 + 1.076 z_{eps/2} n^(3/2) '
        '+ O(z^2 n) layers. In the other limit, ln(1/eps) >> n, the coefficient is '
        '1.73287 n.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        sp.Float(3.46574), 'n', _CY + ", section 'Summary' and sec:relstrong",
        check=('expo', 4)),
}

# === path ===================================================================
_PA = 'families/graphs/path/reference/asymptotics.json, summary_rows at q = 2'
_PAT = 'families/graphs/path/theory.tex'
DATA['graphs/path'] = {
    'anticoncentration': given(
        5, 'ln n', _PAT + ', sec:anti; ' + _PA + ': 5 n ln n layers', check=('poly', 1)),
    'weak_additive': given(
        sp.Rational(5, 2), 'ln n', _PAT + ', sec:addweak; ' + _PA + ': 2.5 n ln n layers',
        check=('poly', sp.Rational(1, 2))),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': given(
        5, 'ln n',
        _PAT + ', sec:relweak: anticoncentration plus 394.784/n layers', check=('poly', 1)),
    'strong_additive': given(
        sp.nsimplify(_PATH_SR['additive_strong_fixed_eps']['a_n2']), 'n',
        _PA + ', additive_strong_fixed_eps.a_n2 = (q^2+1)/(q^2-1) = 5/3; ' + _PAT +
        ', sec:addstrong: at fixed eps, T = (5/3) n^2 + 2.152 z_{eps/2} n^(3/2) + O(z^2 n) '
        'layers. In the other limit, ln(1/eps) >> n, the coefficient is 3.46574 n.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        sp.Float(6.93147), 'n', _PAT + ', sec:relstrong; ' + _PA + ': 6.93147 n^2 layers',
        check=('expo', 4)),
}

# === brickwork, open boundary ===============================================
# Depths are quoted in layers at odd depth; gates/site = layers (n-1)/(2n).
_BO = 'families/brickwork/open_boundary/theory.tex'
_BO_ERR = r'The conversion factor (n-1)/n adds a relative O(1/n) correction.'
DATA['brickwork/open_boundary'] = {
    'anticoncentration': poly(
        1, _BO + ', sec:anti: 4.4814 ln(0.375 n/eps) layers', remark=_BO_ERR),
    'weak_additive': poly(
        sp.Rational(1, 2), _BO + ', sec:addweak: 4.4814 ln(0.5463 sqrt(n)/eps) layers'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Rational(5, 6), 'n',
        _BO + ', sec:addstrong, and reference/asymptotics.json as_slope_layers_per_site: '
        '5/3 layers per site at fixed eps (ballistic front), that is 5/6 n gates per site. '
        'In the other limit, ln(1/eps) >> n, the coefficient is 1.55 n.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, _BO + ', sec:relstrong: 4.4814 ln(0.06107 4^n/(n^1.5 eps)) layers'),
}

# === brickwork, periodic boundary ===========================================
# gates/site = layers/2 exactly.
_BP = 'families/brickwork/periodic_boundary/theory.tex'
DATA['brickwork/periodic_boundary'] = {
    'anticoncentration': poly(2, _BP + ', sec:anti: 2.2407 ln(0.07031 n^2/eps) layers'),
    'weak_additive': poly(1, _BP + ', sec:addweak: 2.2407 ln(0.2268 n/eps) layers'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Rational(5, 12), 'n',
        _BP + ', sec:addstrong, and reference/asymptotics.json as_slope_layers_per_site: '
        '5/6 layers per site at fixed eps (ballistic front), that is 5/12 n gates per site. '
        'In the other limit, ln(1/eps) >> n, the coefficient is 0.78 n.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, _BP + ', sec:relstrong: 2.2407 ln(0.08145 4^n/(n^2 eps)) layers'),
}

# === binary tree ============================================================
# One gate per layer, so gates/site = T/n.  Apart from the gap, the rows are not
# governed by r = mu: the weak rows use the leaf-pair band rate nu_2.
_TR = 'families/graphs/tree/theory.tex'
_NU2 = 0.4061384068
DATA['graphs/tree'] = {
    'anticoncentration': given(
        1 / _NU2, 'ln n',
        _TR + ', eq:treeantilarge: T/(n-1) = (1/nu_2) [ln(n/eps) + ln(omega_inf/4)], '
        '1/nu_2 = 2.462'),
    'weak_additive': given(
        0.5 / _NU2, 'ln n',
        _TR + ', eq:treeaddlarge: T/(n-1) = (1/nu_2) [ln(sqrt(n)/eps) + ...], '
        '1/(2 nu_2) = 1.231'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        7.392 / float(sp.log(2)), 'ln n',
        _TR + ', eq:treeaddstrongR3leaf: c_leaf(0) = 7.392 in T/(n-1) = c log2 n '
        '(families/graphs/tree/cwD_tight.md), so c/ln 2 = 10.66 gates per site per ln n'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        float(sp.log(4)) / _NU2, 'n',
        _TR + ', sec:relstrong, eq:treerelstrongfixed: ln 4/nu_2 = 3.413 n; lower bound '
        '3.412 n (families/graphs/tree/subtree_rate.py), upper bound ln 4/mu = 4.104 n'),
}

# === hypercube ==============================================================
# One gate per layer.  Constants: theory_working_notes.tex of the family and
# reference/table_entry_draft.json.
_HC = 'families/graphs/hypercube/theory_working_notes.tex'
_GL = 'theory/gap_lower_bound.tex'
# 1 + p_b + q, with p_b = nu_2 - 3/2 and q from results/tunnelling.json
_HC_P_SA = 1 + 0.5306868964207032 + 0.00755848337639518
_HC_FS_LN = (
    'Finite-size correction (formal): R_m = n(1-lambda_1) = 6/5 - (12/25)/m + O(m^-2) with '
    'm = log2 n adds (ln 2/3) p = 0.231 p gates per site, where p is the amplitude '
    'exponent; exact data at reachable n lie above the form (%s, sec:hcperron).' % _HC)
DATA['graphs/hypercube'] = {
    'anticoncentration': poly(
        1, _HC + ', sec:hcperron, prop:hcperron: c_1(0)/n -> 3/4',
        remark=_HC_FS_LN),
    'weak_additive': poly(
        sp.Rational(1, 2),
        _HC + ', sec:hcperron, prop:hcperron: amplitude/sqrt(n) -> sqrt(3/(2 pi)) = 0.691',
        remark=_HC_FS_LN),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(
        1, _HC + ', sec:hcperron: the worst label is the all-zero one at n = 8, 16, 32, '
        'with the anticoncentration amplitude',
        remark=_HC_FS_LN),
    'strong_additive': given(
        1.282, 'ln n',
        _HC + ', sec:hctunnel: (1 + p_b + q)/r = 1.5382/1.2; ' + _GL + ', sec:glsweep',
        remark='Exact dense results at n = 32 reach depth 445.26 (eps = 1e-3) and 668.93 '
               '(eps = 1e-6). Transporting the complete-graph form (1.25 ln n) predicts '
               '424.5 and 646.6. The finite-size accounting is in sec:hctunnel.',
        check=('poly', _HC_P_SA)),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, _GL + ', cor:glstrongrel: T ln(1/lambda_1) = n ln 4 - ln(3n) + ln theta(n) '
        '+ ln(1/eps), theta -> 1; ' + _HC + ', sec:hcperron',
        remark='Finite-size correction (formal): 1.155 n + 0.462 n/log2 n + ..., from '
               'R_m = 6/5 - (12/25)/m.'),
}

# ---------------------------------------------------------------------------
# Status of each entry: (status, basis).
#   proved     a complete proof is in the repository or the literature
#   derived    an analytic derivation of the leading term that is not a full
#              proof (it may assume a worst-case label found numerically, a
#              truncation to the leading modes, or a closure)
#   numerical  a numerically evaluated or fitted input enters the leading
#              coefficient or the form of the entry
#   estimate   a heuristic or conjectured constant, or a best guess between
#              bounds
# 'theory.tex' means the family's own theory document.  A measurable entry
# takes the status of the additive one (theory/convergence_notions.tex,
# prop:meas).
# ---------------------------------------------------------------------------
STATUS = {}

STATUS['perfect_matching'] = {
    'spectral_gap': ('derived',
        'lambda_1 >= 2/(q^2+1) is proved at every n. That this is the limit rests on a '
        'two-mode perturbation argument with numerically checked inputs (n <= 256). '
        "theory.tex, section 'Where did the asymptotic formulas come from?'."),
    'anticoncentration': ('derived',
        'Leading mode, with the large-n eigenvector; compared with the exact chain up to '
        'n = 1024. theory.tex, sec:d-anticon.'),
    'weak_additive': ('derived',
        'Leading mode with a Gaussian readout; the worst label is found numerically '
        '(even n <= 80). theory.tex, sec:d-addweak.'),
    'weak_relative': ('derived',
        'The maximum is on the diagonal (theory/convergence_reductions.tex, '
        'lem:gramcollapse); the worst label is found numerically (n <= 64). '
        'theory.tex, sec:d-relweak.'),
    'strong_additive': ('derived',
        'Expansion as n -> infinity and eps -> 0 with no fitted constant; the worst label '
        'is found numerically (n <= 100, T <= 40). theory.tex, sec:d-addstrong.'),
    'strong_relative': ('derived',
        'The coefficient is a rigorous lower bound on the slope; the matching upper bound '
        'uses the derived gap. Exact lumped chain up to n = 1024. theory.tex, '
        'sec:d-relstrong.'),
}

STATUS['graphs/complete'] = {
    'spectral_gap': ('proved',
        'lambda_1 equals that of a one-dimensional chain (theory/gap_lower_bound.tex, '
        'prop:gleq), and n(1-lambda_1) -> 6/5 (thm:gluniv).'),
    'anticoncentration': ('proved',
        'The leading coefficient is a theorem of Dalzell et al. (arXiv:2011.12277). The constant '
        'inside the logarithm is derived from the leading mode, checked for '
        'n = 32..1024. theory.tex, sec:anti.'),
    'weak_additive': ('derived',
        'Leading mode with a Gaussian readout; checked against the exact plateau for '
        'n = 16..128. theory.tex, sec:addweak.'),
    'weak_relative': ('derived',
        'As anticoncentration; that the two share the worst label is found numerically. '
        'theory.tex, sec:anti.'),
    'strong_additive': ('estimate',
        'The coefficient comes from a formal walker argument (theory/gap_lower_bound.tex, '
        'prop:glwalker), not a proof. The slope of the exact curve agrees to 0.30-0.53% at '
        'n = 4096 (q = 2..5). theory.tex, sec:addstrong.'),
    'strong_relative': ('proved',
        'Two-sided bound on the depth at q = 2: theory/gap_lower_bound.tex, '
        'cor:glstrongrel, which covers K_n (rem:glampscope). The amplitude is '
        'derived, checked against exact depths up to n = 64. theory.tex, sec:relstrong.'),
}

STATUS['graphs/hypercube'] = {
    'spectral_gap': ('proved',
        'n(1-lambda_1) -> 6/5 from both sides: theory/gap_lower_bound.tex, thm:glsharp; '
        'theory_working_notes.tex, prop:hclimit.'),
    'anticoncentration': ('derived',
        'The lower bound on the depth is proved (prop:hcperron). The upper bound assumes '
        'that the leading mode alone sets the depth at the all-zero label, which is not '
        'proved. Exact data n <= 32. theory_working_notes.tex, sec:hcperron.'),
    'weak_additive': ('derived',
        'The lower bound is proved. The upper bound assumes that the leading mode sets the '
        'depth and that the all-zero label is worst, neither proved. Exact data n <= 32. '
        'theory/gap_lower_bound.tex, cor:glconditional.'),
    'weak_relative': ('derived',
        'As weak additive: lower bound proved, upper bound conditional on the same two '
        'assumptions. Exact data n <= 32. theory/gap_lower_bound.tex, cor:glconditional.'),
    'strong_additive': ('estimate',
        'The constant 1.282 comes from a mean-field estimate and is not tested at reachable '
        'n (exact data n <= 32). Proved: the coefficient is at least 0.979. '
        'theory_working_notes.tex, sec:hctunnel and thm:hcsandwich.'),
    'strong_relative': ('proved',
        'Two-sided bound on the depth at q = 2: theory/gap_lower_bound.tex, '
        'cor:glstrongrel. Compared with exact data at n = 32.'),
}

STATUS['graphs/star'] = {
    'spectral_gap': ('proved', 'theory_working_notes.tex, prop:stargap.'),
    'anticoncentration': ('derived',
        'Leading mode, with a closed-form large-n eigenvector; amplitude checked for '
        'n = 16..448. theory.tex, sec:anti.'),
    'weak_additive': ('derived',
        'Same eigenvector with a Gaussian readout; the worst label is found numerically '
        '(n <= 24); depths compared with exact data up to n = 448. theory.tex, sec:addweak.'),
    'weak_relative': ('derived',
        'Same eigenvector; the maximum over all labels is checked for n = 12..60 at '
        'eps = 1e-2. theory.tex, sec:relweak.'),
    'strong_additive': ('numerical',
        'The finite-size form has two constants fitted inside logarithms; the leading '
        'coefficient follows from the form. Compared with exact depths up to n = 40. '
        'theory.tex, sec:addstrong.'),
    'strong_relative': ('derived',
        'Initial deviation 4^n/3 decaying at the gap rate. The amplitude of the slowest '
        'mode is not separated from finite-size corrections; exact depths (n <= 40) rise '
        'towards the formula, reaching 0.92 of it. theory_working_notes.tex.'),
}

STATUS['spiral_staircase'] = {
    'spectral_gap': ('derived',
        'Free-fermion solution; matches dense diagonalisation up to n = 20. '
        "theory.tex, section 'Spectral gap'."),
    'anticoncentration': ('derived',
        'The ln n coefficient follows from two independent domain walls; the constant is '
        'numerical and not proved. Compared with exact rows for n = 12..30. '
        "theory.tex, section 'Amplitudes and depth forms'."),
    'weak_additive': ('derived',
        'The power of n follows from the two-wall eigenvector; its constant is numerical. '
        "Exact data n <= 20. theory.tex, section 'Amplitudes and depth forms'."),
    'weak_relative': ('derived',
        'As anticoncentration at leading mode; the worst label is found numerically '
        "(n = 8..14). theory.tex, section 'Amplitudes and depth forms'."),
    'strong_additive': ('estimate',
        'A cover-time argument with two front speeds whose closed forms are conjectured '
        '(Monte Carlo agrees to 3e-4). The cover time matches exact depths at n = 12, 20, '
        "30. theory.tex, section 'Amplitudes and depth forms'."),
    'strong_relative': ('numerical',
        'The base of the exponential amplitude and its n^-4 prefactor are read from exact '
        'eigenvectors (n <= 20). theory.tex, section '
        "'Amplitudes and depth forms'."),
}

STATUS['graphs/cycle'] = {
    'spectral_gap': ('proved',
        'Closed form at every n: theory/gap_lower_bound.tex, prop:gleq.'),
    'anticoncentration': ('derived',
        'Leading-mode amplitude from the exact eigenvector. Keeping only that mode is '
        'checked only for n <= 10, and the worst label for n = 7..10. theory.tex, '
        'sec:anti.'),
    'weak_additive': ('derived',
        'Leading mode, with a readout constant measured up to n = 256; the same truncation '
        'as anticoncentration. theory.tex, sec:addweak.'),
    'weak_relative': ('derived',
        'As anticoncentration; the two share the worst label for n = 7..10. theory.tex, '
        'sec:anti.'),
    'strong_additive': ('derived',
        'Ballistic front; T/n^2 -> 5/6 checked up to n = 384. The worst label is found '
        'numerically (n <= 16). theory.tex, sec:addstrong.'),
    'strong_relative': ('derived',
        'Leading-mode amplitude; the worst label and the truncation are not proved. Exact '
        'depths only for n = 8..16. theory.tex, sec:relstrong.'),
}

STATUS['graphs/path'] = {
    'spectral_gap': ('proved',
        'Closed form at every n: theory/gap_lower_bound.tex, prop:gleq.'),
    'anticoncentration': ('derived',
        'Leading-mode amplitude, exact at finite n; keeping only that mode is assumed. '
        'Amplitudes checked for n = 32..512. theory.tex, sec:anti.'),
    'weak_additive': ('derived',
        'Leading mode; amplitudes checked for n = 32..512. theory.tex, sec:addweak.'),
    'weak_relative': ('derived',
        'Leading mode, worst label from the sign of the eigenvector (checked n = 4..10). '
        'theory.tex, sec:relweak.'),
    'strong_additive': ('derived',
        'Ballistic front; T/n^2 -> 5/3 checked up to n = 768. The worst label is checked '
        'over all labels at n = 8 only (end against middle row up to n = 14). theory.tex, '
        'sec:addstrong.'),
    'strong_relative': ('derived',
        'At fixed eps only two modes are kept, which is not proved (the eps -> 0 limit at '
        'fixed n is derived). Exact data only for n = 4, 6, 8. theory.tex, sec:relstrong.'),
}

STATUS['brickwork/open_boundary'] = {
    'spectral_gap': ('proved',
        'Deneris et al. (arXiv:2408.11201); theory.tex, sec:eigenspace.'),
    'anticoncentration': ('derived',
        'Sum over one-domain-wall modes, odd depth; compared with matrix-product-state '
        'depths up to n = 1536. theory.tex, sec:anti.'),
    'weak_additive': ('derived',
        'Gaussian closure and a worst label found numerically (n <= 36). theory.tex, '
        'sec:addweak.'),
    'weak_relative': ('derived',
        'Worst label found numerically (n <= 36), not proved. theory.tex, sec:relweak.'),
    'strong_additive': ('derived',
        'Ballistic front (first passage of a biased walk); worst label found numerically '
        '(n <= 34). theory.tex, sec:addstrong.'),
    'strong_relative': ('derived',
        'Exact mode sum at a worst label found numerically (n <= 34). theory.tex, '
        'sec:relstrong.'),
}

STATUS['brickwork/periodic_boundary'] = {
    'spectral_gap': ('proved',
        'Deneris et al. (arXiv:2408.11201); theory.tex, sec:eigenspace.'),
    'anticoncentration': ('proved',
        'The leading coefficient is a theorem of Dalzell et al. (arXiv:2011.12277). The constant '
        'inside the logarithm is derived from a sum over two-domain-wall modes; '
        'compared with exact data up to n = 40. theory.tex, sec:anti.'),
    'weak_additive': ('derived',
        'Chi-squared closure and a worst label found numerically (n = 20..40). theory.tex, '
        'sec:addweak.'),
    'weak_relative': ('derived',
        'Worst label found numerically (n <= 40). theory.tex, sec:anti.'),
    'strong_additive': ('derived',
        'Ballistic front (first passage); worst label found numerically (n <= 40). '
        'theory.tex, sec:addstrong.'),
    'strong_relative': ('derived',
        'Exact asymptote at a worst label found numerically (n <= 40). theory.tex, '
        'sec:relstrong.'),
}

STATUS['graphs/tree'] = {
    'spectral_gap': ('numerical',
        'mu(2) has no closed form; it is converged numerically from an exact series and '
        'tensor-network values up to n = 255. theory.tex, eq:treerate.'),
    'anticoncentration': ('numerical',
        'Two classes of modes, with rates and weights computed numerically and one weight '
        'extrapolated; within 3.5% of exact data for eps <= 1e-3 (n <= 31). theory.tex, '
        'sec:antirelweak.'),
    'weak_additive': ('numerical',
        'As anticoncentration. The growth ln sqrt(n) sets in beyond all exact data '
        '(n <= 31; crossover near n = 126 at eps = 1e-3). theory.tex, sec:addweak.'),
    'weak_relative': ('numerical', 'As anticoncentration. theory.tex, sec:antirelweak.'),
    'strong_additive': ('numerical',
        'Derived given a window chain, whose constant 7.392 is computed numerically; the '
        'logarithmic correction is open. Monte Carlo for trees of height up to 11 gives '
        'slopes 4-7% (cover time) and 9-14% (total variation) below the constant, and '
        'rising. theory.tex, sec:addstrong.'),
    'strong_relative': ('estimate',
        'Best guess between a lower bound of 3.412 n and an upper bound of 4.104 n. All '
        'exact data (n <= 24) lie in another regime. theory.tex, sec:relstrong.'),
}

STATUS_WORDS = ('proved', 'derived', 'numerical', 'estimate')


def status_of(family, measure):
    """(status, basis); measurable entries take the additive entry's."""
    if measure.endswith('_measurable'):
        status, _ = STATUS[family][measure.replace('_measurable', '_additive')]
        return status, ('Equals the additive entry (theory/convergence_notions.tex, '
                        'prop:meas).')
    return STATUS[family][measure]


def resolve(family, measure):
    row = DATA[family][measure]
    while row['kind'] == 'same_as':
        row = DATA[family][row['ref']]
    return row


def leading_coeff(family, row):
    """Gates-per-site leading coefficient: p/r, ln(base)/r, or the quoted value."""
    r = R[family]
    if row['kind'] == 'poly':
        return float(row['p']) / r
    if row['kind'] == 'expo':
        return float(sp.log(row['base'])) / r
    if row['kind'] == 'given':
        return float(row['value'])
    raise ValueError(row['kind'])


def fmt(x, nd=2):
    """Two decimals, for display only; checks use full precision."""
    return '%.*f' % (nd, float(x))


def row_form(row):
    if row['kind'] == 'poly':
        return 'ln n'
    if row['kind'] == 'expo':
        return 'n'
    form = row['form']
    if form not in ('ln n', 'n'):
        raise ValueError('unknown form %r' % form)
    return form


# ---------------------------------------------------------------------------
# Checks.
# ---------------------------------------------------------------------------
def run_checks():
    ok = True
    print('=== reference values ===')
    # The perfect matching coefficient 2.6733 is per layer; a layer has n/2
    # gates, so gates per site halves it.
    c_pm = leading_coeff('perfect_matching', resolve('perfect_matching', 'strong_additive'))
    print('perfect matching, strong additive: %.4f ln n (2.6733/2 = %.4f)' % (c_pm, 2.6733 / 2))
    if abs(c_pm - 2.6733 / 2) > 0.002:
        print('  ** MISMATCH **')
        ok = False

    c_path = leading_coeff('graphs/path', resolve('graphs/path', 'strong_additive'))
    print('path, strong additive: %.4f n (fixed-eps front, 5/3 n)' % c_path)
    if abs(c_path - 5 / 3) > 0.002:
        print('  ** MISMATCH **')
        ok = False
    c_lim = float(_PATH_SR['leading_depth']['additive_strong, ln(1/eps) >> n'].split()[0])
    c_lim_r = float(sp.log(2)) / R['graphs/path']
    print('path, strong additive for ln(1/eps) >> n: JSON %.4f n, ln2/r = %.4f n'
          % (c_lim, c_lim_r))
    if abs(c_lim - 3.466) > 0.002 or abs(c_lim_r - 3.466) > 0.002:
        print('  ** MISMATCH **')
        ok = False

    print()
    print('=== quoted coefficients against p/r or ln(base)/r ===')
    n_checked = 0
    for f in FAMILY_ORDER:
        for m in MEASURES[1:]:
            row = resolve(f, m)
            if row['kind'] != 'given' or row.get('check') is None:
                continue
            n_checked += 1
            kind, p_or_base = row['check']
            recomputed = (float(p_or_base) / R[f] if kind == 'poly'
                          else float(sp.log(p_or_base)) / R[f])
            quoted = float(row['value'])
            flag = '' if abs(recomputed - quoted) / max(abs(quoted), 1e-9) < 0.01 \
                else '  ** MISMATCH **'
            print('  %-28s %-18s quoted=%.5f  recomputed(%s)=%.5f%s'
                  % (f, m, quoted, kind, recomputed, flag))
            if flag:
                ok = False
    print('(%d quoted coefficients checked)' % n_checked)

    for f in FAMILY_ORDER:
        for m in MEASURES:
            status, basis = status_of(f, m)
            if status not in STATUS_WORDS or not basis:
                print('  ** bad status entry: %s %s **' % (f, m))
                ok = False
    return ok


# ---------------------------------------------------------------------------
# LaTeX table.
# ---------------------------------------------------------------------------
def render_cell(family, measure):
    if measure == 'spectral_gap':
        star = r'\textsuperscript{*}' if (family, measure) in UNSURE else ''
        return r'$%s$' % fmt(R[family]) + star
    row = resolve(family, measure)
    form = row_form(row)
    body = r'$%s\,%s$' % (fmt(leading_coeff(family, row)), form.replace('ln n', r'\ln n'))
    if form == 'n':
        body = r'{\boldmath%s}' % body
    star = r'\textsuperscript{*}' if (family, measure) in UNSURE else ''
    return body + star


def build_table_tex():
    lines = [r'\begin{tabular}{l' + 'c' * len(FAMILY_ORDER) + '}', r'\toprule']
    header = ['\\textbf{measure}'] + [
        r'\rotatebox{60}{\textbf{%s}}' % FAMILY_LABEL[f] for f in FAMILY_ORDER]
    spans, rules, col = [''], [], 2
    for title, families in SECTIONS:
        spans.append(r'\multicolumn{%d}{c}{%s}' % (len(families), title))
        rules.append(r'\cmidrule(lr){%d-%d}' % (col, col + len(families) - 1))
        col += len(families)
    lines.append(' & '.join(spans) + r' \\')
    lines.append(' '.join(rules))
    lines.append(' & '.join(header) + r' \\')
    lines.append(r'\midrule')
    prev_group = None
    for m in MEASURES:
        group, sub = MEASURE_LABEL[m]
        if group and group != prev_group:
            lines.append(r'\addlinespace[2pt]')
        prev_group = group
        label = (r'\textit{%s} %s' % (group, sub)) if group else sub
        lines.append(' & '.join([label] + [render_cell(f, m) for f in FAMILY_ORDER]) + r' \\')
        if m == 'spectral_gap':
            lines.append(r'\midrule')
    lines.append(r'\bottomrule')
    lines.append(r'\end{tabular}')
    return '\n'.join(lines)


# ---------------------------------------------------------------------------
# Markdown tables.
# ---------------------------------------------------------------------------
def family_link(family):
    return '[%s](../families/%s/)' % (FAMILY_LABEL[family], family)


def md_cell(family, measure):
    if measure == 'spectral_gap':
        body = fmt(R[family])
    else:
        row = resolve(family, measure)
        body = '%s %s' % (fmt(leading_coeff(family, row)), row_form(row))
        if row_form(row) == 'n':
            body = '**%s**' % body
    return body + (r'\*' if (family, measure) in UNSURE else '')


def md_rows(measures, name, cell):
    """One row per family, with a title row at the start of each section."""
    lines = []
    for title, families in SECTIONS:
        lines.append('| ***%s*** |' % title + ' |' * len(measures))
        for f in families:
            lines.append('| ' + ' | '.join([name(f)] + [cell(f, m) for m in measures]) + ' |')
    return lines


def md_grid(cell):
    lines = ['| family | ' + ' | '.join(MEASURE_HEADER[m] for m in MEASURES) + ' |',
             '|---' * (len(MEASURES) + 1) + '|']
    return lines + md_rows(MEASURES, family_link, cell)


TABLE_HEADER = """# Summary table

<!-- Generated by generate_table.py. Do not edit by hand. -->

Depth at which each circuit family reaches a given distance from Haar, in the
second moment.
"""

TABLE_LEGEND = r"""
**Reading the table**

- Unit: gates per site (circuit size / n) at local dimension q = 2. The gap
  column is a rate, not a depth.
- Each entry is a best guess at the leading term as n grows with the error
  eps fixed. No bounds are given. The absence of \* does not mean that an
  entry is proved; see [STATUS.md](STATUS.md).
- \* : the entry involves a curve fit or an uncontrolled approximation;
  [STATUS.md](STATUS.md) says which.
- Bold: the depth grows linearly in n, not logarithmically.
- **gap r**: the spectral-gap rate per gate per site. The second-largest
  eigenvalue of a step of g gates is about exp(-r g/n).
- **anticoncentration**: excess of the collision probability over its Haar
  value, relative to the Haar value.
- **weak additive**: diamond-norm distance between the second-moment channel
  and the Haar one.
- **weak measurable**: error seen by the best adaptive experiment that uses the
  circuit twice.
- **weak relative**: the usual relative-error approximate 2-design.
- **strong**: the same three errors when the circuit's inverse, conjugate or
  transpose may also be used
  ([convergence_notions.tex](../theory/convergence_notions.tex)).
- Measurable equals additive by a proposition that holds for second moments of
  locally invariant ensembles, which all these families are.
- Not included: prism, LPS, Cayley and random regular graphs (numerical data or
  partial results, no asymptotic depth formulas) and the clique path
  (spectral-gap analysis, no depth table).

Sources and remarks for each entry: [table_data.json](table_data.json).
"""


def build_table_md():
    return TABLE_HEADER + '\n' + '\n'.join(md_grid(md_cell)) + '\n' + TABLE_LEGEND


# The shorter table in the main README leaves out the measurable columns, which
# equal the additive ones, and the bold type, which only TABLE.md explains.
README_MARKS = '<!-- table:start -->', '<!-- table:end -->'


def readme_cell(family, measure):
    # The asterisk is written as an entity so that no Markdown viewer drops it.
    return md_cell(family, measure).replace('**', '').replace(r'\*', '&#42;')


def build_readme(text):
    """The main README with the table between README_MARKS rewritten."""
    measures = [m for m in MEASURES if not m.endswith('_measurable')]
    lines = ['| family | ' + ' | '.join(
        'gap rate' if m == 'spectral_gap' else MEASURE_HEADER[m] for m in measures) + ' |',
        '|---' * (len(measures) + 1) + '|']
    lines += md_rows(measures, lambda f: '[%s](families/%s/)' % (FAMILY_LABEL[f], f), readme_cell)
    start, end = README_MARKS
    head, rest = text.split(start)
    _, tail = rest.split(end)
    return head + start + '\n\n' + '\n'.join(lines) + '\n\n' + end + tail


STATUS_HEADER = """# Status of the summary-table entries

<!-- Generated by generate_table.py. Do not edit by hand. -->

What each entry of [TABLE.md](TABLE.md) rests on.

- **proved**: a complete proof is in this repository or in the literature.
- **derived**: an analytic derivation of the leading term that is not a full
  proof. It may assume a worst-case label found numerically, a truncation to
  the leading modes, or a closure.
- **numerical**: a numerically evaluated or fitted input enters the leading
  coefficient or the form of the entry.
- **estimate**: a heuristic or conjectured constant, or a best guess between
  bounds.

Below, "theory.tex" and "theory_working_notes.tex" mean the family's own files
(for perfect matching, in `families/perfect_matching/docs/theory/`); other
paths are from the repository root. Labels such as `sec:anti` are LaTeX labels.
A range of n is the range on which the named check was made.

Terms used below. The second moments of a circuit follow a Markov chain on bit
strings of length n:

- **label**: a bit string, used as the starting state of that chain. Most error
  measures take the maximum over labels; the *worst label* attains it.
- **leading mode**: the eigenvector of the chain with the largest eigenvalue
  below 1. Its weight is the *amplitude*.
- **lumped chain**: the chain reduced by symmetry, with no approximation.
- **readout, closure**: the step from the leading mode to the error measure, and
  the Gaussian or chi-squared approximation used in it.
- **front**: for strong additive error on one-dimensional circuits, the moving
  boundary that has to cross the system.
- **window chain** (tree): the chain restricted to a finite window along a path
  from root to leaf.

The curve fit or uncontrolled approximation in each starred entry:

- **hypercube, strong additive and measurable**: the constant is a mean-field
  estimate that no reachable size tests.
- **binary tree, strong additive and measurable**: the constant is for error fixed
  as n grows, and the logarithmic correction is not known.
- **binary tree, strong relative**: the coefficient is only known to lie between
  two bounds, and all exact data are in a different regime.
- **spiral staircase, strong relative**: the exponential growth of the amplitude is
  read from fits to exact eigenvectors (n <= 20), not derived.
"""


def build_status_md():
    lines = [STATUS_HEADER]
    lines += md_grid(lambda f, m: status_of(f, m)[0] + (r'\*' if (f, m) in UNSURE else ''))
    for f in FAMILY_ORDER:
        lines += ['', '## %s' % FAMILY_LABEL[f], '']
        groups = []   # [status, basis, [measure names]]
        for m in MEASURES:
            if m.endswith('_measurable'):
                continue
            status, basis = status_of(f, m)
            names = [MEASURE_HEADER[m]]
            if m.endswith('_additive'):
                names.append(MEASURE_HEADER[m.replace('_additive', '_measurable')])
            groups.append([status, basis, names])
        for status, basis, names in groups:
            lines.append('- **%s** (%s): %s' % (', '.join(names), status, basis))
    return '\n'.join(lines) + '\n'


# ---------------------------------------------------------------------------
# JSON record.
# ---------------------------------------------------------------------------
def build_data_json():
    out = {}
    for f in FAMILY_ORDER:
        native_latex, native_unit = GAP_NATIVE[f]
        status, basis = status_of(f, 'spectral_gap')
        out[f] = {
            'r': R[f], 'r_exact': sp.sstr(R_FAMILY[f]),
            'spectral_gap_native': native_latex,
            'spectral_gap_unit': native_unit,
            'spectral_gap': {'status': status, 'basis': basis},
        }
        if (f, 'spectral_gap') in UNSURE:
            out[f]['spectral_gap']['unsure'] = UNSURE[(f, 'spectral_gap')]
        for m in MEASURES[1:]:
            row = resolve(f, m)
            status, basis = status_of(f, m)
            provenance = DATA[f][m].get('provenance', '')
            if not provenance:
                provenance = 'same leading term as %s' % DATA[f][m]['ref'].replace('_', ' ')
            entry = {
                'kind': row['kind'],
                'gates_per_site_leading_coeff': leading_coeff(f, row),
                'form': row_form(row),
                'provenance': provenance,
                'status': status,
                'basis': basis,
            }
            if (f, m) in UNSURE:
                entry['unsure'] = UNSURE[(f, m)]
            if row.get('remark'):
                entry['remark'] = row['remark']
            out[f][m] = entry
    return out


def main():
    ok = run_checks()
    outputs = {
        'table.tex': build_table_tex() + '\n',
        'table_data.json': json.dumps(build_data_json(), indent=1, sort_keys=True),
        'TABLE.md': build_table_md(),
        'STATUS.md': build_status_md(),
    }
    print()
    for name, text in outputs.items():
        with open(os.path.join(HERE, name), 'w') as fh:
            fh.write(text)
        print('wrote summary_table/%s' % name)
    readme = os.path.join(ROOT, 'README.md')
    with open(readme) as fh:
        text = build_readme(fh.read())
    with open(readme, 'w') as fh:
        fh.write(text)
    print('wrote the table in README.md')
    if not ok:
        raise SystemExit('CHECK FAILED -- see above; do not reconcile silently')


if __name__ == '__main__':
    main()
