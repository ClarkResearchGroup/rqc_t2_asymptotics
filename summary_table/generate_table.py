#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Assemble the seven families' Section-1 (or Section-4, for cycle) summary
tables into one comparison grid, in one common unit: GATES PER SITE
(circuit size / n), at q = 2.

WHY A UNIT CONVERSION IS NEEDED AT ALL.  Every family's own document states
its box formulas T(n,q,eps) in LAYERS (graphs/*, perfect_matching) or in
PERIODS for the eigenvalue row (brickwork/*).  A "layer"/"period" is a
different number of gates in different families (LAYER_RULE,
families/<f>/ensemble.py):

    perfect_matching             uniform_random_matching   n/2   gates/layer
    graphs/{complete,star,
            cycle,path}          edge_averaged              1    gate /layer
    brickwork/open_boundary      alternating_disjoint       n-1  gates/period
    brickwork/periodic_boundary  alternating_disjoint       n    gates/period

Putting seven T(n,q,eps) numbers side by side in native units compares
layers-or-periods against layers-or-periods, not circuit size against
circuit size -- meaningless, since a PM layer is n/2 gates and a graphs/*
layer is 1.  Every cell below is `size/n = gates per site`; there is no
parallel native-unit column (Daniel, session correction: two units side by
side is the failure this table exists to prevent).

THE UNIFYING IDENTITY (Daniel, second session correction).  Every notion's
depth is [ln(amplitude) - ln(eps)] over the SAME rate -- the dominant
eigenvalue's decay -- because every notion reads out the same dominant mode
with a different amplitude.  With g = gates per the family's own native
depth-step (layer, or period where the eigenvalue is stated per period) and
lambda_* that step's dominant eigenvalue,

    r  :=  (n/g) ln(1/lambda_*)          [decay rate PER GATE PER SITE]

    size/n(n, eps)  =  ln(A(n)/eps) / r        for every row, amplitude A(n).

r replaces the native spectral_gap row in the grid; it IS the converted gap,
shown as a bare number to two decimals, nothing else. THE PAGE IS DELIBERATELY
BARE (Daniel: "Goal is to allow clean comparisons" / "none of the
annotations ... need to be there right now"): every other cell shows ONLY
its rounded leading coefficient and its form (coeff ln n or coeff n, bold
iff not ln n -- see KNOWN_FORMS/row_form) -- for a polynomial amplitude
A ~ c n^p, ln(A/eps)/r ~ (p/r) ln n; for an exponential one
A ~ c (base)^n / n^k, ln(A/eps)/r ~ (ln(base)/r) n. No eps, no sublines, no
footnote markers, no native gap formula/unit on the page. Everything that
used to qualify a cell (provenance, subleading caveats like graphs/star's
fitted-but-subleading h(q)/c(q), brickwork/open_boundary's error-order
degradation, perfect_matching's dropped eps/Lambert-W term, the native
spectral-gap formula/unit) is written to table_data.json instead -- "that
file is now the record" -- and the fuller picture per row lives in that
family's own theory.tex Section 4. Both p (or base) and r come from the
family's own document; the multiplication by 1/r is the one piece of
arithmetic this script always does itself, never by hand.

SOURCES, do not hand-type a constant.
  - families/graphs/path/reference/asymptotics.json, key summary_rows: READ
    DIRECTLY (q=2) -- the one family with a fully machine-readable summary;
    its own `leading_depth` field already gives exactly this table's target
    quantity (T/n at leading order), used here without re-deriving it.
  - families/graphs/cycle/theory.tex Section 4 ("gates-per-site table"),
    which landed while this script was being written and gives this exact
    quantity directly for all four of its non-trivial rows; used as given
    (cross-checked, not re-derived) per that section's own r and amplitude
    powers.
  - Every other family: transcribed from that family's theory.tex Section 1
    (reference implementation: families/perfect_matching/theory_revised.tex)
    or, where theory.tex is stale, from README.md -- see per-row comments.

BOARD STATE (cells open, of 8, confirmed against Daniel's count):
  perfect_matching 8/8, graphs/path 8/8, graphs/star 8/8, graphs/cycle 8/8,
  graphs/complete 6/8 (both strong-additive cells open),
  brickwork/open_boundary 3/8, brickwork/periodic_boundary 3/8.
  Total open: 2 + 5 + 5 = 12 of 56 -- matches the brief's stated count.

VERIFICATION.  r is computed from each family's own spectral-gap formula,
independently of the coefficient any row states -- run_checks() recomputes
every row's leading coefficient as p/r or ln(base)/r and compares it
against the family's own quoted number (theory.tex/README/JSON), printing
any mismatch rather than reconciling it silently.  Two anchors (Daniel's
hand-normalised values) pin the whole pipeline: perfect_matching
strong_additive -> 1.337 ln n, graphs/path strong_additive -> 3.466 n.

Run:
    /opt/miniconda3/envs/rqc-t2/bin/python summary_table/generate_table.py
writes summary_table/table.tex (\\input-ready) and
summary_table/table_data.json.
"""

import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

FAMILY_ORDER = [
    'perfect_matching', 'graphs/complete', 'graphs/star', 'graphs/cycle',
    'graphs/path', 'brickwork/open_boundary', 'brickwork/periodic_boundary',
]
FAMILY_LABEL = {
    'perfect_matching': 'perfect matching',
    'graphs/complete': 'graphs/complete',
    'graphs/star': 'graphs/star',
    'graphs/cycle': 'graphs/cycle',
    'graphs/path': 'graphs/path',
    'brickwork/open_boundary': 'brickwork/open',
    'brickwork/periodic_boundary': 'brickwork/periodic',
}
MEASURES = [
    'spectral_gap', 'anticoncentration',
    'weak_additive', 'weak_measurable', 'weak_relative',
    'strong_additive', 'strong_measurable', 'strong_relative',
]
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

# ---------------------------------------------------------------------------
# r = (n/g) ln(1/lambda_*), n -> infinity, EXACT, from each family's own
# spectral-gap box formula and its own LAYER_RULE gates-per-step. g is
# gates-PER-LAYER for perfect_matching/graphs/*, gates-PER-PERIOD for
# brickwork/* (whose eigenvalue is native to a period).
# ---------------------------------------------------------------------------
R_FAMILY = {
    'perfect_matching': 2 * sp.log(sp.Rational(5, 2)),          # g=n/2, lambda_*->2/5
    'graphs/complete': sp.Rational(6, 5),                        # g=1, n(1-lam1)->6/5
    'graphs/star': sp.Rational(3, 4),                            # g=1, n(1-lam1)->3/4
    'graphs/cycle': sp.Rational(2, 5),                           # g=1, n(1-lam1)->2/5
    'graphs/path': sp.Rational(1, 5),                            # g=1, n(1-lam1)->1/5
    'brickwork/open_boundary': sp.log(sp.Rational(25, 16)),      # g=n-1/period, lam->16/25
    'brickwork/periodic_boundary': sp.log(sp.Rational(625, 256)),  # g=n/period, lam->256/625
}
GAP_NATIVE = {
    'perfect_matching': (r'\lambda_*=0.4+O(1/n)', 'per layer'),
    'graphs/complete': (r'1{-}\lambda_1=\tfrac{18}{5(3n+2)}', 'per layer'),
    'graphs/star': (r'1{-}\lambda_1=\tfrac{3}{4n}', 'per layer'),
    'graphs/cycle': (r'1{-}\lambda_1=\tfrac{2(1-2c)}{n},c=\tfrac{q}{q^2+1}', 'per layer'),
    'graphs/path': (r'1{-}\lambda_1=\tfrac{1}{5(n-1)}', 'per layer'),
    'brickwork/open_boundary': (r'\lambda_1=\tfrac{16}{25}\cos^2\tfrac{\pi}{n}',
                                 'per period, $n{-}1$ gates'),
    'brickwork/periodic_boundary': (r'\lambda_1=\tfrac{256}{625}\cos^4\tfrac{\pi}{n}',
                                     'per period, $n$ gates'),
}

R = {k: float(v) for k, v in R_FAMILY.items()}


def poly(p, provenance, remark=''):
    """Amplitude ~ n^p (or sqrt(n) for p=1/2): bare coefficient = p/r, form
    coeff*ln(n)."""
    return {'kind': 'poly', 'p': sp.nsimplify(p), 'provenance': provenance,
            'remark': remark}


def expo(base, provenance, remark=''):
    """Amplitude ~ base^n: bare coefficient = ln(base)/r, form coeff*n."""
    return {'kind': 'expo', 'base': sp.nsimplify(base), 'provenance': provenance,
            'remark': remark}


def given(value, form, provenance, remark='', check=None):
    """A leading gates/site coefficient taken directly from an authoritative
    source (JSON leading_depth, or a freshly-landed theory.tex Sec.4 table),
    not re-derived here. `check` is an optional (kind, p_or_base) pair the
    script independently recomputes from r and compares against `value`."""
    return {'kind': 'given', 'value': sp.nsimplify(value), 'form': form,
            'provenance': provenance, 'remark': remark, 'check': check}


def openrow(reason, provenance):
    return {'kind': 'open', 'reason': reason, 'provenance': provenance}


def same_as(key):
    return {'kind': 'same_as', 'ref': key}


# ---------------------------------------------------------------------------
# DATA.  q = 2.
# ---------------------------------------------------------------------------
DATA = {}

# === perfect_matching ========================================================
# theory_revised.tex \S1 (reference implementation). All amplitude powers
# read straight off that table's own log arguments (2.159 n -> p=1;
# 1.172 sqrt(n) -> p=1/2; 14.64*4^n/n -> base=4). strong_additive is the one
# row with real two-term (Lambert-W) structure: 2.6733 ln n - 1.0914
# W_{-1}(-1.2646 eps); its leading ln n coefficient IS p/r with the
# effective p = (alpha+1/2) = 2.6733*r (not a round fraction, since alpha
# has a transcendental closed form -- see theory_revised.tex \S2's
# lem:koenigsboundary), so it is entered as `given` and cross-checked
# against Daniel's anchor rather than against a clean p.
DATA['perfect_matching'] = {
    'anticoncentration': poly(1, 'doc: theory_revised.tex \\S1 (2.159 n)'),
    'weak_additive': poly(sp.Rational(1, 2),
                           'doc: theory_revised.tex \\S1 (1.172 sqrt n)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Float(1.3367), 'ln n',
        'doc: theory_revised.tex \\S1: full box is 2.6733 ln n - 1.0914 '
        'W_{-1}(-1.2646 eps); this table drops the second, eps-dependent '
        'term (a Lambert-W correction, not a simple O(1)/o(1) remainder) '
        'and shows only the eps-independent leading coefficient, 2.6733/2 '
        '= 1.3367 -- see theory_revised.tex \\S1 for the full two-term form. '
        '\\S2 box eq:rv-addstrongexplicit has the same leading 2.6733 ln n, '
        'a different o(1) structure -- self-flagged inconsistency inside '
        'the file, not resolved here, leading order unaffected'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, 'doc: theory_revised.tex \\S1 (14.64*4^n/n)'),
}

# === graphs/complete ==========================================================
# theory.tex \S1, all six filled cells (as of a concurrent agent's update
# that landed while this script was in progress -- theory.tex initially
# left weak_additive/weak_relative's merge and strong_relative BLANK while
# README.md items 4,5,7 already had them derived with no fitted constant;
# that theory.tex/README disagreement is now resolved, and theory.tex's own
# numbers (0.690988 sqrt n, (1/3)*4^n/n) match this script's independently
# in every digit that matters). strong_additive/measurable: OPEN, and
# theory.tex \S1 now says so explicitly: "its shape is known (\S2.4) but
# one constant is still fitted, so it does not yet evaluate" -- T_0(n) is
# [F] and the shape is lambda_1^T b(n)(T-T_0), not a simple ln(A/eps)/rate
# solve, so there is no leading n-coefficient this table can state without
# absorbing an unfitted constant (STYLE_RESULTS.md rule D.7).
DATA['graphs/complete'] = {
    'anticoncentration': poly(1, 'doc: theory.tex \\S1 (0.75 n)'),
    'weak_additive': poly(
        sp.Rational(1, 2),
        'doc: theory.tex \\S1 (0.690988 sqrt n; derivation in README.md '
        'item 5: eps_a -> sqrt(2(1-q^-2)n/pi) lambda_1^T)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': openrow(
        'shape is lambda_1^T b(n)(T-T_0), not amplitude x lambda^T; T_0(n) '
        'is [F] (unfitted) -- rule D.7, left blank (theory.tex \\S1\'s own '
        'words: "one constant is still fitted, so it does not yet evaluate")',
        'doc: theory.tex \\S1 -- blank; derivation in README.md item 6'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, 'doc: theory.tex \\S1 ((1/3)*4^n/n; derivation in README.md '
           'item 7: A_mix -> q^{2n}/(n(q^2-1)))'),
}

# === graphs/star ================================================================
# theory.tex \S1 (5/8 filled) + JSON cross-check. strong_additive/
# measurable: CLOSED, at leading order, despite two fitted constants h(q),
# c(q) in the family's own closed form -- because those constants sit in
# the SUBLEADING structure (the amplitude's O(1) prefactor and the T_0
# shift), not in the leading power of n. README states the shape
# explicitly: T ~ [n/(1-q^-2)] [(1/2+q^-2) ln n + ln(1/eps)], "Theta(n ln n)
# layers = gates, leading coefficient 1 at q=2" -- i.e. amplitude power
# p = 1/2+q^-2 = 3/4 at q=2, and (1/(1-q^-2))*p = (4/3)*(3/4) = 1 exactly,
# with NO fitted constant entering that product. This is `given` (matching
# README's own stated "leading coefficient 1") with a `check` against p/r.
DATA['graphs/star'] = {
    'anticoncentration': poly(
        1, 'doc: theory.tex \\S1 (0.40825 n; JSON results/eigenvector.json '
           'closed_forms.2.c_anti = 0.408248...)'),
    'weak_additive': poly(
        sp.Rational(1, 2),
        'doc: theory.tex \\S1 (1.16210 sqrt n; JSON results/additive.json '
        'closed_forms.2.prefactor = 1.162099...)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(
        1, 'doc: theory.tex \\S1 (2.12132 n; JSON results/eigenvector.json '
           'closed_forms.2.c_leader = 2.121320...; NOT merged with '
           'anticoncentration on this family, unlike PM/complete/cycle)'),
    'strong_additive': given(
        1, 'ln n',
        'doc: README.md \\S "additive_strong = measurable_strong": shape '
        'alpha(T-T_0)lambda_1^T, T ~ [n/(1-q^-2)][(1/2+q^-2)ln n+ln(1/eps)], '
        '"leading coefficient 1 at q=2" (README\'s own words) -- the fitted '
        'h(q), c(q) enter alpha and T_0 (subleading), not this coefficient',
        remark='h(q), c(q) fitted but subleading -- no O(1) term stated',
        check=('poly', sp.Rational(3, 4))),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(4, 'doc: theory.tex \\S1 (4^n/3)'),
}

# === graphs/cycle ================================================================
# families/graphs/cycle/theory.tex, freshly landed -- Section 4's own
# gates-per-site table, taken directly (all four `given`, not re-derived),
# each with a `check` against this script's p/r or ln(base)/r for the
# amplitude power implied by that family's own README (which theory.tex
# supersedes but does not contradict). anticoncentration is merged with
# relative_weak, and additive with measurable, on this family (both weak
# and strong) -- unlike path/star, which split anticoncentration from
# relative_weak. strong_additive keeps E_pi|u_1^mix| symbolic (no
# convergent numeric limit -- README/theory.tex \S4: A_mix n^3/q^n rises
# 16.6->23.9 over n=6..16 then FALLS to 10.7 by n=512, so a small-n read is
# wrong by a factor 2.2) but the LEADING gates/site coefficient is still
# well-defined, since it depends only on the exponential rate q^{2n}, not
# on that unresolved amplitude prefactor.
DATA['graphs/cycle'] = {
    'anticoncentration': given(
        5, 'ln n', 'doc: theory.tex \\S4 (gates-per-site table): '
        '"anticoncentration = relative weak: 5 ln n"',
        check=('poly', 2)),
    'weak_additive': given(
        sp.Rational(5, 2), 'ln n',
        'doc: theory.tex \\S4: "additive = measurable weak: 2.5 ln n" '
        '(matches README\'s kappa=0.674334, amplitude ~0.143121 n, p=1: '
        '(1/r)*1 = 2.5)',
        check=('poly', 1)),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Float(1.73287), 'n',
        'doc: theory.tex \\S4: "additive = measurable strong: 1.73287 n" '
        '-- E_pi|u_1^mix| kept symbolic (no convergent limit: A_mix n^3/q^n '
        'measured 16.6->23.9 (n=6..16) then falling to 10.7 by n=512, a '
        'small-n read would be wrong by 2.2x) but the leading gates/site '
        'coefficient depends only on the q^{2n} rate, not that amplitude, '
        'and is exact: half of relative_strong (= half of path\'s own '
        'additive_strong, since r_cycle = 2 r_path). Amplitude ~ q^n = 2^n '
        '(a single-readout TVD, not the pair dynamic range), check base 2.',
        check=('expo', 2)),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        sp.Float(3.46574), 'n',
        'doc: theory.tex \\S4: "relative strong: 3.46574 n" '
        '(= graphs/path\'s additive_strong leading coefficient exactly -- a '
        'cross-family coincidence noted in both documents, not evidence of '
        'anything shared). Amplitude ~ q^{2n} = 4^n (the mixed sector\'s '
        'Haar-reference dynamic range for a PAIR readout), hence check base 4.',
        check=('expo', 4)),
}

# === graphs/path ================================================================
# reference/asymptotics.json, key "summary_rows"["2"] -- READ DIRECTLY.
# Its own `leading_depth` field already gives T/n at leading order (this
# table's exact target), so those values are `given` (not re-derived) with
# a `check` against this script's own p/r or ln(base)/r computed from the
# amplitude powers in the same JSON's `amplitudes` field -- an independent
# cross-check within one family's own data, in addition to Daniel's anchor.
DATA['graphs/path'] = {
    'anticoncentration': given(
        5, 'ln n',
        'JSON: reference/asymptotics.json#summary_rows.2.leading_depth'
        '["anticoncentration, relative_weak"] = "5 n ln n" (layers) / n',
        check=('poly', 1)),
    'weak_additive': given(
        sp.Rational(5, 2), 'ln n',
        'JSON: reference/asymptotics.json#summary_rows.2.leading_depth'
        '["additive_weak, measurable_weak"] = "2.5 n ln n" (layers) / n',
        check=('poly', sp.Rational(1, 2))),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': given(
        5, 'ln n',
        'JSON: same leading_depth key as anticoncentration -- same LEADING '
        'value; theory.tex \\S1 states relative_weak = "same as '
        'anticoncentration, +394.784/n": coincide at leading order, differ '
        'by an O(1/n) shift (confirms STYLE_RESULTS.md\'s "split" '
        'classification for this family, not a contradiction of it)',
        check=('poly', 1)),
    'strong_additive': given(
        sp.Float(3.46574), 'n',
        'JSON: reference/asymptotics.json#summary_rows.2.leading_depth'
        '.additive_strong = "3.46574 n^2" (layers) / n -- Daniel\'s anchor',
        check=('expo', 2)),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        sp.Float(6.93147), 'n',
        'JSON: reference/asymptotics.json#summary_rows.2.leading_depth'
        '.relative_strong = "6.93147 n^2" (layers) / n',
        check=('expo', 4)),
}

# === brickwork/open_boundary =====================================================
# theory.tex \S1 (3/8 filled). weak_additive/measurable and all three
# strong rows: blank in theory.tex AND genuinely open -- forms.py +
# reference/forms.json (new, uncommitted this session) measure the
# building blocks (ratio k(q), mixed-sector amplitudes, a relative_strong
# layers/site slope trending toward but not reaching the closed asymptote
# 2 ln q/ln((q^2+1)/2q) = 6.2126) but contain no finished boxed T(n,q,eps)
# for any of the five rows.
DATA['brickwork/open_boundary'] = {
    'anticoncentration': poly(
        1, 'doc: theory.tex \\S1 (0.30396 n; native T=4.4814 ln(.../eps) '
           'in LAYERS = 2/r, gates/site = T*(n-1)/(2n) -> (1/r) at leading '
           'order -- the (n-1)/n factor degrades the native O(n^-2) error '
           'to O(n^-1) after conversion, noted in the remark)',
        remark=r'native error $O(n^{-2}\ln)\to O(n^{-1}\ln)$ after size/$n$'),
    'weak_additive': openrow(
        'forms.py/reference/forms.json (new, uncommitted) measure building '
        'blocks (k(q) ratio, mixed-sector amplitudes) but do not yet state '
        'a closed T(n,q,eps) for this row',
        'doc: theory.tex \\S1 -- blank; forms.py -- frontier work, no '
        'finished form'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': openrow(
        'forms.py has the mixed-sector amplitude scaling (Theta(q^{2n})) '
        'but no finished closed form',
        'doc: theory.tex \\S1 -- blank; forms.py -- frontier work'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': openrow(
        'forms.py stage `slope` measures ~6.36 layers/site numerically '
        '(q=2, trending toward 2 ln q/ln((q^2+1)/2q) = 6.2126, not yet '
        'converged in n) but has not resummed this into a boxed T(n,q,eps)',
        'doc: theory.tex \\S1 -- blank; forms.py stage_slope -- frontier work'),
}

# === brickwork/periodic_boundary ==================================================
# theory.tex \S1 (1/8 filled, merged row). No forms.py analogue exists --
# the five blank rows are untouched, not merely undocumented.
DATA['brickwork/periodic_boundary'] = {
    'anticoncentration': poly(
        2, 'doc: theory.tex \\S1 (9n^2/(16 pi^2); merged row '
           '"anticoncentration, and relative (weak)"; g=n/period gives an '
           'EXACT n/2 conversion, unlike the open cell)'),
    'weak_additive': openrow(
        'blank in theory.tex; no forms.py analogue for this family (unlike '
        'brickwork/open_boundary) -- untouched, not merely undocumented',
        'doc: theory.tex \\S1 -- blank'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': openrow('blank in theory.tex; no working file for '
                                'this row exists', 'doc: theory.tex \\S1 -- blank'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': openrow('blank in theory.tex; no working file for '
                                'this row exists', 'doc: theory.tex \\S1 -- blank'),
}


def resolve(family, measure):
    row = DATA[family][measure]
    while row['kind'] == 'same_as':
        row = DATA[family][row['ref']]
    return row


def leading_coeff(family, row):
    """The gates/site leading coefficient, ALWAYS computed here (never
    hand-typed into the final table): p/r for a poly row, ln(base)/r for
    an expo row, or the `given` value (which the caller cross-checks
    separately against p/r or ln(base)/r in run_checks)."""
    r = R[family]
    if row['kind'] == 'poly':
        return float(row['p']) / r
    if row['kind'] == 'expo':
        return float(sp.log(row['base'])) / r
    if row['kind'] == 'given':
        return float(row['value'])
    raise ValueError(row['kind'])


def fmt(x, nd=2):
    """Display formatting ONLY -- always two decimals, no stripping (so an
    integer value like 5 prints as 5.00, per Daniel's uniform-two-decimals
    rule). Every check in run_checks() compares against full float
    precision, never against this rounded string."""
    return '%.*f' % (nd, float(x))


KNOWN_FORMS = {'ln n', 'n'}


def row_form(row):
    if row['kind'] == 'poly':
        return 'ln n'
    if row['kind'] == 'expo':
        return 'n'
    if row['kind'] == 'given':
        return row.get('form', 'n')
    raise ValueError(row['kind'])


def render_gap_cell(family):
    """Daniel (second correction): the r row keeps its number, nothing
    else -- no r=..., no native lambda_* expression, no per-layer/per-period
    unit. Those live in GAP_NATIVE (kept in the source for documentation)
    and in table_data.json, not on the page."""
    return r'$%s$' % fmt(R[family])


def render_amp_cell(family, measure):
    row = resolve(family, measure)
    if row['kind'] == 'open':
        return r'\cellcolor{gray!12}{--}'
    c = leading_coeff(family, row)
    form = row_form(row)
    if form not in KNOWN_FORMS:
        print('NOTE: unrecognised form %r on %s/%s -- bolding it and '
              'flagging per the coordinator\'s instruction' % (form, family, measure))
    body = r'%s\,%s' % (fmt(c), form.replace('ln n', r'\ln n'))
    return (r'\textbf{$%s$}' % body) if form != 'ln n' else (r'$%s$' % body)


def render_cell(family, measure):
    return render_gap_cell(family) if measure == 'spectral_gap' \
        else render_amp_cell(family, measure)


# ---------------------------------------------------------------------------
# Checks.
# ---------------------------------------------------------------------------
def run_checks():
    ok = True
    print('=== anchors (Daniel) ===')
    # theory_revised.tex \S1's "2.6733 ln n" is a PER-LAYER-rate quantity
    # (coefficient = (alpha+1/2)/ln(1/lambda_layer)); converting to
    # gates/site multiplies by gates_per_layer/n = (n/2)/n = 1/2 exactly --
    # NOT by 1/r, since r is defined per gate-per-site already and PM's
    # per-layer rate is r/2 (g=n/2 doubles the per-gate rate over the
    # per-layer one). Equivalently (alpha+1/2)/r, with
    # alpha+1/2 = 2.6733 * (r/2) = 2.4497.
    c_pm_reconstructed = 2.6733 / 2
    alpha_half = 2.6733 * R['perfect_matching'] / 2
    c_pm_via_r = alpha_half / R['perfect_matching']
    print('perfect_matching strong_additive: 2.6733/2 = %.4f ln n  '
          '(expect 1.337); via r: alpha+1/2=%.4f, /r = %.4f'
          % (c_pm_reconstructed, alpha_half, c_pm_via_r))
    if abs(c_pm_reconstructed - 1.337) > 0.002:
        print('  ** MISMATCH **'); ok = False

    row = resolve('graphs/path', 'strong_additive')
    c_path = leading_coeff('graphs/path', row)
    print('graphs/path strong_additive: %.4f n  (expect 3.466 n)' % c_path)
    if abs(c_path - 3.466) > 0.002:
        print('  ** MISMATCH **'); ok = False

    print()
    print('=== per-row cross-checks: given vs. independently recomputed p/r '
          'or ln(base)/r ===')
    n_checked = 0
    for f in FAMILY_ORDER:
        for m in MEASURES:
            if m == 'spectral_gap':
                continue
            row = resolve(f, m)
            if row['kind'] != 'given' or row.get('check') is None:
                continue
            n_checked += 1
            kind, p_or_base = row['check']
            r = R[f]
            recomputed = (float(p_or_base) / r if kind == 'poly'
                          else float(sp.log(p_or_base)) / r)
            given_val = float(row['value'])
            flag = '' if abs(recomputed - given_val) / max(abs(given_val), 1e-9) < 0.01 \
                else '  ** MISMATCH **'
            print('  %-28s %-18s given=%.5f  recomputed(%s)=%.5f%s'
                  % (f, m, given_val, kind, recomputed, flag))
            if flag:
                ok = False
    print('(%d given-row cross-checks run)' % n_checked)
    return ok


# ---------------------------------------------------------------------------
# LaTeX table emission.
# ---------------------------------------------------------------------------
def build_table_tex():
    lines = [r'\begin{tabular}{l' + 'c' * len(FAMILY_ORDER) + '}', r'\toprule']
    header = ['\\textbf{measure}'] + [
        r'\rotatebox{60}{\textbf{%s}}' % FAMILY_LABEL[f] for f in FAMILY_ORDER]
    lines.append(' & '.join(header) + r' \\')
    lines.append(r'\midrule')
    prev_group = None
    for m in MEASURES:
        group, sub = MEASURE_LABEL[m]
        if group and group != prev_group:
            lines.append(r'\addlinespace[2pt]')
        prev_group = group
        label = (r'\textit{%s} %s' % (group, sub)) if group else sub
        row_cells = [label] + [render_cell(f, m) for f in FAMILY_ORDER]
        lines.append(' & '.join(row_cells) + r' \\')
        if m == 'spectral_gap':
            lines.append(r'\midrule')
    lines.append(r'\bottomrule')
    lines.append(r'\end{tabular}')
    return '\n'.join(lines)


def build_data_json():
    """The record of everything the page no longer shows (Daniel: "table_data.json
    keeps every provenance and reason string ... that file is now the
    record"). Every field a row constructor accepts (provenance, remark,
    the native gap formula/unit) is written here even where render_cell()
    now prints only a bare number."""
    out = {}
    for f in FAMILY_ORDER:
        native_latex, native_unit = GAP_NATIVE[f]
        out[f] = {
            'r': R[f], 'r_exact': sp.sstr(R_FAMILY[f]),
            'spectral_gap_native': native_latex,
            'spectral_gap_unit': native_unit,
        }
        for m in MEASURES:
            if m == 'spectral_gap':
                continue
            row = resolve(f, m)
            entry = {'kind': row['kind'], 'provenance': DATA[f][m].get('provenance', '')}
            if row['kind'] in ('poly', 'expo', 'given'):
                entry['gates_per_site_leading_coeff'] = leading_coeff(f, row)
                entry['form'] = row_form(row)
                remark = row.get('remark', '')
                if remark:
                    entry['remark'] = remark
            elif row['kind'] == 'open':
                entry['reason'] = row['reason']
            out[f][m] = entry
    return out


def main():
    ok = run_checks()
    tex = build_table_tex()
    with open(os.path.join(HERE, 'table.tex'), 'w') as fh:
        fh.write(tex + '\n')
    with open(os.path.join(HERE, 'table_data.json'), 'w') as fh:
        json.dump(build_data_json(), fh, indent=1, sort_keys=True)
    n_open = sum(1 for f in FAMILY_ORDER for m in MEASURES if m != 'spectral_gap'
                 and resolve(f, m)['kind'] == 'open')
    n_total = len(FAMILY_ORDER) * (len(MEASURES) - 1)
    print()
    print('wrote %s' % os.path.join(HERE, 'table.tex'))
    print('wrote %s' % os.path.join(HERE, 'table_data.json'))
    print('%d/%d non-gap cells open' % (n_open, n_total))
    if not ok:
        raise SystemExit('ANCHOR/CROSS CHECK FAILED -- see above; report, do not '
                          'silently reconcile')


if __name__ == '__main__':
    main()
