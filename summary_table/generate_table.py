#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Assemble the nine families' Section-1 (or Section-4, for cycle) summary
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

Putting nine T(n,q,eps) numbers side by side in native units compares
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
    powers.  strong_additive is READ from cycle/reference/front.json.
  - strong_additive is the fixed-eps ballistic front for every 1D family
    (path, cycle, brickwork): a_n2 from path's summary_rows
    additive_strong_fixed_eps and cycle's reference/front.json.  The older
    exponential-amplitude cells (path 3.466 n, cycle 1.733 n) are the
    ln(1/eps) >> n limit and are kept in the provenance.
  - Every other family: transcribed from that family's theory.tex Section 1
    (reference implementation: families/perfect_matching/docs/theory/theory.tex)
    or, where theory.tex is stale, from README.md -- see per-row comments.

BOARD STATE (2026-10-20): all eight families are 8/8 (no open and no partial
cells).  brickwork/periodic_boundary's two-wall derivation landed the same day.
The `partial` row kind (see openrow/partial below) renders as a shaded "~"
rather than the "--" a genuinely untouched cell gets; run_checks()/main()
report open and partial counts separately.  Cells resting on a best-guess
convention are listed in UNSURE and drawn with a superscript *.

VERIFICATION.  r is computed from each family's own spectral-gap formula,
independently of the coefficient any row states -- run_checks() recomputes
every row's leading coefficient as p/r or ln(base)/r and compares it
against the family's own quoted number (theory.tex/README/JSON), printing
any mismatch rather than reconciling it silently.  Two anchors (Daniel's
hand-normalised values) pin the whole pipeline: perfect_matching
strong_additive -> 1.337 ln n, and graphs/path strong_additive -> 3.466 n,
which since 2026-10-22 is checked as that cell's ln(1/eps) >> n limit; the
cell itself is the fixed-eps front, 5/3 n.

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
    'perfect_matching', 'graphs/complete',
    'graphs/hypercube',   # r = 6/5 like complete; K_n-analogue amplitude powers
    'graphs/star',
    'spiral_staircase',   # star with spokes in fixed cyclic order; r = 2 ln(3/2)
    'graphs/cycle',
    'graphs/path', 'brickwork/open_boundary', 'brickwork/periodic_boundary',
    'graphs/tree',
]
FAMILY_LABEL = {
    'perfect_matching': 'perfect matching',
    'graphs/complete': 'graphs/complete',
    'graphs/hypercube': 'graphs/hypercube',
    'graphs/star': 'graphs/star',
    'spiral_staircase': 'spiral staircase',
    'graphs/cycle': 'graphs/cycle',
    'graphs/path': 'graphs/path',
    'brickwork/open_boundary': 'brickwork/open',
    'brickwork/periodic_boundary': 'brickwork/periodic',
    'graphs/tree': 'graphs/tree',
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
    # g=1; n(1-lam1)->6/5 is [D] on Q_m (theory/gap_lower_bound.tex thm:glsharp, audited;
    # hypercube/theory_working_notes.tex prop:hclimit): 6/5 - (12/25)/log2 n + O(log^-2 n)
    'graphs/hypercube': sp.Rational(6, 5),
    'graphs/star': sp.Rational(3, 4),                            # g=1, n(1-lam1)->3/4
    'spiral_staircase': 2 * sp.log(sp.Rational(3, 2)),           # g=1, n(1-mu_1)->2 ln(3/2)  (theory.tex "Gap")
    'graphs/cycle': sp.Rational(2, 5),                           # g=1, n(1-lam1)->2/5
    'graphs/path': sp.Rational(1, 5),                            # g=1, n(1-lam1)->1/5
    'brickwork/open_boundary': sp.log(sp.Rational(25, 16)),      # g=n-1/period, lam->16/25
    'brickwork/periodic_boundary': sp.log(sp.Rational(625, 256)),  # g=n/period, lam->256/625
    'graphs/tree': sp.Float('0.3377740476307'),                  # g=1, n(1-lam1)->mu(2), tree/theory.tex l.51, l.106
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

# Cells whose value or form rests on a best-guess choice, not on a settled
# convention. Rendered with a superscript * on the page and listed under
# 'unsure' in table_data.json. Keyed (family, measure).
UNSURE = {
    ('graphs/tree', 'strong_additive'):
        'Headline law T/(n-1) = c(y) log2 n along eps = n^(-y/ln2); taken at y->0 (fixed eps) '
        'for the DEEPEST-LEAF row, c_leaf(0) = 7.392 (root probe gives 5.577 -> 8.05 ln n). '
        'Conditional on the window chain; the log correction is open.',
    ('graphs/tree', 'strong_relative'):
        'Value is ln 4 / nu2 at fixed eps, set by modes localised near one leaf; proved only to lie '
        'between 3.412 n (confined 31-site subtree, rate evaluated numerically) and '
        'ln 4 / mu = 4.104 n. For ln(1/eps) > 2.73 n the slowest mode takes over (rate mu, '
        'amplitude 2^n), and that regime describes all exact data (n <= 24 at eps = 1e-3).',
}
for (_f, _m) in [k for k in UNSURE if k[1] == 'strong_additive']:
    UNSURE[(_f, 'strong_measurable')] = UNSURE[(_f, _m)]   # measurable = additive (same_as)

# graphs/hypercube.  Only strong_additive and strong_measurable are starred: their value is
# the large-n form at fixed eps with T << 1/delta, and its constant 1.282 is [formal] (a
# mean-field estimate of nu_2) and untested at reachable n.  No other hypercube cell is
# starred: r = 6/5 [D] (thm:glsharp), the amplitude powers are [D] (prop:hcperron), and the
# rank-1 reading at b = 0 ((RL_0)) and the label-0 argmax ((ARG)) are assumptions with exact
# support at n up to 32, stated in each cell's remark.  strong_relative is [D]
# (cor:glstrongrel).  Numbers from families/graphs/hypercube/reference/table_entry_draft.json.
# Placed after the strong_additive->strong_measurable copy above, so both strong keys are
# entered explicitly.
_HC_R = (
    ' Rate r = 6/5 [D] (theory/gap_lower_bound.tex thm:glsharp, audited; '
    'theory_working_notes.tex prop:hclimit): R_m = n(1-lambda_1) = 6/5 - (12/25)/m '
    '+ O(m^-2), m = log2 n; exact R_m = 0.869, 0.789, 0.984, 1.059 at n = 4..32.')
_HC_AMP_AC = (
    ' Amplitude c_1(0)/n -> 3/4 [D] (prop:hcperron(b), thm:glamp; K_n\'s constant), so '
    'p = 1; exact c_1(0)/n = 0.162, 0.445, 1.086, 0.958 (n = 4..32); the ratio 1.18 to '
    'K_n at n = 16, 32 is the 1/m transient given in the finite-size correction.')
_HC_AMP_WA = (
    ' Amplitude A_L1/sqrt(n) -> sqrt(3/(2 pi)) = 0.691 [D] (prop:hcperron(b); K_n\'s '
    'constant), so p = 1/2; exact A_L1/sqrt(n) = 0.386, 0.512, 0.787, 0.775 (n = 4..32), '
    'a 1/m transient.')
_HC_RL0 = (
    ' The rank-1 reading at b = 0 is assumed ((RL_0), theory/gap_lower_bound.tex '
    'sec:glamp, unproved) and supported [exact] by S(0.1) = diag_0/(c_1 lambda_1^T) = '
    '1.077, 1.131 and S(0.3) = 1.139, 1.371 at n = 16, 32 (K_n at the same n: 1.092, '
    '1.088 and 1.184, 1.279); the rank-1 depth is within 0.1% of exact at n up to 32. '
    'If D stayed below 1, the second mode (c_2 ~ c_1^2/2 [formal]) would multiply the '
    'ln n coefficient by 2/(1 + D); D -> 1 is [formal] (Fock structure of the Aut '
    'sector, R_2 -> 12/5), exact D = 0.514, 0.814 at n = 16, 32 (sec:glamp).')
_HC_ARG = (
    ' The max over labels is taken at b = 0 up to an n-independent factor ((ARG)), '
    'which does not move the ln n coefficient: [D] for labels of bounded weight '
    '(prop:glargweight), open on bulk labels; at n = 32 the argmax among same-sector '
    'labels is certified at finite depth for the labels 0, all-ones and odd weight-1, '
    'and at rank 1 on the even class (sec:hcperron, F-hc-72). Rank 1 fails at labels '
    'with small c_1(b) (exact Q_4, at the first depth where c_1(b) lambda_1^T reaches '
    '0.1: diag/(c_1 lambda_1^T) up to 2e7, against 1.08 at b = 0; prop:glrlfalse); only b = 0 and the argmax enter the value.')
_HC_SA = (
    'Regime and value. The cell is the large-n form at fixed eps with T << 1/delta '
    '(delta the even/odd splitting, 1/delta the tunnelling time). Its constant 1.282 = '
    '(1 + p_b + q)/r is [formal]: r = 6/5 [D], p_b = nu_2 - 3/2 = 0.5307 and q = 0.0076, '
    'from a mean-field estimate nu_2 = 3 t_fill/(5 ln2) = 2.0307 (first-moment front of '
    'the biased-voter sweep, shell ladder for q; unproved steps: mean-field closure, the '
    'tilt, the front for beta > 0), not yet tested at reachable n: the '
    'n = 32 local exponent 2.05 of delta 2^n is finite-size (1 + 0.50 + 0.55 accounting; '
    'direct estimates at n = 64..2^24 give 1.55, 1.32, 1.23, 1.13, 1.06, 1.02, 1.02, '
    '1.01 [approximate], against the formal limit nu_2 - 1 = 1.0307, not reached by '
    'n = 2^24), not a power. "Q_m is K_n with a 1/m drift" (p_b = 1/2, 1.25 '
    'ln n) is excluded [D] (thm:hcsandwich(iii), Aut-invariant pair, class-top '
    'identification F-hc-13), though only by 0.03 in the exponent of delta 2^n; the K_n '
    'transport 1.25 is 2.5% below 1.282. The walker form on Q_m is [F] (K_n\'s function, '
    'one measured input b), not derived; A_mem is not proved. n = 32 data conditional '
    'on F-hc-13.')
UNSURE.update({
    ('graphs/hypercube', 'strong_additive'): _HC_SA,
    ('graphs/hypercube', 'strong_measurable'): _HC_SA,
})
_HC_FS_LN = (
    'Finite-size correction [formal expansion of 1/R_m, R_m = n(1-lambda_1) = '
    '6/5 - (12/25)/m, m = log2 n]: T/n = p ln n / R_m = (5p/6) ln n + p (12/25) '
    'ln2/(6/5)^2 + O(1/log2 n); the additive constant (ln2/3) p = 0.231 p gates '
    'per site does not vanish, so the cell is the large-n slope, not an '
    'offset-free fit. At reachable n the data sit further above the form: n = '
    '32, eps = 1e-2 / 1e-3: %s gates per site [exact dense minus the closed-form '
    '(n/r) ln(A_form/eps), figures/hypercube_rows.py]; that excess also carries '
    'the eps term ln(1/eps)(1/R_m - 1/r), which tends to 0 only like 1/log2 n, '
    'and an amplitude part (exact amplitude against the K_n form). The amplitude '
    'part also tends to 0, like 1/m: the amplitude tends to the K_n form [D] with a '
    'first-order transient, c_1(0)/n = (3/4)(1 + 0.7331/m), A_L1/sqrt(n) = 0.691 '
    '(1 + 0.3666/m) [D, formal], so it is a known 1/m term, not a trend to fit.')
_HC_FS_N = (
    'Finite-size correction [formal expansion of 1/R_m, R_m = 6/5 - (12/25)/m, '
    'm = log2 n]: T/n = n ln4 / R_m = (5 ln4/6) n + (ln4)(12/25)/(6/5)^2 '
    'n/log2 n + O(n/log2^2 n) = 1.155 n + 0.462 n/log2 n + ...; the second term '
    'is o(n) but relatively 0.40/log2 n of the first. At n = 32 it is 2.96 '
    'gates per site against an observed excess over the form of +4.15 / +4.37 '
    '(eps = 1e-2 / 1e-3; exact dense minus (n/r) ln(A_form/eps), '
    'figures/hypercube_rows.py): the O(m^-2) terms of R_m are not small at m = 5 '
    '(deficit 0.141, against 0.096 from the 12/25 term alone). The 1.155 n is the '
    'coefficient of cor:glstrongrel [D]; the correction terms are [D, formal], '
    'the -ln(3n)/R_m and ln theta(n) terms of ln(A/eps) are o(n).')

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
    """Genuinely untouched: no measurement, no argmax, nothing to close."""
    return {'kind': 'open', 'reason': reason, 'provenance': provenance}


def partial(reason, provenance):
    """Measured but not closed: a gated argmax and a measured amplitude
    exist (e.g. forms.py's ablate/mixed_amp/slope stages) but no boxed
    T(n,q,eps) has been resummed from them yet -- distinct from `openrow`
    so ten cells reading identically to genuinely untouched ones doesn't
    understate where that work stands (coordinator's instruction)."""
    return {'kind': 'partial', 'reason': reason, 'provenance': provenance}


def same_as(key):
    return {'kind': 'same_as', 'ref': key}


# ---------------------------------------------------------------------------
# DATA.  q = 2.
# ---------------------------------------------------------------------------
DATA = {}
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_PATH_SR = json.load(open(os.path.join(_ROOT, 'families/graphs/path/reference/asymptotics.json')))['summary_rows']['2']
_CYCLE_FRONT = json.load(open(os.path.join(_ROOT, 'families/graphs/cycle/reference/front.json')))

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
# theory.tex \S1, all six ln(A/eps)-style cells (theory.tex/README
# disagreement over weak_additive/relative and strong_relative, resolved by
# a concurrent agent -- theory.tex's numbers now match this script's
# independently in every digit that matters). strong_additive/measurable:
# now CLOSED too, from families/graphs/complete/reference/additive_strong.json
# (families/graphs/complete/additive_strong.py), READ DIRECTLY rather than
# transcribed: depth_law[0] = {q:2, K:1.25, theta_1:1.2}. Its own `form`
# field: "gates/site -> K(q) ln(n) + O1(q,eps) + ln(1/eps)/theta_1(q)".
# Tags per families/graphs/complete/README.md item 6 (commit 530ed57; the JSON's
# form field still carries the older [D]/[F] tags): K(q) = 0.75(q^2+1)/(q^2-1)
# [formal] (prop:glwalker; the first derivation took T_0/T -> f < 1, which is
# false); O1(q,eps) [formal], also measured per (q,eps); T_0(n) [formal].
# K(q) = 1.5/theta_1(q) = (p/r) with p = 3/2 -- an amplitude ~ n^1.5, not
# O1/T_0, is what fixes the leading coefficient, so this is `given` with a
# `check` against poly p=3/2 (verified q=2,3,4,5, n=64..4096, slopes within
# 0.30-0.53%). O1 depends on eps -- kept out of the grid (Daniel: bare
# numbers) but recorded in table_data.json's remark.
DATA['graphs/complete'] = {
    'anticoncentration': poly(1, 'doc: theory.tex \\S1 (0.75 n)'),
    'weak_additive': poly(
        sp.Rational(1, 2),
        'doc: theory.tex \\S1 (0.690988 sqrt n; derivation in README.md '
        'item 5: eps_a -> sqrt(2(1-q^-2)n/pi) lambda_1^T)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Float(1.25), 'ln n',
        'JSON: families/graphs/complete/reference/additive_strong.json'
        '#depth_law[q=2].K = 1.25 (K(q) = 1.5/theta_1(q) [formal], theta_1(2) = 1.2, '
        'matches r; README.md item 6, prop:glwalker); form field: "gates/site -> '
        'K(q) ln(n) + O1(q,eps) + ln(1/eps)/theta_1(q)" -- O1 and T_0 are [formal], '
        'O1 depends on eps, and both are deliberately excluded from this leading term',
        remark='K(q) [formal] (README.md item 6). O1(q,eps) [formal], depends on eps; '
               'T_0(n) [formal], though K(q) does not depend on it -- both '
               'kept out of the grid, not out of this record',
        check=('poly', sp.Rational(3, 2))),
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

# === spiral_staircase ============================================================
# families/spiral_staircase/theory.tex ("Gap", "Amplitudes and depth forms") and
# README.md Status table; q = 2, one gate per layer, r = 2 ln(3/2) = 0.81093.
DATA['spiral_staircase'] = {
    'anticoncentration': poly(
        2, 'doc: pattern_walk_tight.md S5-S7: amplitude power 2 (two walls, free fermions), '
           'c_1 proportional to n^2 measured from exact eigenvectors at q=2 (n<=20) and q=3 (n<=18); rank-1 '
           'T matches exact T to <0.35 gates at n=10..20 (q=2)'),
    'weak_additive': poly(
        1, 'doc: pattern_walk_tight.md S5-S7: rank-1 additive amplitude |R_1(0)| E_pi|L_1/pi| '
           'is linear in n (exact eigenvectors, q=2 n<=20, q=3 n<=18): power 1 = sqrt(c_1) x O(1); '
           'rank-1 T matches exact T to <0.35 gates (q=2, n=10..20)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(
        2, 'doc: pattern_walk_tight.md S3/S5: row = column = label 0 (all-label max, q=2,3, '
           'n=8..14); at rank 1 max|R_1| and max|L_1/pi| both sit at label 0',
        remark='equals anticoncentration at rank 1'),
    'strong_additive': given(
        sp.Rational(4, 15), 'n',
        'doc: theory.tex "Amplitudes and depth forms": a cover time; front speeds '
        'v_R = q^2-1, v_L = 1-q^-2, numerical to 3e-4; T ~ q^2 n^2/(q^4-1) layers, '
        'so gates/site = q^2/(q^4-1) n = 4/15 n',
        remark='an n^{3/2} central-limit term z_eps sqrt(D/v^3) n^{3/2} is as large '
               'as the leading term at n <= 30'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, 'doc: pattern_walk_tight.md S5/S9: rank-1 amplitude R_1(probe) max|L_1/pi| ~ q^(2n)/n^4 '
           'from exact eigenvectors (base ln 9 to 3 digits at q=3; q=2 n<=20); rank-1 T within 3% of '
           'exact T at n=10..20 (q=2); ln(q^2)/r = 2 ln q / c',
        remark='n^-4 prefactor fitted; argmax column cycles over a period'),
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
        sp.nsimplify(_CYCLE_FRONT['2']['a_n2']), 'n',
        'JSON: cycle/reference/front.json["2"].a_n2 = (q^2+1)/(2(q^2-1)) = 5/6 '
        '(layers per site^2 = gates/site / n): fixed-eps ballistic front, T = 5/6 n^2 '
        '+ 1.076 z_{eps/2} n^{3/2} + O(z^2 n) layers (theory.tex \\S1-2, wall_front.py; '
        'wall-pair walk matches dense to 0.4%, n=22..32; T/n^2 -> 5/6 checked to n=384). '
        'The previous cell 1.73287 n (ln(2^n)/r) is the ln(1/eps) >> n limit.'),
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
        sp.nsimplify(_PATH_SR['additive_strong_fixed_eps']['a_n2']), 'n',
        'JSON: reference/asymptotics.json#summary_rows.2.additive_strong_fixed_eps.a_n2 '
        '= (q^2+1)/(q^2-1) = 5/3: fixed-eps ballistic front, T = 5/3 n^2 + 2.152 z_{eps/2} '
        'n^{3/2} + O(z^2 n) layers (wall_front.py: exact one-wall walk = dense to 4e-10, '
        'n=5..30; T/n^2 -> 5/3 checked to n=768). leading_depth["additive_strong, '
        'ln(1/eps) >> n"] = "3.46574 n^2" is the limit (Daniel\'s anchor, still checked).'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        sp.Float(6.93147), 'n',
        'JSON: reference/asymptotics.json#summary_rows.2.leading_depth'
        '.relative_strong = "6.93147 n^2" (layers) / n',
        check=('expo', 4)),
}

# === brickwork/open_boundary =====================================================
# theory.tex \S1, fully filled as of 2026-10-20 (commits 68fa45b, 104cc43;
# reference/asymptotics.json). Native forms in LAYERS (1/r_layer = 4.4814,
# q=2, odd depth); gates/site = layers (n-1)/(2n) -> layers/2.
#   anticoncentration  4.4814 ln(0.375 n/eps)            DERIVED (single-wall mode)
#   weak additive      4.4814 ln(0.5463 sqrt(n)/eps)     DERIVED, CONDITIONAL on
#                      the Gaussian closure and the b* argmax (measured to n=36)
#   strong relative    4.4814 ln(0.06107 4^n/(n^1.5 eps))  DERIVED, CONDITIONAL on
#                      the argmax 1^(n-1)0 (exact all-label max to n=34)
#   strong additive    (5/3) n + 1.721 z sqrt(n) layers at fixed eps (ballistic
#                      front, DERIVED leading term, measured O(1))
DATA['brickwork/open_boundary'] = {
    'anticoncentration': poly(
        1, 'doc: theory.tex \\S1 (4.4814 ln(0.375 n/eps) layers; was 0.30396 n '
           'before 2026-10-18 -- the ln n coefficient is unchanged, only the '
           'constant inside the log moved). gates/site = layers*(n-1)/(2n) -> '
           '(1/r) at leading order -- the (n-1)/n factor degrades the native '
           'O(n^-2) error to O(n^-1) after conversion, noted in the remark)',
        remark=r'native error $O(n^{-2}\ln)\to O(n^{-1}\ln)$ after size/$n$'),
    'weak_additive': poly(
        sp.Rational(1, 2),
        'doc: theory.tex \\S1 (4.4814 ln(0.5463 sqrt(n)/eps) layers, odd depth); '
        'amplitude ~ sqrt(n), p=1/2. CONDITIONAL on the Gaussian closure '
        'E|f| ~ sqrt(2/pi)|f|_2 (measured error 1.4-3.4%, ~-2.5/n layers) and on '
        'the b* argmax (exact all-label max to n=36)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Rational(5, 6), 'n',
        'doc: theory.tex \\S1 / reference/asymptotics.json as_slope_layers_per_site '
        '= 5/3 layers per site (ballistic front at fixed eps) -> 5/6 gates/site. '
        'Leading term derived (first passage of a q^2/(q^2+1)-biased walk), O(1) '
        'measured +1.3..2.4 layers; conditional on the argmax (exact to n=34). '
        'The exponential-amplitude value 4.4814 ln(2^n/eps) = 1.55 n gates/site is '
        'the ln(1/eps) >> n limit; strong_additive is at fixed eps for every 1D family.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4,
        'doc: theory.tex \\S1 (4.4814 ln(0.06107 4^n/(n^1.5 eps)) layers; '
        'rs_slope_layers_per_site = 6.2126 = 2 ln q/ln((q^2+1)/2q)); amplitude '
        '~ 4^n, ln4/r = 3.106 n gates/site. Conditional on the argmax 1^(n-1)0 '
        '(exact all-label max to n=34); walk vs exact max 5e-9 relative'),
}

# === brickwork/periodic_boundary ==================================================
# theory.tex \S1, fully filled as of 2026-10-20 (two-wall derivation; commits
# 0b349c9 theory.tex, fb93592 wall_pair.py + reference/asymptotics.json).
# C_layers = 2.2407 = 1/(2 ln(5/4)) layers per e-fold = 1.1204 gates/site;
# gates/site = layers/2 exactly (g = n gates per 2-layer period, no (n-1)/n
# degradation, unlike the open cell).
#   anticoncentration = relative_weak  2.2407 ln(0.07031 n^2/eps)      DERIVED
#                      (0.07031 = 9/128; the old 0.05699 lacked the pi^2/8
#                      odd-j band factor); relative_weak CONDITIONAL on the
#                      label-0 argmax (measured n=20..40)
#   weak additive     2.2407 ln(0.2268 n/eps)  CONDITIONAL on the chi^2_1 closure
#   strong relative   2.2407 ln(0.08145 4^n/(n^2 eps))  CONDITIONAL on the argmax 1^(n-1)0
#   strong additive   (5/6) n + 0.8607 z sqrt(n) layers at fixed eps (ballistic
#                      front; leading term derived, O(1) measured and positive)
DATA['brickwork/periodic_boundary'] = {
    'anticoncentration': poly(
        2, 'doc: theory.tex \\S1 (2.2407 ln(0.07031 n^2/eps) layers; constant 9/128, '
           'was 0.05699 before 2026-10-20 -- the ln n coefficient is unchanged); '
           'g=n/period gives an EXACT layers/2 conversion, unlike the open cell'),
    'weak_additive': poly(
        1, 'doc: theory.tex \\S1 (2.2407 ln(0.2268 n/eps) layers); amplitude ~ n, p=1. '
           'CONDITIONAL on the chi^2_1 (Gaussian) closure (box minus exact -0.21..-0.08 '
           'layers, n=18..40) and the label-0 argmax'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        sp.Rational(5, 12), 'n',
        'doc: theory.tex \\S1 / reference/asymptotics.json as_slope_layers_per_site = 5/6 '
        'layers per site (ballistic front at fixed eps) -> 5/12 gates/site. Leading term '
        'derived (first passage); O(1) measured, box over-reports exact by +1.7..3.9 '
        'layers (n=18..34); conditional on the argmax class. The exponential-amplitude '
        'value 2.2407 ln(2^n/eps) = 0.78 n gates/site is the ln(1/eps) >> n limit.'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4, 'doc: theory.tex \\S1 (2.2407 ln(0.08145 4^n/(n^2 eps)) layers; '
           'rs_slope_layers_per_site = 3.106); amplitude ~ 4^n, ln4/r = 1.553 n gates/site. '
           'Conditional on the argmax 1^(n-1)0 (exact all-label max to n=40; walk vs exact '
           '1e-6 to n=30)'),
}

# === graphs/tree ================================================================
# graphs/tree/theory.tex \S1 (l.46-65), q=2, binary tree d=2, layer = one gate
# (LAYER_RULE edge_averaged), so gates/site = T/n and r = mu(2) = 0.33777.
# The four WEAK rows are governed by the cherry-band rate nu2 = 0.40614, NOT by
# r = mu: 1/nu2 = 2.462 vs 1/mu = 2.961. So they are `given` with no p/r check
# (a check would fail by design: the "same dominant eigenvalue" identity of the
# docstring does not hold on the tree for weak rows).
#   anticoncentration = relative_weak: 2.46 (n-1) [ln(n/eps) - 0.54]
#   additive_weak = measurable_weak:   2.46 (n-1) [ln(sqrt(n)/eps) - 0.49]
#   strong_relative:  (n-1)/nu2 * 2 n ln q at fixed eps (leaf-localised modes);
#                     (n-1)/mu [ln(1/eps) + n ln q + ln2 + B_n] once ln(1/eps) > 2.73 n
#   strong_additive:  T/(n-1) = c(y) log2 n, eps = n^(-y/ln2)   (R3)
DATA['graphs/tree'] = {
    'anticoncentration': given(
        1 / 0.4061384068, 'ln n',
        'doc: tree/theory.tex l.54, l.229-235: T/(n-1) = (1/nu2)[ln(n/eps) + '
        'ln(omega_inf/4)], 1/nu2 = 2.462. Constants a priori (solvers, not fits); '
        'form conditional on band additivity and on omega_inf/canopy extrapolation. '
        'Within 3.5% of exact data for eps<=1e-3'),
    'weak_additive': given(
        0.5 / 0.4061384068, 'ln n',
        'doc: tree/theory.tex l.57, l.266-269: T/(n-1) = (1/nu2)[ln(sqrt(n)/eps) + ...], '
        '1/(2 nu2) = 1.231. Same status as anticoncentration. The ln sqrt(n) growth is '
        'extrapolated beyond all data (crossover n*~126 at eps=1e-3)'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': same_as('anticoncentration'),
    'strong_additive': given(
        7.392 / float(sp.log(2)), 'ln n',
        'doc: tree/theory.tex l.328-331 (R3, headline), tree/cwD_tight.md:20: deepest-leaf '
        'c_leaf(0) = 7.392 in T/(n-1) = c log2 n, so c/ln2 ln n = 10.66 ln n gates/site '
        '(root probe c(0+) = 5.577 -> 8.05 ln n). Fixed eps = y->0 limit. DERIVED given the '
        'window chain; log correction and heuristic unreached-subtree argument open'),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': given(
        float(sp.log(4)) / 0.4061384068, 'n',
        'doc: tree/theory.tex sec:relstrong, eq:treerelstrongfixed: amplitude 4^n at the '
        'leaf-localised rate nu2, so ln(4)/nu2 = 3.413 n gates/site at fixed eps. Lower bound '
        '3.412 n from families/graphs/tree/subtree_rate.py, upper bound ln(4)/mu = 4.104 n'),
}

# === graphs/hypercube ============================================================
# families/graphs/hypercube/reference/table_entry_draft.json (audited), q=2,
# layer = one gate (edge_averaged), so gates/site = T/n.
# r = 6/5 is [D] on Q_m (thm:glsharp).  Amplitude powers are [D] (hcperron: c_1(0)/n -> 3/4,
# A_L1/sqrt(n) -> sqrt(3/2pi), K_n's constants).  The weak cells and anticoncentration
# assume the rank-1 reading at b = 0 ((RL_0)) and, for the weak cells, the label-0 argmax
# ((ARG)); each remark gives the exact support.  strong_relative is [D] (cor:glstrongrel).
# strong_additive (and strong_measurable = strong_additive) is `given` 1.282 ln n since
# 2026-11-01, starred: [formal] K_SA = (1 + p_b + q)/r = 1.5382/1.2, p_b = nu_2 - 3/2 =
# 0.5307 and q = 0.0076 recomputed from results/tunnelling.json (mf.first_moment.p_b,
# mf.limit_richardson.q); it was `partial` 2026-10-23..31 after the K_n-tunnelling 1.25 ln n
# failed at n = 32 (exact 445.26 vs 424.5 predicted, F-hc-37).  Each remark carries the
# finite-size correction.
_HC_P_SA = 1 + 0.5306868964207032 + 0.00755848337639518      # = 1.538245, tunnelling.json
DATA['graphs/hypercube'] = {
    'anticoncentration': poly(
        1,
        'doc: families/graphs/hypercube/theory_working_notes.tex sec:hcperron '
        '(c_1(0)/n -> 3/4 [D], prop:hcperron; rank-1 reading at b = 0 assumed, (RL_0) of '
        'theory/gap_lower_bound.tex sec:glamp, cor:glconditional(a)); exact c_1(0) at '
        'n = 4..32 from the Aut-lumped top eigenvector; JSON results/amplitude_theory.json '
        'reach.same_b0, results/amplitude_perron.json',
        remark='(5/6) ln n.' + _HC_R + _HC_AMP_AC + _HC_RL0 +
               ' Amplitude read pointwise at the extremal label from the Perron vector, '
               'not from an L2 overlap (PATTERN 18). ' + _HC_FS_LN % '+0.99 / +1.19'),
    'weak_additive': poly(
        sp.Rational(1, 2),
        'doc: families/graphs/hypercube/theory_working_notes.tex sec:hcperron '
        '(A_L1/sqrt(n) -> sqrt(3/(2 pi)) = 0.691 [D], prop:hcperron; (RL_0) at b = 0 and '
        '(ARG) assumed, cor:glconditional(c)); exact A_L1 = |f_1(0)| E_pi|f_1| at '
        'n = 4..32; K_n analogue sqrt(2(1-q^-2)n/pi) = 0.691 sqrt n',
        remark='(5/12) ln n; weak_measurable is the same quantity (prop:meas, k = 2).' +
               _HC_R + _HC_AMP_WA + _HC_RL0 + _HC_ARG +
               ' This row needs the L1 argmax at b = 0, which the L2 statement (ARG) '
               'implies. ' + _HC_FS_LN % '+0.67 / +0.90'),
    'weak_measurable': same_as('weak_additive'),
    'weak_relative': poly(
        1,
        'doc: families/graphs/hypercube/theory_working_notes.tex sec:hcperron (rel = diag '
        'at b = 0 at n = 8, 16, 32; amplitude as anticoncentration; (RL_0) and (ARG) '
        'assumed, cor:glconditional(c))',
        remark='(5/6) ln n. rel = diag at b = 0 at n = 8, 16, 32 (argmax_a |f_1(a)| = 0, '
               'rank 1, even class), not at n = 4 (checkerboard).' +
               _HC_R + _HC_AMP_AC + _HC_RL0 + _HC_ARG + ' ' + _HC_FS_LN % '+0.99 / +1.19'),
    'strong_additive': given(
        1.282, 'ln n',
        'doc: families/graphs/hypercube/theory_working_notes.tex sec:hctunnel '
        '(K_SA = (1 + p_b + q)/r = 1.5382/1.2 [formal]; p_b = nu_2 - 3/2 = 0.5307, q = 0.0076; '
        'K_n transport excluded [D], thm:hcsandwich(iii); walker form on Q_m [F]); '
        'theory/gap_lower_bound.tex sec:glsweep; JSON results/tunnelling.json (mf, slope, '
        'curve, sweep); exact dense results/exact_dense/hypercube_probe_mixed_n32.json '
        '(slurm 11742957)',
        remark='[formal], from a mean-field estimate of nu_2 (unproved steps: mean-field '
               'closure, the tilt, the front for beta > 0), not yet tested at reachable n. '
               'Large-n form '
               '(n -> infinity at fixed eps, T << 1/delta): T/n = (1/R)[ln g_0(n) + '
               'ln(1/g_eps)], g_0 = b/(sqrt(2/pi) (-ln lambda_1)) ~ n^(1 + p_b) with b(n) ~ '
               'n^(p_b) the shell-0 slope, so the coefficient of ln n is (1 + p_b + q)/r '
               'with r = 6/5 (q = the ladder\'s power). '
               'Finite-size: R_m = 6/5 - (12/25)/m adds p ln2/3 = +0.36 gates per site '
               '[formal] at p = 1.5382; the constant ln g_0 - 1.5307 ln n is 1.63-1.69, '
               '1.60-1.66, 1.57-1.64, 1.52-1.58 at m = 12, 16, 20, 24 (K_n: 0.26) '
               '[approximate, Z band, drifting, not converged]; the n = 32 local '
               'exponent 2.05 of delta 2^n and b/sqrt(n) = 0.005, 0.746, 2.146 (n = 8, '
               '16, 32) are finite-size, not powers. Exact (n = 32, dense): T_L1(1e-3) '
               '= 445.26, T_L1(1e-6) = 668.93; K_n transport (1.25 ln n shape) predicted '
               '424.5 / 646.6 and failed (+20.8 / +22.3 gates, threshold 15, F-hc-37). '
               'The Q_m walker form (K_n function, shell-0 slope b as the single measured '
               'input) reproduces the exact shell-0 curve to 0.6% in T at n = 16, 32 '
               '(T_0 low by 10% at n = 32) [F]. Conditional pre-registered predictions '
               '(shell 0, Z band, expected form error 0.6%): n = 64: T(1e-3) = 956-959, '
               'T(1e-6) = 1392-1395 [conditional]; n = 128: 2027-2034, 2886-2893.',
        check=('poly', _HC_P_SA)),
    'strong_measurable': same_as('strong_additive'),
    'strong_relative': expo(
        4,
        'doc: families/graphs/hypercube/theory_working_notes.tex sec:hcperron / '
        'prop:hcsim [D]; theory/gap_lower_bound.tex cor:glstrongrel [D, q = 2; A1\'\', A4, '
        'A6]: T ln(1/lambda_1) = ln(A/eps) = n ln4 - ln(3n) + ln theta(n) + ln(1/eps) at '
        'polynomial depth; amplitude A = theta(n) (4^n-1)/(3n) with theta -> 1 as the window sum of '
        'prop:glmirror [D]; finite-size theta = 0.790, 0.796, 0.888 (n = 8, 16, 32), '
        'theta(32) conditional on the odd top (F-hc-13); n = 32 prediction '
        'T_rel(1e-3) = 1384.8 CONFIRMED by exact dense '
        'results/exact_dense/hypercube_probe_mixed_n32.json: 1384.82 (1e-6 not '
        'reached; JSON results/amplitude_theory.json landing_n32)',
        remark='[D] (cor:glstrongrel): (ln4/r) n = 1.155 n with r = 6/5 [D] and base 4 [D] '
               '(theta enters only the O(1)); needs neither (RL_0) nor (ARG), nor the odd '
               'top. ' + _HC_FS_N),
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
    and in table_data.json, not on the page.  Exception: a (family,
    'spectral_gap') entry in UNSURE (r not established for that family) puts
    a superscript * on the number; the reason goes to table_data.json under
    'spectral_gap_unsure'."""
    star = r'\textsuperscript{*}' if (family, 'spectral_gap') in UNSURE else ''
    return r'$%s$' % fmt(R[family]) + star


def render_amp_cell(family, measure):
    row = resolve(family, measure)
    if row['kind'] == 'open':
        # genuinely untouched: no measurement, no argmax
        return r'\cellcolor{gray!12}{--}'
    if row['kind'] == 'partial':
        # measured (a gated argmax, a measured amplitude) but not closed
        # into a boxed T(n,q,eps) -- visually distinct from `open` so it
        # doesn't read as identically blank (coordinator's instruction)
        return r'\cellcolor{gray!25}{$\sim$}'
    c = leading_coeff(family, row)
    form = row_form(row)
    if form not in KNOWN_FORMS:
        print('NOTE: unrecognised form %r on %s/%s -- bolding it and '
              'flagging per the coordinator\'s instruction' % (form, family, measure))
    body = r'%s\,%s' % (fmt(c), form.replace('ln n', r'\ln n'))
    star = r'\textsuperscript{*}' if (family, measure) in UNSURE else ''
    return ((r'\textbf{$%s$}' % body) if form != 'ln n' else (r'$%s$' % body)) + star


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
    print('graphs/path strong_additive: %.4f n  (expect 1.667 n, fixed-eps front)' % c_path)
    if abs(c_path - 5 / 3) > 0.002:
        print('  ** MISMATCH **'); ok = False
    c_lim = float(_PATH_SR['leading_depth']['additive_strong, ln(1/eps) >> n'].split()[0])
    c_lim_r = float(sp.log(2)) / R['graphs/path']
    print('graphs/path strong_additive, ln(1/eps) >> n limit: JSON %.4f n, ln2/r = %.4f n  '
          '(expect 3.466 n, Daniel\'s anchor)' % (c_lim, c_lim_r))
    if abs(c_lim - 3.466) > 0.002 or abs(c_lim_r - 3.466) > 0.002:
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
        if (f, 'spectral_gap') in UNSURE:
            out[f]['spectral_gap_unsure'] = UNSURE[(f, 'spectral_gap')]
        for m in MEASURES:
            if m == 'spectral_gap':
                continue
            row = resolve(f, m)
            entry = {'kind': row['kind'], 'provenance': DATA[f][m].get('provenance', '')}
            if (f, m) in UNSURE:
                entry['unsure'] = UNSURE[(f, m)]
            if row['kind'] in ('poly', 'expo', 'given'):
                entry['gates_per_site_leading_coeff'] = leading_coeff(f, row)
                entry['form'] = row_form(row)
                remark = row.get('remark', '')
                if remark:
                    entry['remark'] = remark
            elif row['kind'] in ('open', 'partial'):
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
    n_partial = sum(1 for f in FAMILY_ORDER for m in MEASURES if m != 'spectral_gap'
                     and resolve(f, m)['kind'] == 'partial')
    n_total = len(FAMILY_ORDER) * (len(MEASURES) - 1)
    print()
    print('wrote %s' % os.path.join(HERE, 'table.tex'))
    print('wrote %s' % os.path.join(HERE, 'table_data.json'))
    print('%d/%d non-gap cells open (untouched), %d/%d partial (measured, '
          'not closed)' % (n_open, n_total, n_partial, n_total))
    if not ok:
        raise SystemExit('ANCHOR/CROSS CHECK FAILED -- see above; report, do not '
                          'silently reconcile')


if __name__ == '__main__':
    main()
