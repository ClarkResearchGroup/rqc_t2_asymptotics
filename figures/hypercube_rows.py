"""graphs/hypercube, q = 2, edge_averaged (1 layer = 1 gate): the gap and the five table rows,
exact data against (a) the finite-n spectral prediction and (b) the table's leading form.
Counterpart of figures/graphs_weak_Tvn.py and figures/graphs_strong_Tvn_form.py.
Unit T/n = gates per site; x = n on a log axis (hypercube: n = 4, 8, 16, 32 only, n = 2^m);
eps = 1e-2 (blue) and 1e-3 (red).  Under each row panel: signed residuals in layers.
Stored data only; the model and form values at eps = 1e-2 are closed-form evaluations of stored
amplitudes / eigenvalues (gated against the stored values at eps = 1e-3, 1e-6); nothing is fitted
and nothing is re-run.

PANELS (one per table row, plus the gap and its ladder)
  1  gap     n(1 - lambda_1) at n = 4..32, even / odd class tops, vs the proved bound 6/5 [D]
             (and the proved limit n(1 - lambda_1) -> 6/5 [D], thm:glsharp) and the degree-2 trial bound (theory thm:gbw2, exact
             closed form in n, drawn for m = 2..10, n = 4..1024; stored values families/graphs/
             hypercube/results/gap_theory.json w2.classes.{even,odd}.values at n = 4..20, 64..400
             gate the evaluation).  Class tops n <= 16: results/spectrum.json summary.blocks
             (exact dense / Fourier blocks).  n = 32: Aut-invariant tops, results/lumped_aut_n32.json
             spec.{even,odd}.n_times_gap (cross-checked against lumped_stab_n32_same_odd.json and
             lumped_stab_n32_mixed.json): the CLASS top only CONDITIONALLY, halo.
             n = 4 odd: the class top is 1.2 (spectrum.json), NOT the Aut-invariant 2.0 that
             reference/table_entry_draft.json measured_n_times_gap lists.
  1b ladder  n(1 - lambda_k) of the top of each Walsh-momentum shell k, x = k/m, m = 3, 4, 5,
             vs the per-shell [D] bound 6/5 + 4k/(5m), 2^-n terms dropped (a straight line in k/m, the same for all m):
             results/ladder_theory.json bounds.rows exact_top (n <= 16: Fourier-block tops; n = 32:
             Stab-lumped mixed levels IDENTIFIED with shells by the degree-2 bounds, not independent,
             halo; k = m is exactly 2 [D]).  The line is the t -> 0 limit of the parity-exact
             degree-1 bound deg1_closed (they differ by < 0.03 at n = 8, < 2e-3 at n = 16).
  2  anticoncentration   diag at b = 0 (the (0,0) kernel entry: b = 0 IS the notion, all n)
  3  weak relative       rel at the all-label argmax (= diag at b = 0 where b = 0 is the argmax)
  4  weak additive       L1 (= 2 TVD) at the all-label argmax  (= measurable_weak)
  5  strong additive     L1 at the single-zero mixed label, all-label argmax  (= measurable_strong)
  6  strong relative     rel = diag at the single-zero mixed label, all-label argmax

TABLE STATUS OF THE ROWS (hypercube notes sec:hcperron, sec:hctunnel; theory/gap_lower_bound.tex)
  2, 3, 4  amplitude powers [D] (c_1(0)/n -> 3/4, A_L1/sqrt(n) -> 0.691) and depth LOWER sides [D]; the table star
           is the UPPER side: (RL_0) for anticoncentration, (RL_0) + (ARG) for the weak rows (about b = 0 and the
           argmax, not rank 1 at every label: prop:glrlfalse).  The dotted forms below are the leading forms with
           the K_n-analogue amplitude, not new claims.
  6        strong relative: closed two-sided [D] (cor:glstrongrel), no star.  The drawn form is its leading term
           (coefficient (5/6) ln4 of n) at finite n; n = 32 theta = 0.888 is a finite-size number conditional on the
           odd top, the limit theta -> 1 is [D].
  5        strong additive: table entry 1.282 ln n, starred, [formal] ((1 + p_b + q)/r, p_b = 0.5307, q = 0.0076,
           from nu_2 = 2.0307 whose upper side is unproved); proved lower bound 0.979 ln n [D]; "K_n with a 1/m drift"
           is false [D].  The dotted line is the [formal] walker form (K_n's function, the measured shell-0 slope b
           as its single input; results/tunnelling.json slope.walker_checks), eps = 1e-3, n = 16, 32 only.  The
           shell-0 n = 64 prediction (T(1e-3) = 956-959, [conditional]) is OFF this axis (n <= 40), so it is not drawn.

EXACT DATA (rows 2-6; all exact dense 2^n float64, no truncation, no fit)
  b = 0 same-sector rows: results/exact_dense/hypercube_zero_same_n{4,8,16,32}.json
      T_reach_{diag,rel,L1}['0.01' | '0.001'] (n = 32: campus cluster slurm 11724215; cross-checked
      against the Aut-lumped curve in lumped_aut_n32.json).
  single-zero mixed rows: results/exact_dense/hypercube_probe_mixed_n{4,8,16,32}.json (n = 32:
      slurm 11742957; cross-checked against the Stab-lumped curve in lumped_stab_n32_mixed.json).
  Argmax certification: results/argmax_orbits.json argmax.n{4,8,16}_{same,mixed}.summary
      'all|{L1,rel,diag}|eps': every label of the sector by Aut(Q_m) orbit representative
      (n = 4: 6 / 5 orbits, 8: 22 / 21, 16: 402 / 401), argmax orbit and T_argmax stored.
      same sector: b = 0 is the argmax of rel, L1 and diag at n = 8, 16 (both eps); at n = 4 the
      argmax of every readout is the checkerboard (zeros = one bipartition class), so the plotted
      relative / additive points at n = 4 are the certified all-label max, not b = 0.
      mixed sector: the argmax of L1 and rel is the single-zero label at n = 4, 8, 16 (both eps),
      and the mixed sector beats the same sector for both readouts (strong = max over sectors).
      Dense T at that row equals T_argmax to < 1e-9 (gate printed).
  n = 32: ONE row (b = 0 for rows 3, 4; single-zero for rows 5, 6); the argmax over labels is not
      certified at n = 32 (no all-label scan): halo.  Row 2 has no halo (b = 0 is the notion).

MODELS (a): finite-n spectral prediction, T = first T with sum_j c_j lambda_j^T <= eps (diag) or
  A lambda_1^T = eps (rank 1), exact lambda_j and amplitudes read at the label (PATTERN 18):
  rows 2, 3, 4  rank 1: T = ln(A/eps)/ln(1/lambda_1), A = c_1(0) (diag; rel: A_rel = c_1 for
      n >= 8) or A_L1 = |f_1(0)| E_pi|f_1| (L1); lambda_1, A from results/amplitude_theory.json
      same.{n}.even (Aut-lumped top, exact; n = 32: the Aut-invariant top is label-complete at
      b = 0, so the prediction does not rest on the conditional class top).  Gated against reach.same_b0 T_rank1_exact_A.
      No model at n = 4 for rows 3, 4: the argmax there is the checkerboard, the model is for b = 0.
  row 6 the even/odd top pair as ONE cluster with BOTH eigenvalues: diag(T) = c_a lam_a^T + c_b
      lam_b^T, n = 4, 8, 16 from amplitude_theory.json mixed.{n}.pair (c_diag, lam), n = 32 from the
      exact Stab(v)-lumped top pair in lumped_stab_n32_mixed.json spec (top, top_pair_amplitudes.
      c_diag; label-complete).  Gated against reach..strong_relative T_rank2_members (n <= 16) and
      T_pred (n = 32, the conditional odd-top route; they differ by 0.0016 layer).
  row 5 stored rank-2 members' L1 curve, eps = 1e-3 only (mixed.{n}.rank_r.2.L1; its eigenvector
      overlaps are not stored, so no 1e-2 value), n = 4, 8, 16.  No spectral model at n = 32.
      K_n TRANSPORT (diamonds): the exact K_n mixed L1 curve at the same n, rescaled by
      (lambda_1^Q/lambda_1^K)^T, n = 4, 8, 16, 32 (amplitude_theory.json kn.{n}.mixed_single_zero.
      curve_L1); CONDITIONAL (K_n tunnelling shape assumed to carry over).  This is the test that
      FAILED at n = 32: 424.5 against exact 445.3 at 1e-3 (pre-set threshold 15 gates, 20.8 seen;
      landing_n32).  eps = 1e-3 / 1e-6 stored, 1e-2 evaluated from the stored K_n curve.
      [formal] WALKER FORM (row 5, dotted line, crosses): T = ln(g_0/g_eps)/r_layer, g_0 = b/(sqrt(2/pi) r_layer),
      the K_n walker function W transported to Q_m with the measured shell-0 slope b at the same eps as its single
      input (tunnelling.json slope.walker_checks, built from curve.{16,32}.crossing); eps = 1e-3, n = 16, 32.
      It tests W only (a weak test: T depends on T_0 logarithmically; T_0 is low by 10% at n = 32) and does
      not remove a parameter [F].  Gated against the stored shell-0 depths (which equal the dense single-zero
      L1 depths to <= 0.06 layer) and the K_SA = (1 + p_b + q)/r = 1.282 arithmetic.

FORM (b): dotted line, T = n ln(A_form(n)/eps) / (r) with r = 6/5 [D as n -> infinity] (lambda_1 -> exp(-(6/5)/n)),
  A_form the K_n-analogue closed-form amplitude exactly as reference/table_entry_draft.json
  finite_n_accuracy T_table_r65 evaluates it (gated to 1e-9 at n = 4..32, eps = 1e-3, 1e-6):
      anticoncentration, weak relative   A = (3/4) n                       [K_n: c_1(0)/n -> 1 - q^-2]
      weak additive                      A = sqrt(2(1-q^-2) n/pi) = 0.69099 sqrt(n)
      strong relative                    A = (4^n - 1)/(3n) (1 - 2/(3n))   [K_n closed form; the
          prop:hcsim amplitude is (4^n-1)/(3n) theta(n), theta = 0.790, 0.796, 0.888 measured,
          no closed form; the draft's own n = 32 T_table_r65 = 1242.29 uses the measured
          cluster amplitude, this line gives 1244.90 there]
      strong additive                    NOT this form.  Its own [formal] line (walker form, see MODELS
          below) replaces the former 'PARTIAL, no form' text; the K_n-transport 1.25 ln n failed at n = 32.
  Leading coefficients per site (table draft preview, T/n = coeff * ln n unless noted): anticoncentration
  and weak relative 5/6 = 0.8333, weak additive and measurable 5/12 = 0.4167, strong relative
  T/n = 1.1552 n (= (5/6) ln 4 n) [D, two-sided], strong additive 1.282 ln n [formal].  Rows 2, 3 are lower
  bounds on the coefficient (prop:hcposlb); the amplitude powers are now [D], so the open side of rows 2-4 is the
  upper depth bound (RL_0, ARG).

MARKERS
  filled circle      exact dense: the notion itself (row 2) or the certified all-label argmax (rows 3-6)
  circle + halo      exact dense at one row (n = 32), argmax not certified; gap panel: Aut-invariant
                     top, class top conditional; ladder: n = 32 levels identified by bounds
  +                  model (a), spectral, stored eigenvalues x amplitudes
  hollow diamond     K_n-transport prediction (row 5 only), conditional, failed at n = 32
  dotted line        form (b)
  strips             signed, layers: data - form (small dots, dotted), data - model (+); the
                     strip scale is set by data - form; max |data - model| is printed in the strip.

OUTPUT (the full per-n table and every gate are printed to stdout)
    data - model, max |.| in layers: anticoncentration 0.52, weak relative 0.52, weak additive 0.37,
        strong additive 0.05 (eps = 1e-3, n <= 16 only), strong relative 0.27 (n = 4..32)
    strong additive data - [formal] walker form (eps = 1e-3): +0.21 (n = 16), -1.79 (n = 32) layers
    data - form at n = 32 (eps 1e-2 / 1e-3): anticoncentration, weak relative +31.6 / +38.2;
        weak additive +21.5 / +28.7; strong relative +132.9 / +139.9 (the form uses r = 6/5 where the
        exact lambda_1 gives n(1-lambda_1) = 1.059 at n = 32, and it grows with n)
    strong additive n = 32: data - K_n transport = +19.5 / +20.8 layers (eps 1e-2 / 1e-3)
    gap n(1-lambda_1) even / odd: 0.869 / 1.200 (n=4), 0.789 / 1.104 (8), 0.984 / 1.004 (16),
        1.0586 / 1.0586 (32, Aut-invariant); degree-2 trial bound even 0.989, 0.982, 1.143, 1.174 -> 1.199 (m=10)

    python figures/hypercube_rows.py        ->  figures/hypercube_rows.png  (+ stdout table)
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import figstyle as FS

HC = f'{ROOT}/families/graphs/hypercube'
RES = f'{HC}/results'
EPS = (1e-2, 1e-3)
EKEY = {1e-2: '0.01', 1e-3: '0.001'}
NS = (4, 8, 16, 32)
R_GUARD = 1.2
KN_ANTI = 0.75
KN_L1 = float(np.sqrt(2 * (1 - 2.0 ** -2) / np.pi))
GATES = []                 # (label, worst, tol) printed at the end


def jload(path):
    with open(path) as f:
        return json.load(f)


def gate(label, worst, tol):
    GATES.append((label, float(worst), tol))
    assert worst <= tol, (label, worst, tol)


def d2r(T, E, target):
    """First T with E <= target, log-interpolated (shared.solvers.depth_to_reach convention)."""
    T = np.asarray(T, float)
    E = np.asarray(E, float)
    i = np.flatnonzero(E <= target)
    if i.size == 0:
        return None
    i = int(i[0])
    if i == 0:
        return float(T[0])
    l0, l1 = np.log(E[i - 1]), np.log(E[i])
    return float(T[i - 1] + (np.log(target) - l0) / (l1 - l0) * (T[i] - T[i - 1]))


def tr1(A, lam, eps):
    return float(np.log(A / eps) / np.log(1.0 / lam))


# ---------------------------------------------------------------- load
AMP = jload(f'{RES}/amplitude_theory.json')
AMX = jload(f'{RES}/argmax_orbits.json')['argmax']
SPEC = jload(f'{RES}/spectrum.json')['summary']['blocks']
GAPJ = jload(f'{RES}/gap_theory.json')
LAD = jload(f'{RES}/ladder_theory.json')
LAUT = jload(f'{RES}/lumped_aut_n32.json')
LST_M = jload(f'{RES}/lumped_stab_n32_mixed.json')
LST_O = jload(f'{RES}/lumped_stab_n32_same_odd.json')
TUN = jload(f'{RES}/tunnelling.json')

DZ, DP = {}, {}
for n in NS:
    for tag, store, sector, row in (('zero_same', DZ, 'same', 'zero'), ('probe_mixed', DP, 'mixed', 'probe')):
        d = jload(f'{RES}/exact_dense/hypercube_{tag}_n{n}.json')
        assert (d['family'], d['n'], d['sector'], d['row'], d['q'], d['dtype'], d['exact']) == \
            ('hypercube', n, sector, row, 2, 'float64', True), (tag, n)
        store[n] = d

# ---- cross-checks of the n = 32 dense rows against the lumped exact curves
for ro in ('diag', 'rel', 'L1'):
    for e in EPS:
        a = DZ[32][f'T_reach_{ro}'][EKEY[e]]
        b = LAUT['curve']['even_b0']['T_reach'][ro][EKEY[e]]
        gate(f'n=32 b=0 dense vs lumped_aut curve {ro} {e:g}', abs(a - b) / a, 2e-8)
        a = DP[32][f'T_reach_{ro}'][EKEY[e]]
        b = LST_M['curve']['T_reach'][ro][EKEY[e]]
        gate(f'n=32 single-zero dense vs lumped_stab curve {ro} {e:g}', abs(a - b) / a, 2e-8)
for n in NS:    # rel = diag at the b = 0 row (n = 4: b=0 rel is not diag)
    for e in EPS:
        if n >= 8:
            gate(f'b=0 rel==diag n={n} {e:g}', abs(DZ[n]['T_reach_rel'][EKEY[e]] -
                                                   DZ[n]['T_reach_diag'][EKEY[e]]), 1e-9)
        gate(f'single-zero rel==diag n={n} {e:g}', abs(DP[n]['T_reach_rel'][EKEY[e]] -
                                                        DP[n]['T_reach_diag'][EKEY[e]]), 1e-9)


def amx(sector, n, ro, e):
    s = AMX[f'n{n}_{sector}']['summary'][f'all|{ro}|{EKEY[e]}']
    return s['T_argmax'], s['argmax_orbits']


# ---- certification facts, asserted
CERT_NOTE = []
for n in (4, 8, 16):
    for sector, tot in (('same', 2 ** n), ('mixed', 2 ** n - 1)):
        assert AMX[f'n{n}_{sector}']['n_labels_covered'] == tot
    for e in EPS:
        for ro in ('L1', 'rel', 'diag'):
            _, orb = amx('same', n, ro, e)
            is_b0 = any(o['b'] == 0 for o in orb)
            assert is_b0 == (n >= 8), ('same argmax b=0', n, ro, e, [o['short'] for o in orb])
            if n == 4:
                assert all('checkerboard' in o['short'] for o in orb)
        for ro in ('L1', 'rel'):
            _, orb = amx('mixed', n, ro, e)
            assert len(orb) == 1 and orb[0]['n_zero'] == 1, ('mixed argmax single zero', n, ro, e)
            assert amx('mixed', n, ro, e)[0] > amx('same', n, ro, e)[0]
# dense row == argmax value at that row
for n in (4, 8, 16):
    for e in EPS:
        for ro in ('L1', 'rel'):
            if n >= 8:
                gate(f'dense b=0 {ro} vs argmax_orbits n={n} {e:g}',
                     abs(DZ[n][f'T_reach_{ro}'][EKEY[e]] - amx('same', n, ro, e)[0]), 1e-7)
            gate(f'dense single-zero {ro} vs argmax_orbits n={n} {e:g}',
                 abs(DP[n][f'T_reach_{ro}'][EKEY[e]] - amx('mixed', n, ro, e)[0]), 1e-7)

# ---------------------------------------------------------------- panels
# pts[panel][n][eps] = (T, status);  status: 'notion' | 'cert' | 'row'
PAN = ('ac', 'wr', 'wa', 'sa', 'sr')
pts = {p: {} for p in PAN}


def put(p, n, e, T, status):
    pts[p].setdefault(n, {})[e] = (float(T), status)


for n in NS:
    for e in EPS:
        put('ac', n, e, DZ[n]['T_reach_diag'][EKEY[e]], 'notion')
        if n <= 16:
            put('wr', n, e, amx('same', n, 'rel', e)[0], 'cert')
            put('wa', n, e, amx('same', n, 'L1', e)[0], 'cert')
            put('sa', n, e, amx('mixed', n, 'L1', e)[0], 'cert')
            put('sr', n, e, amx('mixed', n, 'rel', e)[0], 'cert')
        else:
            put('wr', n, e, DZ[n]['T_reach_rel'][EKEY[e]], 'row')
            put('wa', n, e, DZ[n]['T_reach_L1'][EKEY[e]], 'row')
            put('sa', n, e, DP[n]['T_reach_L1'][EKEY[e]], 'row')
            put('sr', n, e, DP[n]['T_reach_rel'][EKEY[e]], 'row')

# ---- models (a):  mod[panel][n][eps] = (T, route)
mod = {p: {} for p in PAN}
knt = {}                                   # K_n transport, row 5: knt[n][eps] = T
SR = AMP['reach']['same_b0']
for n in NS:
    S = AMP['same'][str(n)]['even']
    lam, b0 = S['lam'][0], S['b0']
    if n >= 8:
        gate(f'A_rel == c1 n={n}', abs(b0['A_rel'] / b0['c1'] - 1), 1e-9)
    spec = {'ac': b0['c1'], 'wr': b0['A_rel'] if n >= 8 else None,
            'wa': b0['A_L1'] if n >= 8 else None}
    for p, A in spec.items():
        if A is None:
            continue
        for e in EPS:
            mod[p].setdefault(n, {})[e] = (tr1(A, lam, e), 'rank-1')
    for e in (1e-3, 1e-6):                 # gates against the stored rank-1 predictions
        for p, nt in (('ac', 'anticoncentration'), ('wr', 'weak_relative'), ('wa', 'weak_additive')):
            A = {'ac': b0['c1'], 'wr': b0['A_rel'], 'wa': b0['A_L1']}[p]
            gate(f'rank-1 vs stored T_rank1_exact_A {nt} n={n} {e:g}',
                 abs(tr1(A, lam, e) - SR[str(n)][nt]['reach'][str(e)]['T_rank1_exact_A']), 1e-9)

Tg = np.arange(1, 4000.0)
for n in (4, 8, 16):
    M = AMP['mixed'][str(n)]
    c, lam = np.array(M['pair']['c_diag']), np.array(M['pair']['lam'])
    Ec = (c[None, :] * lam[None, :] ** Tg[:, None]).sum(1)
    for e in (1e-3, 1e-6):
        gate(f'rank-2 diag vs stored n={n} {e:g}',
             abs(d2r(Tg, Ec, e) - M['rank_r']['2']['diag'][str(e)]), 1e-9)
    for e in EPS:
        mod['sr'].setdefault(n, {})[e] = (d2r(Tg, Ec, e), 'pair, both lambda')
    mod['sa'].setdefault(n, {})[1e-3] = (M['rank_r']['2']['L1']['0.001'], 'rank-2 members (stored)')
sp = LST_M['spec']
tpa = sp['top_pair_amplitudes']
assert tpa['modes'] == [0, 1] and sp['top_pair_resolved']
c, lam = np.array(tpa['c_diag']), np.array(sp['top'][:2])
Ec = (c[None, :] * lam[None, :] ** Tg[:, None]).sum(1)
for e in (1e-3, 1e-6):
    gate(f'n=32 pair model vs stored T_pred (F-hc-13 route) {e:g}',
         abs(d2r(Tg, Ec, e) - AMP['reach']['mixed_single_zero']['32']['T_pred'][str(e)]), 0.01)
for e in EPS:
    mod['sr'].setdefault(32, {})[e] = (d2r(Tg, Ec, e), 'pair, both lambda (Stab-lumped)')

for n in NS:                               # K_n transport on Q_m's lambda_1
    kn = AMP['kn'][str(n)]['mixed_single_zero']
    TK, L1K = np.asarray(kn['curve_L1']['T']), np.asarray(kn['curve_L1']['L1'])
    lamQ = AMP['same']['32']['even']['lam'][0] if n == 32 else AMP['mixed'][str(n)]['lam'][0]
    L1t = L1K * (lamQ / kn['lam'][0]) ** TK
    knt[n] = {e: d2r(TK, L1t, e) for e in EPS}
    st = (AMP['reach']['mixed_single_zero']['32']['strong_additive_T_pred_Kn_curve_on_Qm_rate'] if n == 32
          else {k: AMP['reach']['mixed_single_zero'][str(n)]['strong_additive']['reach'][k]
                ['T_Kn_curve_on_Qm_rate'] for k in ('0.001', '1e-06')})
    gate(f'K_n transport vs stored n={n}', abs(knt[n][1e-3] - st['0.001']), 1e-9)

# ---- [formal] walker form (row 5): stored in tunnelling.json, eps = 1e-3, n = 16, 32 (shell-0 slope b as input)
WALK = {}
for n in (16, 32):
    w = TUN['slope']['walker_checks'][str(n)]['0.001']
    WALK[n] = w['T_walker']
    gate(f'shell-0 stored depth vs dense single-zero L1, n={n}, 1e-3',
         abs(w['T_shell0_exact'] - DP[n]['T_reach_L1']['0.001']), 0.06)
P_SA = 1 + TUN['mf']['first_moment']['p_b'] + TUN['mf']['limit_richardson']['q']      # 1 + p_b + q
K_SA = P_SA / R_GUARD
gate('K_SA = (1 + p_b + q)/r vs the table cell 1.282', abs(K_SA - 1.282), 5e-4)
gate('p_b = nu_2 - 3/2', abs(TUN['mf']['first_moment']['p_b'] - (TUN['mf']['first_moment']['nu2'] - 1.5)), 1e-12)
P64 = {r['n']: r for r in TUN['slope']['predictions']}[64]
PRED64 = (P64['T_0.001_lo'], P64['T_0.001_hi'])     # shell 0, [conditional]; n = 64 is off this axis, not drawn

# ---- forms (b)
LN4 = float(np.log(4.0))


def lnA_form(p, n):
    n = np.asarray(n, float)
    if p in ('ac', 'wr'):
        return np.log(KN_ANTI * n)
    if p == 'wa':
        return np.log(KN_L1 * np.sqrt(n))
    if p == 'sr':
        return n * LN4 + np.log1p(-4.0 ** (-n)) - np.log(3 * n) + np.log1p(-2.0 / (3 * n))
    raise KeyError(p)


def form_T(p, n, e):
    return np.asarray(n, float) * (lnA_form(p, n) - np.log(e)) / R_GUARD


for n in NS:
    for e in (1e-3, 1e-6):
        for p, nt in (('ac', 'anticoncentration'), ('wr', 'weak_relative'), ('wa', 'weak_additive')):
            gate(f'form vs stored T_table_r65 {nt} n={n} {e:g}',
                 abs(form_T(p, n, e) - SR[str(n)][nt]['reach'][str(e)]['T_table_r65']), 1e-9)
        if n <= 16:
            gate(f'form vs stored T_table_r65 strong_relative n={n} {e:g}',
                 abs(form_T('sr', n, e) - AMP['reach']['mixed_single_zero'][str(n)]['strong_relative']
                     ['reach'][str(e)]['T_table_r65']), 1e-9)
SR32_DRAFT = AMP['reach']['mixed_single_zero']['32']['T_table_r65']['0.001']

# ---- gap panel data
GAP = {}
for b in SPEC:
    if b['block'] in ('same_parity0', 'same_parity1'):
        GAP.setdefault(b['n'], {})['even' if b['block'].endswith('0') else 'odd'] = \
            (b['n_one_minus_lambda1'], 'exact class top')
for cls in ('even', 'odd'):
    GAP.setdefault(32, {})[cls] = (LAUT['spec'][cls]['n_times_gap'], 'Aut-invariant top (class top conditional)')
gate('n=32 odd Aut-lumped vs Stab(v)-lumped odd', abs(GAP[32]['odd'][0] - LST_O['spec']['n_times_gap']), 1e-9)
gate('n=32 even Aut-lumped vs Stab(v)-lumped mixed', abs(GAP[32]['even'][0] - LST_M['spec']['n_times_gap']), 1e-9)
assert abs(GAP[4]['odd'][0] - 1.2) < 1e-9 and GAP[4]['odd'][1] == 'exact class top'


def w2_nR(n, par):
    """thm:gbw2 closed form: n R_P(phi_n) = 6/5 - (2/5) N/V, t = +-2^-n (even / odd class)."""
    n = np.asarray(n, float)
    t = (1.0 if par == 0 else -1.0) * 2.0 ** (-n)
    N = (18 * (3 * n + 11) + 81 * (12 * n ** 3 - 76 * n ** 2 + 161 * n - 122) * t
         - 72 * (81 * n ** 2 - 180 * n + 140) * t * t)
    V = (3 * (9 * n ** 2 + 18 * n - 2) + 81 * (n - 1) * (4 * n ** 2 - 9 * n + 6) * t
         - 12 * (81 * n ** 2 - 96 * n + 40) * t * t)
    return 1.2 - 0.4 * N / V


for cls, par in (('even', 0), ('odd', 1)):
    vals = GAPJ['w2']['classes'][cls]['values']
    gate(f'degree-2 closed form vs gap_theory.json w2 ({cls}, {len(vals)} stored n)',
         max(abs(float(w2_nR(int(k), par)) - v['n_R']) for k, v in vals.items()), 1e-9)
for n in NS:   # the trial bound sits above the exact class top
    for cls, par in (('even', 0), ('odd', 1)):
        assert w2_nR(n, par) >= GAP[n][cls][0] - 1e-9, (n, cls)

# ---- ladder data
LADR = {}
for r in LAD['bounds']['rows']:
    LADR[(r['n'], r['k'], r['parity'])] = r


# ---------------------------------------------------------------- table (stdout)
def residuals(p):
    out = []
    for n in sorted(pts[p]):
        for e in EPS:
            T, st = pts[p][n][e]
            row = dict(p=p, n=n, e=e, T=T, st=st)
            row['model'] = mod[p].get(n, {}).get(e)
            row['form'] = float(form_T(p, n, e)) if p != 'sa' else None
            row['knt'] = knt[n][e] if p == 'sa' else None
            out.append(row)
    return out


NAME = {'ac': 'anticoncentration (diag at b=0)', 'wr': 'weak relative (rel at argmax)',
        'wa': 'weak additive (L1 at argmax)', 'sa': 'strong additive (L1, single-zero mixed)',
        'sr': 'strong relative (diag=rel, single-zero mixed)'}


def print_table():
    print('GAP  n(1-lambda_1)  (even / odd class tops; degree-2 trial bound closed form; proved bound 6/5)')
    print(f'{"n":>5s} {"m":>2s} {"even":>9s} {"odd":>9s} {"trial_even":>11s} {"trial_odd":>10s} {"6/5":>5s}   status')
    for n in NS:
        m = int(round(np.log2(n)))
        print(f'{n:>5d} {m:>2d} {GAP[n]["even"][0]:>9.5f} {GAP[n]["odd"][0]:>9.5f} '
              f'{float(w2_nR(n, 0)):>11.5f} {float(w2_nR(n, 1)):>10.5f} {1.2:>5.2f}   {GAP[n]["even"][1]}')
    print('  degree-2 trial bound, even / odd, m = 2..10 (n = 2^m):')
    print('  ' + '  '.join(f'm={m}:{float(w2_nR(2 ** m, 0)):.4f}/{float(w2_nR(2 ** m, 1)):.4f}' for m in range(2, 11)))
    print()
    print('LADDER  n(1-lambda_k) top of shell k (even / odd), bound 6/5 + 4k/(5m)  [n = 32: identified levels]')
    print(f'{"n":>4s} {"m":>2s} {"k":>2s} {"k/m":>5s} {"even":>9s} {"odd":>9s} {"6/5+4k/5m":>10s}  deg1_closed(even)')
    for n in (8, 16, 32):
        m = int(round(np.log2(n)))
        for k in range(m + 1):
            re, ro = LADR[(n, k, 0)], LADR[(n, k, 1)]
            print(f'{n:>4d} {m:>2d} {k:>2d} {k / m:>5.2f} {re["exact_top"]:>9.5f} {ro["exact_top"]:>9.5f} '
                  f'{re["mean_field"]:>10.4f}  {re["deg1_closed"]:.5f}')
    print()
    print('ROWS  T in layers (= gates); T/n gates per site.  res = data - (form | model | K_n transport).')
    print('status: notion = b=0 is the notion; cert = certified all-label argmax (n<=16); '
          'row = single row, argmax NOT certified (n=32)')
    for p in PAN:
        print(f'\n[{p}] {NAME[p]}')
        print(f'{"n":>3s} {"eps":>6s} {"T_data":>9s} {"T/n":>7s} {"status":>6s} | {"T_model":>9s} {"res":>8s} | '
              f'{"T_form":>9s} {"res":>8s} | {"T_Kn":>8s} {"res":>8s}   model route')
        for r in residuals(p):
            f = lambda x: f'{x:>9.3f}' if x is not None else f'{"-":>9s}'
            g = lambda x: f'{x:>+8.3f}' if x is not None else f'{"-":>8s}'
            mT = r['model'][0] if r['model'] else None
            print(f'{r["n"]:>3d} {r["e"]:>6g} {r["T"]:>9.3f} {r["T"] / r["n"]:>7.3f} {r["st"]:>6s} | '
                  f'{f(mT)} {g(r["T"] - mT if mT is not None else None)} | '
                  f'{f(r["form"])} {g(r["T"] - r["form"] if r["form"] is not None else None)} | '
                  f'{f(r["knt"])[1:]} {g(r["T"] - r["knt"] if r["knt"] is not None else None)}   '
                  f'{r["model"][1] if r["model"] else ""}')
    print(f'\nstrong relative n=32 form: this line {float(form_T("sr", 32, 1e-3)):.2f} (K_n closed amplitude) vs the '
          f'draft T_table_r65 {SR32_DRAFT:.2f} (measured cluster amplitude), eps 1e-3')
    print('n = 4 rows 3, 4: certified all-label max is the checkerboard; b = 0 row values for reference: '
          + ', '.join(f'{ro} {DZ[4]["T_reach_" + ro][EKEY[e]]:.2f}@{e:g}' for ro in ('rel', 'L1') for e in EPS))
    print('\nGATES (label, worst, tol)')
    for lab, w, tol in GATES:
        print(f'  {lab:<74s} {w:9.2e} <= {tol:g}')


# ---------------------------------------------------------------- figure
XLIM = (3.4, 40)
XT = [4, 8, 16, 32]
TITLE = {'ac': 'anticoncentration: diag at $b=0$ (the notion)',
         'wr': 'weak relative: rel at the all-label argmax ($n=4$: checkerboard)',
         'wa': 'weak additive (= measurable): $L^1$ at the argmax ($n=4$: checkerboard)',
         'sa': 'strong additive (= measurable), single-zero mixed: $1.28\\ln n$* [formal]',
         'sr': 'strong relative (diag = rel), single-zero mixed: form [D]'}


def mark(a, st, n, y, c, small=False):
    ms = 3.6 if small else 5
    a.plot(n, y, 'o', ms=ms, color=c, zorder=4, mec='white', mew=0.5)
    if st == 'row':
        a.plot(n, y, 'o', ms=12, mec='none', color=c, alpha=FS.HALO_ALPHA, zorder=1)


def draw_row(ax, axr, p):
    xs = np.geomspace(4, 38, 140)
    rlo = rhi = 0.0
    rec = []
    mres = []
    for i, e in enumerate(EPS):
        c = FS.SERIES[i]
        if p != 'sa':
            ax.plot(xs, form_T(p, xs, e) / xs, ':', color=c, lw=1.6, zorder=2)
        for n in sorted(pts[p]):
            T, st = pts[p][n][e]
            mark(ax, st, n, T / n, c)
            if p != 'sa':
                R = T - float(form_T(p, n, e))
                rec.append(('form', st, n, R, c))
                rlo, rhi = min(rlo, R), max(rhi, R)
            if n in mod[p] and e in mod[p][n]:
                mT = mod[p][n][e][0]
                ax.plot(n, mT / n, '+', ms=12, mew=1.2, color=c, zorder=3)
                rec.append(('model', st, n, T - mT, c))
                mres.append(abs(T - mT))
            if p == 'sa':
                kT = knt[n][e]
                ax.plot(n, kT / n, 'D', ms=5.5, mfc='white', mec=c, mew=1.3, zorder=5)
                rec.append(('knt', st, n, T - kT, c))
                rlo, rhi = min(rlo, T - kT), max(rhi, T - kT)
                if e == 1e-3 and n in WALK:                      # [formal] walker form, eps = 1e-3 only
                    ax.plot(n, WALK[n] / n, 'x', ms=7.5, mew=1.5, color=c, zorder=6)
                    rec.append(('formal', st, n, T - WALK[n], c))
                    rlo, rhi = min(rlo, T - WALK[n]), max(rhi, T - WALK[n])
        if p == 'sa' and e == 1e-3:
            nw = sorted(WALK)
            ax.plot(nw, [WALK[k] / k for k in nw], ':', color=c, lw=1.6, zorder=2)
    pad = 0.2 * max(rhi - rlo, 1.5)
    axr.set_ylim(rlo - pad, rhi + pad)
    for kind, st, n, R, c in rec:
        if kind == 'form':
            mark(axr, st, n, R, c, small=True)
        elif kind == 'model':
            axr.plot(n, R, '+', ms=8, mew=1.4, color=c, zorder=5)
        elif kind == 'formal':
            axr.plot(n, R, 'x', ms=7.5, mew=1.5, color=c, zorder=6)
        else:
            axr.plot(n, R, 'D', ms=5.5, mfc='white', mec=c, mew=1.3, zorder=5)
    for i, e in enumerate(EPS):      # dotted guides through the form residuals
        if p != 'sa':
            ns = np.array(sorted(pts[p]))
            axr.plot(ns, [pts[p][n][e][0] - float(form_T(p, n, e)) for n in ns], ':', color=FS.SERIES[i],
                     lw=1.0, zorder=2)
    ax.set_title(TITLE[p], fontsize=9.5, loc='left')
    ax.set_xlim(*XLIM)
    FS.logticks(ax, XT, axis='x')
    FS.grid(ax)
    ax.tick_params(labelbottom=False, labelsize=8.5)
    ax.margins(y=0.12)
    if p == 'sa':                       # headroom below the data for the annotation block
        ax.set_ylim(0.0, 15.5)
    axr.axhline(0, color=FS.INK, lw=0.8, zorder=1)
    FS.logticks(axr, XT, axis='x')
    axr.set_xlim(*XLIM)
    FS.grid(axr)
    axr.tick_params(labelsize=8.5)
    axr.set_ylabel('data $-$ ref\n(layers)', fontsize=8)
    if mres:
        axr.text(0.015, 0.94, f'max |data $-$ model| = {max(mres):.2f} layers' +
                 ('  (eps $=10^{-3}$ only)\nreference = $K_n$ transport (diamonds); $\\times$ = data $-$ [formal] form' if p == 'sa' else ''),
                 transform=axr.transAxes, fontsize=7.4, color='#555555', ha='left', va='top')
    if p == 'sa':
        ax.text(0.98, 0.04,
                'table cell $1.282\\ln n$*: $K_{\\rm SA}=(1+p_b+q)/r$ [formal], $p_b=0.5307$, $q=0.0076$\n'
                '(from $\\nu_2=2.0307$, upper side unproved); proved: $K_{\\rm SA}\\geq0.979$ [D];\n'
                '"$K_n$ with a $1/m$ drift" is false [D].  Dotted, $\\times$: [formal] walker form,\n'
                '$K_n$\'s function with the measured shell-0 slope $b$ as its one input\n'
                '(eps $=10^{-3}$, $n=16,32$ only; a weak test, [F] on $Q_m$).  Diamonds: $K_n$\n'
                'transport, the FAILED test.  Model (+): stored rank-2 members (eps $=10^{-3}$,\n'
                f'$n\\leq16$).  Shell-0 $n=64$, off axis: $T(10^{{-3}})={PRED64[0]:.0f}$--{PRED64[1]:.0f} '
                '[predicted, not data].',
                transform=ax.transAxes, fontsize=7.0, color='#444444', va='bottom', ha='right')


def draw_gap(ax):
    ax.axhline(1.2, color=FS.INK, lw=1.3, zorder=2)
    ax.text(1300, 1.215, '$6/5$: proved bound and proved limit [D]\n(thm:glsharp; even class)', fontsize=7.6,
            va='bottom', ha='right', color=FS.INK)
    mm = np.array([2 ** m for m in range(2, 11)], float)      # closed form at n = 2^m, joined in log n
    ax.plot(mm, w2_nR(mm, 0), '-s', ms=3.8, lw=1.4, color='#7f7f7f', zorder=3)
    ax.plot(mm, w2_nR(mm, 1), '--s', ms=3.8, lw=1.4, mfc='white', mec='#7f7f7f', color='#7f7f7f', zorder=3)
    for cls, fill in (('even', True), ('odd', False)):
        for n in NS:
            v, st = GAP[n][cls]
            if fill:
                ax.plot(n, v, 'o', ms=5.5, color=FS.INK, zorder=5, mec='white', mew=0.5)
            else:
                ax.plot(n, v, 'o', ms=5.5, mfc='white', mec=FS.INK, mew=1.3, zorder=5)
            if n == 32:
                ax.plot(n, v, 'o', ms=12, mec='none', color=FS.INK, alpha=FS.HALO_ALPHA, zorder=1)
    ax.text(10, 1.62, 'odd class: degree-2 trial\nbound (dashed, □)', fontsize=7.6, color='#555555', va='center')
    ax.text(12, 0.76, 'even and odd coincide at $n=32$ (markers and trial\nbounds; dashed line overlies solid for $n\\geq32$)',
            fontsize=7.4, color='#555555', va='center', ha='left')
    ax.text(60, 1.08, 'even class: degree-2 trial bound\n(solid, ■), closed form at $m=2..10$',
            fontsize=7.6, color='#555555', va='top')
    ax.text(1300, 2.06, 'exact tops: $\\bullet$ even class, $\\circ$ odd class.  Halo: $n=32$ Aut-invariant\n'
                        'top, class top only conditionally (F-hc-13).  $n=4$ odd class top is 1.2\n'
                        '(spectrum.json), not the Aut-invariant 2.0.',
            fontsize=7.6, color=FS.INK, va='top', ha='right')
    ax.set_xlim(3.4, 1400)
    ax.set_ylim(0.65, 2.1)
    ticks = [4, 8, 16, 32, 64, 128, 256, 512, 1024]
    FS.logticks(ax, ticks, axis='x')
    ax.set_xticklabels([f'{t}\n$m$={int(np.log2(t))}' for t in ticks], fontsize=7.8)
    FS.grid(ax)
    ax.tick_params(labelsize=8.5)
    ax.set_ylabel('$n\\,(1-\\lambda_1)$  (per gate, times $n$)')
    ax.set_xlabel('$n=2^m$  (log axis)')
    ax.set_title('gap: $n(1-\\lambda_1)$ vs the proved bound and the degree-2 trial bound', fontsize=9.5, loc='left')


def draw_ladder(ax):
    kk = np.linspace(0, 1, 50)
    ax.plot(kk, 1.2 + 0.8 * kk, '-', color=FS.INK, lw=1.3, zorder=2)
    ax.text(0.02, 2.06, '$6/5+4k/(5m)$: per-shell bound, $2^{-n}$ terms\ndropped [D]; the same line for every $m$ (solid)', fontsize=7.6,
            ha='left', va='top', rotation=0)
    shapes = {3: '^', 4: 's', 5: 'o'}
    for n in (8, 16, 32):
        m = int(round(np.log2(n)))
        for par, fill in ((0, True), (1, False)):
            for k in range(m + 1):
                v = LADR[(n, k, par)]['exact_top']
                x = k / m
                c = FS.INK
                if fill:
                    ax.plot(x, v, shapes[m], ms=5.5, color=c, zorder=5, mec='white', mew=0.5)
                else:
                    ax.plot(x, v, shapes[m], ms=5.5, mfc='white', mec=c, mew=1.2, zorder=5)
                if n == 32 and k < m:
                    ax.plot(x, v, 'o', ms=12, mec='none', color=c, alpha=FS.HALO_ALPHA, zorder=1)
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(0.7, 2.1)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    FS.grid(ax)
    ax.tick_params(labelsize=8.5)
    ax.set_xlabel('$k/m$  ($k$ = Walsh momentum shell, $m=\\log_2 n$)')
    ax.set_ylabel('$n\\,(1-\\lambda_k)$ of the shell top')
    ax.set_title('ladder: shell tops vs $6/5+4k/(5m)$', fontsize=9.5, loc='left')
    ax.text(0.98, 0.04, 'markers: △ $m=3$, □ $m=4$, ○ $m=5$ ($n=32$, halo: levels identified\n'
                        'with shells by the degree-2 bounds, not independent);  filled even, hollow odd;\n'
                        '$k=m$ is exactly 2 [D].  $n\\leq16$ exact Fourier-block tops.',
            transform=ax.transAxes, fontsize=7.4, color=FS.INK, ha='right', va='bottom')


def main():
    print_table()
    fig = plt.figure(figsize=(11.2, 16.6))
    outer = GridSpec(4, 2, figure=fig, left=0.07, right=0.985, top=0.958, bottom=0.092,
                     hspace=0.30, wspace=0.20)
    draw_gap(fig.add_subplot(outer[0, 0]))
    draw_ladder(fig.add_subplot(outer[0, 1]))
    cells = {'ac': (1, 0), 'wr': (1, 1), 'wa': (2, 0), 'sa': (2, 1), 'sr': (3, 0)}
    for p, (r, c) in cells.items():
        inner = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r, c], height_ratios=[3.4, 1], hspace=0.07)
        ax = fig.add_subplot(inner[0])
        axr = fig.add_subplot(inner[1], sharex=ax)
        draw_row(ax, axr, p)
        if c == 0:
            ax.set_ylabel('$T/n$  (gates per site)')
        axr.set_xlabel('$n$  (log axis)')
    kax = fig.add_subplot(outer[3, 1])
    kax.axis('off')
    h = FS.eps_keys(EPS) + [
        Line2D([], [], color=FS.INK, lw=1.6, ls=':',
               label='form (b): $T=n\\ln(A_{\\rm form}/\\varepsilon)/(6/5)$, $K_n$-analogue $A_{\\rm form}$,\n'
                     '$r=6/5$ [D, $n\\to\\infty$]; strong relative: leading term of cor:glstrongrel [D];\n'
                     'strong additive: its own [formal] line (next entry)'),
        Line2D([], [], color=FS.INK, marker='x', ls=':', ms=7.5, mew=1.5, lw=1.6,
               label='[formal] walker form (strong additive): $K_n$\'s function, measured shell-0 slope\n'
                     'as input; eps $=10^{-3}$, $n=16,32$ only; shell-0 $n=64$ prediction is off-axis'),
        Line2D([], [], color=FS.INK, marker='o', ls='none', ms=5,
               label='exact dense: the notion itself (anticoncentration panel) /\ncertified all-label argmax ($n\\leq16$)'),
        FS.big_key('exact dense at ONE row, $n=32$: argmax over labels NOT certified\n'
                   '(gap, ladder: Aut-invariant / identified levels, conditional)'),
        Line2D([], [], color=FS.INK, marker='+', ls='none', ms=8, mew=1.4,
               label='model (a): stored exact eigenvalue(s) $\\times$ amplitude(s) at the label'),
        Line2D([], [], color=FS.INK, marker='D', ls='none', ms=5.5, mfc='white', mew=1.3,
               label='$K_n$-transport prediction (strong additive), conditional;\nthe pre-registered test that FAILED at $n=32$'),
        Line2D([], [], color=FS.INK, marker='o', ls=':', ms=3.6, lw=1.0,
               label='strips (layers, signed): data $-$ form (dots, dotted), data $-$ model (+),\ndata $-$ $K_n$ transport (diamonds)'),
    ]
    kax.legend(handles=h, loc='center', fontsize=8.2, framealpha=.95, borderpad=0.9, labelspacing=0.8)
    fig.suptitle('graphs/hypercube, $q=2$, edge-averaged ($n=2^m$): gap and the five table rows, exact dense data '
                 'against the spectral model and the table form', fontsize=10.5, y=0.992)
    fig.text(0.07, 0.012,
             'Depth $T$ = layers = gates.  Colours: blue $\\varepsilon=10^{-2}$, red $10^{-3}$.  Strip scale is set by data $-$ form (or $K_n$ transport); '
             'model residuals: strip text, stdout.\n'
             'Form $T=n\\ln(A/\\varepsilon)/(6/5)$ [$r=6/5$ is [D] as $n\\to\\infty$], $A$ = $K_n$-analogue closed amplitude: $A=\\frac{3}{4}n$ '
             '(anticoncentration, weak relative; leading $\\frac{5}{6}\\ln n$ per site),\n'
             '$A=0.691\\sqrt{n}$ (weak additive; $\\frac{5}{12}\\ln n$),  '
             '$A=\\frac{4^n-1}{3n}(1-\\frac{2}{3n})$ (strong relative; $T/n\\to1.1552\\,n=\\frac{5}{6}\\ln4\\cdot n$ [D], two-sided).  '
             'Amplitude powers [D]; the stars on rows 2-4 are the upper depth side ((RL$_0$), (ARG)).\n'
             'Strong additive: table $1.282\\ln n$* [formal] (lower bound $0.979\\ln n$ [D]); the dotted line is the walker form, '
             'one measured input (b, same n and eps).  No other fit.\n'
             'Row panels at $n=32$ are single-row values (argmax not certified); no model point at $n=4$ in the weak-row panels (checkerboard argmax).  '
             'Additive rows: $\\varepsilon$ is on $L^1=2\\,$TVD.\n'
             'Data: families/graphs/hypercube/results (exact_dense, argmax_orbits, amplitude_theory, spectrum, lumped_aut_n32, '
             'lumped_stab_n32_mixed, gap_theory, ladder_theory, tunnelling).',
             fontsize=7.2, color='#555555', va='bottom', ha='left')
    os.makedirs(HERE, exist_ok=True)
    fig.savefig(f'{HERE}/hypercube_rows.png', dpi=150)
    print(f'wrote {HERE}/hypercube_rows.png')


if __name__ == '__main__':
    main()
