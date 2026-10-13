"""Emit families/graphs/tree/reference/*.json — copies constants out of already
-computed results (no recomputation of exact/finite-n numbers), per
STYLE_RESULTS.md's "emit the table's constants; do not type them" rule. The
only numbers computed by *this* script are walk_fpp.json's first-passage-
percolation model outputs (Model A/B), which are cheap closed-form/ODE
evaluations, not re-diagonalizations of the exact operator.

Run: python reference_emit.py   (writes families/graphs/tree/reference/*.json)
"""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, 'results')
OUT = os.path.join(HERE, 'reference')
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)


def _load(path):
    with open(path) as f:
        return json.load(f)


def _write(name, obj):
    path = os.path.join(OUT, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
        f.write('\n')
    print(f'wrote {path}', flush=True)


# ---------------------------------------------------------------------------
# 1. mu_series.json
# ---------------------------------------------------------------------------

def emit_mu_series():
    # Series mu(q) = sum_{k=0}^{16} c_k p^k + O(p^17), p = q/(q^2+1). All c_k
    # are exact rationals from results/museries/coeffs.json (museries_tight.md).
    from fractions import Fraction
    mc = _load(os.path.join(RESULTS, 'museries', 'coeffs.json'))
    MU_PROV = ('mu_series_exact.py, exact rational RS perturbation theory on the infinite '
               'tree; height saturation verified (museries_tight.md)')
    coeffs = {}
    for k in range(17):
        s_k = mc['coeffs'][f'c{k}']
        coeffs[f'c{k}'] = {'value': s_k, 'value_float': float(Fraction(s_k)),
                           'exact': True, 'provenance': MU_PROV}
    # Earlier wall-truncation-fit values (mu_series.md Route 3), superseded.
    superseded = {
        'c3': '1.999 +- 0.001 (fit; exact value 2)',
        'c4': '-2.91 +- 0.07 (fit; exact value -3)',
        'note': 'previous emitter hard-coded these two fitted values with form O(p^5); '
                'replaced by exact c3, c4 (and c5..c16) from museries/coeffs.json',
    }

    # Exact large-n mu(q) = lim_n (n-1)(1-lambda_1), Aitken-extrapolated or
    # read directly off a large-n ARPACK top eigenvalue.
    exact_mu = [
        {'q': 2, 'mu': 0.33777405, 'route': 'TTN-DMRG (ttn_dmrg.py) (n-1)(1-lambda_1) at n=255, chi-stable to 3e-9; n=127 gives 0.33777400. Validated against ED (n=7,15, 1e-13) and the exact n=31 lumped Lanczos (0.33767938). Replaces 0.3392, an Aitken extrapolation of a wall-truncated sequence whose n=31 entry (0.3381) overshot the exact 0.33768'},
        {'q': 3, 'mu': 0.55230701, 'route': 'TTN-DMRG (ttn_dmrg.py) (n-1)(1-lambda_1) at n=255, chi-stable to 1e-11'},
        {'q': 4, 'mu': 0.67173073, 'route': 'TTN-DMRG (ttn_dmrg.py) (n-1)(1-lambda_1) at n=255, chi-stable to 1e-11'},
        {'q': 8, 'mu': 0.849707,
         'route': "(n-1)(1-lam) at n=23 from results/q_sweep/q8_n23_mixed_spectral_site0.json arpack_eigs[0][0]=0.9613769664698266 -> (23-1)*(1-0.9613769664698266)=0.8497067376638143"},
    ]

    # Finite-n gap_mu_n = (n-1)(1-lambda1) at q=2, mixed/single_zero sector,
    # from the series driver (already an ARPACK top eigenvalue per n, not
    # recomputed here).
    ps = _load(os.path.join(RESULTS, 'pattern_series.json'))
    gap_rows = []
    for row in ps['series'].get('mixed/single_zero', []):
        if row.get('q', 2) != 2:
            continue
        gap_rows.append({'n': row['n'], 'gap_mu_n': row['gap_mu_n'], 'lambda1': row['lambda1']})
    gap_rows.sort(key=lambda r: r['n'])

    # [8/8] Pade of the exact p-series (17 terms) evaluated at p = q/(q^2+1),
    # against the TTN-DMRG n -> infinity references (results/muq/summary.json).
    import mpmath as mp
    mp.mp.dps = 50
    Cm = [mp.mpf(Fraction(mc['coeffs'][f'c{k}']).numerator) / Fraction(mc['coeffs'][f'c{k}']).denominator
          for k in range(17)]
    Pn, Qd = mp.pade(Cm, 8, 8)
    muq = {r['q']: r['mu'] for r in _load(os.path.join(RESULTS, 'muq', 'summary.json'))['rows']}
    pade_rows = []
    for q in (1.5, 2, 3):
        pp = mp.mpf(q) / (mp.mpf(q) ** 2 + 1)
        val = mp.polyval(Pn[::-1], pp) / mp.polyval(Qd[::-1], pp)
        ref = muq[q]
        pade_rows.append({'q': q, 'p': float(pp), 'pade_8_8': float(val),
                          'reference_ttn': ref,
                          'abs_error': float(val - ref), 'rel_error': float((val - ref) / ref)})
    pade_block = {
        'definition': '[8/8] Pade (mpmath, 50 digits) of the exact degree-16 series; error = pade - reference',
        'reference_source': 'results/muq/summary.json rows (TTN-DMRG n -> infinity extrapolation)',
        'reference_caveat': 'mu_gap_tight.md / results/mu_gap/validation.txt: the TTN references at q=3 and q=4 '
            'are too high by about 1e-10 (>= 1.2e-10 at q=3, >= 2.9e-11 at q=4), because mu_gap.py\'s rigorous '
            'Perron-Frobenius upper bound lies below them (q=3 value from mu_gap runs: 0.5523070076). Irrelevant '
            'for the Pade errors here (>= 7e-8) but relevant for the 8-digit exact_large_n_mu entries at q=3, 4.',
        'rows': pade_rows,
        'note_q_le_1p5': 'for q <= 1.5 the v-series (v = 2/(q+1)) is better (mu_gap_tight.md, structure search)',
    }
    mu_gap_note = {
        'source': 'families/graphs/tree/mu_gap_tight.md; results/mu_gap/validation.txt',
        'finding': 'mu_gap.py (cost-truncated infinite-tree wall operator, Collatz-Wielandt certified) gives rigorous '
                   'upper bounds on mu. At q=3 the upper bound (and the estimate 0.5523070076) lies below the TTN '
                   'value 0.5523070081255, so the TTN value is too high by >= 1.2e-10; at q=4 the bound is 2.9e-11 '
                   'below the TTN value 0.6717307274696. Hence exact_large_n_mu entries at q=3, 4 (8 digits) are '
                   'good to 8 digits but their TTN-derived digits beyond ~1e-10 are not reliable. q=2 agrees to 2e-8 or better; q=8 to 1e-12.',
        'ttn_overestimate': {'3': '>= 1.2e-10', '4': '>= 2.9e-11'},
    }

    obj = {
        'family': 'graphs/tree',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'sources': [
            'families/graphs/tree/results/museries/coeffs.json (exact c0..c16, museries_tight.md)',
            'families/graphs/tree/results/muq/summary.json (TTN references for the Pade errors)',
            'families/graphs/tree/mu_gap_tight.md',
            'families/graphs/tree/mu_series.md (superseded fit values only)',
            'families/graphs/tree/wall_reformulation_notes.md',
            'families/graphs/tree/results/q_sweep/q8_n23_mixed_spectral_site0.json',
            'families/graphs/tree/results/pattern_series.json',
        ],
        'p_definition': 'p = q / (q^2 + 1)',
        'series_form': 'mu(q) = sum_{k=0}^{16} c_k p^k + O(p^17); EXACT rational coefficients (value = rational string, value_float = its double)',
        'series_status': 'EXACT (rational arithmetic, no truncation: left-vector supports are exactly the states <= k-1 forward hops from the root-edge orbit; '
                        'infinite tree, height saturation c_k(h) = c_k(inf) for h >= floor(k/2)+1). Radius of convergence about 1/2 in p (inferred, not proven).',
        'series_coeffs': coeffs,
        'superseded_fit_values': superseded,
        'pade_8_8': pade_block,
        'mu_gap_finding': mu_gap_note,
        'exact_large_n_mu': exact_mu,
        'finite_n_gap_mu_n': {
            'q': 2, 'sector': 'mixed/single_zero',
            'note': 'gap_mu_n = (n-1)*(1-lambda1) at finite n, from pattern_series.json (single weight-1-Pauli query row, not a max over labels)',
            'rows': gap_rows,
        },
    }
    _write('mu_series.json', obj)


# ---------------------------------------------------------------------------
# 2. addstrong.json
# ---------------------------------------------------------------------------

def emit_addstrong():
    shape = _load(os.path.join(RESULTS, 'shape_lumped_merged.json'))
    shape_rows = []
    for r in shape['rows']:
        shape_rows.append({
            'n': r['n'], 'sector': r['sector'],
            'T_reach_max_over_single_zero_sites': r.get('T_reach_max_over_single_zero_sites'),
            'T_reach_all_zero': r.get('T_reach_all_zero'),
            'argmax_site': r.get('argmax_site'),
            'argmax_role': r.get('argmax_role'),
            'argmax_depth': r.get('argmax_depth'),
            'dtype': r.get('dtype'),
            'complete': r.get('complete'),
        })

    qs = (2, 3, 4, 8)
    ns = (7, 11, 15, 23, 31)
    kinds = ('mixed_leaf', 'mixed_root', 'same_allzero')
    q_sweep_rows = []
    for q in qs:
        for n in ns:
            for kind in kinds:
                path = os.path.join(RESULTS, 'q_sweep', f'q{q}_n{n}_{kind}.json')
                if not os.path.exists(path):
                    continue
                d = _load(path)
                T = None if d.get('timed_out') else d.get('T_reach_0_001')
                q_sweep_rows.append({
                    'q': q, 'n': n, 'kind': kind,
                    'T_reach_0_001': T,
                    'timed_out': d.get('timed_out'),
                })

    obj = {
        'family': 'graphs/tree',
        'notion': 'additive_strong',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'sources': [
            'families/graphs/tree/results/shape_lumped_merged.json',
            'families/graphs/tree/results/q_sweep/q{q}_n{n}_{mixed_leaf,mixed_root,same_allzero}.json',
        ],
        'shape_lumped': shape_rows,
        'q_sweep': q_sweep_rows,
    }
    _write('addstrong.json', obj)
    return shape_rows


# ---------------------------------------------------------------------------
# 3. walk_fpp.json
# ---------------------------------------------------------------------------

def emit_walk_fpp(shape_rows):
    import walk_fpp as W

    # argmax_site lookup, preferring mixed sector, falling back to same,
    # falling back to n-1 (farthest leaf under the module's n-1-rooted BFS numbering).
    argmax_by_n = {}
    for sector in ('mixed', 'same'):
        for r in shape_rows:
            if r['sector'] == sector and r.get('argmax_site') is not None:
                argmax_by_n.setdefault(r['n'], r['argmax_site'])

    qs = (2, 3, 4, 8)
    ns = list(range(4, 34)) + [63, 127, 255, 511, 1023, 2047]
    epss = (1e-1, 1e-2, 1e-3, 1e-4)
    B_TIME_CAP = 20.0
    B_N_CAP = 63

    rows = []
    t0 = time.time()
    stop = False
    for q in qs:
        if stop:
            break
        a, b = W.ab(q)
        p = q / (q * q + 1.0)
        for n in ns:
            if time.time() - t0 > 280:
                stop = True
                break
            v = argmax_by_n.get(n, n - 1)
            row = {'q': q, 'n': n, 'a': a, 'b': b, 'argmax_site': v,
                   'argmax_site_source': 'addstrong.json' if n in argmax_by_n else 'fallback n-1',
                   'single': {}, 'union': {}, 'modelB': {}}
            for eps in epss:
                key = repr(eps)
                try:
                    t_s = W.modelA_single(q, n, v, eps=eps)
                    row['single'][key] = {'t': t_s, 'T': t_s * (n - 1)}
                except Exception as e:
                    row['single'][key] = {'t': None, 'T': None, 'error': str(e)}
                try:
                    t_u = W.modelA_union(q, n, v, eps=eps)
                    row['union'][key] = {'t': t_u, 'T': t_u * (n - 1)}
                except Exception as e:
                    row['union'][key] = {'t': None, 'T': None, 'error': str(e)}
                if n <= B_N_CAP:
                    tb0 = time.time()
                    try:
                        if v == 0:
                            t_b = W.modelB_root(q, n, eps=eps)
                        else:
                            t_b = W.modelB_leaf(q, n, v, eps=eps)
                        dt = time.time() - tb0
                        if dt <= B_TIME_CAP:
                            row['modelB'][key] = {'t': t_b, 'T': t_b * (n - 1), 'wall_s': dt}
                        else:
                            row['modelB'][key] = {'t': None, 'T': None, 'skipped': f'over {B_TIME_CAP}s cap ({dt:.1f}s)'}
                    except Exception as e:
                        row['modelB'][key] = {'t': None, 'T': None, 'error': str(e)}
            row['c_q'] = 2 * (q * q + 1) / (q * q - 1) + math.log(2) / MU_EXACT.get(q, float('nan'))
            row['tail_rate'] = 1 - 2 * p
            rows.append(row)
            print(f'walk_fpp q={q} n={n} done ({time.time()-t0:.1f}s elapsed)', flush=True)

    obj = {
        'family': 'graphs/tree',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'model': 'front = biased birth-death walk (a=q^2/(q^2+1) up, b=1-a down), ring units; Model A = single-farthest-leaf / union-over-leaves FPT, Model B = per-vertex subtree-completion recursion (r=3 retreat cap)',
        'unit': 't is per-(n-1) (ring units); T = t*(n-1) is the gate count',
        'note_modelB': f'Model B only computed for n <= {B_N_CAP} and only kept if the call finished under {B_TIME_CAP}s',
        'c_q_definition': C_Q_RETIRED_DEFINITION,
        'c_q_status': C_Q_RETIRED_STATUS,
        'tail_rate_definition': '1 - 2p, p = q/(q^2+1)',
        'rows': rows,
    }
    _write('walk_fpp.json', obj)


C_Q_RETIRED_DEFINITION = ('RETIRED heuristic c(q) = 2(q^2+1)/(q^2-1) + ln2/mu(q); the per-row "c_q" values are kept '
                          'for the record only')
C_Q_RETIRED_STATUS = ('RETIRED: its apparent match to the data was a numerical coincidence (it used the hole-relaxation '
                      'rate mu(q) in place of the walk\'s own tail rate (sqrt(a)-sqrt(b))^2; smoothing_tight.md). '
                      'Superseded by the branching velocity v* (blocks "vstar" for the bare r=3 / r=infinity walk, '
                      '"window_chain_vstar" for the window chain) and, along eps = n^(-y/ln2), by the path law '
                      'c(y) in reference/addstrong_r3.json.')


def _aitken_last(seq):
    """Aitken delta^2 limit from the last three terms of a sequence (None if degenerate)."""
    a, b, c = seq[-3:]
    d1, d2 = b - a, c - b
    den = d2 - d1
    return None if den == 0 else c - d2 * d2 / den


def _window_chain_vstar():
    """v*, s* of the window-chain branching random walk (the y -> 0 end of the path law c(y)).
    w = 6 recomputed from results/diag_path/L_q{q}_w6.npz (Legendre transform of L(theta) = ln rho(theta),
    leaf_theory.Law). w -> infinity: q = 2 Aitken extrapolation of the stored w = 7, 8, 9 values
    (results/cw/ext.json); q = 4 the w = 8 value (results/cw/leg.json, converged to 1e-9); q = 3 none stored."""
    import leaf_theory as LT
    ext = _load(os.path.join(RESULTS, 'cw', 'ext.json'))
    leg = _load(os.path.join(RESULTS, 'cw', 'leg.json'))
    out = {}
    for q in (2, 3, 4):
        G = LT.Law(q, 6)
        d = {'v_star_w6': float(G.vstar), 's_star_w6': float(G.s0),
             'mean_crossing_time_per_edge_m': float(G.m),
             'v_star_w_infinity': None, 's_star_w_infinity': None, 'w_infinity_route': 'not stored for this q (w = 6 only)'}
        if q == 2:
            vs = [ext['v_s'][str(w)] for w in (7, 8, 9)]
            d['v_star_w_by_window'] = {str(w): ext['v_s'][str(w)][0] for w in range(5, 10)}
            d['s_star_w_by_window'] = {str(w): ext['v_s'][str(w)][1] for w in range(5, 10)}
            d['v_star_w_infinity'] = _aitken_last([v[0] for v in vs])
            d['s_star_w_infinity'] = _aitken_last([v[1] for v in vs])
            d['w_infinity_route'] = 'Aitken delta^2 on the stored w = 7, 8, 9 values (results/cw/ext.json); w = 9 value is 1.7e-5 below'
        if q == 4:
            d['v_star_w_infinity'] = leg['4,8']['v']
            d['s_star_w_infinity'] = leg['4,8']['s']
            d['w_infinity_route'] = 'w = 8 value (results/cw/leg.json); w=5..8 agree to 1e-9'
        out[str(q)] = d
    return out


def _mark_cq_retired(obj):
    obj['c_q_definition'] = C_Q_RETIRED_DEFINITION
    obj['c_q_status'] = C_Q_RETIRED_STATUS


# mu(q) values needed by c(q); reuse the exact large-n numbers from mu_series.json
MU_EXACT = {2: 0.33777405, 3: 0.55230701, 4: 0.67173073, 8: 0.849707}


# ---------------------------------------------------------------------------
# 3b. v* addendum to walk_fpp.json (branching velocity, replaces c(q))
# ---------------------------------------------------------------------------

def emit_vstar():
    """Adds a 'vstar' block to the existing walk_fpp.json: v*, s* (r=infinity
    closed form and r=3 numeric, matching smoothing.py/smoothing_tight.md),
    and the leaf-probe per-doubling prediction climb+v*(r=3). Does not touch
    the 'rows' (Model A/B) already in the file -- loads and re-writes only
    this block, so it stays under smoothing.py's own (cheap, <10s) cost
    rather than re-running the ~280s Model A/B sweep."""
    import smoothing as S

    path = os.path.join(OUT, 'walk_fpp.json')
    obj = _load(path)

    vstar = {}
    for q in (2, 3, 4, 8):
        a, b = S.ab(q)
        mu = (math.sqrt(a) - math.sqrt(b)) ** 2
        s_inf, v_inf = S.vstar(lambda s: S.mgf_closed_form(a, b, s), mu)
        x3 = S.edge_pdf(a, b, 3)
        s3, v3 = S.vstar(lambda s: S.mgf_numeric(x3, s), mu)
        Fs = S.climb_recursion(x3, hmax=14)
        ts = [S.quantile(1 - F, 1e-3) for F in Fs]
        climb_incr_h14 = ts[-1] - ts[-2]
        vstar[str(q)] = {
            'v_star_r_inf': v_inf, 's_star_r_inf': s_inf,
            'v_star_r3': v3, 's_star_r3': s3,
            'climb_per_level_h14': climb_incr_h14,
            'leaf_probe_prediction_per_doubling': climb_incr_h14 + v3,
        }

    obj['vstar'] = vstar
    # Window-chain values (finite-memory front chain; y -> 0 end of the addstrong_r3 path law):
    # NOT the bare r = infinity walk value v*(2) = 6.45 above.
    obj['window_chain_vstar'] = _window_chain_vstar()
    obj['window_chain_vstar_definition'] = (
        'v*, s* of the window-chain branching random walk (per-edge crossing time = Markov-additive process of '
        'prediction_s.py MAP, bath depth D = 1, window w; L(theta) = ln rho(theta)); v* = c(0), s* = theta*(0) in '
        'reference/addstrong_r3.json. Distinct from the bare r = infinity walk value in "vstar" '
        '(v*(2) = 6.45, no window/memory structure) and from the r = 3 walk value: at q = 2 they are 5.563 '
        '(window chain, w -> infinity) vs 6.45 (r = infinity) vs 6.00 (r = 3). Window-chain values are the ones '
        'used by theory.tex eq. (treevstar)/(treeaddstrongR3). w = 6 recomputed from results/diag_path/L_q*_w6.npz; '
        'w -> infinity from results/cw (q = 2 Aitken, q = 4 w = 8). Epistemic status: DERIVED given the window chain; '
        'q = 2 carries ~1% model uncertainty from bath depth (see addstrong_r3.json bath_depth).')
    _mark_cq_retired(obj)
    obj['vstar_definition'] = ('v* = inf_{s>0} [ln2 + ln phi(s)]/s, phi(s) = '
        'E[e^{sX}] (closed form at r=infinity from front_chain.md busy-period '
        'MGF; numeric trapezoid on the DT=0.02 grid at r=3, matching the r=3 '
        'headline walk model). s_star is the minimiser. climb_per_level_h14 '
        'is smoothing.py climb_recursion\'s single-path eps=1e-3 quantile '
        'increment at h=14 (still decreasing toward mean(X) as h grows -- an '
        'upper estimate, not the h->infinity limit). '
        'leaf_probe_prediction_per_doubling = climb_per_level_h14 + v_star_r3, '
        'the number to compare against a genuine leaf-probe (not root-probe) '
        'per-doubling cost; replaces the c(q) heuristic, which was a '
        'coincidental fit (smoothing_tight.md).')
    srcs = obj.get('sources', [])
    for extra in ('families/graphs/tree/smoothing.py', 'families/graphs/tree/leaf_theory.py (window-chain Law)',
                  'families/graphs/tree/results/diag_path/L_q*_w6.npz', 'families/graphs/tree/results/cw/ext.json, leg.json'):
        if extra not in srcs:
            srcs.append(extra)
    obj['sources'] = srcs

    _write('walk_fpp.json', obj)


# ---------------------------------------------------------------------------
# 3c. addstrong_r3.json -- path law T/(n-1) = c(y) log2 n along eps = n^(-y/ln2)
# ---------------------------------------------------------------------------

R3_YS = (0.0, 0.25, 0.5, 1.0, 2.0)

# Hand-typed values as they appear in theory.tex (tables at eq. treeaddstrongR3 and treeaddstrongR3leaf) and
# diag_path_tight.md; used ONLY to flag disagreement with the recomputed numbers, never as data.
HAND_ROOT = {   # q -> {y: c}   (v* = c(0); theory.tex gives c(0.5), c(1), c(2); diag_path_tight.md sec. 5 gives c(0.25) to 3 sig figs)
    2: {0.0: '5.563', 0.25: '6.51', 0.5: '7.41', 1.0: '9.16', 2.0: '12.52'},
    3: {0.0: '3.703', 0.25: '4.27', 0.5: '4.82', 1.0: '5.846', 2.0: '7.794'},
    4: {0.0: '3.218', 0.25: '3.70', 0.5: '4.15', 1.0: '5.014', 2.0: '6.628'}}
HAND_S = {2: '0.258', 3: '0.423', 4: '0.501'}
HAND_THETA1 = {2: '0.291', 3: '0.497', 4: '0.597'}
HAND_LEAF = {
    2: {0.0: '7.32', 0.25: '9.25', 0.5: '10.36', 1.0: '12.30', 2.0: '15.91'},
    3: {0.0: '4.99', 0.25: '6.24', 0.5: '6.93', 1.0: '8.11', 2.0: '10.28'},
    4: {0.0: '4.37', 0.25: '5.45', 0.5: '6.04', 1.0: '7.03', 2.0: '8.85'}}


def _cmp(recomputed, hand_str):
    """Compare a recomputed number with a hand-typed one (given as the string as typed, so trailing zeros count)
    at the hand-typed precision."""
    hand = float(hand_str)
    nd = len(hand_str.split('.')[1]) if '.' in hand_str else 0
    half = 0.5 * 10 ** (-nd)
    return {'hand_typed': hand_str, 'recomputed_minus_hand': recomputed - hand,
            'recomputed_rounded_to_hand_digits': round(recomputed, nd),
            'agrees_to_hand_precision': bool(abs(recomputed - hand) <= half + 1e-12)}


def _nan_none(x):
    x = float(x)
    return None if x != x else x


def _parse_leaf_table(path):
    """Parse results/leaf_path/table_all.txt (leaf_analyze.py output): per (q, y, h) rows of the leaf-probe
    cover-time and best-TV-statistic MC, plus the secant-slope summary."""
    import re
    blocks, secant = {}, []
    cur = None
    in_secant = False
    for line in open(path):
        m = re.match(r'--- q=(\d+) y=([\d.]+): .*c_leaf FM=([\d.]+) corr=([\d.]+) \| root c\(y\)=([\d.]+)', line)
        if m:
            cur = (int(m.group(1)), float(m.group(2)))
            blocks[cur] = {'c_leaf_FM_printed': float(m.group(3)), 'c_leaf_corr_printed': float(m.group(4)), 'rows': []}
            in_secant = False
            continue
        if line.startswith('SECANT SLOPES'):
            in_secant = True
            continue
        if in_secant:
            m = re.match(r'\s*(\d+)\s+([\d.]+)\s+\|\s+h(\d+)-(\d+)\s+([\d.]+)\+-([\d.]+)\s+\[\s*([\d.]+)%\]\s+\|\s+h(\d+)-(\d+)\s+'
                         r'([\d.]+)\+-([\d.]+)\s+\[\s*([\d.]+)%\]\s+\|\s+([\d.]+)', line)
            if m:
                g = m.groups()
                secant.append({'q': int(g[0]), 'y': float(g[1]),
                               'cover_h_range': [int(g[2]), int(g[3])], 'cover_slope': float(g[4]), 'cover_slope_se': float(g[5]),
                               'cover_pct_below_c_leaf_corr_printed': float(g[6]),
                               'bestTV_h_range': [int(g[7]), int(g[8])], 'bestTV_slope': float(g[9]), 'bestTV_slope_se': float(g[10]),
                               'bestTV_pct_below_c_leaf_corr_printed': float(g[11]), 'K_TV_slope': float(g[12])})
            continue
        if cur is not None and '|' in line and not line.strip().startswith('h '):
            parts = line.split('|')
            f0 = parts[0].split()
            if len(f0) < 4 or not f0[0].isdigit():
                continue
            m1 = re.match(r'\s*(\S+)\s+(\S+)\+-\s*(\S+)\s+(\S+)\s+(\S+)', parts[1])
            tv = parts[2].split()
            ts, se = f0[2].split('+-')
            blocks[cur]['rows'].append({
                'h': int(f0[0]), 'N': int(f0[1]), 't_cover': _nan_none(ts), 't_cover_se': _nan_none(se),
                't_best_TV': _nan_none(m1.group(2)), 't_best_TV_se': _nan_none(m1.group(3)), 'best_stat': m1.group(5),
                'TV_over_x_K_C1_C2_best': [_nan_none(v) for v in tv[:4]]})
    return blocks, secant


def _root_cover_mc(Gs):
    """Root-probe cover-time MC (cover_mc.py samples): t_y(h) = ring time at which P(cover > t) = eps/2,
    eps = e^(-y h); secant slope over 3 levels against the recomputed c(y)."""
    import cover_mc as CM
    out = {}
    for q in (2, 3, 4):
        for y in (0.25, 0.5, 0.75, 1.0):
            rows = []
            for h in range(2, 15):
                G = CM.load_G(q, h)
                if G is None:
                    break
                n = 2 ** (h + 1) - 1
                t, lo, hi, cnt = CM.quantile_t(G, n, np.exp(-y * h) / 2)
                if cnt < 30:
                    break
                rows.append({'h': h, 'samples': int(len(G)), 'tail_count': float(cnt), 't': float(t), 'sigma': float((hi - lo) / 2)})
            c = float(Gs[q].c_of_y(y)[0])
            slopes = []
            for i, r in enumerate(rows):
                prev = [x for x in rows if x['h'] == r['h'] - 3]
                if prev:
                    sl = (r['t'] - prev[0]['t']) / 3
                    se = float(np.hypot(r['sigma'], prev[0]['sigma']) / 3)
                    slopes.append({'h': r['h'], 'secant_slope': float(sl), 'se': se, 'pct_below_c_w6': float(100 * (1 - sl / c))})
            good = [s_ for s_ in slopes if s_['se'] <= 0.1]
            out[f'{q},{y}'] = {'c_w6': c, 'rows': rows, 'secant_slopes_3level': slopes,
                               'slope_at_largest_h': slopes[-1] if slopes else None,
                               'slope_at_largest_h_with_se_le_0.1': good[-1] if good else None}
    return out


def emit_addstrong_r3():
    import leaf_theory as LT
    ext = _load(os.path.join(RESULTS, 'cw', 'ext.json'))
    scen = _load(os.path.join(RESULTS, 'cw', 'scen.json'))
    wc = _window_chain_vstar()
    LN2 = math.log(2)

    Gs = {q: LT.Law(q, 6) for q in (2, 3, 4)}
    root, leaf = {}, {}
    for q, G in Gs.items():
        rrows, lrows = {}, {}
        for y in R3_YS:
            if y == 0.0:
                c, th = float(G.vstar), float(G.s0)
            else:
                c, th = (float(v) for v in G.c_of_y(y))
            r = {'c_w6': c, 'theta_star_w6': th, 'compare_theory_tex': _cmp(c, HAND_ROOT[q][y])}
            key = f'{q},{y}'
            if y == 0.0:
                vi = wc[str(q)]['v_star_w_infinity']
                if vi is not None:
                    r['c_w_infinity'] = vi
                    r['theta_star_w_infinity'] = wc[str(q)]['s_star_w_infinity']
                    r['w_infinity_route'] = wc[str(q)]['w_infinity_route']
            elif key in ext:
                e = ext[key]
                r['c_w_infinity'] = e['c_inf']
                r['c_w_infinity_err'] = e['c_err']
                r['theta_star_w_infinity'] = e['th_inf']
                r['w_infinity_route'] = ('results/cw/ext.json: ' + ('Aitken delta^2 on w = 6..10 (w = 10 via local polynomial)'
                                         if q == 2 else 'w = 8 value (w = 5..8 agree to 1e-8)'))
                if 'c_w' in e:
                    r['c_by_window'] = e['c_w']
            if y == 1.0:
                r['compare_theta_star_1_diag_path_tight'] = _cmp(th, HAND_THETA1[q])
            rrows[str(y)] = r
        root[str(q)] = {'s_star_w6': float(G.s0), 'compare_s_star_theory_tex': _cmp(float(G.s0), HAND_S[q]),
                        'window_chain_vstar_block': wc[str(q)], 'rows': rrows}
        for y in R3_YS:
            if y == 0.0:
                c_corr, th_corr = float(G.vstar + G.m), 0.0
                c_fm, th_fm = (float(v) for v in G.leaf_fm(0.0))
            else:
                c_corr, th_corr = (float(v) for v in G.leaf_corr(y))
                c_fm, th_fm = (float(v) for v in G.leaf_fm(y))
            lrows[str(y)] = {'c_leaf_w6': c_corr, 'theta_star_w6': th_corr,
                             'c_leaf_first_moment_only_w6': c_fm,
                             'formula': ('v* + c(y - ln2)' if y < LN2 else '2 c((y - ln2)/2)'),
                             'compare_theory_tex': _cmp(c_corr, HAND_LEAF[q][y])}
        leaf[str(q)] = {'c_leaf_0_equals_vstar_plus_m': float(G.vstar + G.m), 'rows': lrows}

    # theta*(1) as its own block (all q)
    theta1 = {str(q): {'theta_star_1_w6': root[str(q)]['rows']['1.0']['theta_star_w6'],
                       'compare_diag_path_tight': root[str(q)]['rows']['1.0']['compare_theta_star_1_diag_path_tight']}
              for q in Gs}

    # Bath depth (q = 2 matters; q = 4 <= 0.05%).
    D1 = scen['D1 (cw_ext)']; DI = scen['D->inf (additive extrap)']
    bath = {
        'status': 'EXTRAPOLATION (additive in D from D = 1, 2, 3; stated uncertainty +-0.01, diag_path_tight.md sec. 1), not a converged D -> infinity limit',
        'source': 'results/cw/scen.json (cw_depth.py); fit_depth_all.txt',
        'note': 'c is not monotone in D at q = 2, y = 0.25: 6.507, 6.421, 6.453 at D = 1, 2, 3 (D = 2 value is at w = 5, D = 3 at w = 3 plus a window correction)',
        'q2_D_infinity': {'c(0.25)': DI['2,0.25']['c'], 'theta_star(0.25)': DI['2,0.25']['th'],
                          'c(0.5)': DI['2,0.5']['c'], 'theta_star(0.5)': DI['2,0.5']['th'],
                          'rel_change_vs_D1_pct': {'0.25': 100 * (DI['2,0.25']['c'] / D1['2,0.25']['c'] - 1),
                                                   '0.5': 100 * (DI['2,0.5']['c'] / D1['2,0.5']['c'] - 1)}},
        'q4_D_infinity': {'c(0.25)': DI['4,0.25']['c'], 'c(0.5)': DI['4,0.5']['c'],
                          'rel_change_vs_D1_pct': {'0.25': 100 * (DI['4,0.25']['c'] / D1['4,0.25']['c'] - 1),
                                                   '0.5': 100 * (DI['4,0.5']['c'] / D1['4,0.5']['c'] - 1)}},
        'scenarios_as_stored': scen,
        'consequence': 'q = 2 c values in this file (D = 1) carry about 1% model uncertainty; 0.5-1.4% below D = 1 for the D -> infinity estimate',
    }

    # Exact (E) finite-h increments, leaf and root (leaf_theory.py `exact`), small h only.
    UW = LT.UW
    exact = {}
    for q in (2, 3, 4):
        G = Gs[q]
        mleaf = UW.LEAF_M[q]
        for y in (0.25, 0.5, 1.0, 2.0):
            tl, tr = {}, {}
            for h in (2, 3):
                n = 2 ** (h + 1) - 1
                te, ee = UW.load_exact(q, n, mleaf[n]); tl[h] = UW.cross(te, ee, np.exp(-y * h))
            for h in (2, 3, 4):
                n = 2 ** (h + 1) - 1
                te, ee = UW.load_exact(q, n, 0); tr[h] = UW.cross(te, ee, np.exp(-y * h))
            cl = float(G.leaf_corr(y)[0]); c = float(G.c_of_y(y)[0])
            exact[f'{q},{y}'] = {
                'leaf_increment_h2_to_3': float(tl[3] - tl[2]), 'c_leaf_w6': cl,
                'leaf_increment_over_c_leaf': float((tl[3] - tl[2]) / cl),
                'root_increment_h2_to_3': float(tr[3] - tr[2]), 'root_increment_h3_to_4': float(tr[4] - tr[3]),
                'c_w6': c, 'root_increment_h3_to_4_over_c': float((tr[4] - tr[3]) / c)}

    # Leaf-probe MC (results/leaf_path/table_all.txt) and count_tv validation lines.
    blocks, secant = _parse_leaf_table(os.path.join(RESULTS, 'leaf_path', 'table_all.txt'))
    leaf_mc = {f'{q},{y}': b for (q, y), b in blocks.items()}
    for sct in secant:
        c_corr = leaf[str(sct['q'])]['rows'][str(sct['y'])]['c_leaf_w6']
        sct['c_leaf_w6_recomputed'] = c_corr
        sct['cover_pct_below_recomputed'] = 100 * (1 - sct['cover_slope'] / c_corr)
        sct['bestTV_pct_below_recomputed'] = 100 * (1 - sct['bestTV_slope'] / c_corr)

    import re
    tvval = []
    for line in open(os.path.join(RESULTS, 'count_tv', 'analysis.txt')):
        m = re.match(r'q=(\d+) h=(\d+) y=([\d.]+) N=(\d+)\s+leaf-set ([\d.]+)\+-([\d.]+) .*all-set ([\d.]+)\+-([\d.]+)', line)
        if m:
            g = m.groups()
            tvval.append({'q': int(g[0]), 'h': int(g[1]), 'y': float(g[2]), 'N': int(g[3]),
                          'TV_leaf_count_over_exact_eps': float(g[4]), 'se_leaf': float(g[5]),
                          'TV_all_site_over_exact_eps': float(g[6]), 'se_all': float(g[7])})

    obj = {
        'family': 'graphs/tree',
        'notion': 'additive_strong',
        'regime': 'R3: eps = n^(-y/ln2) = e^(-y h), h = log2 n, y fixed',
        'generated_by': 'families/graphs/tree/reference_emit.py (emit_addstrong_r3)',
        'law': 'T/(n-1) = c(y) log2 n - O(ln log n); c(y) = inf_{theta>0} [ln2 + y + L(theta)]/theta, equivalently '
               'sup_theta[theta c - L(theta)] - ln2 = y with maximiser theta*(y); L(theta) = ln rho(theta) is the window-chain '
               'per-edge cumulant generating function (prediction_s.py); y -> 0 gives v* = c(0), s* = theta*(0). '
               'Leaf probe: c_leaf(y) = v* + c(y - ln2) for y < ln2, 2 c((y - ln2)/2) for y >= ln2; c_leaf(0) = v* + m.',
        'epistemic_status': {
            'root_c_and_leaf_c': 'DERIVED given the window chain (no fitted constants). RECOMPUTED here from the stored '
                'L(theta) grids, not copied from prose. w = 6 window everywhere; w -> infinity where stored (see c_w_infinity).',
            'window_convergence': 'q = 2: w = 6 values are 0.014-0.026% below the w -> infinity limit at y = 0.25, 0.5 (c_by_window); '
                'q = 4 converged to 5 digits by w = 5. Leaf c has w = 6 only.',
            'bath_depth': 'D = 1 throughout; q = 2 carries ~1% model uncertainty (bath_depth block, an extrapolation).',
            'monte_carlo': 'MC of the true dynamics; cover time confirms root c(y) to 1-3% for h <= 11, secant slopes rising from below.',
            'exact': 'E: exact finite-h increments (h = 2..4 only).',
            'log_correction': 'OPEN: exponent of the ln log n correction not established (diag_path_tight.md sec. 7-8).'},
        'validity_range': {'theta_star_below_mu': 'y < 4.35 (q = 3), y < 3.82 (q = 4) (L grid edge y_edge); q = 2: window tail rate below mu for w >= 5, no edge at finite y (y_edge = 283 at w = 6)'},
        'sources': [
            'families/graphs/tree/diag_path_tight.md',
            'families/graphs/tree/leaf_theory.py (Law class: Legendre transform of results/diag_path/L_q{q}_w6.npz)',
            'families/graphs/tree/results/diag_path/L_q{2,3,4}_w6.npz',
            'families/graphs/tree/results/cw/ext.json, leg.json, scen.json',
            'families/graphs/tree/results/leaf_path/table_all.txt',
            'families/graphs/tree/results/count_tv/analysis.txt',
            'families/graphs/tree/results/cover_mc/G_q*_h*_s*.npy',
            'families/graphs/tree/theory.tex (hand-typed numbers, comparison only)'],
        'y_grid': list(R3_YS),
        'root_c': root,
        'leaf_c': leaf,
        'theta_star_at_y1': theta1,
        'bath_depth': bath,
        'mc_validation': {
            'root_cover_time': {
                'description': 'ring time t at which P(cover > t) = eps/2, eps = e^(-y h), per height h (cover_mc.py samples), and 3-level secant slopes vs the recomputed c(y). Slopes rise toward c(y) from below.',
                'by_q_y': _root_cover_mc(Gs)},
            'leaf_cover_time_and_TV': {
                'description': 'leaf probe, table_all.txt: t_cover and best count-statistic TV time per height; secant slopes vs recomputed c_leaf (percent below recomputed in *_pct_below_recomputed).',
                'by_q_y': leaf_mc, 'secant_slopes': secant},
            'tv_leaf_count_vs_exact_eps': {
                'description': 'count_tv.py: TV of the identity-leaf count (rigorous lower bound on eps) divided by exact eps, h = 2..4',
                'rows': tvval}},
        'exact_finite_h': {'description': 'leaf_theory.py exact: increments of the exact crossing time (additive error eps = e^(-y h)) between small heights, against c_leaf and c', 'by_q_y': exact},
        'retired': 'The c(q) = 2(q^2+1)/(q^2-1) + ln2/mu(q) heuristic is retired (see walk_fpp.json c_q_status).',
    }
    _write('addstrong_r3.json', obj)


# ---------------------------------------------------------------------------
# 4b. notions.json
# ---------------------------------------------------------------------------

# Same-sign slow mode (lam1, f1(0), E|f1|) per (n,q), copied verbatim from
# /tmp/same_slowmode_run.log (same_slowmode.py's own stdout; the JSON write
# crashed downstream of these lines, so the log is the source of record --
# same_slowmode.md's tables are a rounded subset of this).
SLOWMODE_LOG = [
    (7, 2, 0.942623, 1.18235, 0.88776), (11, 2, 0.966152, 1.55318, 0.87945),
    (15, 2, 0.976210, 1.85773, 0.88364), (19, 2, 0.981448, 1.86777, 0.88286),
    (23, 2, 0.984759, 1.71554, 0.88492), (27, 2, 0.987070, 1.72579, 0.88700),
    (31, 2, 0.988744, 1.56075, 0.88555), (16, 2, 0.977813, 1.93256, 0.88000),
    (20, 2, 0.982379, 1.81248, 0.88466), (24, 2, 0.985436, 1.79851, 0.88275),
    (7, 3, 0.909198, 1.53429, 0.85067), (15, 3, 0.960595, 1.69027, 0.85450),
    (23, 3, 0.974910, 1.59099, 0.85217), (31, 3, 0.981590, 1.49056, 0.84929),
    (7, 4, 0.889245, 1.65489, 0.84257), (15, 4, 0.952028, 1.57758, 0.82823),
    (23, 4, 0.969469, 1.53259, 0.82722), (31, 4, 0.977609, 1.48752, 0.82606),
]

# same_band.md table (a): N_band/W_band, |gap_k-mu|<=0.15, mu=gap_1. Only 5
# (n,q) rows exist (same_band.py runs).
BAND_TABLE = [
    (15, 2, 0.333, 2, 7.54), (19, 2, 0.334, 5, 10.92), (23, 2, 0.335, 4, 14.21),
    (15, 4, 0.672, 2, 12.42), (23, 4, 0.672, 4, 21.05),
]

NOTIONS_EPS = ('0.1', '0.01', '0.001')
SAME_NOTIONS = ('anticoncentration', 'additive_weak', 'relative_weak')
STRONG_NOTIONS = ('additive_strong', 'relative_strong')


def emit_notions():
    dense = _load(os.path.join(RESULTS, 'notions', 'notions_all.json'))
    task2 = _load(os.path.join(RESULTS, 'notions', 'task2_same_sign_extra.json'))
    task3 = _load(os.path.join(RESULTS, 'notions', 'task3_relative_strong_extra.json'))
    addstrong = _load(os.path.join(OUT, 'addstrong.json'))

    # crossings, keyed by (q, n): eps -> T for each notion, plus route/argmax
    # flags carried per row where the source has them.
    rows = {}

    def _row(q, n, route):
        return rows.setdefault((q, n), {'q': q, 'n': n, 'route': route})

    # -- dense route (n=4..10 q=2, n=4..8 q=3): additive_strong and
    # relative_strong (= 'measurable_strong'/'relative_strong' keys) come
    # from here too, since the dense run has every notion.
    for r in dense['dense']:
        q, n = r.get('q', 2), r['n']
        row = _row(q, n, 'dense')
        c = r['crossing']
        for notion in SAME_NOTIONS + STRONG_NOTIONS:
            src_key = notion if notion in c else None
            if src_key is None:
                continue
            row[notion] = {e: c[src_key].get(e) for e in NOTIONS_EPS}

    # -- task2: same-sign lumped extra, n=11..31 (q=2), n=7,11,15,23,31 (q=3,4)
    for r in task2:
        q, n = r['q'], r['n']
        row = _row(q, n, 'lumped_same_sign_extra')
        c = r['crossing']
        for notion in SAME_NOTIONS:
            if notion in c:
                row[notion] = {e: c[notion].get(e) for e in NOTIONS_EPS}
        row['relative_weak_argmax_is_query_orbit'] = r.get('relative_weak_argmax_is_query_orbit')

    # -- task3: mixed-sector orbit-max strong notions, n=11..24 (q=2 only)
    for r in task3:
        q, n = r['q'], r['n']
        row = _row(q, n, 'lumped_mixed_strong_extra')
        c = r['crossing']
        if 'additive_strong' in c:
            row['additive_strong'] = {e: c['additive_strong'].get(e) for e in NOTIONS_EPS}
        if 'relative_strong_orbit_max' in c:
            row['relative_strong'] = {e: c['relative_strong_orbit_max'].get(e) for e in NOTIONS_EPS}
        row['argmax_orbit_is_query_row_orbit'] = r.get('argmax_orbit_is_query_row_orbit')
        row['argmax_site_role'] = r.get('argmax_site_role')
        row['argmax_site_depth'] = r.get('argmax_site_depth')

    # -- addstrong.json shape_lumped, mixed sector, n=25..33: additive_strong
    # at eps=1e-3 only (that's the single eps the upstream sweep stored).
    for r in addstrong['shape_lumped']:
        if r['sector'] != 'mixed' or r['n'] < 25:
            continue
        row = _row(2, r['n'], 'shape_lumped_tail')
        row.setdefault('additive_strong', {})['0.001'] = r.get('T_reach_max_over_single_zero_sites')
        row['additive_strong_complete'] = r.get('complete')

    argmax_facts = {
        'relative_weak_attained_at_all_zero_orbit': 'True except n=12 (task2_same_sign_extra.json '
            "relative_weak_argmax_is_query_orbit field; the all-zero row IS the query row here)",
        'relative_strong_attained_at_query_row_orbit': True,
        'relative_strong_argmax_role': 'leaf (constant across n=11..24, task3_relative_strong_extra.json '
            'argmax_site_role); argmax_orbit_is_all_zero is constant False; depth does not track '
            'log2(n) cleanly (same_band.md notes non-monotonic depths, mostly 3)',
    }

    slowmode = [{'n': n, 'q': q, 'lambda1': lam1, 'f1_0': f0, 'Eabs_f1': eab}
                for (n, q, lam1, f0, eab) in SLOWMODE_LOG]
    slow_by_nq = {(n, q): (lam1, f0, eab) for (n, q, lam1, f0, eab) in SLOWMODE_LOG}

    band = [{'n': n, 'q': q, 'mu': mu, 'N_band': nb, 'W_band': wb}
            for (n, q, mu, nb, wb) in BAND_TABLE]

    # derived: rank-1 amplitudes and A_eff = eps*lam1^-T at eps=1e-3, per
    # notion, at the (n,q) where both a slowmode row and a crossing T(1e-3)
    # exist.
    derived = []
    eps3 = 1e-3
    for (n, q), (lam1, f0, eab) in sorted(slow_by_nq.items()):
        row = rows.get((q, n))
        d = {'n': n, 'q': q, 'lambda1': lam1,
             'rank1_anti_amp': f0 ** 2, 'rank1_add_amp': f0 * eab,
             'A_eff': {}}
        if row is not None:
            for notion in SAME_NOTIONS + STRONG_NOTIONS:
                T = row.get(notion, {}).get('0.001') if isinstance(row.get(notion), dict) else None
                if T is not None:
                    d['A_eff'][notion] = eps3 * lam1 ** (-T)
        derived.append(d)

    obj = {
        'family': 'graphs/tree',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'sources': [
            'families/graphs/tree/results/notions/notions_all.json (dense route)',
            'families/graphs/tree/results/notions/task2_same_sign_extra.json (lumped same-sign extra)',
            'families/graphs/tree/results/notions/task3_relative_strong_extra.json (lumped mixed strong extra)',
            'families/graphs/tree/reference/addstrong.json (shape_lumped tail, n=25..33, additive_strong eps=1e-3 only)',
            '/tmp/same_slowmode_run.log (same-sign slow mode lam1,f1(0),E|f1| per (n,q))',
            'families/graphs/tree/same_band.md (band table (a), N_band/W_band)',
        ],
        'notions_eps_grid': [float(e) for e in NOTIONS_EPS],
        'notion_key_note': 'additive_weak == measurable_weak; relative_strong (task3 field '
            "'relative_strong_orbit_max') is the mixed-sector orbit-max readout",
        'crossings': [rows[k] for k in sorted(rows, key=lambda k: (k[0], k[1]))],
        'argmax_facts': argmax_facts,
        'slowmode': slowmode,
        'band': band,
        'derived': derived,
    }
    _write('notions.json', obj)


# ---------------------------------------------------------------------------
# 4. spectral.json
# ---------------------------------------------------------------------------

def emit_spectral():
    spec_dir = os.path.join(RESULTS, 'spectral')
    per_file = []
    if os.path.isdir(spec_dir):
        for fn in sorted(os.listdir(spec_dir)):
            if not fn.endswith('.json'):
                continue
            d = _load(os.path.join(spec_dir, fn))
            modes0 = d.get('modes', [{}])[0] if d.get('modes') else {}
            per_file.append({
                'n': d.get('n'), 'sector': d.get('sector'), 'site': d.get('site'),
                'arpack_eigs_top4': d.get('arpack_eigs', [])[:4],
                'modes0_contrib_l1': modes0.get('contrib_l1'),
                'source': f'results/spectral/{fn}',
            })

    ps = _load(os.path.join(RESULTS, 'pattern_series.json'))
    series_rows = []
    for key, rows in ps['series'].items():
        for r in rows:
            series_rows.append({
                'series': key, 'n': r.get('n'),
                'lambda1': r.get('lambda1'),
                'T_rank1': r.get('T_rank1'),
                'T_exact': r.get('T_exact'),
                'r_needed': r.get('r_needed'),
            })

    obj = {
        'family': 'graphs/tree',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'sources': [
            'families/graphs/tree/results/spectral/*.json',
            'families/graphs/tree/results/pattern_series.json',
        ],
        'per_site': per_file,
        'pattern_series': series_rows,
    }
    _write('spectral.json', obj)


# ---------------------------------------------------------------------------
# 5. amplitude.json -- exact rank-1 (R1) amplitude ln A1, complete binary
#    (q=2) and ternary (q=3) trees, root and deepest-leaf normalisations.
#    Route A = full enumeration (n<=15); Route B = Stab(v)-lumped two-pass
#    Lanczos (n=23,24,31), converged (resid column) unless noted.
# ---------------------------------------------------------------------------

def emit_amplitude():
    import math

    def _try(path):
        p = os.path.join(RESULTS, path)
        return _load(p) if os.path.exists(p) else None

    rows = []

    # q=2 complete/incomplete trees, n=7,11,15 (Route A, full enumeration).
    for n in (7, 11, 15):
        d = _try(f'mn_exact/route_a_n{n}.json')
        if d is None:
            continue
        rows.append({
            'q': 2, 'n': n, 'route': 'A_full_enumeration',
            'A1_root': d.get('A1_root'), 'A1_leaf': d.get('A1_leaf'),
            'ln_A1_root': math.log(d['A1_root']) if d.get('A1_root') else None,
            'ln_A1_leaf': d.get('ln_A1_leaf'),
            'source': f'results/mn_exact/route_a_n{n}.json',
        })

    # q=2, n=23 (Route B, both root and leaf in one file).
    d = _try('mn_exact/route_b_n23.json')
    if d is not None:
        rows.append({
            'q': 2, 'n': 23, 'route': 'B_lumped_lanczos',
            'status': d.get('status'),
            'A1_root': d.get('A1_root'), 'A1_leaf': d.get('A1_leaf'),
            'ln_A1_root': math.log(d['A1_root']) if d.get('A1_root') else None,
            'ln_A1_leaf': d.get('ln_A1_leaf'),
            'source': 'results/mn_exact/route_b_n23.json',
        })

    # q=2, n=24 and n=31 (Route B, separate root/leaf lanczos files).
    for n in (24, 31):
        rt = _try(f'mn_exact/lanczos_n{n}_root.json')
        lf = _try(f'mn_exact/lanczos_n{n}_leaf.json')
        if rt is None and lf is None:
            continue
        row = {'q': 2, 'n': n, 'route': 'B_lumped_lanczos'}
        if rt is not None:
            row['A1_root'] = rt.get('A1_v')
            row['ln_A1_root'] = math.log(rt['A1_v']) if rt.get('A1_v') else None
            row['root_resid'] = rt.get('resid')
        if lf is not None:
            row['A1_leaf'] = lf.get('A1_v')
            row['ln_A1_leaf'] = math.log(lf['A1_v']) if lf.get('A1_v') else None
            row['leaf_resid'] = lf.get('resid')
        row['source'] = [p for p, ok in
                          ((f'results/mn_exact/lanczos_n{n}_root.json', rt),
                           (f'results/mn_exact/lanczos_n{n}_leaf.json', lf))
                          if ok is not None]
        rows.append(row)

    # q=3 leaf, n=7,15 (Route A, mn_arity.py) and n=31 (Route B lanczos,
    # root/leaf disagree ~29% on N per mn_arity_tight.md -- both kept).
    for n in (7, 15):
        d = _try(f'mn_arity/route_a_q3_n{n}.json')
        if d is None:
            continue
        rows.append({
            'q': 3, 'n': n, 'route': 'A_full_enumeration',
            'A1_root': d.get('A1_root'), 'A1_leaf': d.get('A1_leaf'),
            'ln_A1_root': math.log(d['A1_root']) if d.get('A1_root') else None,
            'ln_A1_leaf': d.get('ln_A1_leaf'),
            'source': f'results/mn_arity/route_a_q3_n{n}.json',
        })

    rt = _try('mn_arity/lanczos_d2_q3_n31_root.json')
    lf = _try('mn_arity/lanczos_d2_q3_n31_leaf.json')
    if rt is not None or lf is not None:
        row = {'q': 3, 'n': 31, 'route': 'B_lumped_lanczos',
               'note': 'root/leaf N estimates disagree ~29% at this point (mn_arity_tight.md); both kept, value uncertain'}
        if rt is not None:
            row['A1_root'] = rt.get('A1_v')
            row['ln_A1_root'] = math.log(rt['A1_v']) if rt.get('A1_v') else None
            row['root_resid'] = rt.get('resid')
        if lf is not None:
            row['A1_leaf'] = lf.get('A1_v')
            row['ln_A1_leaf'] = math.log(lf['A1_v']) if lf.get('A1_v') else None
            row['leaf_resid'] = lf.get('resid')
        row['source'] = [p for p, ok in
                          (('results/mn_arity/lanczos_d2_q3_n31_root.json', rt),
                           ('results/mn_arity/lanczos_d2_q3_n31_leaf.json', lf))
                          if ok is not None]
        rows.append(row)

    obj = {
        'family': 'graphs/tree',
        'notion': 'additive_strong_R1_amplitude',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'law': 'eps(T) -> A1(v)*lambda1^T exactly (no fitted 1/2 factor); '
               'A1(v) = |f_1(v)| * E_pi|f_1|, f_1 the unit-pi-norm slow-mode '
               'eigenfunction (amp_reconcile_tight.md)',
        'growth_law_status': 'OPEN: q=2 root/leaf per-doubling increments of '
            'ln A1 are still growing at n=31 (three points fit a*h^2, n^0.3, '
            'or a slowly-saturating a*h); q=3 leaf increments are nearly '
            'constant, supporting a*log2(n) with a~3.8 at q=3. The earlier '
            '"ln A ~ 3.8 ln n" statement (spectral.py rank-1 Ritz modes, '
            '60-step unconverged Krylov) does not hold: mn_exact_tight.md, '
            'mn_arity_tight.md, amp_reconcile_tight.md.',
        'incomplete_tree_argmax': 'On incomplete trees (n=11,23,24) the '
            'max-A1 site is a shallow-side leaf, not the deepest leaf '
            '(n=23 site 11: A1=13285; n=24 site 12: A1=20317); only complete '
            'trees (n=7,15,31) form a clean scaling sequence.',
        'sources': [
            'families/graphs/tree/mn_exact_tight.md',
            'families/graphs/tree/amp_reconcile_tight.md',
            'families/graphs/tree/mn_arity_tight.md',
            'families/graphs/tree/results/mn_exact/*.json',
            'families/graphs/tree/results/mn_arity/*.json',
        ],
        'rows': rows,
    }
    _write('amplitude.json', obj)


# ---------------------------------------------------------------------------

def load(name):
    """Loader for downstream code: reference_emit.load('mu_series') etc."""
    path = os.path.join(OUT, f'{name}.json')
    return _load(path)


if __name__ == '__main__':
    t0 = time.time()
    if '--notions-only' in sys.argv:
        emit_notions()
    elif '--vstar-only' in sys.argv:
        emit_vstar()
    elif '--mu-only' in sys.argv:
        emit_mu_series()
    elif '--r3-only' in sys.argv:
        emit_addstrong_r3()
    else:
        emit_mu_series()
        shape_rows = emit_addstrong()
        emit_walk_fpp(shape_rows)
        emit_vstar()
        emit_addstrong_r3()
        emit_spectral()
        emit_notions()
        emit_amplitude()
    print(f'done in {time.time() - t0:.1f}s')
