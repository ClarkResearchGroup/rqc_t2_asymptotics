"""Emit families/graphs/tree/reference/*.json — copies constants out of already
-computed results (no recomputation of exact/finite-n numbers), per
STYLE_RESULTS.md's "emit the table's constants; do not type them" rule. The
only numbers computed by *this* script are walk_fpp.json's first-passage-
percolation model outputs (Model A/B), which are cheap closed-form/ODE
evaluations, not re-diagonalizations of the exact operator.

Run: python reference_emit.py   (writes families/graphs/tree/reference/*.json)
"""
import json, math, os, sys, time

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
    # Series mu(q) = 1 - p - 2p^2 + c3 p^3 + c4 p^4 + O(p^5), p = q/(q^2+1).
    # c0..c2 exact (mu_closedform.md route, restated in mu_series.md's header
    # chain); c3, c4 from mu_series.md Route 3 (n=31/63 wall-truncation fit,
    # n-convergence saturated by n=31, quoted with the fit spread as error).
    coeffs = {
        'c0': {'value': 1, 'exact': True,
               'provenance': 'mu_closedform.md chain (wall_reformulation_notes.md subset/wall operator), mu = 1 - p - 2p^2 + O(p^3)'},
        'c1': {'value': -1, 'exact': True,
               'provenance': 'mu_closedform.md chain (wall_reformulation_notes.md subset/wall operator), mu = 1 - p - 2p^2 + O(p^3)'},
        'c2': {'value': -2, 'exact': True,
               'provenance': 'mu_closedform.md chain (wall_reformulation_notes.md subset/wall operator), mu = 1 - p - 2p^2 + O(p^3)'},
        'c3': {'value': 1.999, 'error': 0.001, 'exact': False,
               'provenance': 'mu_series.md Route 3 (mu_series_bign.py), wall-count-truncated fit at n=31 and n=63 (agree to 4 sig figs; n-convergence saturated by n=31); UNCONVERGED at n=7,15 (mu_series.py Route 1)'},
        'c4': {'value': -2.91, 'error': 0.07, 'exact': False,
               'provenance': 'mu_series.md Route 3 (mu_series_bign.py), wall-count-truncated fit at n=31 and n=63 (agree to 4 sig figs; n-convergence saturated by n=31); UNCONVERGED at n=7,15 (mu_series.py Route 1)'},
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

    obj = {
        'family': 'graphs/tree',
        'generated_by': 'families/graphs/tree/reference_emit.py',
        'sources': [
            'families/graphs/tree/mu_series.md',
            'families/graphs/tree/wall_reformulation_notes.md',
            'families/graphs/tree/results/q_sweep/q8_n23_mixed_spectral_site0.json',
            'families/graphs/tree/results/pattern_series.json',
        ],
        'p_definition': 'p = q / (q^2 + 1)',
        'series_form': 'mu(q) = c0 + c1*p + c2*p^2 + c3*p^3 + c4*p^4 + O(p^5)',
        'series_coeffs': coeffs,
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
        'c_q_definition': 'c(q) = 2(q^2+1)/(q^2-1) + ln2/mu(q)',
        'tail_rate_definition': '1 - 2p, p = q/(q^2+1)',
        'rows': rows,
    }
    _write('walk_fpp.json', obj)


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
    obj['sources'] = obj.get('sources', []) + ['families/graphs/tree/smoothing.py']

    _write('walk_fpp.json', obj)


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
    else:
        emit_mu_series()
        shape_rows = emit_addstrong()
        emit_walk_fpp(shape_rows)
        emit_spectral()
        emit_notions()
        emit_amplitude()
    print(f'done in {time.time() - t0:.1f}s')
