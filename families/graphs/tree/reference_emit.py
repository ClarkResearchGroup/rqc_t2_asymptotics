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
        {'q': 2, 'mu': 0.3392, 'route': 'Aitken on the monotone n=15,31,63 wall-truncated sequence 0.3331, 0.3381, 0.3390 (mu_algebraic.md); the older 0.3363 used the non-monotone n=7,15,31 triple'},
        {'q': 3, 'mu': 0.55237, 'route': 'Aitken extrapolation (monotone, fast), wall_reformulation_notes.md line ~192'},
        {'q': 4, 'mu': 0.67173, 'route': 'Aitken extrapolation (monotone, fast), wall_reformulation_notes.md line ~192'},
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
MU_EXACT = {2: 0.3392, 3: 0.55237, 4: 0.67173, 8: 0.849707}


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

def load(name):
    """Loader for downstream code: reference_emit.load('mu_series') etc."""
    path = os.path.join(OUT, f'{name}.json')
    return _load(path)


if __name__ == '__main__':
    t0 = time.time()
    emit_mu_series()
    shape_rows = emit_addstrong()
    emit_walk_fpp(shape_rows)
    emit_spectral()
    print(f'done in {time.time() - t0:.1f}s')
