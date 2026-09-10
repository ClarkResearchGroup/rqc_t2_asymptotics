#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""" Generate notions.md from results/notions/notions_all.json,
results/shape_lumped_merged.json and results/pattern_series.json.
Run after notions_run.py finishes (or partially finishes -- it reads
whatever checkpoint is on disk). """
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')


def load(name):
    with open(os.path.join(RES, name)) as f:
        return json.load(f)


def fmt(x, nd=2):
    if x is None:
        return '--'
    return f'{x:.{nd}f}'


def mu_n_series(pattern_series, ns):
    """gap_mu_n from pattern_series.json's same/all_zero series, linearly
    extrapolated (fit over n>=21) for any n in `ns` not present on disk --
    gap_mu_n plateaus near n>=20, so this is a mild extrapolation."""
    s = pattern_series['series']['same/all_zero']
    mu = {r['n']: r['gap_mu_n'] for r in s}
    missing = [n for n in ns if n not in mu]
    if missing:
        fit_ns = [n for n in mu if n >= 21]
        fit_ys = [mu[n] for n in fit_ns]
        nmean = sum(fit_ns) / len(fit_ns)
        ymean = sum(fit_ys) / len(fit_ys)
        num = sum((n - nmean) * (y - ymean) for n, y in zip(fit_ns, fit_ys))
        den = sum((n - nmean) ** 2 for n in fit_ns)
        slope = num / den
        intercept = ymean - slope * nmean
        for n in missing:
            mu[n] = slope * n + intercept
    return mu


def main():
    na = load(os.path.join('notions', 'notions_all.json'))
    merged = load('shape_lumped_merged.json')
    pattern_series = load('pattern_series.json')
    t2 = load(os.path.join('notions', 'task2_same_sign_extra.json'))
    t3 = load(os.path.join('notions', 'task3_relative_strong_extra.json'))
    t2_by = {(r['n'], r.get('q', 2)): r for r in t2}
    t3_by = {r['n']: r for r in t3}
    rows_by = {}
    for r in merged['rows']:
        rows_by.setdefault((r['n'], r['sector']), r)

    # na['dense'] holds both q=2 and q=3 rows (notions_run.py runs q=3 at
    # small n too); keying by n alone let the q=3 n<=8 rows clobber the q=2
    # ones since q=3 is appended after q=2 in the list. §1's table is q=2
    # only, so filter to q=2 before collapsing to a dict.
    dense = {r['n']: r for r in na['dense'] if r.get('q', 2) == 2}
    ns_dense = sorted(dense)

    out = []
    out.append('# `graphs/tree`: depth-to-eps for every convergence notion\n')
    out.append(
        'A1 (sector collapse, strong notions): licensed True, `[D]`, same '
        'argument as every `edge_averaged` graphs/* cell -- one random edge '
        'per layer i.i.d., so the layer word is trivially a palindrome.\n')

    out.append('## 1. Dense route (n = 4..%d, q = 2), [V]\n' % max(ns_dense))
    out.append(
        'Full `2^n x 2^n` propagation, both sectors, `notions_at_depth` '
        'every depth. `n = 11..14` **not attempted**: row/pair functionals '
        'cost `O(4^n)`/depth and the strong notions need `O(n^2)` extra '
        'depth, projected an order of magnitude past the 600s cap (n=13,14 '
        'also cost 1.1-4.3 GB/sector). Lumped route substitutes at these n '
        '(§3).\n')

    out.append('### T(eps) at q=2, dense route (full T(1e-1/1e-2/1e-3) in '
               '`results/notions/notions_n{n}_q2.json`)\n')
    notions_order = ['anticoncentration', 'additive_weak', 'additive_strong',
                     'relative_weak', 'relative_strong']
    header = '| n | ' + ' | '.join(f'{k}(1e-3)' for k in notions_order) + ' |'
    out.append(header)
    out.append('|---' * (1 + len(notions_order)) + '|')
    for n in ns_dense:
        r = dense[n]
        cells = [str(n)]
        for k in notions_order:
            c = r['crossing'].get(k, {})
            cells.append(fmt(c.get('0.001'), 1))
        out.append('| ' + ' | '.join(cells) + ' |')
    out.append('')

    strong_sectors = set()
    argmax_by_n = {}
    for n in ns_dense:
        diag = dense[n].get('diag_at_1em3', {})
        strong_sectors.add(diag.get('additive_strong', {}).get('strong_sector_additive'))
        strong_sectors.add(diag.get('relative_strong', {}).get('strong_sector_relative'))
        argmax_by_n[n] = diag.get('additive_weak', {}).get('arg_additive_same', '--')
    out.append(f'Sector (both strong notions, every n above): **'
               f'{", ".join(sorted(s for s in strong_sectors if s))}**. Weak '
               'notions are same-sign only (no sector choice). '
               f'`additive_weak` argmax label by n: '
               + ', '.join(f'n={n}:{argmax_by_n[n]}' for n in ns_dense) + '.\n')

    out.append('### Gate vs `results/shape_lumped_merged.json`\n')
    out.append('| n | additive_strong dense | max-over-single-zero (lumped) | '
               'match | additive_weak dense | all-zero row (lumped) | match |')
    out.append('|---|---|---|---|---|---|---|')
    for g in na['gate']:
        if g.get('q') != 2:
            continue                   # shape_lumped_merged.json is q=2 only
        out.append(
            f"| {g['n']} | {fmt(g.get('additive_strong_dense'))} | "
            f"{fmt(g.get('additive_strong_lumped_max_single_zero'))} | "
            f"{g.get('additive_strong_match')} | "
            f"{fmt(g.get('additive_weak_dense'))} | "
            f"{fmt(g.get('additive_weak_lumped_all_zero'))} | "
            f"{g.get('additive_weak_match')} |")
    out.append('')
    out.append(
        'Where `additive_weak_match` is False: the weak notion is a '
        'same-sector max over ALL query rows, and is not the all-zero row '
        'at small n -- the argmax label it actually reads is above.\n')

    out.append('## 2. Rate and amplitude\n')
    out.append(
        '`1-lambda_1` (one-period subdominant modulus) vs `mu_n/(n-1)` '
        '(`gap_mu_n` in `results/pattern_series.json`) -- exact match at '
        'every n below to 4 digits. `ln A(n) = ln(eps) + T(eps)*ln(1/'
        'lambda_1)`, eps=1e-3.\n')
    header = ('| n | 1-lambda_1 | mu_n/(n-1) | ' + ' | '.join(notions_order)
              + ' |')
    out.append(header)
    out.append('|---' * (3 + len(notions_order)) + '|')
    for rec in na.get('rate_amplitude', []):
        cells = [str(rec['n']), fmt(rec['rate_1_minus_lambda1'], 4),
                fmt(rec.get('mu_n_over_n_minus_1'), 4)]
        for k in notions_order:
            cells.append(fmt(rec.get(f'lnA_{k}'), 3))
        out.append('| ' + ' | '.join(cells) + ' |')
    out.append('')
    out.append('ln A per doubling (n -> 2n): ' + '; '.join(
        f"{inc['n']}->{inc['n2']}: " + ', '.join(
            f'{k}={fmt(inc.get(f"lnA_{k}"), 2)}' for k in notions_order)
        for inc in na.get('lnA_per_doubling', [])) + '\n')

    import math
    t2_ns_q2 = sorted(n for (n, q) in t2_by if q == 2)
    mu = mu_n_series(pattern_series, t2_ns_q2)
    ln1e3 = math.log(1e3)

    def lnA_eff(n, notion):
        r = t2_by.get((n, 2))
        if r is None:
            return None
        T = r.get('crossing', {}).get(notion, {}).get('0.001')
        if T is None or n not in mu:
            return None
        return mu[n] * T / (n - 1) - ln1e3

    out.append('### Effective amplitude, extended (n = 11..31, q = 2)\n')
    out.append(
        '`ln A_eff(n) = mu_n*T(1e-3)/(n-1) - ln(1e3)`, `mu_n` = `gap_mu_n` '
        'from `pattern_series.json` (n=29-31 linearly extrapolated from '
        'n=21..28, where `mu_n` plateaus near 0.335-0.337). '
        'anticoncentration/additive_weak by n: ' + ' '.join(
            f'{n}:{fmt(lnA_eff(n, "anticoncentration"))}/'
            f'{fmt(lnA_eff(n, "additive_weak"))}'
            for n in [11, 15, 20, 25, 28, 31]) + '.\n')
    def lnA_delta(a, b, notion):
        va, vb = lnA_eff(a, notion), lnA_eff(b, notion)
        return None if va is None or vb is None else vb - va

    doublings = [(11, 22), (15, 30)]
    out.append('ln A_eff per doubling: ' + '; '.join(
        f'{a}->{b}: anti={fmt(lnA_delta(a, b, "anticoncentration"))} '
        f'addw={fmt(lnA_delta(a, b, "additive_weak"))}'
        for a, b in doublings) + '\n')

    out.append('## 3. Lumped route: n up to 31, q = 2, [V]\n')
    out.append(
        'Exact via `shape_lumped.py`\'s `Stab(v)`-orbit lumping (same-sign, '
        'all-zero query row). `additive_weak`/the strong-additive gate '
        'target reuse `results/shape_lumped_merged.json` (n=4..33 already '
        'on disk). `anticoncentration` and `relative_weak` (orbit-max '
        'readout `mass(o)/pi_mass(o)-1`, orbit size cancels so this is the '
        'exact label ratio) are new, added this task, cross-checked '
        'against dense n<=%d above.\n' % max(ns_dense))
    out.append('| n | additive_weak(1e-3) | anticoncentration(1e-3) | '
               'relative_weak(1e-3) |')
    out.append('|---|---|---|---|')
    for r in na.get('lumped_extra', []):
        c = r.get('crossing', {})
        note = ' (timed out, 550s)' if r.get('timed_out') else ''
        out.append(f"| {r['n']}{note} | "
                   f"{fmt(c.get('additive_weak', {}).get('0.001'))} | "
                   f"{fmt(c.get('anticoncentration', {}).get('0.001'))} | "
                   f"{fmt(c.get('relative_weak', {}).get('0.001'))} |")
    out.append('')
    out.append(
        'Not run: q=3,4 at n=15,23,31; n=17..31 besides the 5 above.\n')

    out.append(
        '## 4. Same-sign all-zero-row notions, extended (lumped route, '
        'n up to 31)\n')
    argmax_exceptions = [f'n={n},q={q}' for (n, q) in sorted(t2_by)
                        if not t2_by[(n, q)].get(
                            'relative_weak_argmax_is_query_orbit', True)]
    exc_note = ('True everywhere' if not argmax_exceptions else
               'True except ' + ', '.join(argmax_exceptions))
    out.append(
        'Same route as §3, extending q=2 to every n and adding q=3,4 at '
        'n=7,11,15,23,31. `relative_weak_argmax_is_query_orbit`: '
        + exc_note + '.\n')
    out.append('T(1e-3), q=2, n=11..31 (additive_weak/anticoncentration/'
               'relative_weak; n=30 timed out at 560s, crossing still '
               'valid):\n')

    def notion_str(r):
        c = r.get('crossing', {})
        return '/'.join(fmt(c.get(k, {}).get('0.001'))
                        for k in ['additive_weak', 'anticoncentration',
                                  'relative_weak'])

    line = []
    for n in t2_ns_q2:
        r = t2_by[(n, 2)]
        tag = f'{n}*' if r.get('timed_out') else str(n)
        line.append(f'{tag}:{notion_str(r)}')
    out.append(' '.join(line) + '\n')
    out.append('q=3,4 at n=7,11,15,23,31 (same order):\n')
    for q in [3, 4]:
        line = [f'{n}:{notion_str(t2_by[(n, q)])}'
               for n in [7, 11, 15, 23, 31] if (n, q) in t2_by]
        out.append(f'q={q}: ' + ' '.join(line) + '\n')

    out.append('## 5. Relative_strong orbit-max, mixed sector '
               '(n=11..24, q=2)\n')
    t3_ns = sorted(t3_by)
    all_zero_vals = {t3_by[n].get('argmax_orbit_is_all_zero') for n in t3_ns}
    query_orbit_vals = {t3_by[n].get('argmax_orbit_is_query_row_orbit')
                        for n in t3_ns}
    role_vals = {t3_by[n].get('argmax_site_role') for n in t3_ns}
    depths = [t3_by[n].get('argmax_site_depth') for n in t3_ns]
    out.append(
        f'Mixed-sector, argmax single-zero query row. argmax_orbit_is_'
        f'all_zero is constant ({sorted(all_zero_vals)[0] if len(all_zero_vals) == 1 else "varies"}); '
        f'argmax_orbit_is_query_row_orbit is constant '
        f'({sorted(query_orbit_vals)[0] if len(query_orbit_vals) == 1 else "varies"}); '
        f'argmax_site_role is always '
        f'{"leaf" if role_vals == {"leaf"} else "not always leaf"}. '
        f'argmax_site_depth by n (does not track log2(n) cleanly, '
        f'non-monotonic, mostly 3): ' + ' '.join(
            f'{n}:{d}' for n, d in zip(t3_ns, depths)) + '.\n')
    out.append('T(1e-3), n=11..24 (additive_strong/'
               'relative_strong_orbit_max):\n')
    line = []
    for n in t3_ns:
        r = t3_by[n]
        c = r.get('crossing', {})
        line.append(
            f"{n}:{fmt(c.get('additive_strong', {}).get('0.001'))}/"
            f"{fmt(c.get('relative_strong_orbit_max', {}).get('0.001'))}")
    out.append(' '.join(line) + '\n')

    skipped_ns = sorted({s['n'] for s in na.get('dense_skipped', [])
                        if s.get('route', 'dense_2n') == 'dense_2n'})
    if skipped_ns:
        out.append('## Skipped runs\n')
        out.append(f'- dense route, q=2, n={skipped_ns}: not attempted, cost '
                   'projected past the 600s cap (row/pair functionals '
                   'O(4^n)/depth, O(n^2) extra depth for the strong '
                   'notions; n=13,14 also 1.1-4.3 GB/sector). Lumped route '
                   '(§3) substitutes for the same-sign all-zero-row notions.')

    md = '\n'.join(out)
    words = len(md.split())
    p = os.path.join(HERE, 'notions.md')
    with open(p, 'w') as f:
        f.write(md + f'\n\n<!-- word count: {words} -->\n')
    print(f'wrote {p} ({words} words)')


if __name__ == '__main__':
    main()
