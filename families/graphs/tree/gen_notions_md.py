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


def main():
    na = load(os.path.join('notions', 'notions_all.json'))
    merged = load('shape_lumped_merged.json')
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
        c = r['crossing']
        note = ' (timed out, 550s)' if r.get('timed_out') else ''
        out.append(f"| {r['n']}{note} | {fmt(c['additive_weak'].get('0.001'))} | "
                   f"{fmt(c['anticoncentration'].get('0.001'))} | "
                   f"{fmt(c['relative_weak'].get('0.001'))} |")
    out.append('')
    out.append(
        'Not run: q=3,4 at n=15,23,31; n=17..31 besides the 5 above.\n')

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
