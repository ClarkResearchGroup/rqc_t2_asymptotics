"""Loaders that merge the 2026-10-16 exact data into the older exact series.

All depths: q = 2, 2*TVD = L1 units, crossing of the stored curve.  Returned as
{n: T}.  `strong` series for cycle / path / prism are `max over sectors` of the
stored single-row propagation (cycle, prism: probe row b = 2^n - 2; path: max
over the 'end' and 'middle' single-zero rows).  The probe row is certified as
the argmax only to n = 16 (all-label scan), so n > CERT_N points are exact AT
THAT ROW, not certified maxima; `is_row_only(n)` marks them.
"""
import glob
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = f'{ROOT}/families/graphs'
WK = f'{ROOT}/results/exact_weekend_2026-10-16'
OV = f'{ROOT}/results/overnight_2026-10-07/exact'
CERT_N = 16


def is_row_only(n):
    return n > CERT_N


def _old(paths):
    out = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        doc = json.load(open(p))
        for r in (doc['rows'] if isinstance(doc, dict) else doc):
            T = r.get('T_reach_0_001')
            if T is not None:
                out[r['n']] = max(out.get(r['n'], 0.0), T)
    return out


# Exact dense 2^n float64 T_reach(L1 = 1e-3) from the campus-cluster chain jobs of
# 2026-10-20/21, transcribed from families/graphs/<fam>/working_notes.md because
# the n >= 28 JSONs have not been fetched (`cluster/cc_fetch.sh`).  Same rows as
# the stored files: cycle probe row (mixed sector), path chain-end single-zero row.
# Path n >= 28 is the end row only (the middle row was not run), and n = 32 is
# still running.  A fetched JSON for the same (fam, row, n) is merged by max.
NOTES = {('cycle', 'probe'): {28: 1231.5, 30: 1390.0, 32: 1557.1},
         ('path', 'end'): {28: 2438.0, 30: 2755.8}}


def _new(fam, rows):
    out = {}
    files = (glob.glob(f'{WK}/{fam}_*_n*.json')
             + glob.glob(f'{G}/{fam}/results/exact_dense/**/{fam}_*_n*.json',
                         recursive=True))
    for f in files:
        d = json.load(open(f))
        if d['row'] in rows and d.get('T_reach_0_001'):
            out[d['n']] = max(out.get(d['n'], 0.0), d['T_reach_0_001'])
    for (f, row), vals in NOTES.items():
        if f == fam and row in rows:
            for n, T in vals.items():
                out[n] = max(out.get(n, 0.0), T)
    return out


def _merge(old, new):
    out = dict(old)
    out.update(new)          # no overlap in n; new extends
    return dict(sorted(out.items()))


def cycle_strong():
    return _merge(_old([f'{G}/cycle/results/exact_addstrong_check.json',
                        f'{OV}/exact_addstrong_cycle_n18.json']),
                  _new('cycle', {'probe'}))


def path_strong():
    return _merge(_old([f'{G}/path/results/exact_addstrong_check.json',
                        f'{OV}/exact_addstrong_check_n16.json']),
                  _new('path', {'end', 'middle'}))


def prism_strong():
    return _merge(_old([f'{G}/prism/results/exact_addstrong.json']),
                  _new('prism', {'probe'}))


def path_zero_rel(eps='0.01'):
    """Single-row (all-zero label, same sector) relative error crossing, n >= 17."""
    out = {}
    for f in glob.glob(f'{WK}/path_zero_same_n*.json'):
        d = json.load(open(f))
        out[d['n']] = d['T_reach_rel'][eps]
    return dict(sorted(out.items()))


def tree_strong():
    """additive_strong, complete over all site orbits, max over sectors."""
    out = {}
    doc = json.load(open(f'{G}/tree/results/shape_lumped_merged.json'))
    for r in doc['rows']:
        if r['complete'] and r['n'] <= 31:
            out[r['n']] = max(out.get(r['n'], 0.0), r['T_reach_truemax_candidates'])
    wk = json.load(open(f'{G}/tree/results/weekend_merged.json'))
    by = {}
    for r in wk['strong']:
        if r['complete']:
            by[r['n']] = max(by.get(r['n'], 0.0), r['T_reach_max'])
    for n, T in by.items():
        if n > 31:
            out[n] = T
    return dict(sorted(out.items()))


def tree_zero(notion='relative_weak', eps='0.01'):
    """All-zero row, same sector (exact; the argmax for these notions on the tree)."""
    out = {}
    for c in json.load(open(f'{G}/tree/reference/notions.json'))['crossings']:
        if c['q'] == 2 and notion in c:
            out[c['n']] = c[notion][eps]
    wk = json.load(open(f'{G}/tree/results/weekend_merged.json'))
    for r in wk['allzero']:
        out[r['n']] = r['crossing'][notion][eps]
    return dict(sorted(out.items()))


def star_strong(eps='0.001'):
    out = {}
    for f in glob.glob(f'{G}/star/results/strong_reach/n*_full_q2.json'):
        d = json.load(open(f))
        out[d['n']] = d[f'additive_strong@{eps}']
    return dict(sorted(out.items()))


def star_weak(notion='relative_weak', eps='0.01'):
    out = {}
    for f in glob.glob(f'{G}/star/results/weak_reach/n*_full_q2.json'):
        d = json.load(open(f))
        out[d['n']] = d[f'{notion}@{eps}']
    return dict(sorted(out.items()))
