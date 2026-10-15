#!/usr/bin/env python3
"""
compare.py -- accuracy reached within fixed time budgets, old solvers vs fast/, q = 2, same
machine (group computer, single thread, niced).  Old: wall time 't' from their own logs
(results/old/*.log); new: CPU time minus the first checkpoint (one-time numba compile).
Errors are against the best values below (fast/ extrapolations).
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REF = dict(mu=0.3377740476307, nu2=0.406138403, w=2.09948, om=2.3408)
BUDGETS = (10, 30, 100, 300, 600)


def lines(fn):
    out = []
    for l in open(fn):
        l = l.strip()
        if l.startswith('{'):
            try:
                out.append(json.loads(l))
            except ValueError:
                pass
    return out


def best_within(rows, budget, tkey, vkey, ref):
    err = None
    for d in rows:
        if d[tkey] <= budget:
            v = d[vkey]
            v = v[0] if isinstance(v, list) else v
            e = abs(v - ref)
            err = e if err is None else min(err, e)
    return err


def table(name, rows, tkey, vkey, ref):
    errs = [best_within(rows, b, tkey, vkey, ref) for b in BUDGETS]
    print(f"{name:34s} " + " ".join('   --   ' if e is None else f"{e:8.1e}" for e in errs))


if __name__ == '__main__':
    R = os.path.join(HERE, 'results')
    print('error reached within', BUDGETS, 's')
    old = os.path.join(R, 'old')
    if os.path.exists(os.path.join(old, 'old_mu_gap_q2.log')):
        table('mu   old mu_gap (wall)', lines(os.path.join(old, 'old_mu_gap_q2.log')), 't', 'mu', REF['mu'])
    if os.path.exists(os.path.join(old, 'old_root_local_q2.log')):
        rows = lines(os.path.join(old, 'old_root_local_q2.log'))
        table('mu   old root_local (wall)', rows, 't', 'lam', REF['mu'])
        table('w_R  old root_local (wall)', rows, 't', 'w', REF['w'])
    if os.path.exists(os.path.join(old, 'old_nu2_gap_q2.log')):
        table('nu2  old nu2_gap (wall)', lines(os.path.join(old, 'old_nu2_gap_q2.log')), 't', 'mu', REF['nu2'])
    if os.path.exists(os.path.join(old, 'old_leaf_run_q2.log')):
        rows = lines(os.path.join(old, 'old_leaf_run_q2.log'))
        table('nu2  old leaf_local (wall)', rows, 't', 'lam', REF['nu2'])
        table('om   old leaf_local (wall)', rows, 't', 'omega', REF['om'])
    for fn, keys in (('trace_root_q2.jsonl', (('mu', 'lam'), ('mu', 'pt2'), ('w', 'f0csq'))),
                     ('trace_canopy_q2.jsonl', (('nu2', 'lam'), ('nu2', 'pt2'), ('om', 'f0csq'))),
                     ('tp_canopy_q2.jsonl', (('nu2', 'lam'), ('nu2', 'pt2'), ('om', 'f0csq')))):
        p = os.path.join(R, fn)
        if not os.path.exists(p):
            continue
        rows = lines(p)
        c0 = rows[0]['cpu']
        for d in rows:
            d['tc'] = d['cpu'] - c0
        for ref, k in keys:
            table(f"{ref:4s} new {fn.split('.')[0]} {k}", rows, 'tc', k, REF[ref])
