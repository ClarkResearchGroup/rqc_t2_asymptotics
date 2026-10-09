#!/usr/bin/env python3
"""cw_fit2.py scen.json tag -- cover-time log-correction fit (as cw_fit.py) for scenarios of (c, theta*) per (q,y).
scen.json: {"name": {"q,y": {"c":..., "th":...}}}; writes results/cw/fit_depth_{tag}.txt"""
import os, sys, json
import numpy as np
import logcorr_analyze as LA
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, 'results', 'cw')
scen = json.load(open(sys.argv[1])); out = []
for name, S in scen.items():
    out.append(f'=== scenario {name}')
    for key, e in S.items():
        q, y = int(key.split(',')[0]), float(key.split(',')[1]); c, th = e['c'], e['th']; bBR = 1 / (2 * th)
        cov = [p for p in (LA.cover_point(q, h, y) for h in range(2, 14)) if p and p['cnt'] >= 100]
        out.append(f'q={q} y={y}: c={c:.5f} th*={th:.5f}  b_BR={bBR:.3f}')
        for hmin in (5, 8):
            (b, s, chi2, dof, r), n = LA.fit_t(cov, c, hmin)
            P = [p for p in cov if hmin <= p['h']]
            h = np.array([p['h'] for p in P], float); t = np.array([p['t'] for p in P]); se = np.maximum([p['se'] for p in P], LA.SEFLOOR)
            A = np.vstack([h, np.ones_like(h)]).T
            bb, ss, chi2b, dofb, _ = LA.wls(A, t + bBR * np.log(h), se)
            out.append(f'   h>={hmin} (n={n}) c fixed: b={b[0]:.3f}+-{s[0]:.3f} chi2/dof={chi2:.1f}/{dof} b/b_BR={b[0]/bBR:.2f} ({(b[0]-bBR)/s[0]:.1f} sig) | b=BR: c_fit={bb[0]:.4f}+-{ss[0]:.4f} ({100*(bb[0]/c-1):+.2f}% vs c) chi2/dof={chi2b:.1f}/{dofb}')
txt = '\n'.join(out); open(os.path.join(D, f'fit_depth_{sys.argv[2]}.txt'), 'w').write(txt + '\n'); print(txt)
