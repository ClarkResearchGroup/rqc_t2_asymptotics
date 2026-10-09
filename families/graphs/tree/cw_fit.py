#!/usr/bin/env python3
"""cw_fit.py -- cover-time log-correction fit t = c h - b ln h + a with c fixed at c_inf(y) (cw_leg.json, extrapolated)."""
import os, sys, json
import numpy as np
import logcorr_analyze as LA
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, 'results', 'cw')
ext = json.load(open(os.path.join(D, 'ext.json')))
out = []
for q in (2, 4):
    for y in (0.25, 0.5):
        e = ext[f'{q},{y}']; c, th = e['c_inf'], e['th_inf']; bBR = 1 / (2 * th)
        cov = [p for p in (LA.cover_point(q, h, y) for h in range(2, 14)) if p and p['cnt'] >= 100]
        out.append(f'q={q} y={y}: c_inf={c:.5f} (+-{e["c_err"]:.5f}) th*={th:.5f}  b_BR=1/(2th*)={bBR:.3f}')
        for hmin in (5, 8):
            (b, s, chi2, dof, r), n = LA.fit_t(cov, c, hmin)
            out.append(f'   h>={hmin} (n={n}) c fixed: b={b[0]:.3f}+-{s[0]:.3f} a={b[1]:.3f} chi2/dof={chi2:.1f}/{dof}  b/b_BR={b[0]/bBR:.2f}  ({(b[0]-bBR)/s[0]:.1f} sigma)')
            # b fixed at BR: fitted c
            P = [p for p in cov if hmin <= p['h']]
            h = np.array([p['h'] for p in P], float); t = np.array([p['t'] for p in P]); se = np.maximum([p['se'] for p in P], LA.SEFLOOR)
            A = np.vstack([h, np.ones_like(h)]).T
            bb, ss, chi2b, dofb, _ = LA.wls(A, t + bBR * np.log(h), se)
            out.append(f'   h>={hmin} b fixed at BR: c_fit={bb[0]:.4f}+-{ss[0]:.4f} ({100*(bb[0]/c-1):+.2f}% vs c_inf) a={bb[1]:.3f} chi2/dof={chi2b:.1f}/{dofb}')
            # sensitivity to c +- 1% 
            for f in (0.99, 1.01):
                (b2, s2, _, _, _), _ = LA.fit_t(cov, c * f, hmin)
                out.append(f'      c x {f}: b={b2[0]:.3f}')
txt = '\n'.join(out); open(os.path.join(D, 'fit_report.txt'), 'w').write(txt + '\n'); print(txt)
