#!/usr/bin/env python3
"""cwD_report.py -- final tables -> stdout (redirect to results/cw/cwD_final.txt)"""
import numpy as np, cwD_final as F, cwD_comb as C, cwD_leg as CL
q = 2
# ---- raw profiles (poly deg 7 on the 0.26..0.34 grid)
def raw(name, tm=None, deg=7):
    th, L, n, secs = CL.load(q, name)
    if tm: k = th <= tm; th, L = th[k], L[k]
    m = th > 0.255; o = CL.quant(th[m], L[m], deg); return o, n, secs
def row(label, o, n=None, secs=None):
    print(f'{label:34s} {o["v"]:.4f} {o["s"]:.5f} {o["c0.25"]:.4f} {o["c0.5"]:.4f} {o["c1.0"]:.4f}  th*={o["th0.25"]:.4f}' + (f'  N={n:,} cpu={secs:.0f}s' if n else ''))
print('--- direct runs (deg-7 fit of L on 0.26..0.34); columns v*, s*, c(.25), c(.5), c(1)')
for lab, nm, tm, *dg in [('D=1 w=2 (1,1)', '11', None), ('D=1 w=3', '111', None, 6), ('D=1 w=4', '1111', 0.332, 6), ('D=1 w=5', '11111', 0.324, 5), ('D=1 w=6', '111111', 0.316, 5),
                    ('D=2 w=2', '22', None), ('D=2 w=3', '222', None), ('D=2 w=4', '2222', None), ('D=2 w=5', '22222', None),
                    ('D=3 w=2', '33', None), ('D=3 w=3', '333', None), ('(3,2,2,2)', '3222', None),
                    ('D=4 w=2 (4,3)', '43', None), ('(4,2,2)', '422', None), ('(4,3,2)', '432', None)]:
    try:
        o, n, s = raw(nm, tm, *(dg or [7])); row(lab, o, n, s)
    except Exception as e: print(lab, 'fail', e)
print('--- sparse runs (5-point difference to reference, L_est = L_ref + poly fit of difference, anchored at theta=0)')
T44 = ('44', '43', 5); T432 = ('432', '43', 7); T4222 = ('4222', '422', 5); T5 = ('22222', '2222', 7)
def est(label, base, terms):
    th, L, info = F.build(q, base, terms); o = F.legendre(th, L); F.show(label, o); return th, L, o
est('D=4 w=2  (4,4)', '43', [T44])
est('D=4 w=3  (4,4)+[(4,3,2)-(4,3)]', '43', [T44, T432])
est('D=4 w=4  + [(4,2,2,2)-(4,2,2)]', '43', [T44, T432, T4222])
th4, L4, o4 = est('D=4 w=5  + [(2^5)-(2^4)]', '43', [T44, T432, T4222, T5])
est('D=3 w=3', '33', [('333', '33', 7)])
th3, L3, o3 = est('D=3 w=5  (3,3,3)+[(3,2,2,2)-(3,2,2)]+[(2^5)-(2^4)]', '33', [('333', '33', 7), ('3222', '322', 7), T5])
est('D=2 w=5', '22', [('222', '22', 7), ('2222', '222', 7), T5])
print('--- site-2 depth context test (L_est4 + [(2,2,4)-(2,2,2)]), an upper bound on the site>=2 correction')
est('D=4 w=5 + site2(2->4 in ctx 22)', '43', [T44, T432, T4222, T5, ('224', '222', 7)])

# ---- D = 5 estimate: site-0 increment from w=1 and (5,1), scaled by the D3->D4 amplification
print('--- D=5 estimate: dL5 = A(theta) * [L(5)-L(4)](theta) * kappa45/kappa34, A = [L_est4-L_est3]/[L(4)-L(3)] (w=1), kappa = (.,1)-increment / w=1 increment')
G = lambda n: C.get(q, n)
g5, g4, g3, g51, g41, g31 = G('5'), G('4'), G('3'), G('51'), G('41'), G('31')
th = np.array([k for k in sorted(g5) if k > 0.255])
# D=4 and D=3 full-window estimates on that grid (high part)
thb, Lb, _ = F.build(q, '43', [T44, T432, T4222, T5]); thc, Lc, _ = F.build(q, '33', [('333', '33', 7), ('3222', '322', 7), T5])
L4e = dict(zip(np.round(thb, 5), Lb)); L3e = dict(zip(np.round(thc, 5), Lc))
ks51 = sorted(set(g51) & set(g41) & set(g5))
kap45 = {k: (g51[k] - g41[k]) / (g5[k] - g4[k]) for k in ks51}
kap34 = {k: (g41[k] - g31[k]) / (g4[k] - g3[k]) for k in sorted(set(g41) & set(g31))}
print('kappa45 at', {float(k): round(v, 4) for k, v in kap45.items()}, ' kappa34 at same:', {float(k): round(kap34[k], 4) for k in kap45})
rat = np.mean([kap45[k] / kap34[k] for k in kap45])
A = {k: (L4e[k] - L3e[k]) / (g4[k] - g3[k]) for k in th}
dL5 = np.array([A[k] * (g5[k] - g4[k]) * rat for k in th])
print('A(theta) range', min(A.values()), max(A.values()), ' kappa ratio used', rat)
L5 = np.array([L4e[k] for k in th]) + dL5
o4 = CL.quant(th, np.array([L4e[k] for k in th]), 7); o5 = CL.quant(th, L5, 7)
for lab, o in (('D=4 (w=5 est)', o4), ('D=5 (est)', o5)):
    print(f'{lab}: v*={o["v"]:.5f} s*={o["s"]:.5f} c.25={o["c0.25"]:.5f} c.5={o["c0.5"]:.5f} c1={o["c1.0"]:.5f} th*={o["th0.25"]:.5f}')
print('D5-D4 increments: v*', o5['v'] - o4['v'], ' c.25', o5['c0.25'] - o4['c0.25'], ' c.5', o5['c0.5'] - o4['c0.5'], ' c1', o5['c1.0'] - o4['c1.0'])
print('previous increments D3->D4 (est):', {k: CL.quant(thb[thb > .255], Lb[thb > .255], 7)[k] - CL.quant(thc[thc > .255], Lc[thc > .255], 7)[k] for k in ('v', 'c0.25', 'c0.5', 'c1.0')})
