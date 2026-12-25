#!/usr/bin/env python3
"""cwD_table.py q name1 name2 ... -- table of v*, s*, c(y) (deg-7 fit; deg 6/8 spread) for profiles, with N and cpu seconds."""
import sys, numpy as np
import cwD_leg as CL
q = int(sys.argv[1])
print('prof            N        v*       s*      c.25     c.5      c1     th.25   spread(c.25) cpu_s')
for arg in sys.argv[2:]:
    name, _, tm = arg.partition(':')
    th, L, n, secs = CL.load(q, name)
    if tm:
        k = th <= float(tm); th, L = th[k], L[k]
    r = {}
    for dg in (6, 7, 8):
        if dg < len(th) - 1:
            try: r[dg] = CL.quant(th, L, dg)
            except ValueError: pass
    if not r: print(name, 'no fit', len(th)); continue
    d = r.get(7, list(r.values())[-1]); sp_ = max(v['c0.25'] for v in r.values()) - min(v['c0.25'] for v in r.values())
    print(f'{name:10s} {n:10d} {d["v"]:.5f} {d["s"]:.5f} {d["c0.25"]:.5f} {d["c0.5"]:.5f} {d["c1.0"]:.5f} {d["th0.25"]:.5f} {sp_:.1e} {secs:.0f} (npts {len(th)})')
