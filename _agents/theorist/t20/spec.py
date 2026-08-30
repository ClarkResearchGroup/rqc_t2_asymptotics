import sys, numpy as np
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from chain import MixedChain

def spectrum(n, q):
    ch = MixedChain(n, q)
    st = [(h, 1) for h in range(1, n + 1)] + [(h, 0) for h in range(1, n)]
    A = np.zeros((len(st), len(st)))
    for k, (h, b) in enumerate(st):
        e = np.zeros((n + 1, 2)); e[h, b] = 1.0
        o = ch.step(e)
        A[k] = [o[hh, bb] for hh, bb in st]
    assert abs(A.sum(1) - 1).max() < 1e-12, abs(A.sum(1) - 1).max()
    ev = np.linalg.eigvals(A)
    return np.sort_complex(ev)[::-1], ch

for q in (2, 3):
    lam_inf = 2.0/(q*q + 1.0)
    print(f'q={q}  lam_inf = {lam_inf:.10f}')
    print(f'  {"n":>5} {"lam_1":>14} {"lam_2":>14} {"n(lam_1-lam_inf)":>18} '
          f'{"|lam_1-lam_2|":>14}')
    for n in (16, 32, 64, 128, 256, 512):
        ev, ch = spectrum(n, q)
        r = np.sort(np.abs(ev))[::-1]
        r = r[r < 1 - 1e-9]                       # drop the unit mode(s)
        l1, l2 = r[0], r[1]
        print(f'  {n:5d} {l1:14.10f} {l2:14.10f} {n*(l1-lam_inf):18.6f} '
              f'{abs(l1-l2):14.3e}')
