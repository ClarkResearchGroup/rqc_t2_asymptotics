"""Reproduce the float64 failure independently of PM's stage: same weight chain,
double precision, against the exact values from splitting.py."""
import sys, pathlib, numpy as np, mpmath as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from splitting import weight_chain_exact, block_top

def f64_split(W, n):
    out = []
    for par in (0, 1):
        idx = [w for w in range(n + 1) if w % 2 == par]
        A = np.array([[float(W[w][wp]) for wp in idx] for w in idx])
        ev = np.sort(np.abs(np.linalg.eigvals(A)))[::-1]
        out.append(ev[1])
    return out[0] - out[1]                     # positive by construction

print(f'{"q":>2} {"n":>4} {"float64 split":>15} {"exact split":>15} '
      f'{"rel err":>10}  verdict')
for q in (2, 3, 5):
    for n in range(32, 65, 8):
        W = weight_chain_exact(n, q)
        f = f64_split(W, n)
        ex = abs(block_top(W, n, 0, dps=120) - block_top(W, n, 1, dps=120))
        rel = abs(f - float(ex))/float(ex)
        v = ('SIGN FLIP (positive by construction)' if f < 0 else
             'ok' if rel < 1e-2 else f'wrong by {rel:.3g} relative, sign correct')
        print(f'{q:>2} {n:>4} {f:15.4e} {mp.nstr(ex,6):>15} {rel:10.2e}  {v}')
