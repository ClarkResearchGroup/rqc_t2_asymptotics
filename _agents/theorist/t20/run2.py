"""Same chain, DEVIATION gauge: propagate d = p - pi.  The step is linear and
pi is invariant, so this is the same object with the cancellation removed."""
import sys, json, time, numpy as np
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from chain import MixedChain


def sweep(n, q, Tmax):
    ch = MixedChain(n, q)
    P = np.stack([ch.pi0, ch.pi1], axis=1)
    resid = np.abs(ch.step(P) - P).max()/P.max()
    d = ch.start() - P
    rows = []
    for T in range(1, Tmax + 1):
        d = ch.step(d)
        rows.append(dict(T=T, M=-float(q*q*(ch.h @ d.sum(1))/n),
                         tvd=0.5*float(np.abs(d).sum()),
                         tvds=0.5*float(np.abs(d.sum(1)).sum()),
                         mass=float(d.sum())))
    return rows, resid


if __name__ == '__main__':
    q = int(sys.argv[1]); Tmax = int(sys.argv[2])
    out = {}
    for n in [int(x) for x in sys.argv[3].split(',')]:
        t0 = time.time()
        out[str(n)], resid = sweep(n, q, Tmax)
        print(f'q={q} n={n}  pi-invariance residual {resid:.2e}  '
              f'{time.time()-t0:.1f}s', flush=True)
    json.dump(out, open(f'dev_q{q}.json', 'w'))
