#!/usr/bin/env python3
"""
holo_compare.py -- collect holo_series.py outputs into results/holo/coeffs.json,
compare with exact diagonalisation (holo_ed.py outputs), and evaluate
Pade approximants in s = p^2 at q = 2, 3 next to the binary-tree mu.

Usage: python holo_compare.py leaf_json bulk_json [finite_h_json ...]
  leaf_json : saturated finite-h run (h -> inf leaf series)
  others    : finite-h runs whose h matches an ed_h{h}.json for the ED check
"""
import sys, json
from fractions import Fraction
import numpy as np

R = 'results/holo/'
S3 = 3 ** 0.5


def parse(c):
    if isinstance(c, list):
        return Fraction(c[0]), Fraction(c[1])
    return Fraction(c), Fraction(0)


def fval(c):
    a, b = parse(c)
    return float(a) + float(b) * S3


def series(coeffs, p):
    return sum(fval(c) * p ** k for k, c in enumerate(coeffs))


def pade_s(cs, L, M, s):
    """[L/M] Pade in s of sum_j cs[j] s^j (float)."""
    c = np.array(cs, float)
    if M == 0:
        return np.polyval(c[:L + 1][::-1], s)
    A = np.array([[c[L + i - j] if L + i - j >= 0 else 0.0 for j in range(1, M + 1)]
                  for i in range(1, M + 1)])
    rhs = -np.array([c[L + i] for i in range(1, M + 1)])
    b = np.concatenate([[1.0], np.linalg.solve(A, rhs)])
    a = [sum(b[j] * c[i - j] for j in range(0, min(i, M) + 1)) for i in range(L + 1)]
    return np.polyval(np.array(a)[::-1], s) / np.polyval(b[::-1], s)


def main():
    leaf = json.load(open(sys.argv[1]))
    bulk = json.load(open(sys.argv[2]))
    fin = [json.load(open(f)) for f in sys.argv[3:]]
    out = dict(
        note="mu = sum_k c_k p^k, p = q/(q^2+1). leaf: entries [a, b] mean a + b*sqrt(3); "
             "odd orders vanish. leaf = lowest eigenvalue (the gap) of the holographic tree, "
             "h -> inf (saturated in h). bulk = single-wall sector of the infinite 3-regular tree.",
        leaf=dict(h=leaf['h'], K=leaf['K'], coeffs=leaf['coeffs']),
        bulk=dict(K=bulk['K'], coeffs=bulk['coeffs']),
        finite={str(f['h']): dict(K=f['K'], coeffs=f['coeffs']) for f in fin})
    json.dump(out, open(R + 'coeffs.json', 'w'), indent=1)

    Kl = leaf['K']
    print("Saturation in h: first k with c_k(h) != c_k(h->inf), and the difference")
    for f in fin:
        diff = [(k, float(parse(f['coeffs'][k])[0] - parse(leaf['coeffs'][k])[0])
                 + float(parse(f['coeffs'][k])[1] - parse(leaf['coeffs'][k])[1]) * S3)
                for k in range(min(Kl, f['K']) + 1)
                if parse(f['coeffs'][k]) != parse(leaf['coeffs'][k])]
        print(f"  h={f['h']} (n={3*2**f['h']-2}, K={f['K']}): " +
              (f"first k={diff[0][0]}, dc={diff[0][1]:.4g}" if diff else "identical"))
    print("ED check: mu_n(ED), finite-h series, h->inf leaf series, bulk series")
    for f in fin:
        try:
            ed = json.load(open(R + f"ed_h{f['h']}.json"))
        except FileNotFoundError:
            continue
        for row in ed['rows']:
            p = row['p']
            sf, sl, sb = series(f['coeffs'], p), series(leaf['coeffs'], p), series(bulk['coeffs'], p)
            nxt = abs(fval(leaf['coeffs'][Kl])) * p ** (Kl + 2) * 10
            print(f"  h={f['h']} n={ed['n']} q={row['q']:5g}: ED={row['mu']:.15f}"
                  f"  ED-fin={row['mu']-sf:+.2e}  ED-inf={row['mu']-sl:+.2e}"
                  f"  bulk={sb:.10f}  (next-term scale {nxt:.1e})")

    # Pade in s
    lc = [fval(leaf['coeffs'][2 * j]) for j in range(Kl // 2 + 1)]
    bc = [fval(bulk['coeffs'][2 * j]) for j in range(bulk['K'] // 2 + 1)]
    try:
        cd = json.load(open('results/museries/coeffs.json'))['coeffs']; binc = [float(Fraction(cd[f'c{k}'])) for k in range(len(cd))]
    except Exception:
        binc = None
    print("\nPade in s = p^2 (leaf = holo gap; bulk; binary = binary-tree mu, [8/8] in p)")
    for q in (2.0, 3.0, 4.0, 8.0):
        p = q / (q * q + 1); s = p * p
        Jl, Jb = len(lc) - 1, len(bc) - 1
        lp = {f"[{L}/{Jl-L}]": pade_s(lc, L, Jl - L, s) for L in range(max(1, Jl // 2 - 1), Jl + 1)}
        bp = {f"[{L}/{Jb-L}]": pade_s(bc, L, Jb - L, s) for L in range(max(1, Jb // 2 - 1), Jb + 1)}
        line = f"  q={q:g} p={p:.4f}\n    leaf: " + "  ".join(f"{k}={v:.5f}" for k, v in lp.items())
        line += "\n    bulk: " + "  ".join(f"{k}={v:.5f}" for k, v in bp.items())
        if binc:
            n = len(binc) - 1
            M = n // 2
            c = np.array(binc)
            A = np.array([[c[M + i - j] for j in range(1, M + 1)] for i in range(1, M + 1)])
            b = np.concatenate([[1.0], np.linalg.solve(A, -c[M + 1:M + M + 1])])
            a = [sum(b[j] * c[i - j] for j in range(0, min(i, M) + 1)) for i in range(M + 1)]
            line += f"\n    binary [{M}/{M}] in p: {np.polyval(np.array(a)[::-1], p)/np.polyval(b[::-1], p):.5f}"
        print(line)


if __name__ == '__main__':
    main()
