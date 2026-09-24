#!/usr/bin/env python3
"""
prediction_theta.py -- exact anatomy of theta at q=2, n=7 and 15 (complete
trees), from dual_qsd.compute_qsd.  theta = P_tilt(Z>phi0) - pi(Z>phi0),
Z(b) = Q(S subset ones(b)).  Tilt law of b computed exactly by a weighted
superset-sum transform: T(b) = 3^{|zeros(b)|} sum_{S' sup zeros(b)} Q(S')
4^{-|S'|} (q=2), all-ones rejected.  Second block: split theta into the part
carried by the number of zeros of b alone (a binomial shift by the QSD hole
size |V minus S'|) and the remainder (where the zeros sit).
"""
import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../..')))
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, '.')
import numpy as np
from dual_qsd import compute_qsd, zeta_transform
from families.graphs.tree.shape_lumped import build_tree
q = 2
for n in (7, 15):
    edge_list, children, parent = build_tree(n, 2)
    res = compute_qsd(n, edge_list)
    N = 1 << n
    Qf = np.zeros(N); Qf[res['idx']] = res['q']
    phi0 = res['phi0']
    Z = zeta_transform(n, Qf)                # Z[b] = Q(S subset ones(b))
    idxs = np.arange(N)
    pop = np.array([bin(i).count('1') for i in range(N)])
    # tilt law of b: zeros(b)=Z0 subset S', T(b) = 3^{|Z0|} sum_{S' sup Z0} Q(S') 4^{-|S'|}
    g = Qf * (0.25 ** pop)
    G = g.copy()
    for bit in range(n):          # superset sum
        m = 1 << bit
        no = (idxs & m) == 0
        G[no] += G[idxs[no] | m]
    Z0 = (N - 1) ^ idxs                       # zeros set of b
    T = (3.0 ** pop[Z0]) * G[Z0]
    T[N - 1] = 0.0                            # reject all-ones
    T /= T.sum()
    pi = (0.25 ** pop) * (0.75 ** (n - pop)); pi[N - 1] = 0; pi /= pi.sum()
    hit = Z > phi0 * (1 + 1e-12)
    th_t = T[hit].sum(); th_p = pi[hit].sum()
    # root = vertex 0? find root
    root = [v for v in range(n) if parent[v] in (-1, None)][0]
    ch = children[root]
    def sub(v):
        out = [v]; st = [v]
        while st:
            u = st.pop()
            for c in children[u]:
                out.append(c); st.append(c)
        return out
    Lm = sum(1 << u for u in sub(ch[0])); Rm = sum(1 << u for u in sub(ch[1]))
    rm = 1 << root
    z0 = Z0
    ev = {
        'root in zeros': (z0 & rm) != 0,
        'zeros subset L': (z0 & ~Lm & (N-1)) == 0,
        'zeros subset L or R': ((z0 & ~Lm & (N-1)) == 0) | ((z0 & ~Rm & (N-1)) == 0),
        'zeros hit both halves': ((z0 & Lm) != 0) & ((z0 & Rm) != 0),
        'zeros meet at most one half (+root any)': ~(((z0 & Lm) != 0) & ((z0 & Rm) != 0)),
    }
    print(f"n={n} phi0={phi0:.3e} theta={th_t-th_p:.4f} P_tilt(Z>phi0)={th_t:.4f} pi(Z>phi0)={th_p:.2e}")
    for k, e in ev.items():
        pt = T[e].sum(); pj = T[e & hit].sum()
        print(f"   {k:40s} P_tilt={pt:.4f}  P_tilt(&Z>phi0)={pj:.4f}  P(Z>phi0|ev)={pj/max(pt,1e-300):.4f}")
    # distribution of |zeros| under tilt, and P(hit | |zeros|)
    for k in range(0, min(n, 8)):
        e = pop[z0] == k
        pt = T[e].sum()
        if pt > 1e-4:
            print(f"   |zeros|={k}: P_tilt={pt:.4f}  P(Z>phi0|.)={T[e&hit].sum()/pt:.4f}")

print("---- |zeros| mechanism")
from math import comb, sqrt, exp, pi as PI
from scipy.stats import norm
for n in (7, 15):
    edge_list, children, parent = build_tree(n, 2)
    res = compute_qsd(n, edge_list)
    N = 1 << n
    Qf = np.zeros(N); Qf[res['idx']] = res['q']
    phi0 = res['phi0']
    Z = zeta_transform(n, Qf)
    idxs = np.arange(N)
    pop = np.array([bin(i).count('1') for i in range(N)])
    H = n - pop                      # hole size of S
    EH = (Qf * H).sum(); EH2 = (Qf * H * H).sum()
    g = Qf * (0.25 ** pop); G = g.copy()
    for bit in range(n):
        m = 1 << bit; no = (idxs & m) == 0; G[no] += G[idxs[no] | m]
    Z0 = (N - 1) ^ idxs
    T = (3.0 ** pop[Z0]) * G[Z0]; T[N - 1] = 0; T /= T.sum()
    pi_ = (0.25 ** pop) * (0.75 ** (n - pop)); pi_[N - 1] = 0; pi_ /= pi_.sum()
    hit = Z > phi0
    kz = pop[Z0]
    th = T[hit].sum() - pi_[hit].sum()
    # hypothesis: hit depends on b only through |zeros|; use pi's conditional
    hk = np.array([pi_[(kz == k) & hit].sum() / max(pi_[kz == k].sum(), 1e-300) for k in range(n + 1)])
    hk_t = np.array([T[(kz == k) & hit].sum() / max(T[kz == k].sum(), 1e-300) for k in range(n + 1)])
    Pt = np.array([T[kz == k].sum() for k in range(n + 1)]); Pp = np.array([pi_[kz == k].sum() for k in range(n + 1)])
    th_k = ((Pt - Pp) * hk).sum()
    p = 0.75; sig = sqrt(n * p * (1 - p)); zq = norm.ppf(1 - pi_[hit].sum())
    th_gauss = norm.pdf(zq) * p * EH / sig
    print(f"n={n} theta={th:.4f} theta(|zeros|-only, pi cond.)={th_k:.4f}  E_Q|H|={EH:.3f} sd={sqrt(EH2-EH**2):.3f} gauss={th_gauss:.4f}")
    print("   k, P(hit|k) pi vs tilt:", [(k, round(hk[k], 3), round(hk_t[k], 3)) for k in range(n + 1) if 0.02 < hk[k] < 0.98 or 0.02 < hk_t[k] < 0.98])
