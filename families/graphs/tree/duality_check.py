#!/usr/bin/env python3
"""
Exact check (n=7 complete tree, any q) of the uncovered-set duality behind
diag_path_tight.md section 4.

Duality function H(b, I) = q^{2|I|} 1{b_v = identity for all v in I}
                         = prod_{v in I} (1 + chi_v(b)),  chi_v = q^2 1{b_v id} - 1.
Claim: M H = H A with A >= 0 and column sums 1, i.e. M H(., I) = E_I[H(., I_1)]
for a Markov chain I_t on subsets (the dual uncovered-set process). Then the
density h_t = P_t / pi from the weight-1 start at the root is
  h_t = q^2/(q^2-1) E_{I_0 = V minus root}[H(., I_t)]   (off the all-identity
label), so g_t = h_t - 1 has the Walsh expansion
  g_t = sum_{A nonempty} c_t(A) chi_A,  c_t(A) = q^2/(q^2-1) P(A subset I_t),
with nonnegative coefficients and chi_A orthogonal under the product measure.
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit('/families/', 1)[0])
from shared.kernels import edge_kernel  # noqa: E402


def main(q=2, n=7):
    edges = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]
    N = 2**n
    K = np.array(edge_kernel(q, 'mixed'))
    bits = np.array([[(b >> i) & 1 for i in range(n)] for b in range(N)])  # 1 = identity
    M = np.zeros((N, N))
    for (u, v) in edges:
        for b in range(N):
            s = 2*bits[b, u] + bits[b, v]
            for a in range(4):
                if K[s, a]:
                    c = (b & ~((1 << u) | (1 << v))) | ((a >> 1) << u) | ((a & 1) << v)
                    M[b, c] += K[s, a]/len(edges)
    full = N - 1
    pi = (q*q - 1.0)**(n - bits.sum(1)); pi[full] = 0; pi /= pi.sum()
    H = np.zeros((N, N))
    for I in range(N):
        m = bits[I]
        H[:, I] = q**(2*m.sum())*(bits[:, m == 1] == 1).all(1)
    A = np.linalg.solve(H, M@H)
    print(f'q={q}: min A = {A.min():.2e}, max |colsum-1| = {np.abs(A.sum(0)-1).max():.2e}')
    h0 = np.zeros(N); broot = full & ~1; h0[broot] = 1/pi[broot]
    c0 = np.linalg.solve(H, h0)
    nz = np.where(np.abs(c0) > 1e-9)[0]
    print('  h0 on H basis:', [(format(I, f'0{n}b')[::-1], round(c0[I], 6)) for I in nz])


if __name__ == '__main__':
    for q in (2, 3, 4):
        main(q)
