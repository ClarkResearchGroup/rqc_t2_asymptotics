"""Exact depth of a random perfect-matching circuit (q=2) vs the asymptotic formulas.
Run:  python examples/quickstart.py"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from families.perfect_matching import lumped as L

q, eps = 2, 0.01
print("Layers needed to get within eps = 0.01 of Haar")
print(f"{'n':>4} | {'anticoncentration':^17} | {'weak additive':^17}")
print(f"{'':>4} | {'exact':>7} {'formula':>9} | {'exact':>7} {'formula':>9}")
for n in (16, 32, 64, 128, 256, 512):
    W  = L.shell_layer_matrix(n, q)     # exact one-layer chain on the Hamming weight
    Pi = L.shell_reference(n, q)        # its Haar (stationary) distribution
    Pi = Pi / Pi.sum()
    u  = -np.ones(n + 1); u[0] += 1 / Pi[0]     # start on basis state 0...0
    found, prev = {}, None
    for T in range(1, 200):
        u = W @ u; u -= Pi @ u
        err = {'ac': u[0], 'add': Pi @ np.abs(u)}   # at output 0...0; averaged over outputs
        for k in err:
            if k not in found and err[k] <= eps:    # log-interpolate the crossing
                found[k] = T - 1 + np.log(prev[k] / eps) / np.log(prev[k] / err[k])
        prev = err
        if len(found) == 2:
            break
    ac  = 1.0914 * np.log(2.159 * n / eps)
    add = 1.0914 * np.log(1.172 * np.sqrt(n) / eps)
    print(f"{n:>4} | {found['ac']:7.2f} {ac:9.2f} | {found['add']:7.2f} {add:9.2f}")
