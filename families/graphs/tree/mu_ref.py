"""Converged large-n slow rate mu(q) = lim_n (n-1)(1 - lambda_1) on complete
binary trees, read from reference/mu_series.json (exact_large_n_mu; q=2,3,4
from TTN-DMRG at n=255, see ttn_dmrg_tight.md). Import MU rather than
hard-coding the numbers.
"""
import json
import os

_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     'reference', 'mu_series.json')


def load_mu():
    with open(_PATH) as f:
        rows = json.load(f)['exact_large_n_mu']
    return {int(r['q']): float(r['mu']) for r in rows}


MU = load_mu()
