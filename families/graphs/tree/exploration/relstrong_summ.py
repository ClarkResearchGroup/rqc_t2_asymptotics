import os
import json,numpy as np,os
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
H=os.path.join(ROOT, 'families/graphs/tree/results/relstrong/')
for n in range(3,17):
    p=H+f'exact_n{n}.json'
    if not os.path.exists(p): continue
    d=json.load(open(p))
    rows=d['rows']
    disc=max(abs(r['twolnf1_direct']-r['twolnf1_formula']) for r in rows)
    ap=max(abs(r['twolnf1_direct']-r['approx']) for r in rows)
    ap_leaf=None
    e=d.get('evo')
    site=e['site'] if e else None
    r=[x for x in rows if x['v']==site][0] if e else None
    pt=d['pair_terms_at_bv']; pa=d['pair_terms_at_argmax']
    last=e['traj'][-1]
    lam=d['lam'][0]
    lnAinf=last[4]
    print(f"n={n} site={site} d={r['depth']} |dir-form|max={disc:.1e} |dir-approx|max={ap:.3f} | 2lnf1={r['twolnf1_direct']:.4f} approx={r['approx']:.4f} "
          f"S^2={pt[0]:.4g} S*S(o*)={pa[0]:.4g} A*A(o*)={pa[1]:.4g} A_bv^2={pt[1]:.4g} lnA_inf(evo)={lnAinf:.4f} lnA_S+A={d['lnA_pair_S_plus_A']:.4f} diff_evo-2lnf1={lnAinf-r['twolnf1_direct']:.4f} argmax_is_bv={e['argmax_is_bv']} theta={d['theta_from_Eabs']:.4f}")
