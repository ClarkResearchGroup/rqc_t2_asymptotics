"""Assemble the identity table: 2 ln f1(b_v) = n ln2 + ln(1/m_n) + 2 ln Qhat_v + delta  (q=2, deepest/argmax leaf v), plus pair term and measured lnA."""
import os
import json,os,numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
H=os.path.join(ROOT, 'families/graphs/tree/'); R=H+'results/relstrong/'
tab=json.load(open(R+'lnA_table.json'))
L2=np.log(2.0); rows=[]
for n in range(7,17):
    d=json.load(open(R+f'exact_n{n}.json')); site=d['evo']['site']; r=[x for x in d['rows'] if x['v']==site][0]
    m=d['m_n']; Q=r['Qv']; two=r['twolnf1_direct']
    pa=d['pair_terms_at_argmax']
    rows.append(dict(n=n,src='exact enumeration',site=site,depth=r['depth'],twolnf1=two,nln2=n*L2,ln_inv_m=-np.log(m),two_lnQ=2*np.log(Q),
        delta=two-(n*L2-np.log(m)+2*np.log(Q)),delta_lead=2/(2**n*m),disc_exact_form=abs(two-r['twolnf1_formula']),
        ln_pair_factor=np.log((pa[0]+pa[1])/pa[0]),
        lnA_pred_inf=np.log(pa[0]+pa[1]),lnA_inf=tab[str(n)].get('lnAinf'),lnA_1e3=tab[str(n)]['lnA3'],rho=pa[1]/pa[0]))
# n=23 (site 11), Route B
a=json.load(open(H+'results/mn_exact/allv_n23.json'))['11']; lz=json.load(open(H+'results/mn_exact/lanczos_n23_leaf.json'))
n=23; phi0=1/(2**n+1); m=lz['m_n']; Q=a['Qhat']; f1=(Q-phi0)/a['N']; two=2*np.log(f1)
rows.append(dict(n=n,src='Route B (lumped Lanczos), site 11',site=11,depth=3,twolnf1=two,nln2=n*L2,ln_inv_m=-np.log(m),two_lnQ=2*np.log(Q),delta=two-(n*L2-np.log(m)+2*np.log(Q)),
   delta_lead=2/(2**n*m),lnA_inf=tab['23']['lnAinf'],lnA_1e3=tab['23']['lnA3'],ln_pair_factor=tab['23']['lnAinf']-two))
# n=31 leaf (site 15): Route B vs TTN
lb=json.load(open(H+'results/mn_exact/lanczos_n31_leaf.json')); lr=json.load(open(H+'results/mn_exact/lanczos_n31_root.json'))
n=31; phi0=lb['phi0']
two_B=2*np.log(lb['f1_at_bv'])
Nroot=lr['N']  # root-run N (residual 1e-15) ; leaf-run N is 1e-4 off
two_BN=2*np.log((lb['Qhat_v']-phi0)/Nroot)
ttn=[g for g in json.load(open(H+'results/ttn_qgauge/summary.json'))['gate'] if g['n']==31 and g['q']==2 and g['chi']==32 and g['left_w']==1.0][0]
Q_t=ttn['Q_leaf_out']; m_t=ttn['m_n']
rhs_t=n*L2-np.log(m_t)+2*np.log(Q_t)
rows.append(dict(n=31,src='Route B leaf run f1(b_v); TTN chi=32 Q,m',site=15,depth=4,twolnf1_routeB_leafrun=two_B,twolnf1_routeB_Qhat_over_rootN=two_BN,
   rhs_TTN=rhs_t,rhs_routeB_leaf=n*L2-np.log(lb['m_n'])+2*np.log(lb['Qhat_v']),nln2=n*L2,ln_inv_m_TTN=-np.log(m_t),two_lnQ_TTN=2*np.log(Q_t),delta_lead=2/(2**n*m_t)))
json.dump(rows,open(R+'identity_table.json','w'),indent=1,default=float)
for r in rows:
    print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()})
