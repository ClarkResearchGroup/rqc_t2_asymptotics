"""Exact (full 2^n enumeration) check at q=2, mixed sector:
 (1) identity f1(b_v) = (Qhat_v - phi0)/N, N^2 = (q^n m_n -1)/(q^{2n}-1) - phi0^2,
     2 ln f1(b_v) vs n ln2 + ln(1/m_n) + 2 ln Q(v notin S);
 (2) the pair (f1=S-like, f2) contribution to the relative-strong amplitude;
 (3) direct evolution from delta_{b_v}: max_b |P_T(b)/pi(b)-1| / lam1^T  at several T.
Usage: python relstrong_exact.py n   -> results/relstrong/exact_n{n}.json
"""
import os, sys, json, time
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
_HERE=os.path.dirname(os.path.abspath(__file__)); _ROOT=os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0,_ROOT)
from families.graphs.tree.shape_lumped import build_tree
from families.graphs.tree.eigfn_anatomy import build_M_sector
from families.graphs.tree.dual_qsd import compute_qsd, zeta_transform
from families.graphs.tree.qsd_markov import m_n_exact
from families.graphs.tree.ensemble import site_roles
from shared.kernels import stationary
q=2
n=int(sys.argv[1]); site=int(sys.argv[2]) if len(sys.argv)>2 else None
edges,children,parent=build_tree(n,2)
depth=np.zeros(n,int)
for v in range(1,n): depth[v]=depth[parent[v]]+1
N_=1<<n; full=N_-1
M=build_M_sector(n,edges,'mixed')
pi=stationary(n,q,'mixed'); idx=np.nonzero(pi>0)[0]; pis=pi[idx]
Ms=M[idx][:,idx]; sp=np.sqrt(pis)
S=diags(sp)@Ms@diags(1/sp); S=(S+S.T)*0.5
K=6
ev,U=eigsh(S,k=K+1,which='LA'); o=np.argsort(-ev); ev=ev[o]; U=U[:,o]
assert abs(ev[0]-1)<1e-8
ev=ev[1:]; U=U[:,1:]
# trivial mode (all-ones excluded) : top eigenvalue <1 here already
fk=np.zeros((K,N_)); 
for k in range(K): fk[k,idx]=U[:,k]/sp
phi0=1/(q**n+1)
# dual QSD
res=compute_qsd(n,edges)
qf=np.zeros(N_); qf[res['idx']]=res['q']
z=zeta_transform(n,qf)
mn=m_n_exact(qf)
Nexact=np.sqrt(np.sum(pi*(fk[0]**2)))  # =1 by construction; use f=z-phi0
f=z-phi0; f[full]=0
Ndir=np.sqrt(np.sum(pi*f**2))
Nform=np.sqrt((q**n*mn-1)/(q**(2*n)-1)-phi0**2)
# sign/scale of f1: f = c*fk[0]
c=np.sum(pi*f*fk[0])
out=dict(n=n,lam=ev.tolist(),phi0=phi0,m_n=mn,N_dir=Ndir,N_form=Nform,c_proportionality=float(c),
         resid_f_vs_f1=float(np.max(np.abs(f[idx]-c*fk[0][idx]))/np.max(np.abs(f[idx]))))
Qv=[float(np.sum(res['q'][(res['idx']&(1<<v))==0])) for v in range(n)]
rows=[]
for v in range(n):
    b=full^(1<<v)
    f1v=fk[0][b]*np.sign(c)
    fv=[float(fk[k][b]*np.sign(c)*(1 if True else 1)) for k in range(K)]
    row=dict(v=v,depth=int(depth[v]),Qv=Qv[v],f1_direct=float(f1v),f1_QN=(Qv[v]-phi0)/Ndir,f1_formN=(Qv[v]-phi0)/Nform,
             twolnf1_direct=2*np.log(abs(f1v)),twolnf1_formula=2*np.log((Qv[v]-phi0)/Nform),
             approx=n*np.log(q)-np.log(mn)+2*np.log(Qv[v]),fk_bv=fv)
    rows.append(row)
out['rows']=rows
# Mixed E|f1|, theta
Eabs=float(np.sum(pi*np.abs(fk[0])))
out['Eabs_f1']=Eabs
out['theta_from_Eabs']=Eabs*Ndir/(2*phi0)
# (3) evolution from b_v  (site given or argmax among leaves)
if site is not None:
    b=full^(1<<site)
    p=np.zeros(N_); p[b]=1.0
    Mt=M.T.tocsr()  # P_{T+1}(b') = sum_b P_T(b) M[b,b']
    lam1=ev[0]
    live=pi>0
    traj=[]
    T=0
    t0=time.time()
    while T<6000:
        T+=1
        p=Mt@p
        if T%10==0 or T<5:
            r=np.zeros(N_); r[live]=np.abs(p[live]/pi[live]-1)
            bm=int(np.argmax(r)); 
            traj.append((T,float(r[bm]),bm,float(r[b])))
            if r[bm]<1e-9: break
        if time.time()-t0>500: break
    out['evo']=dict(site=site,traj=[(t,r,bm,rb,float(np.log(r)+t*(-np.log(lam1)))) for t,r,bm,rb in traj],
        b_v=b, argmax_is_bv=[bm==b for (t,r,bm,rb) in traj][-1])
    # mode sums at argmax and at b_v
    g=lambda lab: [float(fk[k][b]*fk[k][lab]) for k in range(K)]
    out['pair_terms_at_bv']=g(b)
    bm=traj[-1][2]; out['final_argmax_label']=bm; out['pair_terms_at_argmax']=g(bm)
    out['lnA_pair_S_only']=float(np.log(fk[0][b]**2)); out['lnA_pair_S_plus_A']=float(np.log(fk[0][b]**2+fk[1][b]*fk[1][b]))
os.makedirs(os.path.join(_HERE,'results','relstrong'),exist_ok=True)
json.dump(out,open(os.path.join(_HERE,'results','relstrong',f'exact_n{n}.json'),'w'),indent=1,default=float)
print(json.dumps({k:v for k,v in out.items() if k not in('rows','evo')},indent=0,default=float))
for r in rows: print({k:(round(v,6) if isinstance(v,float) else v) for k,v in r.items() if k!='fk_bv'})
if 'evo' in out:
    for t in out['evo']['traj'][::max(1,len(out['evo']['traj'])//12)]: print(t)
    print(out['evo']['traj'][-1])
