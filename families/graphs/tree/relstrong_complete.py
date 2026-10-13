"""Complete-tree sequence n=7,15,31 (q=2): y = lnA_inf = ln2 + 2 ln f_S(b_v) (leaf); fits with 3 points."""
import numpy as np, json
n=np.array([7,15,31.]); L2=np.log(2)
twolnf=np.array([5.539834,13.392893,27.3621]); y=twolnf+L2
B=twolnf-n*L2
print('B(n)=2lnf-n ln2:',B.round(4),'increments',np.diff(B).round(3),'per-site',(np.diff(B)/np.diff(n)).round(3))
print('y local slopes:',(np.diff(y)/np.diff(n)).round(4))
out={}
def fit(name,cols,target):
    A=np.stack(cols,1); co=np.linalg.lstsq(A,target,rcond=None)[0]; r=target-A@co
    out[name]=dict(coef=co.tolist(),resid=r.tolist()); print(name,co.round(4),'resid',r.round(3))
fit('y=c n',[n],y); fit('y=c n+b',[n,np.ones(3)],y)
fit('y-nln2 = a log2n + b',[np.log2(n),np.ones(3)],y-n*L2)
fit('y-nln2 = a log2n^2 + b',[np.log2(n)**2,np.ones(3)],y-n*L2)
fit('y-nln2 = c n + b',[n,np.ones(3)],y-n*L2)
json.dump(out,open('results/relstrong/fit_complete.json','w'),indent=1)
