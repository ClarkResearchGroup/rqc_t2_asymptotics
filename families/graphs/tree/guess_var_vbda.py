from guess_var_lib import *
import guess_var_bda as B
from guess_var_vda import V
import statistics as st
F=[mp.mpf(1),mp.mpf(-1)]
out_g=[];allrows=[]
v0=mp.mpc(-0.1044,0.9552)
for dq in range(2,9):
  for dr in range(3,10):
    for ds in range(0,9):
        n=(dq+1)+(dr+1)+(ds+1)-1
        if n<14 or n>16: continue
        o=B.bda(F,dq,dr,ds,co=V)
        if o is None: continue
        Qt,R,S=o
        roots=mp.polyroots(Qt[::-1],maxsteps=500,extraprec=200)
        near=[z for z in roots if abs(z)<1.05]
        # require a root near v0 (the pair) and no other root inside |v|<1.05 besides conj
        okroots=[z for z in near if abs(z-v0)<0.15 or abs(z-mp.conj(v0))<0.15]
        if len(okroots)!=len(near) or len(near)<2: continue
        g=B.expo(F,Qt,R,mp.mpf(1))
        gp=[B.expo(F,Qt,R,z) for z in okroots if mp.im(z)>0]
        if abs(mp.im(g))<1e-8:
            out_g.append(float(g)); allrows.append((dq,dr,ds,float(g),[complex(x) for x in gp]))
for r in allrows: print(r[:4],[ '%.3f%+.3fi'%(x.real,x.imag) for x in r[4]])
print('n=%d g(v=1): median %.3f mean %.3f sd %.3f'%(len(out_g),st.median(out_g),st.mean(out_g),st.pstdev(out_g)))
