from guess_var_lib import *
import guess_var_da as D
X=xser()
for dq in range(3,9):
  for dr in range(3,9):
    for ds in range(0,9):
        n=(dq+1)+(dr+1)+(ds+1)-1
        if n>16 or n<14: continue
        out=D.da1(dq,dr,ds,co=X)
        if out is None: continue
        sing=D.analyze(*out,rmax=1.2)
        # only sing with Im>0 or real, show q and g
        s=[(z,g) for z,g in sing if mp.im(z)>=-1e-12][:5]
        print(dq,dr,ds,' '.join(f"[x={mp.nstr(z,5)} q={mp.nstr(1/z,4)} g={mp.nstr(g,3)}]" for z,g in s))
