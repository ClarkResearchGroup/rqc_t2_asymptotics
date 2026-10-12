from guess_var_lib import *
import guess_var_da as D
import statistics as st
# v series
def vser():
    num=[mp.mpf(0)]*N; num[1]=mp.mpf(2); num[2]=mp.mpf(-1)
    # 1/(2(2-2v+v^2)) series: 1/(4-4v+2v^2)
    den=[mp.mpf(0)]*N; den[0]=mp.mpf(4); den[1]=mp.mpf(-4); den[2]=mp.mpf(2)
    inv=[mp.mpf(0)]*N; inv[0]=1/den[0]
    for n in range(1,N): inv[n]=-sum(den[k]*inv[n-k] for k in range(1,min(n,2)+1))/den[0]
    ps=mul(num,inv)
    return compose(C,ps)
V=vser()
v0=1-mp.mpc(1.105,-0.953)  # approx
at1=[];pair=[];pairloc=[];at_pole=[]
for dq in range(3,9):
  for dr in range(3,9):
    for ds in range(0,9):
        n=(dq+1)+(dr+1)+(ds+1)-1
        if n>16 or n<14: continue
        out=D.da1(dq,dr,ds,co=V)
        if out is None: continue
        sing=D.analyze(*out,rmax=1.7)
        for z,g in sing:
            if abs(z-1)<0.06 and abs(mp.im(g))<0.3: at1.append((float(mp.re(g)),float(mp.re(z))))
            if abs(z-v0)<0.12 and mp.im(z)>0: pair.append((float(mp.re(g)),complex(z)))
            if abs(z-(1-1j))<0.15 or abs(z-(1+1j))<0.15: at_pole.append(float(mp.re(g)))
print('v=1 : n=%d'%len(at1),'g median %.3f mean %.3f sd %.3f'%(st.median(a for a,_ in at1),st.mean(a for a,_ in at1),st.pstdev(a for a,_ in at1)),' loc median %.4f'%st.median(b for _,b in at1))
gs=sorted(a for a,_ in at1); print('  quartiles',gs[len(gs)//4],gs[len(gs)//2],gs[3*len(gs)//4])
print('pair: n=%d g median %.3f; loc median'%(len(pair),st.median(a for a,_ in pair)),complex(st.median([b.real for _,b in pair]),st.median([b.imag for _,b in pair])))
print('v=1-+i pole exps median',st.median(at_pole) if at_pole else None,len(at_pole))
