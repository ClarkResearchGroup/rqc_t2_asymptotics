# biased differential approximants: F(p) Qt(p) f' = R f + S, F fixed (roots at known singularities)
from guess_var_lib import *
def pmul(a,b):
    r=[mp.mpf(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def bda(F,dq,dr,ds,co=C,nterms=17):
    d=[(j+1)*co[j+1] for j in range(nterms-1)]
    n_unk=(dq+1)+(dr+1)+(ds+1)
    Nord=n_unk-1
    if Nord>nterms-1: return None
    # Qt f' coefficients, then multiply by F  ->  build column for Qt[i]: series of F * p^i * f'
    cols=[]
    for i in range(dq+1):
        base=[mp.mpf(0)]*i+d
        base=base[:nterms-1]
        # multiply by F
        out=[mp.mpf(0)]*(nterms-1)
        for a,fa in enumerate(F):
            for m in range(nterms-1):
                if m+a<nterms-1: out[m+a]+=fa*base[m]
        cols.append(out)
    for i in range(dr+1):
        cols.append([-(co[m-i] if m-i>=0 else 0) for m in range(nterms-1)])
    for i in range(ds+1):
        cols.append([-(1 if m==i else 0) for m in range(nterms-1)])
    fixed=dq
    free=[j for j in range(n_unk) if j!=fixed]
    M=mp.matrix(Nord,len(free)); b=mp.matrix(Nord,1)
    for r in range(Nord):
        for jj,j in enumerate(free): M[r,jj]=cols[j][r]
        b[r]=-cols[fixed][r]
    try: x=mp.lu_solve(M,b)
    except ZeroDivisionError: return None
    v=[None]*n_unk
    for jj,j in enumerate(free): v[j]=x[jj]
    v[fixed]=mp.mpf(1)
    return v[:dq+1], v[dq+1:dq+1+dr+1], v[dq+1+dr+1:]
def expo(F,Qt,R,z):
    Q=pmul(F,Qt)
    dQ=[i*Q[i] for i in range(1,len(Q))]
    return mp.polyval(R[::-1],z)/mp.polyval(dQ[::-1],z)
def other_sing(F,Qt,rmax=0.46):
    r=mp.polyroots(Qt[::-1],maxsteps=500,extraprec=200)
    return [z for z in r if abs(z)<rmax]
if __name__=='__main__':
    import statistics as st
    F=[mp.mpf(1),0,mp.mpf(-4)]   # 1-4p^2
    gp=[];gm=[]
    for dq in range(2,9):
      for dr in range(3,10):
        for ds in range(0,9):
            n=(dq+1)+(dr+1)+(ds+1)-1
            if n<14 or n>16: continue
            out=bda(F,dq,dr,ds)
            if out is None: continue
            Qt,R,S=out
            sing=other_sing(F,Qt)
            g1=expo(F,Qt,R,mp.mpf(1)/2); g2=expo(F,Qt,R,-mp.mpf(1)/2)
            # keep only approximants with no spurious root inside |p|<0.46 except the complex pair near p0
            bad=[z for z in sing if abs(z-mp.mpc(-0.287,0.342))>0.08 and abs(z-mp.mpc(-0.287,-0.342))>0.08]
            if bad: continue
            print(dq,dr,ds,'g(+1/2)=',mp.nstr(g1,4),'g(-1/2)=',mp.nstr(g2,4),'pair:',[mp.nstr(z,4) for z in sing if mp.im(z)>0])
            if abs(mp.im(g1))<1e-9: gp.append(float(g1))
            if abs(mp.im(g2))<1e-9: gm.append(float(g2))
    print('g+ : n=%d median %.3f mean %.3f sd %.3f'%(len(gp),st.median(gp),st.mean(gp),st.pstdev(gp)))
    print('g- : n=%d median %.3f mean %.3f sd %.3f'%(len(gm),st.median(gm),st.mean(gm),st.pstdev(gm)))
