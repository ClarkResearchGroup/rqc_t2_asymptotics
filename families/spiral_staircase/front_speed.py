"""
Front speeds of the operator support under the spiral (helix picture), mixed sector.

Labels: 0 = non-identity, 1 = identity (absorbing pair 11). A gate on (x, y) != (1, 1)
outputs 00 / 01 / 10 with weights (q^2-1, 1, 1)/(q^2+1).

right(): the right front, which rides the sweep. A window of W old sites ends at the
rightmost ever-infected site; the carry entering the window is drawn from pi
(the carry forgets its past in a few sites). left(): the left front, which advances
at most one site per sweep; the site past the window is drawn from pi.

Result (2e7 sweeps, W = 40): vR = q^2 - 1 and vL = 1 - q^-2 to 3e-4 at q = 2, 3, so
v = (q^4 - 1)/q^2.  Batch-mean variance growth gives D = vR-var + vL-var ~ 20.3 at q = 2.

Usage: python front_speed.py SWEEPS W Q[,Q...]     e.g. 2e7 40 2,3  (~30 s, one core)
"""
import numpy as np, numba as nb, sys, time
@nb.njit(cache=True)
def gate(x,y,w0,w1):
    if x==1 and y==1: return 1,1
    u=np.random.random()
    if u<w0: return 0,0
    if u<w0+w1: return 0,1
    return 1,0
@nb.njit(cache=True)
def right(S,W,q,seed):
    np.random.seed(seed); w1=1/(q*q+1); w0=1-2*w1; pc=1-1/(q*q)
    win=np.zeros(W,np.int8)        # old values of sites R-W+1..R ; win[W-1]=site R
    for i in range(W): win[i]=0 if np.random.random()<pc else 1
    win[W-1]=0
    tot=0; nb_=1000; bs=np.zeros(nb_); per=S//nb_
    buf=np.zeros(W+400,np.int8)
    for sw in range(S):
        c=0 if np.random.random()<pc else 1     # carry into site R-W+1 (stationary)
        # gates (k-1,k) for k = R-W+1 .. R  -> final of k-1 (discarded/stored), carry c_k
        for i in range(W):
            f,c=gate(c,win[i],w0,w1)
            if i>0: buf[i-1]=f
        # now c = c_R ; ride: gate (R+m, R+m+1) on (c, 1)
        m=0; last=W-1   # index in buf coordinates: site R is buf[W-1]
        pos=W-1
        while True:
            if c==1:
                buf[pos]=1; break
            f,c2=gate(c,1,w0,w1)
            buf[pos]=f; pos+=1
            if c2==0: m+=1; last=pos; c=c2
            else:
                buf[pos]=1; break
        adv=m
        # new window: last W sites ending at new R (= W-1+adv in buf coords)
        newR=W-1+adv
        for i in range(W): win[i]=buf[newR-W+1+i]
        tot+=adv; bs[sw//per]+=adv
    bs/=per
    return tot/S, bs.std()/np.sqrt(nb_)
@nb.njit(cache=True)
def left(S,W,q,seed):
    np.random.seed(seed); w1=1/(q*q+1); w0=1-2*w1; pc=1-1/(q*q)
    win=np.zeros(W,np.int8)   # old values of sites L..L+W-1
    for i in range(W): win[i]=0 if np.random.random()<pc else 1
    win[0]=0
    fin=np.zeros(W+1,np.int8)
    tot=0; nb_=1000; bs=np.zeros(nb_); per=S//nb_
    for sw in range(S):
        c=1                                   # carry from the identity region into site L-1
        # gate (L-1, L): input (c=1, win[0])
        fL1,c=gate(1,win[0],w0,w1)
        for i in range(1,W):
            f,c=gate(c,win[i],w0,w1); fin[i-1]=f
        oldnext=0 if np.random.random()<pc else 1
        f,c=gate(c,oldnext,w0,w1); fin[W-1]=f
        if fL1==0:
            adv=1
            win[0]=0
            for i in range(1,W): win[i]=fin[i-1]
        else:
            adv=0
            for i in range(W): win[i]=fin[i]
        tot+=adv; bs[sw//per]+=adv
    bs/=per
    return tot/S, bs.std()/np.sqrt(nb_)
S=int(float(sys.argv[1])); W=int(sys.argv[2])
for q in [int(x) for x in sys.argv[3].split(',')]:
    t=time.time(); vr,er=right(S,W,q,1); vl,el=left(S,W,q,2)
    print(f'q={q} W={W} S={S:.0e}: vR={vr:.5f}+-{er:.5f} (q^2-1={q*q-1})  vL={vl:.5f}+-{el:.5f} (1-q^-2={1-1/q**2:.5f})  v={vr+vl:.5f} vs (q^4-1)/q^2={(q**4-1)/q**2:.5f}  {time.time()-t:.0f}s',flush=True)
