import os
import sys, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0,ROOT)
import families.perfect_matching.lumped as L

n, q = 256, 2
W  = L.shell_layer_matrix(n, q)          # (n+1)x(n+1) weight chain
Pi = L.shell_reference(n, q)             # stationary masses
Pi = np.asarray(Pi, float); Pi = Pi/Pi.sum()
W  = np.asarray(W, float)
print('rows sum to 1:', abs(W.sum(1)-1).max())

# start at the all-zeros class (h=0), propagate, track max |P/Pi - 1| over supported classes
sup = Pi > 0
p = np.zeros(n+1); p[0] = 1.0
Ts, eps = [], []
for T in range(1, 61):
    p = p @ W
    r = np.abs(p[sup]/Pi[sup] - 1.0).max()
    Ts.append(T); eps.append(r)
Ts = np.array(Ts); eps = np.array(eps)

# fit the single exponential on the deep tail (last 10 depths)
m = Ts >= Ts[-1]-9
sl, ic = np.polyfit(Ts[m], np.log(eps[m]), 1)
lam1, A = np.exp(sl), np.exp(ic)
single = A*lam1**Ts
print(f'lam1={lam1:.6f}  A={A:.4f}')

# handover: first depth from which the single exponential is within 1% forever after
rel = np.abs(single/eps - 1.0)
Th = None
for i in range(len(Ts)):
    if (rel[i:] < 0.01).all(): Th = Ts[i]; break
print('handover T_h =', Th)
for tgt in (1e-1,1e-2,1e-3,1e-8):
    k = np.argmax(eps < tgt)
    print(f'  eps={tgt:.0e} crossed at T={Ts[k]}')
np.savez('elbow.npz', Ts=Ts, eps=eps, single=single, Th=Th, lam1=lam1, A=A)
