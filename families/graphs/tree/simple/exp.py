import sys, time
sys.path.insert(0, '.')
from core import *
q = float(sys.argv[1]); mode = sys.argv[2]; weight = sys.argv[3]; budget = float(sys.argv[4])
step = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
free = int(sys.argv[6]) if len(sys.argv) > 6 else -1
ex = Lumped(q, mode, weight, free)
t0 = time.process_time(); tau = 0.0; v0 = None; last = 0
while time.process_time() - t0 < budget:
    tau += step
    n = ex.grow(tau)
    if n == last: continue
    last = n
    tb = time.process_time()
    lam, w, y, o = ex.solve()
    print(f"{mode} q={q} {weight} tau={tau:.1f} n={n} lam={lam:.9f} w={w:.5f} t_grow+solve={time.process_time()-t0:.1f} (solve {time.process_time()-tb:.1f})", flush=True)
