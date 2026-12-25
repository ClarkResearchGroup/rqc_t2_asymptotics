# Deeper-bath front chain — results

Code: `front_bath2.py` (incremental results in `results/front_bath2_results.txt`,
full stdout in `results/front_bath2_run.log`, both gitignored). Generalises `front_bath.py`'s window (w spine
sites, each with a bare off-spine bit y_i) to give each off-spine
neighbour its own depth-(D-1) binary subtree (D=1 reproduces
`front_bath.py` exactly, verified to match its drift and eigenvalues on
D=1,w=1). rho closure only (vac traps, per `front_bath_tight.md`).

## A numerics fix that changes the picture

The killed generator (k spine levels stacked) turns out to be **highly
defective**: a 120-state cross-check has its dominant eigenvalue with
algebraic multiplicity >=10 (Jordan block, not diagonalizable). Both
ARPACK shift-invert and plain/shift-invert power iteration — what
`front_bath.py` used — converge to *different wrong values* depending on
the shift (15–20% off dense truth), which is why the old
`front_bath_tight.md` tail rates were flat/noisy with no clean trend. The
fix used here: propagate p(t)=p0·expm(tG) forward and fit ln S(t) = m·ln
t + lam·t + c on the late tail (S=survival prob.) — no eigenvector
convergence needed, since the log-derivative of S(t) still limits to lam
regardless of the polynomial prefactor. Matches dense eig to <1% in <1s.
**This also revises the D=1 (=front_bath.py) row itself**: tail rate at
q=2,w=1 is now 0.444 (was reported 0.357), and it now shows a clean,
monotone trend in w, unlike the old noisy table.

## Part 1: bath depth D vs w (rho closure, fresh-state initial condition)

Gap = 100(tail − mu)/mu. D=2,w=3 (65536 killed states) was tried and
dropped — extrapolated >200s/q from the nwin-scaling of the rows below,
too slow for the run budget.

| q | mu(q) | D=1,w=1 | w=2 | w=3 | w=4 | D=2,w=1 | w=2 | D=3,w=1 |
|---|---|---|---|---|---|---|---|---|
|2|0.339|0.444(+31%)|0.385(+13%)|0.359(+6%)|0.345(+2%)|0.483(+42%)|0.429(+26%)|0.495(+46%)|
|3|0.552|0.678(+23%)|0.627(+14%)|0.605(+10%)|0.594(+8%)|0.719(+30%)|0.673(+22%)|0.722(+31%)|
|4|0.672|0.796(+18%)|0.757(+13%)|0.741(+10%)|0.733(+9%)|0.825(+23%)|0.794(+18%)|0.827(+23%)|
|8|0.850|0.941(+11%)|0.929(+9%)|0.927(+9%)|0.924(+9%)|0.948(+12%)|0.941(+11%)|0.949(+12%)|

Speed converges by w=2 and sits within 0.5–1% of a−b at every D (not
tabulated — see run log).

**Trend: depth does NOT close the gap — it widens it.** At every q, going
deeper (D=2, D=3) at small w is *worse* than staying at D=1 and widening
w; D=3,w=1 is the worst row in the table for every q. Comparing at
*matched state count* (nwin=16: D=1,w=2 vs D=2,w=1) confirms it directly:
q=2 gap 13% (w=2) vs 42% (D=2); q=8 gap 9% (w=2) vs 12% (D=2). The window
needs spine *memory* (more w), not off-spine *branching detail* (more D)
— consistent with `front_bath_tight.md`'s reading (b): revival power is
capped by truncating the bath's own subtree, and adding depth to that one
off-spine branch (instead of correlating it with more of the spine) does
not relieve the cap. Depth 2 does not close the gap at q=4 or q=8;
neither does depth 3.

## Part 2/3: bath-corrected edge law (best chain D=3,w=1) vs bare v*

| q | mean | lam_bath | mu(q) | v*_bath | v*_bare | climb+v*_bath | tree incr |
|---|---|---|---|---|---|---|---|
|2|2.007|0.500|0.339|5.38|6.45|7.38|8.5|
|3|1.376|0.729|0.552|3.69|—|—|—|
|4|1.201|0.834|0.672|3.22|—|—|—|
|8|1.351|0.954|0.850|3.22|2.84|4.57|4.5|

v*_bath < v*_bare at both q=2,8 (the bath-corrected phase-type law is
slower than the bare walk, as expected — window sites can be occupied
already, adding drag). climb+v*_bath (mean crossing time + branching
velocity) lands close to the exact-tree leaf-probe increment at q=8
(4.57 vs 4.5) but under-shoots at q=2 (7.38 vs 8.5) — D=3,w=1 is the
*worst* closure row in Part 1, so this comparison inherits that gap;
D=1,w=4 (closer to mu) was not re-run through Part 2/3.

## eps-slope

1/lam_bath (2.00 at q=2) and 1/mu (2.95) are both far above the measured
local slopes (0.309 additive, 0.336 relative, n=31) — roughly 6–9x. This
chain's lam_bath does not explain the measured eps-slope; the discrepancy
is left open, not resolved.
