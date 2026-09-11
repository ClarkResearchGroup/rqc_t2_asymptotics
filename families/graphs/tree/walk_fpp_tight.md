# walk_fpp: single-leaf, union-bound, and shared-path front models

Code: `walk_fpp.py`. Front = biased birth-death walk, up rate a=q^2/(q^2+1),
down rate b=1-a, time in ring units (front_chain.md), so quantiles compare
directly to exact T/(n-1). Exact data: `results/q_sweep/q{q}_n{n}_mixed_
{leaf,root}.json` (`T_reach_0_001`; `T_final`/`eps_final` log-interpolated
to an exact eps=1e-4 crossing).

**A(single)**: eps(t)=P(front hasn't crossed the k=max leaf-distance edges),
killed birth-death generator. **A(union)**: eps(t)=sum over all leaves w of
the same single-path survival at d(v,w), no sharing. **B**: proper max over
leaves via a per-vertex recursion on the real tree (exact even for the
non-complete n=11,23 shapes): F(u)(t) = P(every leaf under u reached by t
after u entered) = product over children c of (X*F(c))(t), F(leaf)=1. X =
per-edge crossing law of the biased walk allowed to retreat at most r below
the edge start (r=0 = Exp(a); larger r adds memory). Root: eps=1-F(root)(t).
Leaf: climb to each ancestor sums iid r-truncated-X increments; each
ancestor's off-path sibling subtree must finish by t; combined by a forward
recursion, root-found in t. Grid dt=0.05, t<=200; X's pdf uses exact
one-step propagation (`expm(G dt)`), renormalized — a naive cumulative sum
loses the 1e-3..1e-6 tail to O(dt) Riemann bias, compounding badly under 10
levels of squaring.

## Error vs exact (percent, mean over n=7..31, leaf+root; A(single) range in brackets)

| q | A(single) 1e-3 | A(union) 1e-3 | B(r=3) 1e-3 | A(single) 1e-4 | A(union) 1e-4 | B(r=3) 1e-4 |
|---|---|---|---|---|---|---|
| 2 | -11.8 [-31,+4] | +5.3 | +12.5 | -8.4 | +5.4 | +13.9 |
| 3 | -10.9 [-20,-0.1] | +5.0 | +5.7 | -7.7 | +5.2 | +8.1 |
| 4 | -11.3 [-19,-1.6] | +3.7 | +0.9 | -8.2 | +4.1 | +3.3 |
| 8 | -12.6 [-21,-3.3] | +1.1 | -5.5 | -9.6 | +1.7 | -3.5 |
| all | -11.7 | +3.7 | +3.4 | -8.5 | +4.1 | +5.4 |

Reproduces the coordinator's headline numbers: q=8 union within 0.3-3.5%,
q=2 single vs leaf-only within 4% (root is worse, -20 to -31%: k=h misses
the branch on the tree's *other* side). Errors barely shift between eps
decades (already locally exponential at 1e-3). B is not uniformly better
than the union bound — it overshoots at q=2 (X's fat retreat-truncated tail
dominates) and undershoots at q=8 (retreat is rare, so finite r trims the
real tail) — but has the smallest all-q mean bias (+3.4%/+5.4%).

## Retreat-cap r sensitivity (Model B, root probe, q=2, eps=1e-3)

| n | r=0 | r=2 | r=3 | r=4 |
|---|---|---|---|---|
| 7 | 13.25 | 23.98 | 26.24 | 27.42 |
| 15 | 16.75 | 29.66 | 32.27 | 33.65 |
| 31 | 20.13 | 35.15 | 38.10 | 39.66 |

r=0 (bare Exp(a)) undershoots badly; r=2->3->4 still adds 3-5% per step,
matching front_chain.md's slow tail-rate convergence in truncation depth.
r=3 is the headline value; r=infinity sits somewhat above r=4.

## Large-h asymptotics (Model B, root probe, eps=1e-3)

| h | n | q=2 T | q=2 incr. | q=8 T | q=8 incr. |
|---|---|---|---|---|---|
| 4 | 31 | 38.10 | - | 17.13 | - |
| 6 | 127 | 49.54 | 5.72 (avg/lvl) | 22.69 | 2.78 |
| 8 | 511 | 60.87 | 5.67 | 28.18 | 2.75 |
| 10 | 2047 | 72.18 | 5.66 | 33.65 | 2.73 |

Quantile grows linearly in h with per-doubling increment 5.65-5.74 (q=2) and
2.73-2.79 (q=8), flat from h=4 to h=14 (audit F-tree-8 extended the table):
it does NOT converge to the ballistic 2/(a-b) = 3.33 / 2.06. The excess is
the max-over-2^h-leaves (extreme-value) term, itself linear in h, and its
derived rate is the branching-random-walk velocity v* = inf_s [ln2 +
ln phi(s)]/s (phi the MGF of the edge law): v*(2) = 6.45, v*(8) = 2.84 at
r=infinity, 6.00/2.82 at r=3. The measured increments above sit just below
v*(r=3) and are still rising toward it (smoothing_tight.md); the earlier
candidate c(q) = 2(q^2+1)/(q^2-1) + ln2/mu(q) borrowed the wrong rate
(hole-relaxation mu(q), not the walk's own tail) and its numeric match was
coincidental, not derived.
