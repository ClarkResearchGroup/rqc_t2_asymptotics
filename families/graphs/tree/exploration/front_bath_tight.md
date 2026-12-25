# Front-with-bath chain on the spine — results

Code: `front_bath.py`. EXACT reduction, approximate closure (see below).

**Construction.** M = historical-max spine position (monotone; front_chain.py's
proof that M+1 is always pristine carries over unchanged, so M's advance is
exact). Behind M, track a window of w sites (depth 0 = M), each carrying
BOTH its spine bit s_i and its off-spine neighbour's bit y_i — no assumption
that s_0=1, so a site that flickers back to identity can later revive via its
own off-spine edge with no information loss (the "re-seeding" mechanism).
y_i has no dynamics beyond the single edge (site_i, y_i) at every depth (the
"y truncated at depth 1" idea) — this is not a separate variant, it's built
in throughout. The one real approximation is the WALL edge at depth w-1
(spine continuation further behind, never tracked): **rho** redraws the
partner ~Bernoulli(rho) every ring (closed form: rate w1 to flip 1->0, rate
a·rho to flip 0->1); **vac** fixes the partner at 0.

**Finding: vac traps.** Under vac, the all-zero window state (s=0,y=0
everywhere) is a genuine absorbing state — nothing can ever act on it — and
it's reachable, so front speed and tail rate are both exactly 0 at every
q, w tested. This isn't a fluke: a spine with literally no bath support
eventually flatlines and stays there. rho avoids this (from s_{w-1}=0, rate
a·rho > 0 always revives it), giving well-defined finite numbers.

**rho results** (k=30 for w≤3, k=24 for w=4 — smaller state space):

| q | w | speed | a−b | tail rate | mu(q) | gap |
|---|---|-------|-----|-----------|-------|-----|
|2|1|0.573|0.600|0.357|0.339|+5%|
|2|2|0.570|0.600|0.334|0.339|−1%|
|2|3|0.570|0.600|0.320|0.339|−6%|
|2|4|0.570|0.600|0.328|0.339|−3%|
|3|1|0.781|0.800|0.519|0.552|−6%|
|3|2..4|0.780|0.800|0.509–0.542|0.552|−2 to −8%|
|4|1|0.870|0.882|0.596|0.672|−11%|
|4|2..4|0.869|0.882|0.586–0.635|0.672|−6 to −13%|
|8|1|0.966|0.969|0.693|0.850|−18%|
|8|2..4|0.966|0.969|0.687–0.738|0.850|−13 to −19%|

**Speed**: converges by w=2 (flat to 4 digits after), and consistently sits
BELOW a−b, in the right direction toward the q=2 MC value ~0.55 (1/0.556
from front_chain.md's per-edge mean ~1.8) — 0.570 is within ~3% of the MC
number, much better than the bare a−b=0.6.

**Tail rate: does NOT clearly approach mu(q) as w grows.** It stays flat
(noisy at the ±0.01 level, no visible trend) from w=1 through w=4, sitting
5-20% below mu(q), with the gap WIDENING at larger q (5% at q=2, ~18% at
q=8). Two candidate readings: (a) the window saturates almost immediately
(w=1 already captures most of the effect) because the dominant physics is
local; (b) the depth-1-only off-spine truncation structurally caps how much
"revival power" the bath can supply, and this cap becomes a larger share of
the true tree's bath at higher q (more branching depth matters more). Both
push in the observed direction (rho-closure tail rate is a systematic
UNDER-estimate of mu(q)) but neither is confirmed — w=1..4 is too narrow a
range, and the w=4 numbers carry extra numerical noise from the smaller k.
This closure is a genuine local-drift derivation route, not (yet) a proof
route to mu(q) itself.
