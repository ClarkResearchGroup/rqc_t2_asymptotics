# Upstream material for `brickwork/{open,periodic}_boundary`

*Archivist survey, 2026-08-30. Source repo `../graph_t2_simplified`, READ-ONLY,
HEAD `91ae5a1`, 7 dirty paths (none brickwork). Written incrementally as found.*

## HEADLINE

**Upstream has exactly one plain-brickwork route, and it does respect the
alternation.** It is `tools/eight_notions.py` — `brickwork_layers` +
`notions_curve`, added in commit `d5ddd36` ("Phase D"). It is a **dense
`2^n x 2^n` route capped at `MAX_N = 12`**, and it is the *only* thing in that
repo that knows what plain brickwork is.

**Everything else labelled "brickwork" upstream is a different object.**
`tools/fast_architectures.py` is PB / PBFE — *permuted* brickwork, which
**correlates consecutive layers**. Its own docstring in `eight_notions` says
the correlation "also breaks the collapse of the 16 orientation words onto two
sectors", which plain brickwork does not do. Do not reach for that file.

**The paper's 50-qubit figure was NOT produced by any code in that repo, and
never was.** See §4 — this is the single most important negative result here.

---

## 1. The route that exists: `tools/eight_notions.py`

### 1.1 The layer spec — both boundary conditions, one keyword

```
brickwork_layers(n, periodic=True)  ->  [([even], None), ([odd], None)]
    even = [(i, i+1) for i in range(0, n-1, 2)]
    odd  = [(i, i+1) for i in range(1, n-1, 2)]
    if periodic and n > 2 and n % 2 == 0:  odd = odd + [(0, n-1)]
```

A **cycle of length 2**, not one averaged layer. Both of our cells come from
this one function; **`periodic=True` is the DEFAULT**, and `architectures(n)`
calls it bare — so upstream's `'brickwork'` entry is our
`brickwork/periodic_boundary`, and `brickwork/open_boundary` (the one the
paper's figure is about) is reached only by passing `periodic=False`
explicitly. Anyone porting `architectures()` wholesale imports the periodic
cell under the unqualified name. Our `registry.translate('brickwork')` already
raises on the bare name, which is the guard for exactly this.

Sanity: for even `n`, both layers are **perfect matchings** in the periodic
case (`n/2` disjoint pairs each). Open case: even layer is a perfect matching,
odd layer has `n/2 - 1` pairs and leaves sites `0` and `n-1` idle. That
asymmetry is the entire reason open and periodic are separate cells.

### 1.2 The applier — how the alternation is honoured

`notions_curve(n, q, layers, depths)`, one line:

```
P = P @ Ks[t % len(Ks)]
```

`P` is a dense `2^n x 2^n` propagator, `Ks` the list of per-phase layer
kernels. Depth `T` is the ordered product `... K_odd K_even K_odd K_even`,
never a power. The docstring states the rule outright:

> "`layers` is a layer CYCLE: depth t applies `layers[t % len(layers)]`, so
> brickwork's alternating product is expressed directly rather than being
> forced into a matrix power."

And it is **pinned as a test**, `tests/test_eight_notions.py:133`
`test_brickwork_is_an_alternating_product_not_a_power`, whose last line is the
refutation the brief quoted:

```
avg = 0.5*(Ks[0] + Ks[1])
assert not np.allclose(Ks[0] @ Ks[1], avg @ avg)
```

That is the good practice from my A1 survey (pinning a refuted claim in the
refuted direction) applied to exactly our trap. **Port the assertion, not just
the applier.**

### 1.3 What this means for our repo — the gap is a DRIVER, not an operator

`shared/kernels.apply_layer` already accepts a single deterministic disjoint
gate set (`[[matching]]`); its own docstring lists `alternating_disjoint` as
one of the three rules it covers. So the shared *operator* is not missing.

What is missing is the **depth loop**: `registry.LAYER_RULE_APPLIERS
['alternating_disjoint'] is None`, and its comment already diagnoses this
correctly —

> "`alternating_disjoint` additionally needs depth-dependent layers (the
> depth-T kernel is an alternating product, not a power), which no caller
> here supports yet."

**So: it must be written here, but it is small.** Roughly a `apply_cycle(S,
layer_cycle, t0, steps, ...)` that indexes `t % len(cycle)`, plus
`families/brickwork/*/ensemble.py` returning the 2-cycle. Upstream's
`notions_curve` is the wrong thing to port — it fuses the driver, the eight
notions, the argmax bookkeeping and the sector loop into one function, which is
the exact coupling `shared/notions.py` was carved apart to remove (see my A2f
note). **Take the two lines and the test; leave the function.**

`apply_layer`'s row-carrying representation is also strictly better than
upstream's here — see §3.

---

## 2. Where the 50-qubit figure came from: NOT from that repo

`Planning`-relevant negative result, stated as plainly as I can:

**`plots/brickwork_nscaling.png`, `brickwork_anticoncentration.png` and
`brickwork_anticoncentration_gap.png` have never been reproducible in
`graph_t2_simplified`, and upstream says so in two places.**

`plots_for_paper/FIG_REPRODUCTION_STATUS.md`:

> "`brickwork_anticoncentration.png`, `brickwork_anticoncentration_gap.png`,
> `brickwork_nscaling.png` — **not attempted yet** (brickwork family
> deferred)."

`WORKING_NOTES.md` ("Figures not attempted"), more strongly:

> "**The brickwork machinery does not exist in this repo at all.**"

Checked and confirmed, not taken on trust:
- No `*brick*` file anywhere in the tree.
- No brickwork entry in `data/` (`fast_arch_mc`, `full_search`, `graph_census`,
  `graph_connections`, `graph_t2`, `recovery` — none).
- No brickwork figure in `plots/figures/` or `plots_for_paper/figures/`.
- `git log --all -S brickwork` returns only the eight-notions and paper-source
  commits. **The initial commit (`30b46f7`, 2026-08-22) contains no brickwork
  and no tensor-network code**, and `WORKING_NOTES.md` records
  *"deleted the tensor-network library and the t>2 machinery (2026-08-16)"* —
  i.e. the deletion predates version control. It is not recoverable from
  history.

So the honest answer to "something computed it": **yes, and it is gone.** The
50-qubit curve came off the pre-2026-08-16 tensor-network codebase (or a
cluster run of it), which was never committed here.

### What the figure actually is — and it is much cheaper than it sounds

The paper (`theory/belkin_2designs.tex` §"Brickwork", the `sec:brickwork`
Results subsection) is explicit that the 50-qubit computation is **one label,
not a max over labels**:

> "We find empirically that the optimal experiment always corresponds to
> preparing an antisymmetric state on the two endpoints of the line and a
> symmetric state in the bulk … `a = [1 0 0 … 0 0 1]`. We call this irrep the
> **entangled boundaries** experiment … **For this particular choice of
> experiment** we compute the error numerically out to 50 qubits."

**That is the whole trick.** Nobody diagonalised anything at n=50 and nobody
searched 2^50 labels. One fixed same-sector label, evolved. And the figure's
caption says the entangled-boundaries curve is *the* data, with the closed form
`f(n,q,eps)` (`eq:brickwork_formula_template`, with `alpha` and `beta` given in
closed form at `eq:brickwork_alpha`/`eq:brickwork_beta`) plotted against it as
a **semi-empirical model that is only a lower bound**:

> "the entangled boundaries bound is tight everywhere tested, while the
> analytical form `f` is merely a very good approximation."

Two consequences for us:

1. **The entangled-boundaries leader is `[V]`-measured, never proven** — "we
   find empirically that the optimal experiment *always* corresponds to". Same
   epistemic status as the star's even-parity leader and the path's ends-up
   label from my graph-family survey. **This is the third family whose
   dominant-label rule is measured-not-proven, and the pattern from that survey
   holds:** the leader is where the slowest modes localise, and for open
   brickwork that is the boundary — the *same* localisation as `graphs/path`.
   That is a real cross-check available to us: path and brickwork/open share a
   connectivity and land on the same leader by different layer rules.
2. **The closed form is already fully written down**, `alpha`/`beta` in the
   paper, so `brickwork/open_boundary`'s "semi-empirical formula" rung does not
   need re-deriving — it needs *checking*. `beta` in particular is an
   intimidating but completely explicit expression in `n` and `q`.

The paper also says the periodic case was never written out:

> "By a similar strategy one may obtain asymptotic formulas for the
> periodic-boundary-condition brickwork and for the linear and circle graphs."

**So `brickwork/periodic_boundary` has a stated method and no stated formula.**
That is a genuine open item, not an import.

---

## 3. THREE ROUTES, THREE RESOURCES EACH

Same discipline as the graph-family survey: **time, memory, dynamic range**,
per route. All numbers below are **measured tonight on this box** with
`/opt/miniconda3/envs/rqc-t2/bin/python`, `q=2`, `uptime` load 1.7–10, using
`shared.kernels.apply_layer` — i.e. *our* code, not a quoted docstring.

| route | status | time | memory | dynamic range |
|---|---|---|---|---|
| **R1** dense `2^n x 2^n` propagator (upstream `eight_notions.notions_curve`) | exists upstream, `MAX_N = 12` | binds first | ~n=14 | never |
| **R2** row-carrying, all `2^n` labels (`apply_layer`, L=2^n) | **works here today** | **binds: n=13** | n=14–15 | never |
| **R3** row-carrying, ONE label (`apply_layer`, L=1) | **works here today** | **binds: n=26** | n≈28 | never |
| **R4** MPS / TEBD, one label | **does not exist anywhere** | ~n·chi^3·T | negligible | never |

### R2 — all labels, our `apply_layer`, T=8, open BC

| n | time (process) | state | 3 live copies |
|---|---|---|---|
| 8 | 0.01 s | 0.5 MiB | — |
| 10 | 0.12 s | 8 MiB | — |
| 12 | **2.85 s** | 0.125 GiB | 0.4 GiB |
| 13 | **14.5 s** | 0.500 GiB | 1.5 GiB |
| 14 | **101 s** | 2.00 GiB | 6.0 GiB |

~7x per site. **Time binds, and it binds at n=13**: n=14 at T=8 is 101 s, so
any realistic depth sweep at n=14 is over the 120 s cap while still inside
`budget.predict_bytes`' 8 GiB. This is the *opposite* of the graph families'
spectral route, where memory bound first. **Do not carry "memory is the wall"
across from `graphs/path`.** Same connectivity, different wall.

Note R2 beats upstream's R1 by a real margin and it is worth saying why:
upstream forms `P @ K` as a dense `2^n x 2^n` **matmul per depth** (`O(8^n)`);
`apply_layer` spreads gate-by-gate over a `(2,)*n + (L,)` array, `O(n·4^n)`.
That is the whole of upstream's `MAX_N = 12` cap. Consistent with my A4 finding
that `MAX_N = 12` is an unfounded ceiling — **it is a fact about their
representation, not about the family.**

### R3 — ONE label, open BC, T=10 — the paper's setup

| n | time | state |
|---|---|---|
| 16 | 0.024 s | 0.5 MiB |
| 20 | 0.62 s | 8 MiB |
| 22 | 3.2 s | 32 MiB |
| **24** | **13.7 s** | 128 MiB |

~4.3x per two sites. Extrapolating: **n=26 ≈ 60 s (inside the cap)**, n=28
≈ 260 s (outside the 120 s cap, inside tonight's 600 s), n=30 needs 8 GiB of
state and ~3 copies — memory refuses. **Time binds first, at n=26.**

**So R3 alone gets `brickwork/open_boundary` to n≈26 with no new theory and no
new code beyond a ten-line alternating driver.** That is already past every
`graphs/*` reach in my earlier survey except `complete`. It is not 50.

### Dynamic range: brickwork does NOT make it four families

Measured, not assumed. The row representation keeps the state a **probability
vector at every depth** — non-negative, sums to 1, nothing cancels. Smallest
non-zero entry after T layers is exactly `r^(n-1)` with `r = (1 - 2c)/2 = 0.1`
at q=2 (measured: 1e-7 at n=8, 1e-11 at n=12, 1e-13 at n=14, 2.5e-22 at n=24).
Float64 underflows at ~1e-308, so this route runs out of **dynamic range at
n ≈ 307** — three hundred sites past where time stops it.

And upstream's `ErrorOverflow` cannot fire here: all three copies live in
`tools/{bipartite,sector,complete_graph}_t2.py`, the **star and complete
sector solvers**, and brickwork touches none of them.

**Verdict: brickwork is a THREE-family problem, not four.** The queued
`shared/` log-space-carry work does not need to wait for brickwork and
brickwork does not need to wait for it. If R4 (MPS) lands, re-ask — MPS carries
a running `log_norm` precisely because *its* normalisation does drift
(`mps_t2` does exactly this) — but that is a property of the MPS route, not of
the family.

### `figure_common.FIGURE_MAX_N` — checked, and it has NO brickwork entry

`{linear 16, circle 16, complete 20, star 22, lollipop 18, hourglass 18,
bridge 18, tree2/3/4 13}`. **No brickwork key.** So it cannot mislead by
under-reporting a brickwork reach the way it does for complete and star.

**But its absence misleads the other way**, and someone will do this: grepping
for a brickwork limit finds nothing, next to nine families that have one, and
concludes brickwork is out of reach. It is not — R3 reaches 26 tonight. The
right reading of a missing key is *"never attempted"*, which is exactly what
`FIG_REPRODUCTION_STATUS.md` says in words two directories away.

---

## 4. R4 — the route to 50 qubits, and the archived code that ALMOST is it

`tools/mps_t2.py` (900 lines, 130 tests, every primitive validated against
dense). Its first line:

> "STATUS: **ARCHIVED** (2026-08-24). Correct and tested … but not the route
> to use. … **REVIVE IF: you need ONE known label at n >= 20.** The MPS cost
> is ~n^2 with an O(1) bond (measured: max bond 36 at rtol=1e-10, flat in n
> past n ~ 16), against CSR's 2^n, so a single-label large-n curve is exactly
> the case it wins."

**"One known label at n >= 20" is a verbatim description of the paper's
brickwork figure.** This is the closest thing upstream has to the missing
machinery.

### But it is `graphs/path`, not `brickwork/open_boundary` — read the title

Its subject line is *"MPS route for **linear-graph** label histories"* and its
layer is `K = (1/m) sum_e G_e` — **the `edge_averaged` rule**. It is our
`graphs/path` cell, not our brickwork cell. Porting it and calling it brickwork
is precisely the F3 trap the registry's `LAYER_RULE` exists to catch: same
connectivity, wrong rule, silently plausible numbers.

### The reason it was archived does not apply to brickwork — this is the point

It was archived for a specific, recorded cost. `ideas/mps_shared_background.md`:

> "single-label MPS was **90–700x slower** than dense CSR at n = 8..16,
> dominated by **O(m*n) small factorizations per layer** from compressing after
> every edge-add."

That cost is **entirely** the sum over `m` edges: `layer_mpo` builds a
bond-dimension-6 MPO for `sum_e G_e`, and the whole `apply_layer_shared` design
note exists to stop the per-edge adds inflating every bond.

**A brickwork half-layer is not a sum. It is a product of disjoint
nearest-neighbour gates — an MPO of bond dimension 1.** No edge average, no
shared-background accumulation, no per-edge compress. It is a textbook TEBD
sweep: `n/2` two-site gates, one SVD each, `O(n·chi^3)` per layer.

**So the 90–700x penalty that archived this route is a penalty brickwork does
not pay.** An implementer reading only the STATUS line will conclude MPS is a
dead end here. It is the opposite: brickwork is the *easy* case of that file.

### I measured the bond dimension, because the whole route stands or falls on it

Exact single-label state (entangled-boundaries label `b = 100…001`, same
sector, q=2), evolved with the true alternating cycle, then SVD across every
cut. **Max effective Schmidt rank over all cuts, rtol=1e-10:**

| BC | n | T=2 | T=4 | T=8 | T=12 | T=16 | T=20 | T=24 | dense cap |
|---|---|---|---|---|---|---|---|---|---|
| open | 12 | 4 | 16 | 14 | 10 | 8 | 6 | 6 | 64 |
| open | 16 | 4 | 15 | **18** | 14 | 10 | 8 | 6 | 256 |
| periodic | 12 | 16 | 16 | 14 | 12 | 10 | 6 | 6 | 64 |
| periodic | 16 | 16 | **32** | 26 | 19 | 12 | 12 | 8 | 256 |

Three facts, all measured:
1. **The bond PEAKS EARLY (T ≈ 4–8) and then DECAYS.** It has to — the state is
   relaxing to the stationary product state. So the hard depth is the shallow
   one, and the interesting depth (the eps=0.01 crossing, `~log n / log(5/4)`,
   about 20–30 layers at n=50) is on the *cheap* side of the peak.
2. **Growth in n is nearly flat**: open peaks 16 -> 18 going n=12 -> 16, at a
   cut budget that grew 4x. Consistent with upstream's "max bond 36 … flat in
   n past n ~ 16" for the linear graph.
3. **Periodic costs ~2x the bond of open**, exactly as expected — the wrap bond
   makes it a ring, and a ring MPS pays a squared bond or a second cut.
   `chi = 64` covers both with margin at these sizes.

**Extrapolation warning, mine:** n=16 -> n=50 is a 3x extrapolation on a
quantity I measured at two sizes. It is strongly suggestive, not settled. The
cheap way to settle it is to run the same measurement at n=18, 20 on R3 (0.1 s
and 0.6 s respectively) before anyone budgets an MPS implementation.

### What R4 would cost us to build — and the one thing it cannot do

Reusable from `mps_t2.py` *as adapted primitives*, not as a file:
`compress` / `right_canonicalize` / `compress_backward` (bond truncation with
a `ChiExceeded` raise rather than silent over-truncation — that failure
discipline is worth stealing outright), `delta_mps`, `stationary_mps`,
`log_weighted_norm2`, `normalize` with a carried `log_norm`, and the Z2
parity-blocked variants (`apply_layer_z2`, `_block_svd`) which exploit the
Hamming-parity conservation brickwork also has.

Not reusable: `layer_mpo`, `_split_gate`, `apply_layer_shared` and the entire
shared-background design — all of it exists to handle the edge *average*.

**The blocking limitation: `mps_t2` is SAME-SECTOR ONLY.** Its "parity" is
Hamming parity *within* the same sector; there is no mixed-sector object in the
file. That is fine for the paper's figure (the entangled-boundaries label is a
weak/same-sector, relative-error quantity) and it is fine for `1_anticoncentration`,
`3_relative_weak`, `5_additive_weak`, `7_measurable_weak`. It **cannot** give
`4_relative_strong`, `6_additive_strong`, `8_measurable_strong` — and §5 says
two of those three are outside the licence at even brickwork depth anyway.

---

## 5. The two live constraints, carried in, and what they do to the route menu

These are OUR results, not upstream's. Repeated here because the brickwork
folders have no code and whoever writes it will read this file first.

### 5.1 A1 is FALSE at even brickwork depth, both BCs

`STATUS.md` item 10 / `theory/convergence_reductions.tex`, computed at n=4 and
n=6:

> "**A1 is false** there, for both boundary conditions … `additive_strong` and
> `measurable_strong` **must not be computed at even depth** … and the error
> **under-reports**, i.e. it points in the direction that **certifies a design
> which has not been certified**."

Practical effect on everything above: **the strong notions are unavailable at
even depth regardless of route.** Combined with `mps_t2` being same-sector
only (§4), the strong column of the brickwork row is the thin part of this
family, not the reach.

Two consequences an implementer should get for free rather than rediscover:
- **A route that only does the same sector is not as crippled as it looks.**
  R4/MPS delivering notions 1, 3, 5, 7 at n=50 while the strong notions are
  licence-blocked at half the depths is a reasonable trade, not a compromise.
- **The even-depth exclusion and the `pcg`-style "just take `K^T`" habit are
  the same failure wearing two hats.** Both silently produce a number that is
  too small. Any brickwork driver should refuse an even depth for the strong
  notions the way `notions_at_depth` already requires
  `sector_collapse_licensed` with no default (my A3 note).

### 5.2 The palindrome parity is OPPOSITE to the i.i.d. families'

Adam, quoted in `TASKS.md` T14:

> "Brickwork's 'odd depths only' is the same lemma with a period-2 word instead
> of a period-1 one — the word is a mirror-square at odd length there and at
> even length here. **The parities are opposite**, which is a live trap: anyone
> carrying 'A1'' holds at odd depth' off the brickwork row onto an i.i.d.
> family gets exactly the wrong half of the depths."

The paper states the brickwork half independently
(`belkin_2designs.tex` L137): *"it can be shown to hold for many ensembles of
interest, such as graph-sampled circuits **or the 1D brickwork at odd
depths**"* (`app:psd_circuits`). So brickwork = odd, i.i.d. = even, and the
sentence in the paper is the one most likely to be mis-generalised because it
names both kinds of ensemble in a single clause.

**And note the two parities in §5.1 and §5.2 are not the same statement.** A1
fails at *even* depth; A1'' holds at *odd* depth. They happen to agree in which
half of the depths is safe for brickwork, which is exactly the coincidence that
will get them conflated. They are different assumptions with different proofs.
`F22` (give A1/A6/A1'' the `LAYER_RULE` treatment — required slot, no default)
is the fix, and brickwork is the family that forces it: it is the only family
in the grid where these are depth-dependent at all.
