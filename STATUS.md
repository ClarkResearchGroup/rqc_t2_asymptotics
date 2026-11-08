# Project status

*Manager-maintained. Written for the user; no agent writes to this file. Digests
are given on request rather than on a schedule — keep this file current, but
don't build reporting infrastructure around it. Updated
whenever an agent reports back or a decision lands. Living document — rewritten
in place, not appended to. History is in `git log -p STATUS.md`.*

**Last updated:** 2026-08-30, adding items 19–21 (the brickwork tensor-network
route) on top of the restoration below. It had accumulated four
copies of item 7, three orphaned table fragments, and a bottom half two days
stale that contradicted its own top half — the exact decay `README.md` warns a
living document against. Nothing was resolved to do it; **content was moved or
dropped only where the file already said elsewhere that it was settled.** Prior
text is in `git log -p STATUS.md`.

---

## Overnight 2026-09-03 — handoff

**The organising question changed.** Framing is yours: a lightcone argument
shows depth must suffice for information to travel between every pair of
nodes, so the target is **graphs as local as possible with exponential
lightcones**. Everything below sorts into that frame.

**`theory/lightcone.tex`** (`2c95537`, `f675b3c`): `thm:edgeavg`, a fixed-witness
TVD lower bound for edge-averaged layers, for the single-zero mixed-sector
label; a per-family epidemic heuristic, reconciled with the Monte Carlo. **The
open gap is the local-mixing factor** — measured/predicted `~3.1–4.0`, `2.5` on
`complete`, falling with `n`.

**`families/graphs/lightcone`** (`7795aaa`, `4edd68b`): Monte Carlo worst-site
cover time of the one-random-edge-per-layer epidemic, `n = 6..128`. **Two
classes by expansion, not degree**: cycle and prism linear in `n` (`R^2 =
1.0000`, free power `p = 1.00`); hypercube, complete, star, tree,
random_regular best fit `ln n` (free power `p = 0.02–0.08`, degenerate with
`ln n` on this range). Audited — F-lc-1 fixed (random_regular worst site now
taken over all sources, `+5–10%`).
`figures/lightcone_vs_measured.py` plots measured `additive_strong` gates per
site against the MC, with per-family constants `c_fam`: cycle `4.15`, prism
`3.62`, hypercube `3.93`, star `3.49`, complete `2.63`, tree `4.31`,
random_regular `3.58`, cayley `3.38`; last-`n` ratios `3.1–4.0` (`2.5` on
complete), mean `3.3`.

**`families/graphs/tree`** (`55098e7`): incomplete binary tree, `d = 2`, every
`n`; exact max over sites `n = 4..16`, rank-8 `n = 17..21` (`n = 22` over cap).
`T/n`: `13.1` (4), `24.6` (8), `30.3` (12), `34.1` (16), `~35` (20–21). The
mixed sector dominates at all `n` (ratio `1.1 -> 1.9`) with a single-zero
argmax verified exhaustively at `n = 8, 10, 12` (within `0.7%`), so the plotted
values are the true max **[VERIFIED]**; the same-sign sector's argmax is "all
zeros except one leaf", `1.4–1.7x` above its probe (weak notions only). Tree
sits `~1.8x` above random_regular and **above** the cycle for `n <= 16`, as the
root-bottleneck heuristic predicted; the MC predicts the cycle overtakes near
`n ~ 30–40` **[GUARD]**. Audit F-tree-1/2 open (a README wording error; an
`n = 16` same-sector check in progress).
[Superseded by the 2026-09-04 section below: exact now runs to `n = 31`,
rank-8 above `n = 16` measured low, and the cycle crossing is at `n ~ 21`,
not `30–40`.]

**`families/graphs/random_regular`**: `k = 8` seeds at `n = 6..18` (`k = 6` at
20), max over sites, SEM `~0.5–0.7`. `T/n`: `10.15`, `12.91`, `13.66`, `15.03`,
`16.76`, `17.54`, `18.19`, `19.24`. `n = 22` x 3 seeds done under an overnight
3600 s cap exception (values pending merge); `n = 24` seed 0 running.
`growth_fits.py`: `ln n` preferred over `sqrt n` by `dAIC 1.9` only, linear
excluded; gates per site linear in instance diameter (`r = 0.93`) — separating
`ln n` from `sqrt n` needs `n ~ 38`.

**`families/graphs/clique_path`** (`0f08f15`): row of cliques (`m` cliques of
size `k`, complete-bipartite joins), the high-degree local corner. Exact route
is direct tensor contraction on per-clique weight coordinates, reaching `n =
49` cheaply, validated to `1e-15`; mixed argmax is single-zero at an **end**
clique, same-sector `b = 0`. Audit clean except a copy-paste table row (`(4,2)
= (8,2)/8`) and two instances missing from the battery JSON — being fixed;
family being added to both figures and the MC.

**Infrastructure**: `numba 0.67.0` pinned; `shared/kernels_numba.py` dispatched
from `apply_layer` (`USE_NUMBA`, exact to `1e-14`); parallel seed driver with
BLAS pinning; 600 s cap default, 1800–3600 s overnight exceptions recorded per
run.

**Needs you (morning):**
1. Accept the lightcone classification (expansion, not degree) as the
   organising principle, and decide whether the local-mixing factor `~3.3` is
   worth deriving.
2. `n = 22–24` random_regular needs the cap raised permanently, or symmetry
   lumping — random instances have none. [The tree half is done: subtree
   swaps turned out to be enough, because the query row's stabiliser
   factorises — see 2026-09-04 below, exact now to `n = 31`.]
3. F-tree-1/2 and the clique_path table fix are in `_agents/TASKS.md`.
4. Whether to pursue the tree closed form next (root bottleneck + subtree
   recursion looks tractable) or the row-of-cliques `k -> infinity` limit.
   [The exact curve now gives it a target to reproduce: `T ~ n log n` mixed,
   `T ~ n` same-sector, with the per-band slopes in the 2026-09-04 section.]
5. Whether the two-constant form `T = A*cover + B*n` is the semi-empirical
   formula to adopt, with `A` and `B*deg` the fitted constants (`PATTERN 25`
   wants each constant named and what it absorbs).
6. Raise the default cap to 1800 s?

### Addendum, 2026-09-03

- **`random_regular` `n = 22` (`k = 3`, overnight 3600 s cap exception)
  merged**: per-seed `additive_strong` `T/n` (max over sectors of
  `T_reach_argmax_site / 22`, from `results/rank8_maxsite_n22_seed{0,1,2}.json`)
  — seed 0 `17.26`, seed 1 `19.41`, seed 2 `18.53`; mean `18.40`, SEM `0.62`.
  `n = 24` seed 0 was still running at time of writing (file:
  `results/rank8_maxsite_n24_seed0.json` when done).
- **`clique_path` `(7, 7)`** mixed single-zero-end curve converged (`586 s`):
  `T/n = 18.08` at `n = 49`; the family is now on both figures and in the
  lightcone MC; its measured/MC ratio `2.8` at `n = 49` sits inside the
  degree-3 families' `3.1–4.0` band and below complete's `2.5`. Audit F-cp-1
  (the `(4, 2)` table row was `(8, 2)/8`) fixed; `(4, 2)`/`(2, 4)` are now in
  the battery JSON.
- **Tree rate** (`families/graphs/tree/theory_rate_attempt.tex`):
  `n(1 - lambda_1)` plateaus at `0.35 +/- 0.01` over `n = 12..21`, both
  sectors **[VERIFIED]** — bottleneck-limited like path (`0.2`) and cycle
  (`0.4`), not expander-like (LPS `1.09`, complete `1.16`); candidates `0.2`
  and `0.4` rejected. Domain walls do not hop in real space on the tree, so a
  line-graph eigenproblem is the open route (`T-tree-1`). Tree true-max
  confirmation at `n = 13, 14, 16` (same sector) is in progress
  (`results/truemax.json` when done).
- **Mixing factor** (`families/graphs/lightcone/mixing_factor.py`):
  `T/n = A*cover/n + B` fits every family (`R^2 >= 0.94`); `B*mean_degree ~
  13–20` for all bounded-degree families (the constant-gates-per-site
  mixing-tail model), complete breaks it (`B*deg ~ 900`, degree `~ n`).
  Degree and expansion class are confounded in the current nine families —
  the unconfounded test, `random_regular` at `d = 4` and `d = 5`, is running
  now.

### Addendum 2, 2026-09-03

- **Tree true-max confirmation lands** (`6642e69`): the mixed sector dominates
  `additive_strong` at every fully resolved `n` (`8, 10, 12, 16`), and its
  argmax over all labels is a single-zero label (true max = max-over-sites
  within `0.2%`), so the plotted tree curve **is** the true max **[VERIFIED]**.
  The same-sign sector's argmax is "all-zeros-but-one-site" or all-zeros,
  `1.12–1.22x` above its max-over-sites value (`n = 8..16`, not growing) —
  weak notions only. F-tree-1 fixed (`n = 8` argmax is weight `n-2`); F-tree-2
  resolved (the `132x` amplitude proxy corresponds to a `1.14x` depth ratio).
  `n = 13/14` exhaustive scans were partial and are **not certified**.
- **Degree test lands** (`cfd003c`): `random_regular` `d = 4` and `d = 5`,
  exact max over sites, `n = 6..16`, 4 seeds, 0 over-cap, whole campaign under
  2 min. `T/n` at `n = 16`: `17.5` (`d = 3`, `k = 8`), `13.8` (`d = 4`), `12.5`
  (`d = 5`) — monotone in `d` at every `n`. Fit `T/n = A*cover/n + B`: `A =
  2.26, 2.19, 2.10` and `B = 5.95, 5.07, 4.86` for `d = 3, 4, 5`; `B*d = 17.8,
  20.3, 24.3` **[VERIFIED fits, `r^2` `0.95–0.99`]**. Verdict: the mixing tail
  is degree-driven at fixed expansion class, but `B*d` is not constant, so the
  simple `ln(1/eps)/(c*deg)` reading is too naive — three points cannot fix
  the `d`-dependence.
- Housekeeping: figure data JSONs untracked and ignored (`figures/*.json`);
  the session limit killed three agents mid-task overnight, all relaunched
  from disk state.
- Pending at the time of writing: `random_regular` `d = 3` `n = 24` seed 0
  rerun (`results/rank8_maxsite_n24_seed0.json`), path exact dense `n = 4..14`
  and cycle rank-8 `n = 18..22`
  (`families/graphs/path/results/exact_addstrong_check.json`,
  `families/graphs/lps/results/rank_r_sweep_n*__graphs_cycle.json`).

**Needs you (add):**

7. With degree now shown to set the mixing tail and expansion the cover-time
   class, is the two-variable picture (class x degree) the one to write up,
   and which family pair is the cleanest demonstration (`random_regular`
   `d = 3/4/5` for degree; prism vs `random_regular` `d = 3` for class)?
8. F-tree-3 (2026-09-04 section below): the site-index reversal is label-only
   for `tree` (maxima unaffected), but it changes actual numbers in
   `random_regular/rank8_maxsite.py::site_diagnostics`, where the wrong
   vertex reaches `nx.eccentricity`/`local_girth`. **random_regular part
   FIXED 2026-11-07** (diagnostics recomputed; the mixed-sector argmax turns
   out to sit on a triangle, see `random_regular/working_notes.md`). Tree
   part (label-only) fixed 2026-11-08.

---

## Overnight, 2026-08-31 — read this first

**All seven families now have a two-section `theory.tex`** (PM, star, complete,
cycle, path, both brickwork cells) in the house style you set on PM tonight, all
compiling clean. Each family's previous `theory.tex` is preserved beside it as
`theory_working_notes.tex`.
`STYLE_RESULTS.md` holds the eleven rules distilled from your line edits. **Most
rows are blank, deliberately.**

**Four things want your eye, in order:**

1. **`brickwork/open` HAS a verified `T(n,q,eps)` and William left it out.** The
   paper's `f = alpha(ln n - ln eps) + beta`, transcribed in this repo, verified
   over n=4..256 and eps=1e-1..1e-6 with residual `-0.01` to `+1.02` layers, and
   `1/alpha` matches our own gap to `2e-16`. It does **not** contradict
   `rem:rank` — that forbids an in-repo rank-1 truncation; this is the paper's
   dominant-eigenspace bound. He left it blank because the style forbids
   provenance marks and **an unattributed imported box felt worse than a gap.**
   Two boxes if you say yes. *(Good call to ask.)*
2. **A style rule of mine was wrong and is now fixed.** Rule 7 — absorb a
   prefactor into the remainder — is true on PM, whose gap is `Theta(1)`, and
   **false on all six others**, whose depth coefficient is `Theta(n)`: there an
   unknown prefactor costs `Theta(n)` layers. **I generalised from one family
   again.**
3. **`graphs/complete`'s `relative_strong` is one line from fillable.** Star's
   derived box at q=2 gives `1.1552 n^2 + 2.92n`; complete's own file quotes
   "predicted 1.16 n^2 = 4776 at n=64, measured 4828". Looks like a direct
   transfer, not written because complete states a scaling rather than a formula.
4. **The star's depth-gap box was dropped** — `T_2design - T_anti -> 2n
   ln((q+1)/(q-1))`. It is a *difference* of two rows, so the style test excludes
   it, but it is that family's signature result and may want a completing line.

**Also:** my map had `path`'s amplitude in the wrong column (5.67/4.46/4.21/4.31
are **relative weak**, not anticoncentration); `status.json` was stale on the
star's `additive_weak` and `relative_strong`, now fixed. **Suite is 256 passed /
6 skipped** — the baseline moved from 217 while other sessions added tests.

**Plots are today's job, per you.** The board is `status/status.png`.

---

## Where this stopped, 2026-08-30 evening

**The board is the metric now** — `status/status.png`, rendered from
`status/status.json` by `status/render.py`. **49 of 189 green (26%)**, up from
43/182 when it was first populated. Provenance for every entry is in
`status/provenance.md`.

**Four agents were told to wrap up mid-task**, so their work is landed but
partial: the eigenvector step (§2.5b) on `graphs/complete` and `graphs/cycle`,
`additive_weak` on `graphs/star`, and a per-notion reach audit on
`perfect_matching`. **Read their commits and notes before re-dispatching** — each
was asked to record what it ruled out, so a fresh agent does not re-derive it.

**The one thing I would do first next session:** `perfect_matching`'s §5
mixed-chain numbers for `128 <= n <= 1024` **exist as prose in `theory.tex` and
are in no JSON.** Recording them turns `relative_strong` from unplottable to
plottable **with no new computation at all.** Cheapest cell on the board.

**And the structural finding to carry forward:** plots buy `perfect_matching` +5
and `complete` +3, but only +1 each for cycle, path and brickwork — **because
those families have no forms to plot against.** Forms are the bottleneck, and
§2.5b (derive the dominant eigenvector, then everything follows) is the generator.
It worked completely on the star this afternoon.

---

## Overnight 2026-09-04 — tree family, exact to n = 31

**The route.** New file `families/graphs/tree/shape_lumped.py` (driver
`run_shape.py`, tests `tests/test_tree_shape_lumped.py`, 29 tests, 33s)
computes `additive_strong` exactly by lumping the `2^n` label chain onto the
orbits of `Stab(v)`, `v` the query label's marked site. Exact, not a rank
truncation: `b_v` is fixed by `Stab(v)` and the chain commutes with
`Aut(tree)`, so a row constant on `Stab(v)`-orbits stays constant on them. It
factorises because for a rooted tree `Stab(v)` is a **direct product** of the
automorphism groups of the subtrees hanging off the root-to-`v` path — the
orbit space is a tensor product of per-subtree shape spaces, and every edge
touches at most two factors. At `n = 31` that's 3.3M-29.1M states instead of
`2^31 = 2.1e9`. Ceiling ~`n = 35`; `n = 63` needs ~1e13 orbits.

**Validation** [VERIFIED]: matches independent dense `2^n` propagation to
1e-9 (n = 6, 8, 10, both sectors, every site, query families
single_zero/single_one/all_zero); reproduces `results/exact_addstrong_maxsite.json`
to the last digit at n = 4..16; orbit decomposition matches `shared/orbits.py`'s
brute-force enumeration in both orbit count and the full multiset of orbit
sizes, every vertex, n = 8, 10, 12, 14. float32 (used only above n = 31)
calibrated against float64 at n = 24, T ~ 1100: 4.2e-5 relative.

**Data**: `results/shape_lumped_merged.json` (file_cache, not committed) —
exact `additive_strong` max-over-single-zero-sites at every n = 4..31, both
sectors, every site orbit, plus all-zero and single-one for the same-sector
true max. n = 32 partial (float32, root + leaf orbits only).

Mixed-sector `T/n` (exact, the reported curve — mixed dominates at every n):
n=16: 34.071, n=20: 35.569, n=24: 39.347, n=28: 39.976, n=30: 40.122,
n=31: 40.185; n=32 best-so-far 42.853. Same-sector `T/n`: 18.102 (n=16) to
18.783 (n=31), flat.

**`T ~ n log n` mixed, `T ~ n` same-sector** — the sharpest new claim, needs
your eye. Within one BFS depth band, `T` is nearly linear in `n`: mixed
n = 24..31 fits `T = 42.765 n - 78.57`, max residual 3.5 layers (0.32%).
Per-band slope grows: 33.12 (h=2), 40.52 (h=3), 48.98 (h=4). Band-end `T/n`
fits `8.898 log2 n - 3.773`, max residual 0.239 over n = 7, 15, 31 — so the
log comes from band jumps, not in-band curvature; extrapolates to
`T/n(63) = 49.4`. Same sector's per-band slope has stopped growing (26.22,
19.52, 19.10) and its last-band fit is `T = 19.10 n - 10.30` — a different
growth class. [GUARD]: three band-end points, two band transitions.

**Argmax site is always a leaf**, at all 27 complete n — specifically the
most isolated deep leaf, a lone child (orbit size 1) whenever the BFS fill
leaves one. That's the sawtooth: at n = 24 node 11 gains a single child
(node 23) and T/n jumps 36.61 -> 39.35; at n = 32 node 15 gains node 31, the
first depth-5 vertex, and it jumps 40.19 -> 42.85. [VERIFIED]

**Rank-8 was low, sector-dependently** [VERIFIED]: against exact, on-disk
rank-8 mixed-sector numbers at n = 17..21 are 0.7-8.4% low (non-monotone,
worst at n = 19); rank-8's mixed all-zero values are 9.0-12.6% low.
Same-sector rank-8 is exact to within 0.0007%. The previously plotted mixed
curve above n = 16 was an undercount.

**Same-sector true max, now exact** [VERIFIED]: all-zero is the same
sector's argmax at every n = 16..31, beating max-over-single-zero-sites by
1.105-1.152x (mean 1.115, no trend) and beating the best single-one label at
every n. Confirms and quantifies the lower-bound caveat that was rank-8
above n = 16.

**New open finding, F-tree-3** (filed in
`families/graphs/tree/auditor_suggestions.md`): `apply_layer` maps site `i`
to flat bit `n-1-i`, but `exact_addstrong.py` clears flat bit `site` and
annotates it with `ensemble.site_roles(...)[site]`. Every per-site role/depth
on record — every `argmax_site`/`argmax_role`/`argmax_depth` — names the
**reversed** vertex. Proved at n = 8: `max|eps_apply[k] - eps_direct[n-1-k]|
= 6.7e-15` against 2.7e-1 for the un-reversed comparison. Maxima are
unaffected (same multiset, permuted). Same cause hits `rank8_maxsite.py` in
both `tree` and `random_regular` — in
`random_regular/rank8_maxsite.py::site_diagnostics` it changes numbers,
since the wrong vertex reaches `nx.eccentricity`/`local_girth`. `truemax.py`'s
`single_zero_root` is really single-zero at a leaf; its `single_zero_last` is
a weight-(n-1) single-one label. `argmax_check.py` is correct, no change
needed.

**The n ~ 30-40 cycle/tree crossing [GUARD] does not survive.** The cycle's
on-disk curve (T/n = 36.69 at n = 22, rank-8, cross-validated exact to
n = 16) passes the exact tree curve at n = 21 +/- 2, not 30-40. Caveat: the
tree's sawtooth pushes T/n back to 39.35 at n = 24, so it's not a clean
single crossing, and the cycle has no data past n = 22 — nothing beyond
there without new cycle runs.

---

## Needs you

The running list of decisions waiting on you. This section is the contract: if
it's empty, nothing is blocked on you. Answered items move to *Settled* below.

| # | Decision | When |
|---|---|---|
| 15 | **Is the overnight over — restore the 120s cap?** `CONVENTIONS.md` records the 600s lift as *"OVERNIGHT ONLY (2026-08-30) — restore 120s after"*, and the overnight shift it was raised for is now reported. It was your explicit decision, so unwinding it is too. **Live now**, because agents read the cap as a design constraint and three implementers are mid-run. See also the `README.md` note under *Watch items*. | now |
| 16 | **The strong-relative issue** — the reminder you asked for. Detail below. | you said today |
| 17 | **Tier 1: (a) or (b)** for the strong row, now that its amplitude depends on `T`. Detail below. | overnight decision, still open |
| 7 | **Results naming** for ~60 (family × notion) plots. Deferred three times; it goes live with the plots, and a convention decided after the first batch is decided too late. | today |
| 18 | **Tier 3's contents**, and whether the ablation study belongs in it or earns its own tier — it is the thing the figure already shows. | after Tier 2 |
| 19 | **The paper's brickwork caveat is half wrong, and the paper may still be editable.** `f(n,q,eps)` is now checked against data for the first time and it holds to under 1.1 layers over `n=4..256`, `eps=1e-1..1e-6`. But the paper says the deviations *"will shrink as `eps -> 0` AND `n -> infinity`"* — the first is confirmed, **the second is measured false**. Detail below. | before the paper goes out |
| 20 | **A claim's recorded range contradicts its own exceptions list**, in `brickwork/periodic_boundary`. One-line fix, not made, because a range is part of a claim and claims are yours. Detail below. | now |
| 21 | **Is the exact `2^(n/2)` brickwork route still worth building?** Its job has changed rather than gone away. Detail below. | when the grid is next planned |
| 22 | **Which small-world Cayley family next, given every smooth one has ≤3 members below n=28.** Detail below. | before LPS work continues |
| 23 | **F-tree-3: the site-index reversal.** `apply_layer` puts site `i` at flat bit `n-1-i`; `tree/exact_addstrong.py` and both `rank8_maxsite.py` do not, so every per-site role/depth and every `argmax_role`/`argmax_depth` on record names the reversed vertex. Label-only for `tree` (maxima unaffected, same multiset permuted), but it changes NUMBERS in `random_regular/rank8_maxsite.py::site_diagnostics`, where the wrong vertex reaches `nx.eccentricity`/`local_girth`. Filed OPEN in `families/graphs/tree/auditor_suggestions.md` with the decisive n=8 experiment and a suggested fix; not applied, because it touches two families' drivers. **RESOLVED: random_regular fixed 2026-11-07, tree 2026-11-08.** | now |
| 29 | **Tree: the amplitude derivation -- every local/low-order ansatz for the slow mode fails, and here is why.** Tested this round (families/graphs/tree/*_tight.md, working_notes.md 2026-09-11): weight-only, top-region, cherry-additive, wall-linear and wall-quadratic ansatze all capture a fraction of the mode's L2(pi) variance that falls to ~0 with n (wall-linear 0.56 -> 3e-5 from n=7 to 31), while the RATE is a few-wall near-vacuum property (6 walls -> 1e-8; height-3 tree -> 0.3%). The amplitudes are the class-wide normalisation on typical many-wall labels and the tree has no class variable. What survives exactly: the amplitudes as QSD moments of the dual growth process (tilted overlap moment m_n), and a two-term root-mode + leaf-band model reproducing anticoncentration depths to 0.1% at n=31 with mu_leaf(p) local. Proposed next lever: compute m_n by a tree recursion for the invasion cascade into a half-tree (the QSD's mid-size mass). Decision: pursue that, or accept the measured amplitudes. | when you next look at trees |
| 28 | **Tree theory.tex now has all eight rows -- is the table at par?** `families/graphs/tree/theory.tex` (canonical four sections, figures in the family's `figures/`, constants from `reference/*.json`). Derived: the rate mu(q) series (mu(2) = 0.3392, corrected from 0.3363), the strong-additive walk first-passage form (no constants), the strong-relative exponent n ln q, the weak rows' structure (mode expansions, rank-1 for additive weak). Measured: the anticoncentration band amplitude C_a (5.4 at n=31, growing ~0.15 n), the additive-weak O(1) amplitude 0.42, the strong-relative offset, the deep-tail exponent of the mixed sector. Three strategy items were tested and refuted this round: weight-profile (Krawtchouk) ansatz, leaf-anchored transfer matrix for mu, low-degree algebraic mu(p). Open: a derivation of any of the measured amplitudes; all are band or rare-label quantities of the wall mode. | when you next look at trees |
| 27 | **Tree: the q-dependent heuristic formula, no fitted constants -- accept the two-regime statement?** `families/graphs/tree/heuristic_tight.md` + `theory.tex`. (R2, the reported curve, eps ~ 1e-3, n <= ~100): `T/(n-1)` = the (1-eps)-quantile of a biased random walk's first-passage time over `2h` edges, up rate `q^2/(q^2+1)`, down rate `1/(q^2+1)` -- exact on a path (front_chain.md), max over far leaves on the tree; reproduces exact `T` to 0.3-3.5% at q=8 and within 4% at q=2 (leaf), +3.4% mean over q=2..8, n=7..31. Asymptotically `T ~ c(q) n log2 n`, `c = 2(q^2+1)/(q^2-1) + ln2/mu(q)` (5.4 at q=2; data at n<=31 still 8.5 and decreasing). (R1, eps -> 0): `T = (n-1)/mu(q)[ln(1/eps) + ln A]`, `mu = 1 - p - 2p^2 + 2p^3 - 2.91p^4`, `p = q/(q^2+1)` (derived, <1% at q=2,3,4); `ln A1` is now exact, not fitted -- exact enumeration and a converged lumped Lanczos give root/leaf values at n=7,15,23,24,31 (q=2) and leaf values to n=31 (q=3) (`mn_exact_tight.md`, `amp_reconcile_tight.md`, `mn_arity_tight.md`); its growth law in n is open (q=2 increments still growing at n=31, q=3 leaf increments nearly flat) -- the few-wall truncation of the dual QSD fails beyond n=15 (fewwall.md). Audits F-tree-7/8 clean except the ballistic-asymptote prose, corrected. | when you next look at trees |
| 26 | **Tree PATTERN run delivered -- does the CONDITIONAL row stand?** `families/graphs/tree/theory.tex` now has `T = (n-1)/0.336 [ln(1/eps) + 2.65 log2 n - 6.06]` for the additive_strong row, fitted on the three complete trees (residual <= 0.4%), with `mu` measured and `a, c` fitted; `pattern_report_tight.md` has rank (1-6 modes), `kappa_C`, handover depth, ablation and box. What it does NOT have: any derivation of `mu`, `a` or `c`; the same-sector all-zero amplitude shows a one-signed 2.5% residual at n=31 (slow drift not excluded). | when you next look at trees |
| 25 | **Tree: `n log n`, not `n log^2 n`, on spectral evidence -- do you accept the argument?** `tree/spectral.py` on the exact orbit operator: gap `0.335/(n-1)` in BOTH sectors, constant `n = 7..24`; four modes reproduce exact mixed `T` to 5 digits; the log is entirely in the slow mode's amplitude, `ln A` growing ~2 per doubling of `n` plus ~0.7 per level of probe depth, increments shrinking not growing. Two doublings of complete trees only (`n = 63` is out of reach exactly). One page: `families/graphs/tree/scaling_tight.md`. Open: a derivation of the per-level amplitude constants. | when you next look at trees |
| 24 | **Does the plotted tree curve get regenerated from the exact data?** The rank-8 mixed-sector numbers at `n = 17..21` are measured 0.7-8.4% LOW against exact, non-monotonically, and rank-8's mixed all-zero values 9.0-12.6% low. Exact now covers `n = 4..31` both sectors. Figures and `summary_table/` (which has no `tree` row yet) were left untouched. | before the tree curve is shown |

### 18 — figures: I have been breaking a `[user]`-marked convention

`CONVENTIONS.md` §8 says track no binaries — **rendered `.png` ignored** — with an
escape hatch needing your sign-off. **I have tracked five PNGs since this
afternoon without noticing.** The star agent followed my precedent and then
correctly flagged the conflict rather than quietly matching it.

There is now an argument that did not exist when §8 was written: you have decided
figures sit **beside each formula in the per-family writeup**, so `theory.tex`
will `\includegraphics` them and **the PDFs will not build from a clean checkout
without them.** Either §8 is amended for `figures/`, or figures are generated at
compile time from the tracked scripts and data.

**Your call — the section is marked `[user]`.** Scripts and data series are tracked
either way, so nothing is lost by untracking.

### 16 — the strong-relative issue, in full

- **`relative_strong` is the only notion in a different complexity class** —
  `T = Theta(n)` where the other eight are `Theta(ln n)`. 59 layers against 17
  at n=36, eps=0.01.
- **It merges with nothing** in the summary table, has **no closed-form
  amplitude**, and **no dominant-pair theorem exists for any family** — so its
  constant term is undetermined *by construction, not by drift*.
- Its two quoted eps-coefficients were **withdrawn**: 1.52/1.35 belong to the
  mixed additive row (upstream's slip, inherited through our canonical file into
  my reporting). The surviving 1.28 is not separable from a co-parameter since
  corrected 1.40 -> 1.512942, so it cannot be quoted either.
- Its slope **is** derived: `ln(q^2)/ln((q^2+1)/2) = 1.512942` at q=2.

*Since this was written `relative_strong` gained a closed form (commit
`5eb8864`), and the strong row gained an amplitude and a log n term (`5a08989`).
Whether that changes the question above is the first thing to check when you
pick it up.*

### 17 — the Tier 1 decision

The strong row's amplitude now depends on `T`, so depth-to-reach is **implicit**
and your written-out-and-readable rule pulls against the better model.

| | |
|---|---|
| **(a)** Tier 1 keeps the explicit constant-`kappa` row; the derived form lives in Tier 2 | table stays readable at a glance; the headline number stays one we know is arithmetic |
| **(b)** Tier 1 takes the new form | honest, but adds a log-log term to one row and breaks the shared-shape property that made the table work |

**The red ink's meaning has changed either way.** It currently marks "the one
fitted constant". The row now carries a *derived functional form with a fitted
time origin* — a different and better thing, and the marking should probably say
so.

*On the record, unquotable-as-better-than-it-is: a leftover factor 2.1 at q=2 is
the `l^1`-law rung and is **not** derived; `b` differs (−0.425 vs −2.255)
depending on whether it is fitted on amplitudes or depths, so it is currently a
container for two things.*

### 19 — the paper's `f(n,q,eps)`, checked for the first time

`families/brickwork/open_boundary/theory.tex` has carried *"the paper's
semi-empirical `f` ... has not been checked against this data"* as an open
question since it was written. It is checked now, against `eps_diag` at the
entangled-boundaries label over **`n = 4..256`** and `eps = 1e-1..1e-6`.

- **It holds.** The residual `T_measured - f` is between `-0.12` and `+1.02`
  layers everywhere, and positive at large `n` — the sign a lower bound should
  have. **And it is not a `q=2` coincidence:** the same comparison at `q = 3`
  gives `+0.04..+0.22` layers over `n = 16..64`.
- **`alpha` is not an independent constant.** `1/alpha = ln(1/sqrt(lambda_1))`
  with this repo's independently verified closed-form gap, to `2e-16` at every
  `n`. The paper's coefficient and our `[V]` gap are one statement.
- **The caveat is half right.** *"shrink as `eps -> 0`"*: confirmed, monotone
  across five decades at every `n >= 24`. *"and as `n -> infinity`"*: **false**
  — at `eps = 1e-6` the residual is under `0.05` layers up to `n = 32` and then
  climbs to `+0.72` by `n = 256`. It **decelerates** while doing so, so "grows
  without bound" would be as wrong as "shrinks"; two ansätze for the limit give
  `1.2` and `2.1` layers and disagree, so none is quoted. The onset sits exactly
  where the leading eigenvalue stops being isolated at the working depth (band
  modes within `1/e`: 1 at `n<=32`, 3 at 64, 6 at 128, 12 at 256).

The question for you is whether that second clause is worth correcting in the
text, and whether "under one layer over a 64x range in `n`" is a stronger thing
to say than what is there now.

### 20 — the contradicted range

`brickwork/periodic_boundary`'s `LABEL_CLAIM` records `verified_n: (4, 10)` for
the all-zeros leader, and its own exceptions list says *"n = 4: the tie set
coincides with the open cell's, so the two cells agree at n = 4 and the contrast
only appears from n = 6."* Both cannot be true.

Measured exhaustively over all `2^n` labels: at `n = 4` the ring's max is
attained by `0101`/`1010` and the all-zeros representative sits at ratio
**0.1296** at every depth including `T >= 4`; at `n = 6, 8, 10` it attains the
max at **1.000000**. So the exceptions list is right and the range should read
`(6, 10)`. **Not edited** — the range is part of the claim.

### 21 — the `2^(n/2)` route's job has changed

Both brickwork `theory.tex` files carry the exact `2^(n/2)` wall reduction as
the way to reach the paper's `n = 50`. A matrix-product route now reaches
**`n = 256` open (14 s, bond 37, cost LINEAR in `n`)** and `n = 40..48` on the
ring, so that is no longer what it is for. What it would now be is an **exact**
route at sizes where the only route is truncated — and above `n = 26` this
family has no exact cross-check at all. Same task, different reason, different
priority. Your call whether it still earns a slot.

*Note on item 15 while it is open: everything built for the brickwork
tensor-network route is designed to the **120 s** cap, not the 600 s one — four
entry points, each 30–115 s, rather than one that needs minutes.*

### 22 — which small-world Cayley family next

You rejected random regular graphs (your Q1 answer to the earlier ask: you want
a smooth Cayley family whose dominant eigenvector might be guessable, not an
ensemble average). So I surveyed every bounded-degree vertex-transitive
small-world family with a member at `n <= 28` — verified with `networkx` in
scratch, not just looked up:

- **LPS**: with the `r ≡ 3 mod 4` extension (now being implemented), the only
  member below `n = 2184` is `X^{5,3}` on `PGL(2,3) ≅ S4`: `n = 24`, degree 6,
  diameter 3, girth 4, bipartite, `|Aut| = 48`. `PSL(2,3)` (`n = 12`) is never
  a valid member for any admissible `p` (generator collisions). One point, not
  a ladder.
- **Hypercube `Q_m`**: `n = 4, 8, 16` (32 with lumping). Closed-form adjacency
  spectrum, diameter `log2 n`, abelian translation group `Z_2^m` so the
  Fourier/Walsh route that solved cycle applies. Degree grows as `log n`. The
  source paper (`theory/sources/belkin_2designs.tex:514`) itself names it as a
  candidate.
- **Cay(S4, star transpositions)**: `n = 24`, degree 3, diameter 4,
  `|Aut| = 144`. **Cay(S4, bubble-sort)**: `n = 24`, diameter 6. Single points.
- **Generalized Petersen Cayley members**: Möbius–Kantor (16) and Nauru (24),
  degree 3, diameter 4. Two points.
- **Circulants** `Cay(Z_n, {±1, ±s})`: every `n`, degree 4, but diameter
  `~sqrt(n)`, not small-world. `Cay(Z_n, {±1, ±2, ±4, ...})`: every `n`, degree
  `~2 log2 n`, diameter `O(log n)`, abelian, DFT-diagonalizable; not in the
  survey but the natural dense-ladder analogue of the hypercube.

**Structural fact**: every smooth bounded-degree small-world Cayley family
jumps by large multiplicative factors between valid sizes, so an n-fit of the
usual kind is impossible for any of them below the numerical wall. Reach:
dense exact route to `n ≈ 14` within the 120 s cap; rank-k Krylov to `n = 22`
(55 s, 4.3 GiB); `n = 24` projected ~220 s and ~17 GiB on this 24 GiB machine.
Symmetry lumping is exact only over `Stab_G(b)` for the query label
(`lem:equivariance` item 3; star's `reduced.py` records full-G lumping
dropping `lambda_2`), so it buys a factor `|Stab(b)|`, large only for
symmetric labels such as all-zeros.

Theory-first for LPS is a research project: every solved rate used either an
abelian translation symmetry (path, cycle: Fourier) or exchangeability (star,
complete: mean-field); PSL/PGL is non-abelian and no general-graph result
exists in `theory/`.

Options:
(a) Hypercube first: abelian, closed-form, three exact points now (`n = 4, 8,
16`) and a fourth (`n = 32`) if the `Stab(b)` lumping tool is built; the
paper's own candidate. Then the power-of-two circulant as its every-n
companion. LPS `X^{5,3}` at `n = 24` as a single non-abelian comparison point
via Krylov once memory is checked.
(b) LPS `X^{5,3}` only, at `n = 24`, exact dominant eigenvector via `Stab(b)`
lumping, and read its structure in S4 representation terms; no n-trend.
(c) Both (a) and (b), hypercube first.

Recommendation: (c).

**Flagged by the user (2026-09-02, late)**: all `additive_strong` values for
hypercube, prism, cayley and random_regular are the TVD of ONE query row,
`b=(1<<n)-2` (weight-1 Pauli), not the max over labels. That orbit is the
verified mixed-sector argmax on path, cycle, complete and (among 28 symmetric
labels) LPS, but has not been checked on the new families; until
`families/graphs/argmax_check.py` reports, treat those curves as lower
bounds. Figure legends now say `[single-zero row]`.

**Follow-up (2026-09-02, user):** filed as a standing task in `_agents/TASKS.md` — exploit Aut(Cay(G,S))-equivariance of the label kernel (lem:equivariance) via Stab(b)-orbit lumping, irrep block-diagonalization to reach n=120 (S5), or an S_m transfer-matrix coordinate; not scheduled yet.

**State at session end 2026-09-02:**

- LPS family now has code: `routes()`, a registry cell, 24+ tests, a theory
  stub set, and a general quaternion embedding so `r ≡ 3 mod 4` works.
  `X^{5,3}` (`p = 5`, `r = 3`, `PGL(2,3) ≅ S4`, `n = 24`, 6-regular, bipartite,
  diameter 3, girth 4, `|Aut| = 48` per `networkx` in the survey) remains the
  only member below `n = 2184`; `(13, 3)` raises `ValueError` (generator
  collision).
- Assumption audit filed in `theory_working_notes.tex`: A1-A6 satisfied, A7
  `[GUARD]` until checked at `n = 24`; bipartiteness reasoned to add no extra
  grading, also `[GUARD]`.
- `shared/orbits.py` built and validated to ~1e-15 against the dense route on
  cycle, path, hypercube `Q3`/`Q4`, plus two asymmetric fixtures added after
  audit finding F117 (a site-vs-bit convention reversal, fixed). 34 tests
  pass.
- `families/graphs/lps/lumped.py` (vectorized lumped-chain assembly, 11-20x
  faster than the stock loop) validated at `n = 8`; **not yet run at
  `n = 24`**. The blocker: `networkx.GraphMatcher` automorphism enumeration
  stalled past 15 minutes at `n = 24` and was killed rather than left
  running. Next step recorded: derive `Aut(X^{5,3})` structurally instead of
  by cold search (start from PGL(2,3)'s left-regular action on itself, which
  is guaranteed in `Aut`, then find the remaining coset by testing candidates
  such as group inversion composed with generator-set symmetries) -- budget
  seconds, not minutes.
- Once that lands: run `lumped.py` at `n = 24`, `b = 0` (Stab = full Aut,
  ~350k orbits expected), then the single-zero/single-one labels (Stab order
  2, ~8M orbits, ~2.4 GB chain) by analogy with cycle/complete's argmax
  pattern, and compare against the four-family reference table (same-sign
  `n(1-lambda_1)` at `n = 24`: path 0.2158, cycle 0.4137, complete 1.1602,
  star (`n = 12`) 0.7664) to see whether the `additive_strong` amplitude
  reads as exponential or polynomial in `n` -- one point only, so a magnitude
  comparison, not a fit.
- Hypercube scaffold (option (a) above) is committed and parked: degree
  grows unboundedly, deprioritized by you, retained only as the orbits.py
  validation fixture.
- Recorded as broken and off-limits until you say otherwise: the rank-k
  Krylov code (`shared/solvers.py`, `families/graphs/rank_k_reach.py`); its
  `n = 24` run was stopped mid-flight and its outputs deleted.

**Update (later 2026-09-02):** `|Aut(X^{5,3})| = 1152`, n=24 b=0 rows done in
both sectors, n(1-lambda_eff) = 1.086; next is the symmetric-label sweep for
additive_strong.

**Settled (end of 2026-09-02):** Direct eigensolve of the exact
`Stab(b)`-lumped chains (`eig_lumped.py`, `scipy` `eigs` on `M.T`, `k=8`,
four chains: `b=0` and `b=0x7fffff` single-zero, both sectors each,
`results/eig_b0.json`, `results/eig_single_zero.json`) settles the rate:
`lambda_1 = 0.9547579`, `n(1-lambda_1) = 1.0858`, identical across sectors
to `~1e-11` -- `prop:sectorsim` confirmed exact on this family. Argmax over
the 28-label symmetric sweep (`results/sweep_summary.json`): `b=0`
dominates anticoncentration and relative_weak in the same-sign sector
(`A(300) = 1.854`); the single-zero label dominates additive_strong in the
mixed sector (`A(300) = 551`, i.e. ~300x the `b=0` same-sign prefactor,
`2 x 7.582e-6` at `T=400`) -- **your bet that anticoncentration dominates
relative_weak held**, in the same-sign sector. The sweep's earlier apparent
`0.0407` local rate for single-zero/mixed (read as a possible second,
slower eigenvalue) is retracted: extending that row to `T=805` shows it
drifting up toward `0.0463` and a least-squares fit onto the eigensolve's
top-8 eigenvectors is dominated by `lambda_1` throughout -- it was an
under-converged transient. `n=24` table and derivation now in `theory.tex`;
full detail in `families/graphs/lps/working_notes.md`.

Open, needs you: whether to pursue a closed form for `lambda_1 = 0.9547579`
on `Cay(S4, 4-cycles)` via `S4` representation theory (a theorist task --
the eigenvalue sits in the trivial isotypic block already visible under the
full `Aut`, so this looks tractable), or to move on to the next Cayley
family now that LPS's single `n=24` point is exhausted (no second `n`
exists below `n=2184` to fit against, and the argmax sweep covered only 28
of `2^24` labels).

**Rank-8 route:** gated on path; hypercube (n=4,8,16) and cycle (n=8,12,16)
done and cross-checked against dense exact; LPS n=24 running; figure
`figures/rank_r_addstrong_cayley.png`. Open: the error-bound finding above
(`depth_error_bound` underestimates truncation error on hypercube n=16
mixed, rank 8 -- filed for the speed/correctness auditors).

**Reprioritised (late 2026-09-02, user):** the prism is planar/quasi-1D, hence
geometrically local, so it no longer addresses the bounded-degree small-world
question; its data (exact dense n=6..16, rank-8 to n=22,
`families/graphs/prism/results/`) stays as the bounded-degree LOCAL control.
The theorist's transfer-matrix attempt for the prism rate found no closed
form (`u_1` is ring-swap symmetric but not a function of the rung XOR;
`n(1-lambda_1) ~ 0.787` at `q=2`, non-monotone; handover in
`_agents/theorist/log.md` T-prism-1). The Cayley `S_m` tower
(`families/graphs/cayley`) is constant-degree and non-local but has only
`n=6` and `n=24` in reach (exact: `n=6` `T=61.3`; `n=24` same-sector `T=196`,
mixed pending) and is not an expander (gap 0.586 at `n=24`); it is the
structured two-point check, with `n=120` reachable only via the symmetry
TODO in `_agents/TASKS.md`. New priority: random Ramanujan d-regular graphs
(`families/graphs/random_regular`, being built from the user's
random_ramanujan construction), seeded instances at every even `n`, `d=3`,
exact dense `n=6..16` x 4 seeds and rank-8 to `n=22`, reported as
mean/min/max over seeds; purpose is the scaling class of the
`additive_strong` amplitude (polynomial vs exponential in `n`), not a closed
form. Cross-family figure: `figures/rank_r_addstrong_cayley.py`.

**random_regular results (end of 2026-09-02):** `d=3` exact dense `n=6..16` x
4 seeds and rank-8 `n=18,20` x 3 seeds (`n=22` over the 600 s cap);
`additive_strong` gates per site `T/n` mean (min-max): `n=6` 10.08
(9.65-10.22), `8` 12.26 (11.97-12.42), `10` 15.16 (13.01-17.26), `12` 16.53
(13.86-18.58), `14` 16.32 (14.38-19.57), `16` 16.40 (15.54-17.56), `18`
16.60 (15.68-17.74), `20` 20.35 (19.89-20.65); rank-8 vs exact 0.0-0.1% at
`n=12,16`; the degree-3 families (random_regular, prism, cayley) overlap in
gates per site while the cycle (degree 2) sits well above: degree, not
locality, organises the picture at `n <= 24` `[GUARD: n <= 20, one probe
label]`. Caveat: on random instances the single-zero probe label's site
matters by up to 26.7 depth units (~13% of `T`) at `n=12` (max over sites vs
fixed site), so future runs should max over a few sites. Open: (a) `n=22+`
needs the cap raised or lumping; (b) user's proposal of a "row of cliques"
family (blow-up of the path, `m` cliques of size `k` joined by complete
bipartite graphs: high degree, local, lumpable to `(k+1)^m` states) as the
fourth cell of the degree x locality 2x2 -- not started; (c) audit findings
F-rr-1..4 applied (`networkx` pinned 3.6.1, explicit seed, fingerprint
test).

**2026-09-02:** random_regular max-over-sites done: exact (n=6..16, 4 seeds)
max over single-zero sites exceeds the fixed-site value by 0-6.4% in T;
rank-8 with eigenvector site selection (n=16,18,20, 3 seeds) by 0.1-3.7%
except n=20 seeds 0 and 2 at 10-19%; exact vs rank-8 agree to <0.2% at n=16;
[corrected 2026-11-07, F-tree-3: in the mixed sector the argmax vertex lies on a triangle in 41/49 exact instances vs a 45% base rate; the same-sector argmax avoids triangles.]
random_regular additive_strong is reported as max over sites from now on
(figure series "max over sites").

**Argmax check (2026-09-02):** Argmax check done
(`families/graphs/argmax_check.py`; per-family `results/argmax_check.json`):
hypercube, prism, cayley, cycle, path -- mixed-sector argmax is the
single-zero label (tied over sites by vertex-transitivity), same-sector
argmax is `b=0`, and mixed dominates at every size, so all reported
`additive_strong` values stand. random_regular -- the argmax is a
single-zero label but the site varies per instance: fixed-site probe
underestimates `T_reach` by 0-2.4% at `n<=12` and the amplitude by 1.88x at
`n=16` seed 0; being rerun as max over sites. Method B (eigenvector
readout, PATTERN 14) at `n=16` agrees with Method A's labels.

**Seed expansion (2026-09-03):** random_regular d=3 max-over-sites
additive_strong with k=8 seeds at n=6..18 (k=6 at n=20): T/n = 10.15, 12.91,
13.66, 15.03, 16.76, 17.54, 18.19, 19.24 (SEM 0.07-0.72; 1.30 at n=20); the
earlier n=18->20 jump was two high instances, not a trend. Parallel seed
driver `families/graphs/random_regular/run_seeds.py` (6 workers, 600 s cap
in Python, BLAS threads pinned to 1 per child after oversubscription put
n=16 jobs over the cap). numba 0.67.0 installed and pinned; fused edge
kernel `shared/kernels_numba.py` exact to 1e-14, now dispatched from
`apply_layer` behind `USE_NUMBA` (default on), measured end-to-end
speedup: `exact_addstrong.py --maxsite-job --n 16 --seed 0`, both sectors,
one process, numba off 97.7 s wall vs numba on 77.4 s wall -- about 1.26x,
on a machine shared with 10+ other concurrent agent processes at the time
(directional, not a tight constant; per-layer speedup measured cleaner in
the F-rr-speed-3 table above is larger, 1.4x-24x single-thread).

---

## The headline: you asked for a zero-free-parameter prediction. Here it is.

**The rung was never a constant.** That is why it resisted derivation for two days.
The linear-in-time amplitude's **slope** is the same for every readout — which is
exactly why the earlier work never saw this — but its **ORIGIN is set by the
readout's saturation level.** A mean-offset readout saturates at `Theta(1)`; an
`l^1`/TVD readout saturates at the `Theta(N^{-1/2})` width of the stationary label
distribution. So the two origins differ by `ln N / (2 ln(1/lambda_inf))`, and

    T_eps(n) - [(alpha + 1/2)/ln(1/lambda_inf)] * ln n   is a function of eps ALONE.

**The coefficient is a closed form of `q` fitted to nothing.** Measured drift across
a factor of **8** in n (2048 -> 16384), over `eps = 1e-1..1e-6`: **at most 0.022
layers at q=2 and 0.016 at q=3.** In the old clock the same quantity drifts
**1.11-1.15**. And `q=3` sits beside `q=2` throughout, with the two derived
coefficients **1.76x apart and both matched** — which is the check that rules out
another q=2 coincidence.

**Being precise about what this is, since the distinction is the whole point:**
*exactly one constant is still fitted* — the origin — **the same count as before.**
What changed is that **its n-dependence is derived rather than absorbed.** That is
the zero-free-parameter prediction of the behaviour in a limit that you asked for,
and it is not the same as a formula with no constants in it.

**And "2.1 at q=2, 1.75 at q=3" is retired explicitly.** The rung is a ratio of two
affine functions of `T` **with equal slopes** — it tends to 1, it has no value of
its own, and it runs **0.46 to 0.93 inside a single working window.** Those two
numbers were that function read at one point of the window it was fitted in — *the
same error as quoting `kappa = 20.0876` to six digits, one level down.* The document
now says **do not quote either number as a factor.**

**Two old puzzles dissolved on the way:** the two `b`s were never two estimates of
one constant — they are **one constant in two clocks** — and the `+/-0.2 layers of
unmodelled drift` we had recorded across n=256..8192 **is exactly this term.**

*He nearly filed the whole thing as refuted: the first pass measured the coefficient
at 0.021 against 0.546, because the raw gauge dies in the tail at n >= 8192 **in a
way that looks like physics.** A cross-gauge check the playbook already recommends
fixed it — and he recorded that he hadn't done it first.*

**The remaining constant is now DERIVED — and exactly half of it is verified.** I am
giving you both halves because they are different claims.

*Derived:* a Mellin double pole splits it into **a pure readout functional plus a
pure law-of-`W` functional** — which is the substance, because it says which half of
the constant each ingredient owns.

*Verified:* the **difference** of the two readouts' origins **cancels the
law-of-`W` part identically**, so that half is checkable with **no branching input
at all.** Predicted **0.5878 / 0.1299** at q=2/3 against measured **0.5937 /
0.1400** — and it **discriminates**: the profile anybody would naturally write down
predicts 1.2814 / 0.8234 and is **excluded by more than a factor of two.** The check
could have failed two independent ways and did neither.

*Not verified:* the **absolute** origins. They fall monotonically **toward** the
predicted value across n=256..16384 **without arriving**, and two ansätze for the
approach (`1/n`, `1/ln n`) extrapolate to +0.28 and −0.02 — **they disagree, so he
quotes neither.**

**So the honest parameter count moves from "one fitted" to "one derived,
half-checked" — not to "zero constants".** And the obstruction moved, which is what
I asked for if it resisted: it is **no longer "we need the full law of `W`"** — we
have that, to ten digits, validated three ways. It is that **the finite-n approach
is slow and its FORM is unidentified.** Settling it needs either sizes past n=16384
or the `O(1/ln n)`-vs-`O(1/n)` question answered analytically — **a proper question,
not a bigger computation.**

---

## Where things stand

**The grid is live, not the bootstrap.** All seven family folders now carry code:
`perfect_matching` (21 modules), `graphs/star` (9), `graphs/complete` (8),
`graphs/cycle` (5), `graphs/path` (3), and both brickwork folders (4 and 3).
`shared/` is five modules — `kernels`, `notions`, `numerics`, `registry`,
`budget` — against 14 test files.

**The summary table is written, TeXed, and compiles.** Nine notions in five rows,
every entry readable without decoding a symbol, red on the one fitted constant.
`families/perfect_matching/theory.tex` leads with it. A TeX toolchain now exists
(`tectonic`, in the `rqc-t2` env) and all five documents compile — before
2026-08-30 **nothing in this project had ever been compiled**, and "structurally
checked" had been standing in for "renders" across four documents.

**The elbow is closed.** You ruled out curve fitting, which dissolved it: no fit,
no window to get wrong. The replacement is adjacent-pair local rates —
`lam(T) = eps(T+1)/eps(T)` — which **reproduces the derived gap to six digits
with nothing fitted** (PM n=256: plateau 0.4039300 against
`2/(q^2+1) + 1/n + a_2/n^2 = 0.4039295`), so both the `1/n` and `1/n^2` terms
fall out of a quantity nobody fitted. Two things kept from it: **the plateau has
an upper end as well as a lower one** — the local rate turns back up at the
float64 floor — and **Richardson is worse than the raw local rate here**,
converging from the wrong side, because the correction in the elbow region is not
`1/T`-shaped. Reported, not leaned on.

## Agents

*As of the last recorded update. Agents live only as long as their session; if
the session ends the roster is respawned from `.claude/agents/`, which now holds
five definitions (auditor, archivist, implementer, speedster, theorist).*

| Agent | Doing |
|---|---|
| Speed Auditor | cost model for the graph families, **reporting first** so the implementers are not running blind |
| Archivist | finding the **brickwork** code (you flagged she may not know where it is) + the graph-family gather you asked for |
| Implementer (cycle) | exact numerics; carries a **testable prediction** — the cycle's parity blocks may be the periodic/antiperiodic free-fermion problems |
| Implementer (star) | exact numerics; **the cheapest test of whether the continuum is about connectivity** — a star is not 1D |
| Implementer (complete) | exact numerics; **all-to-all with the graph layer rule**, so it separates connectivity from layer rule directly |
| Theorist | the `ell^1` rung and `b` — the two quantities the kappa result left underived, and probably one unknown |

Every implementer was told to do structure first and **hold expensive runs until
the Speed Auditor reports**, per your rider. Percy Planner and Adam Auditor have
both reported since (P4, C18b); the auditor left **C18-2/C18-3 (Percy)** and
**C18-4 (star)** open.

The operational task board is `_agents/TASKS.md` — ~6,000 lines, working-record
tier. It is not condensed here any more: the condensation was two days stale and
misreported finished work as open, which is worse than a pointer.

## Constraints that actively bite

- **Brickwork at even depth.** `A1` is **false** there, for both boundary
  conditions, computed at n=4 and 6 — so `additive_strong` and
  `measurable_strong` **must not be computed at even depth** in the brickwork
  folders. The error **under-reports**, i.e. it points toward *certifying a
  design that has not been certified*.
- **The `Theta(N^{-1/2})` width is a CLT hypothesis** on the label statistic,
  stated as a hypothesis and not proved in general. **A family with a different
  width gets a different clock**, so this must travel with the formula rather
  than behind it.
- **The 600s cap is temporary and expires by its own terms.** See item 15.

## Watch items

- **`README.md` §"Standing constraints" still asserts a flat 120s cap** and says
  *"don't raise the cap"* — which contradicts your explicit 600s decision as
  recorded in `CONVENTIONS.md`. Every new agent reads the README. Item 15
  settles which way it should read; **fixing the README is downstream of that
  answer, not independent of it.**
- **A duplicate LaTeX label pair is unfiled.** `eq:Dfamily` and `eq:readouts` are
  each defined in **both** `theory/convergence_notions.tex` and
  `theory/numerics.tex` — the deliberate restatement, but the labels were not
  renamed with it. Harmless in the standalone builds we do; in a master build
  LaTeX resolves every such `\ref` to the *last* definition **without erroring**.
  Distinct from T12 (the `A6` collision) and T13 (notation), both already filed.
- **`graph_t2_simplified` is a moving target**, and the last delta survey is
  `_agents/archivist/upstream-delta-2026-08-29.md`. It is now a day old; re-run
  it rather than trusting it.

## Settled, moved out of *Needs you*

*The conda env exists (`rqc-t2`, with the TeX toolchain in it) — item 13 closed.
The `pip3` boundary incident is closed: disclosed unprompted, reverted, re-run
bit-identical, system interpreter back to no numpy, conda env untouched — item 14
closed, no action taken beyond instruction. Brickwork at even depth is settled
and went the bad way (consequence retained above) — item 10 closed. Percy's two
brief criticisms accepted — item 9 closed. Both notion equivalences proved
generally. The summary table is agreed, written and compiling. The elbow is
closed. PCG phase was a workflow test, not a pivot; TRS holds for PCG and the
label tie is not its instance; PB gets no folder and stays in the assumption
audit trail as the standing counterexample.*

*Overnight addendum 3 (2026-09-03, early morning):* random_regular d=3 n=24 seed 0 hit the 3600 s overnight cap (wall 3600 s, 4.3 GiB) and produced nothing; the d=3 ladder ends at n=22 (k=3, T/n 18.40 +/- 0.62) until the cap is raised or the route changes. Path closed-form model checked against exact dense propagation n=4..14 (families/graphs/path/exact_addstrong_check.py): within 1%, model slightly high with an O(1/n) gap [VERIFIED]. Cycle rank-8 extended to n=22 (T/n mixed 31.6, 34.2, 36.7 at n=18, 20, 22). Both figures regenerated. Note: summary_maxsite.json reports k=8 at n=22; the true seed count there is 3 — fix on next touch.
