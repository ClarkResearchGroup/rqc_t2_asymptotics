# Leaf excitation

Code: `leafmode.py`, reusing `mu_anchored`'s open-boundary construction
(phantom edge on the top vertex, degree-3; moves that would place a wall
above level L are dropped). Values are exact within K.

## 1. mu_leaf(p)

Ground level (`mu_leaf`) plus the next two levels of the open-boundary
spectrum, L=2/3/4, K=6, p=q/(q²+1):

| q | p | L2 | L3 | L4 | Aitken(L2,3,4) |
|---|---|---|---|---|---|
| - | 0.10 | 0.9670 | 0.9544 | 0.9542 | 0.9542 |
| 8 | 0.1231 | 0.9507 | 0.9321 | 0.9317 | 0.9317 |
| 4 | 0.2353 | 0.8374 | 0.7778 | 0.7732 | 0.7728 |
| 3 | 0.30 | 0.7535 | 0.6632 | 0.6515 | 0.6498 |
| 2 | 0.40 | 0.6077 | 0.4596 | 0.4215 | **0.408** |
| - | 0.45 | 0.5297 | 0.3460 | 0.2840 | **0.252** |

L-convergence is fast for p<=4/17 (L4≈L∞ to 3 digits) but unsettled at
p=0.4-0.45 (8-11% further Aitken drop); L=5/6,K=6 need C(62,6)/C(126,6) ~
9e7/6e9 states — infeasible under the 600s cap, not run. **Contradicts
`mu_anchored.md`'s text claim of <1% L3→L4 drift** — its own table shows
8.3% at p=0.4; flagging, not fixing that file.

Levels 2, 3 at L=4,K=6 (top of the near-degenerate leaf-permutation band,
before a real gap ~1.4-2x wider, plausibly the sibling-pair/"cherry" mode):

| p | level1 | level2 | level3 | gap to next |
|---|---|---|---|---|
|0.10|0.9542|0.9608|0.9799|0.983|
|0.1231|0.9317|0.9412|0.9695|0.970|
|0.2353|0.7732|0.7737|0.7982|0.886|
|0.30|0.6515|0.6539|0.6857|0.809|
|0.40|0.4216|0.4367|0.4806|0.632|
|0.45|0.2840|0.3140|0.3672|0.495|

This spread (0.42-0.63 at p=0.4) overshoots the full tree's quoted band
(0.39-0.45, q=2), matching `mu_leaf`'s own ~20-30% overshoot of global mu.

**Cherry-model cross-check** (`leafmode.py cherry`): `mu_closedform.py`'s
independent small fragments reproduce L2/L3 exactly (5-6 digits): cherry
(apex+2 leaves+boundary edge, E=3, "Model C") = L2; root+2-cherries+
boundary edge (E=7) = L3. q=2,3,4,8: cherry gives 0.6077/0.7535/0.8374/
0.9507; 2-level fragment gives 0.4596/0.6632/0.7778/0.9321. **The quoted
"6-state cherry model" values (0.489/0.674/0.783/0.933) were not found in
`working_notes.md` by grep and match neither** (2-level is closest, 1-7%
off); no source located, reporting the verified numbers instead.

## 2. w_leaf(p) — negative result

The full-tree definition (`f_k = v_k/sqrt(pi)` in the sqrt(pi)-symmetrized
gauge, `pi` the same-sign stationary measure, `w_k=f_k(0)^2`) does **not**
transplant here: `A=D-pW` on the K-truncated wall space has S=0 as a
structural absorbing sink (zero outgoing rate by construction), and a
direct check (2-edge cherry, all q) shows **no** positive weight
pi(S)=r^|S| satisfies detailed balance — some transitions are one-way, so
no reversible local generator exists here. The full tree's
pi lives on the *dual* vertex-label representation (`dual_qsd.md` Claim 1),
where 0 is an ordinary balanced state; mapping that duality into a small
subtree is a real derivation, not attempted here.

Proxy computed instead: fraction of the ground eigenvector's L² mass on a
single leaf-edge wall, per leaf (`leafmode.py weight`). It shrinks with L
rather than converging (p=0.4: 0.0398→0.00209→0.0000529 at L=2/3/4) — the
opposite of the full tree's O(1)-per-leaf `W_band/leaf` (0.94-1.75 across
n,q, `same_band.md`). **No calibration is possible**: off by 3-4 orders of
magnitude, moving the wrong way. `w_leaf(p)` is not answerable from this
construction; reported as a falsified route, not a number.
