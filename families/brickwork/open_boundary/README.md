# Brickwork — open boundary

**Status:** Phase 0 + 0b green; Phase 1 complete to `n = 12` exactly. A closed
form for the spectral gap is `[V]` over a stated range. No Phase 2 approximation
has been introduced, and §2.4 says none of the usual shape is legal here.
**A matrix-product route now reaches `n = 256` and `eps = 1e-8`** — the paper's
own experiment, five times past the paper's own sizes — and the paper's
semi-empirical `f(n, q, eps)` is checked against it for the first time, at
`q = 2` and `q = 3`.
**Aliases elsewhere:** upstream's `brickwork_layers(n, periodic=False)`. Note
upstream's **bare `brickwork` is the periodic cell**, not this one, while the
paper's 50-qubit figure is this one — `registry.translate('brickwork')` refuses
the bare name.

## Definition

Sites `0..n-1` on an open chain. One layer applies Haar two-site gates
**simultaneously** to a set of disjoint bonds, and the layers alternate
deterministically with period two:

    even bonds   (0,1) (2,3) (4,5) ...
    odd  bonds   (1,2) (3,4) (5,6) ...          sites 0 and n-1 are IDLE

Depth `t` applies the even layer for even `t` and the odd layer for odd `t`, so

    K^(T) = ... K_odd K_even K_odd K_even        (T factors)

is an **ordered product and not a power of anything**. This is the only family
in the grid with that property. Layer rule: `alternating_disjoint`.

**Gates per layer:** `floor(n/2)` (even), `floor((n-1)/2)` (odd), mean
`(n-1)/2`. Every depth anywhere in this folder is in **layers**; multiply by
`(n-1)/2` for the paper's circuit-size `s`.

**Not `graphs/path`.** Same connectivity, different cell: that family draws one
uniformly random bond per layer. Measured from its side, substituting this
family's layer word moves the kernel by `4.6e-1` at `n=6, q=2, T=6`.

## What is known

- **Spectral gap, closed form, `[V]`:**
  `lambda_1(one period) = [(p - r) cos(pi/n)]^2` with `p - r = 2q/(q^2+1)`.
  Agreement with the dense in-class eigensolve `<= 1.2e-15` at `q=2, n=3..12`
  and `<= 4.6e-16` at `q=3, n=3..7`.
- **Free-fermion product spectrum, `[V]`:** with
  `mu_j = (p - r) cos(j pi/n)`, `j = 1..floor(n/2)`, the whole **nonzero**
  spectrum of one parity block is exactly
  `{ prod_{j in S} mu_j^2 : S subset {1..floor(n/2)} }`, each multiplicity 1.
  Whole-multiset match, **both `q=2` and `q=3`**, `n=4..12`, both parity blocks,
  `<= 5.0e-13`. Asserted and re-runnable in `spectrum.py` (36 s). The gap above
  is the `S = {1}` case. Note the momentum range is `floor(n/2)` — the halved
  Brillouin zone of a two-site cell — not `n-1` as in `graphs/path`.
- **No legal truncation rank.** `g_out(1) -> 3 pi^2/n^2`, decaying — the top of
  the spectrum is a continuum. But `1 - lambda_1` does **not** decay; it goes to
  `0.36` at `q=2`. So the relaxation rate is `O(1)` and the *level spacing* is
  not, which is a different situation from `graphs/path`.
- **The paper's entangled-boundaries label is confirmed and sharpened.** The
  argmax is an exactly tied set of `2^floor(n/2)` labels forming one even-bond
  wall class (ends antisymmetric, bulk symmetric); `[1 0 ... 0 1]` is a member
  and attains the max at ratio `1.000000` for `n=4..12`, `T=4..20`, `q=2`.
- **`A1` is false at even depth** and the strong notions are withheld there
  rather than returned wrong; the reduced value under-reports. `A1''` and `A6`
  hold at odd depth. Three different assumptions, same safe half of the depths.
- **The paper's `f(n,q,eps)` is confirmed, with a caveat it did not state.**
  Measured against `eps_diag` at the entangled-boundaries label, `n = 4..256`,
  `eps = 1e-1..1e-6`: the residual `T_measured - f` is **between `-0.12` and
  `+1.02` layers everywhere**, always positive at large `n` (consistent with `f`
  being a lower bound). The paper says the deviations *"will shrink as
  `eps -> 0` and `n -> infinity`"*; **the first half is measured true and the
  second half is measured false.**
  - **In `eps`: confirmed.** The residual falls monotonically across all five
    decades at every `n >= 24`; at `n = 256` it runs `+1.022 -> +0.724` from
    `eps = 1e-1` to `1e-6`. (Below `n = 24` the odd/even-`n` zigzag is larger
    than the effect and monotonicity does not hold — that zigzag is also where
    the `-0.12` sits.)
  - **In `n`: it grows.** At `eps = 1e-6` the residual is under `0.05` layers up
    to `n = 32` and then climbs: `+0.20` (n=50), `+0.28` (64), `+0.45` (96),
    `+0.54` (128), `+0.66` (192), `+0.72` (256).
  - **But the growth DECELERATES**, so "grows without bound" would be as wrong
    as "shrinks". The local `d(resid)/d(ln n)` peaks near `n = 96` at `+0.40`
    and falls to `+0.23` by `n = 256`. Two ansätze for the approach extrapolate
    to `~1.2` layers (`a + b/sqrt n`) and `~2.1` layers (`a + b/ln n`) — they
    disagree by a factor of two, **so no limit is quoted.**
  - **The onset is where the leading eigenvalue stops being isolated at the
    depth of interest.** Counting band modes with
    `(mu_j/mu_1)^T >= 1/e` at `T = T(1e-6)`: **1** at `n = 16` and `32`, **3** at
    `64`, **6** at `128`, **12** at `256`. The residual is flat exactly where
    that count is 1 and climbs exactly where it is not. Offered as a
    correspondence, not a derivation — but note the structural version needs no
    fit: `g_out(1) -> 3 pi^2/n^2`, so resolving mode 1 from mode 2 takes
    `~0.07 n^2` layers while the depth of interest grows like `ln n`, and the
    two diverge.
- **And it is not a `q = 2` coincidence.** The same comparison at `q = 3`,
  `n = 16..64`: residual `+0.04` to `+0.22` layers at `eps = 1e-4`, same shape,
  smaller magnitude. `beta` is an explicit function of `q` with four
  `q`-dependent groupings, so this is the check that a transcription right at
  `q = 2` and wrong elsewhere would fail.
- **`alpha` is this repo's own spectral gap.** `1/alpha = ln(1/sqrt(lambda_1))`
  with `lambda_1 = [(p-r)cos(pi/n)]^2`, to `2e-16` at every `n` tested. The
  paper's coefficient and the independently verified closed form are one
  statement, not two agreeing ones.
- **The dominant-label claim reconfirmed by a second route**, exhaustively over
  all `2^n` labels at `n = 4, 6, 8, 10` and to depth 57 rather than the dense
  route's ~50: the entangled-boundaries label attains the max at ratio
  `1.000000` at every `T >= 4`. Below `T = 4` it does not, and the claim's own
  exceptions list already said so — now with a number: at `n = 10, T = 1` the
  leader is the **alternating** label `0101010101` and the claimed label sits at
  ratio `0.2046`.

Details, ranges and exceptions are in `theory.tex`; the raw record and the
`PATTERN.md` defects this family exposed are in `working_notes.md`.

## Files

- `ensemble.py` — the layer cycle, the depth-parity assumption predicates, the
  closed form and the dominant-label claim (both as data, with verified ranges).
- `phase0.py` — the Phase 0 gate against the independent construction, and
  Phase 0b's four corruptions with their margins. Writes `reference/phase0.json`.
- `phase1.py` — a thin driver on `families/brickwork/{curves,_phase1_driver}.py`.
  Writes `reference/phase1.json`, which carries the full per-depth curves.
- `spectrum.py` — the free-fermion multiset match and the discriminating table
  of competing exponent readings. Writes `reference/spectrum.json`.
- `tn_phase.py` — the matrix-product route: the gate against the exact route,
  five corruptions with their margins, `eps_diag` curves to `n = 256`, the
  paper's `f` checked against them at `q = 2` and `q = 3`, and a
  truncation-tolerance convergence check. Writes `results/tn.json`. 67 s.
- `tn_leader.py` — the exhaustive max over all `2^n` labels, testing the
  dominant-label claim rather than assuming it. **Separate from `tn_phase.py`
  because it is the one stage that gets more expensive with `n`** (`2^n`
  curves); together they broke the cap. Writes `results/tn_leader.json`. 95 s.
- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md` — as usual.

Shared with the periodic cell, one directory up (staging locations, all six):
`families/brickwork/cycle_driver.py` (the proposed `shared.kernels.apply_cycle`),
`curves.py`, `_phase1_driver.py`, and for the matrix-product route `tn.py` (the
engine), `tn_curves.py` (curves, the paper's model, the accuracy control) and
`_tn_driver.py` (the runner).

## How to run

    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/phase0.py   # ~37 s
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/phase1.py   # ~81 s, n=4..12
    ... phase1.py 13                                                                    # ~2 min, one more point
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/spectrum.py # ~36 s
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/tn_phase.py  # 67 s, n=4..256
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/tn_leader.py # 95 s, n=4,6,8,10

## Notes

**The binding resource is TIME, not memory** — 39 s at `n=12` for the 51 layers
needed to reach `1e-5`, all well inside the memory ceiling. `graphs/path` shares
this connectivity and binds on **memory**. The axis that decides it is the layer
rule, not the graph; do not carry a reach across it.

**That paragraph is about the EXACT routes and stays true of them.** The
matrix-product route binds on neither: its bond saturates at 37 — measured 37 at
`n = 64, 96, 128, 192` and `256` alike — so its cost is linear in `n` (3.0 s,
4.1 s, 5.3 s, 8.2 s, 11.8 s) and its memory is negligible. **What limits it is
accuracy, not speed**: a truncation bounds the 2-norm error of the whole state
while the readout is one amplitude, and the ratio `||d||/|d(b)|` grows like
`1.062^n`. That ratio is computed at every depth and reported as `err_bar` —
`7e-10` at `n = 64`, `1.5e-8` at `n = 128`, `8.8e-6` at `n = 256` at
`rtol = 1e-11`. Past `n ~ 256`, tighten `rtol`; it is cheap, since the bond only
goes 37 -> 43 between `rtol = 1e-9` and `1e-12`. What binds it is the exhaustive max
over labels — so above `n = 10` the number is `eps_diag` at ONE label and is `relative_weak` only under the diagonal
collapse and the label claim, both `[V]` and neither proved. **The route did not
make those claims safer; it made everything except them cheaper.**

**The exhaustive max is cheaper than `2^n` and this folder said otherwise until
2026-08-30.** The whole row `K^T(b,·)` depends on `b` only through its label
class — the even-bond wall pattern, plus the idle site's bit at odd `n` —
**exactly**, measured `0.0e+00`. So there are `2^ceil(n/2)` distinct experiments,
not `2^n`, and `relative_weak` (a max over the column) is a class function.
`eps_diag` is not, because it ties the column to the row, which is what the
earlier note measured and over-read. **Built and gated** (`tn_curves.max_over_classes`, run by `tn_leader.py`):
`relative_weak` from `2^(n/2)` propagations agrees with the dense max over all
`2^n` rows to `1e-14`, and the same dense states check the **diagonal collapse**
for free — one of the two unproved claims the single-label route rests on, and
`[V]` only to `n = 12` before this. Measured cost: 2.5 s at `n = 10`, 6.8 s at
12, 18.5 s at 14, **57.9 s at 16** — so an exhaustive, exact `relative_weak` at
`n = 16` fits the 120 s cap, and `n = 20` is ~7 min by the measured `2.7x`/step.
**Even `n` only, by decision.** See `working_notes.md`, 2026-08-30 (later).
