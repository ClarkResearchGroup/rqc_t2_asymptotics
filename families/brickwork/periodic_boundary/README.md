# Brickwork — periodic boundary

**Status:** Phase 0 + 0b green; Phase 1 complete to `n = 12` exactly (even `n`
only). A closed form for the spectral gap is `[V]` over a stated range, and so is
a dominant-label claim that **contradicts the one the paper states for the open
chain**. No Phase 2 approximation has been introduced.
**A matrix-product route now reaches `n = 40` in the default sweep** (`n = 48` in
~40 s) **and `eps = 1e-8`** — and there is still no published formula to check
it against, because there has never been one for this cell.
**All eight forms now have a measured (`[V]`, not derived) asymptotic shape** —
`forms.py`: the mixed sector wins `additive_strong`/`measurable_strong`/
`relative_strong` at every `(n,q)` measured, by a margin growing without bound
(`4x` to `546x` over `n = 6..12`), and its amplitude is exponential in `n`
while the per-layer rate does **not** decay with `n` (unlike `graphs/cycle` and
`graphs/path`), so `additive_strong` is **linear in `n`, not `log n`** —
`~0.70 n` gates/site at `q=2` and `~0.48 n` at `q=3` (`n = 6..16`, still
drifting down, not fully converged). `additive_weak`/`measurable_weak` inherit
the closed-form `anticoncentration`/`relative_weak` rate with a measured ratio
`R(n,q) = eps_add/eps_rel` (`0.26`–`0.96` over `n = 4..12`). See `working_notes.md`
(2026-09-02) for the full record and `reference/forms.json` for the data.
**Aliases elsewhere:** **upstream's bare `brickwork` is THIS cell** —
`periodic=True` is its default and `architectures()` calls it bare — while the
paper's 50-qubit figure is `brickwork/open_boundary`.
`registry.translate('brickwork')` refuses the bare name, and that refusal is
doing real work.

## Definition

Sites `0..n-1` on a ring, **`n` even**. Layers alternate with period two:

    even bonds   (0,1) (2,3) ... (n-2,n-1)
    odd  bonds   (1,2) (3,4) ... (n-3,n-2)  and  (0,n-1)

**Both layers are perfect matchings** — every site is busy at every depth, which
is the one structural difference from the open cell. Depth `T` is the ordered
alternating product, not a power. Layer rule: `alternating_disjoint`.

**Odd `n` is refused, deliberately.** A periodic brickwork layer pair is a proper
2-edge-colouring of `C_n`, which exists iff `n` is even. Upstream's generator
silently returns the **open**-boundary layers at odd `n` — a different cell of
the grid under this cell's name. `layers()` raises. `n = 2` is refused too.

**Gates per layer:** exactly `n/2`, every layer, so `s = (n/2) T` — against
`(n-1)/2` on the open chain. Depths in this folder are in **layers**.

**Not `graphs/cycle`.** Same connectivity, different rule. From that cell's
Phase 0b, this family's layer word is its live wrong-rule corruption, caught at
`1.7e-1` to `6.1e-1`.

## What is known

- **Spectral gap, closed form, `[V]`:**
  `lambda_1(one period) = [(p - r) cos(pi/n)]^4` with `p - r = 2q/(q^2+1)`;
  equivalently `lambda_1(periodic, n) = lambda_1(open, n)^2` exactly. Agreement
  `<= 1.4e-15` at `q=2, n=4..12` and `<= 2.2e-16` at `q=3, n=4..8`.
  **Note the exponent: 4 here, 2 on the open chain, same `n` and `q`.**
- **The dominant label is NOT the paper's.** The argmax is an exactly tied set of
  `2^(n/2)` labels forming the **all-symmetric** even-bond wall class, of which
  the **all-zeros collision label** is a member. The entangled-boundaries label
  `[1 0 ... 0 1]` is beaten by a factor that grows to **16x** by `n=10`.
- **`anticoncentration = relative_weak` exactly** — ratio `1.000000000` at every
  depth of the `[1e-3, 1e-1]` window, `n=6,8,10,12`, `q=2`. The playbook records
  that the gap between those two notions *is* the dominant-label question; here
  there is none. `n = 4` is the exception (`0.1296`).
- **The shift automorphism, measured.** Rotating one site carries the even layer
  exactly onto the odd one: `|K_{t0=1} - P K_{t0=0} P^T| <= 5.6e-17`. At even
  depth the reversed word *is* the `t0=1` word, so any max-over-labels functional
  is unchanged under reversal — rows move by up to `4.0e-1`, notions by `0`.
  **That is a property of the functional, not of the ensemble:** `A1` is false at
  even depth here too.
- **The two parity blocks are NOT isospectral** (`1.0e-1 .. 4.9e-2` at
  `n=4..12`), unlike the open cell and unlike `graphs/path`; the even block
  dominates. The **odd** block's top mode is **exactly two-fold degenerate**.
- **No legal truncation rank**, same as the open cell: `g_out(1)` decays like
  `n^-2`, with roughly twice the coefficient.
- **The `lambda_1` closed form is confirmed from a curve, not an eigensolve.**
  The measured per-PERIOD local rate `eps(T+2)/eps(T)` over the window
  `[1e-6, 1e-2]` matches `[(p-r)cos(pi/n)]^4` to six digits at `n = 4..12` and
  to `1e-3` at `n = 40` — the residual being the subdominant band, which closes
  like `n^-2`, not yet resolved at the depths that window covers. The open cell
  shows the same pattern against its own exponent-2 form.
- **And at `q = 3`, where the closed form was `[V]` only for `n = 4, 6, 8`.**
  The same comparison at `q = 3`, `n = 14..40`, agrees to `8e-5 .. 8e-4` — a
  five-fold extension of the verified range, by a route that shares no code with
  the eigensolve that established it. `[(p-r)cos(pi/n)]^4` is not a `q = 2`
  coincidence.
- **The shift automorphism, from a third direction.** Starting the alternating
  word on the odd half-layer instead of the even one moves the deviation VECTOR
  by `8.1e-2` and the label-blind diagonal readout by `8.9e-16` — on the open
  chain the same corruption moves the diagonal by `15.0`. That is
  `strong_notions_rescued_by_shift` and `phase0.stage_shift` measured a third
  way, and the left-hand number is the half that is easy to forget: **the ring's
  rows do move.**
- **The all-zeros leader reconfirmed exhaustively at `n = 6, 8, 10` — and NOT at
  `n = 4`.** At `n = 4` the max is attained by `0101`/`1010` and the all-zeros
  label sits at ratio `0.1296`, at every depth including `T >= 4`. The claim's
  exceptions list already says the two cells agree at `n = 4` and the contrast
  starts at `n = 6`; `LABEL_CLAIM['verified_n'] = (4, 10)` contradicts its own
  exceptions list and should read `(6, 10)`. Flagged, not silently edited.
- **The open cell's free-fermion product spectrum does NOT transfer.** That cell's
  whole nonzero block spectrum is exactly `{ prod_{j in S} mu_j^2 }` over subsets
  of `{1..floor(n/2)}`, multiplicity one. Here that form fails, and so do the two
  natural ring variants (`mu_j^4` products; momenta `2j pi/n`): the distinct
  counts are too small and **the multiplicities are not all 1** (2s and 4s, as a
  `+k`/`-k` degeneracy should give). `lambda_1 = mu_1^4` is unaffected and stands.
  The measured multisets are in `working_notes.md` for whoever takes it up; only
  `lambda_1` is claimed in `theory.tex`, deliberately.
- **The mixed sector wins the strong max at every `(n,q)` measured, by a
  margin growing without bound** (`A_add(mixed)/A_add(same)`: `4.2x, 7.3x,
  14x, 27x` at `q=2, n=6..12`; `7.4x, 32x, 119x, 546x` at `q=3`). Argmax is a
  two-adjacent-non-identity-site orbit (size `n`, by rotation), both readouts
  agreeing. `[V]`, gated against the exact max over every valid mixed row at
  `n = 6, 8, 10` (value agreement `<8e-4`, worst point).
- **`additive_strong`/`measurable_strong` is LINEAR in `n`, not `log n` — the
  brief's geometric-locality hypothesis holds here too, and for a mechanism
  specific to this cell.** The rate `lambda_layer -> (p-r)^2`, a **positive
  constant**, unlike `graphs/cycle`/`graphs/path` where the rate itself decays
  like `1/n`; the mixed amplitude is exponential in `n` at every point
  measured (its exponent is still drifting, `0.53 -> 0.63` at `q=2`,
  `n=6..16`, not yet flat — `PATTERN 11`'s regime check does not close here).
  Because the rate's convergence and the amplitude's are independent, the
  shape question (linear vs log) is settled without the exponent settling.
  **Gates/site `[V]`, `n=6..16`, `eps=1e-2`, not fully converged:**
  `~0.70 n` at `q=2` (drifting down from `0.77` to `0.70`), `~0.48 n` at
  `q=3`. `relative_strong`'s coefficient is larger and drifts the OTHER way
  (`1.08 -> 1.34` at `q=2`) because `ln(A_rel/A_add)` grows roughly linearly
  in `n` (slope `~0.65` at `q=2`, near but not confirmed equal to `ln 2`) —
  the two strong rows do not share one asymptotic coefficient despite sharing
  `lambda_1`, matching the structure the open cell's `forms.py` derives in
  closed form for its own mixed sector.
- **`additive_weak`/`measurable_weak`: the additive argmax reproduces the
  wall class, checked on the additive readout itself** (tie counts match
  `relative_weak`'s `2^(n/2)` at `n=6,8,10,12`, and the `n=4` exception too).
  `R(n,q) = eps_add/eps_rel` (same-sign) is `0.37, 0.43, 0.61, 0.96` (q=2) and
  `0.26, 0.32, 0.38, 0.68` (q=3) at `n=12,10,8,6` — falling with `n` past
  `n=6`, no power law fitted (`R sqrt(n)` is not flat, unlike the open cell's
  own same-sign ratio).

Details, ranges and exceptions are in `theory.tex`; the raw record — including
the full `forms.py` writeup, 2026-09-02 — is in `working_notes.md`.

## Files

- `ensemble.py` — the layer cycle, the even-`n` guard, the depth-parity
  predicates, the shift-rescue predicate kept separate from `a1_holds`, the
  closed form and the dominant-label claim.
- `phase0.py` — the Phase 0 gate (including a memory-lean one-row `q=3` rung),
  `stage_shift`, and Phase 0b. Writes `reference/phase0.json`.
- `phase1.py` — a thin driver on `families/brickwork/{curves,_phase1_driver}.py`.
  Writes `reference/phase1.json`.
- `tn_phase.py` — the matrix-product route: the gate, the corruptions, the
  `eps_diag` curves to `n = 40`, the `q = 3` rate check and a
  truncation-tolerance convergence check. **The `f` stage is skipped** — there
  is no published `f` for this cell and the open cell's is not reused, because
  its `beta` comes from the chain's one-wall eigenspace and the ring's minimal
  configuration has two walls. Writes `results/tn.json`. 46 s.
- `tn_leader.py` — the exhaustive max over all `2^n` labels. Writes
  `results/tn_leader.json`. 56 s.
- `forms.py` — the five open cells: same-sign amplitude/ratio (exact dense
  route, `n<=12`) and mixed-sector amplitude (batched dense route gated
  against the exact max, `n<=16`) for `additive_weak`, `measurable_weak`,
  `additive_strong`, `measurable_strong`, `relative_strong`. `[V]` throughout,
  nothing derived. Writes `reference/forms.json`. 28 s.
- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`.

## How to run

    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/phase0.py   # ~53 s
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/phase1.py   # ~44 s, n=4,6,8,10,12
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/tn_phase.py  # 46 s, n=4..40
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/tn_leader.py # 56 s, n=4,6,8,10
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/forms.py     # 28 s

## Notes

**The ring is the EXPENSIVE cell for a tensor network, and for a structural
reason.** An MPS cut of a ring is TWO cuts of the physical system, so the ring
pays for both arcs. Its bond keeps growing where the chain's saturates — 32 at
`n=16`, 109 at `n=24`, 239 at `n=40`, against a flat 37 for the chain at any
`n` — and cost is roughly cubic in it. That is why this sweep stops near `n=40`
and the open one reaches `n=128`. It is the same wrap bond behind the
`2^(n/2)` reduction applying after every layer here, the parity blocks not being
isospectral, the exponent 4 rather than 2, and the leader label: **four
open/periodic differences, one cause.**

**This cell is the control for the open cell.** Three of the four `PATTERN.md`
defects the open chain exposes — the per-layer local-rate sawtooth, the
`eps_r/Err` flatness failure, and the depth-to-reach interpolation bias — are
**absent here**, exactly `0` in the third case. They are open-boundary effects
caused by the two half-layers having different gate counts, not brickwork
effects. The fourth (§1.2's three-slope test) is present in both and is *sharper*
here: the structural prediction lands within 0.2%.

**The even-`n` restriction costs a real thing:** there is no cheap `n=3` or
`n=5` rung for the definitions oracle, so the `q=3` Phase 0 gate runs on one row
at `n=4` rather than on all rows at `n=3`. Recorded in `routes()`.
