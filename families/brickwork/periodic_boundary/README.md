# Brickwork — periodic boundary

**Status:** Phase 0 + 0b green; Phase 1 complete to `n = 12` (even `n` only). A
closed form for the spectral gap is `[V]` over a stated range, and so is a
dominant-label claim that **contradicts the one the paper states for the open
chain**. No Phase 2 approximation has been introduced.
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
- **The open cell's free-fermion product spectrum does NOT transfer.** That cell's
  whole nonzero block spectrum is exactly `{ prod_{j in S} mu_j^2 }` over subsets
  of `{1..floor(n/2)}`, multiplicity one. Here that form fails, and so do the two
  natural ring variants (`mu_j^4` products; momenta `2j pi/n`): the distinct
  counts are too small and **the multiplicities are not all 1** (2s and 4s, as a
  `+k`/`-k` degeneracy should give). `lambda_1 = mu_1^4` is unaffected and stands.
  The measured multisets are in `working_notes.md` for whoever takes it up; only
  `lambda_1` is claimed in `theory.tex`, deliberately.

Details, ranges and exceptions are in `theory.tex`; the raw record is in
`working_notes.md`.

## Files

- `ensemble.py` — the layer cycle, the even-`n` guard, the depth-parity
  predicates, the shift-rescue predicate kept separate from `a1_holds`, the
  closed form and the dominant-label claim.
- `phase0.py` — the Phase 0 gate (including a memory-lean one-row `q=3` rung),
  `stage_shift`, and Phase 0b. Writes `reference/phase0.json`.
- `phase1.py` — a thin driver on `families/brickwork/{curves,_phase1_driver}.py`.
  Writes `reference/phase1.json`.
- `theory.tex`, `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`.

## How to run

    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/phase0.py   # ~53 s
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/periodic_boundary/phase1.py   # ~44 s, n=4,6,8,10,12

## Notes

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
