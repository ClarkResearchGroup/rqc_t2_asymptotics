# Brickwork — open boundary

**Status:** Phase 0 + 0b green; Phase 1 complete to `n = 12`. A closed form for
the spectral gap is `[V]` over a stated range. No Phase 2 approximation has been
introduced, and §2.4 says none of the usual shape is legal here.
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
- `theory.tex` — the claims, their status tags and their fitted regimes.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md` — as usual.

Shared with the periodic cell, one directory up (staging locations, all three):
`families/brickwork/cycle_driver.py` (the proposed `shared.kernels.apply_cycle`),
`curves.py`, `_phase1_driver.py`.

## How to run

    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/phase0.py   # ~37 s
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/phase1.py   # ~81 s, n=4..12
    ... phase1.py 13                                                                    # ~2 min, one more point
    /opt/miniconda3/envs/rqc-t2/bin/python families/brickwork/open_boundary/spectrum.py # ~36 s

## Notes

**The binding resource is TIME, not memory** — 39 s at `n=12` for the 51 layers
needed to reach `1e-5`, all well inside the memory ceiling. `graphs/path` shares
this connectivity and binds on **memory**. The axis that decides it is the layer
rule, not the graph; do not carry a reach across it.
