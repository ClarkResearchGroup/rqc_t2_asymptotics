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
