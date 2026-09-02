# LPS (Lubotzky–Phillips–Sarnak) graphs

**Status:** scaffold with a checked-in test, no theory, no reference data yet.
`ensemble.py` builds `X^{p,r}` (`_validate`, `_lipschitz_quadruples`,
`_generator_matrices`, `group_kind`, `is_bipartite`, `_group_elements`,
`_build`, `n_qubits`, `edges`, `layers`, `LAYER_RULE='edge_averaged'`) and now
also exposes `routes()` (one entry, `dense_2n`, the generic full-`2^n` route
-- no orbit reduction exists for this family yet).  `tests/test_lps_ensemble.py`
checks vertex count, `(p+1)`-regularity, connectivity, bipartiteness against
`group_kind`, the `edge_averaged` layer shape, and the Ramanujan bound
`|lambda| <= 2 sqrt(p)`, for `(p,r) in {(13,5), (5,13), (5,17), (13,17)}`.
`shared.registry.load(('lps', 'edge_averaged'))` still raises `KeyError`: the
`lps` cell is listed in `families/README.md`'s grid table but `shared/
registry.py`'s `CONNECTIVITIES`/`GRID`/`ACTIVE` have not been updated to
include it -- a `shared/` change, out of this family's scope, needed before
any registry-driven harness can reach this family. Per `families/README.md`,
placed in the `edge-averaged` column: one edge drawn uniformly per layer, one
Haar two-site gate, same layer rule as `complete`/`star`/`path`/`cycle`/`prism`.

**Notation warning, read before writing any code here:** the literature's
usual name for this construction's second prime is `q`. **This project
already uses `q` project-wide for the local qudit dimension**
(`shared/kernels.py`, every other family's `q = 2,3,4,5`). Using the
literature's `q` for anything in this family's code would silently collide
with that. This README renames the construction's two primes `p` and `r`
throughout — `p` unchanged from the literature (it sets the regularity, no
collision), `r` standing in for the literature's `q` (the modulus prime).
Translate on import from any source that writes `(p,q)`; never let the
literature's `q` reach code or theory here.

## Definition

Fix two **distinct odd primes `p`, `r`, both `= 1 mod 4`**. The construction
(Lubotzky, Phillips & Sarnak 1988, "Ramanujan graphs", *Combinatorica*) builds
a `(p+1)`-regular Cayley graph `X^{p,r}` in three steps.

1. **The `p+1` generators, from Jacobi's four-square theorem.** There are
   exactly `p+1` integer solutions of
   `p = a_0^2 + a_1^2 + a_2^2 + a_3^2` with `a_0` odd and positive and
   `a_1, a_2, a_3` even. Each solution is a Lipschitz quaternion of norm `p`.

2. **Reduce mod `r`.** Fix `i = sqrt(-1) mod r` (exists because `r = 1 mod
   4`). Each of the `p+1` quadruples gives a `2x2` matrix over `F_r`:

   ```
   M(a_0,a_1,a_2,a_3) = [ a_0 + i a_1,   a_2 + i a_3  ]   mod r
                         [ -a_2 + i a_3, a_0 - i a_1  ]
   ```

   `det M = a_0^2+a_1^2+a_2^2+a_3^2 = p mod r` for every generator — `p != 0
   mod r` since `p != r`, so every `M` is invertible and the images in
   `PGL(2,r)` are the `p+1`-element symmetric generating set `S` (no self-
   inverse element, since `p` is not itself a square of a rational, so `S`
   generates a genuinely `(p+1)`-regular, simple graph).

3. **Pick the group by a quadratic-residue test.** Whether `S` lands in
   `PSL(2,r)` or only in `PGL(2,r)` turns on whether `det = p` is a square
   mod `r`:
   - **`p` a quadratic residue mod `r`:** `S subset PSL(2,r)` (after
     rescaling by `1/sqrt(p) mod r`). `X^{p,r} = Cay(PSL(2,r), S)`,
     `(p+1)`-regular, non-bipartite, on `|PSL(2,r)| = r(r^2-1)/2` vertices.
   - **`p` a quadratic non-residue mod `r`:** `X^{p,r} = Cay(PGL(2,r), S)`,
     `(p+1)`-regular, **bipartite**, on `|PGL(2,r)| = r(r^2-1)` vertices.

   The bipartite/non-bipartite split is a structural fact about the graph, not
   an implementation footnote — it changes what a layer's Haar-gate ensemble
   looks like (edges only ever cross the two parts in the `PGL` case) and
   should be carried into `ensemble.py` when this family is implemented.

**Why this construction, and not an arbitrary `(p+1)`-regular Cayley graph:**
the point of LPS is that `X^{p,r}` is **Ramanujan** — every eigenvalue
`lambda` of the adjacency matrix other than the trivial `+-(p+1)` satisfies
`|lambda| <= 2 sqrt(p)`, the Alon–Boppana bound, so these graphs are
asymptotically optimal expanders. The proof routes through the Ramanujan
conjecture for weight-2 holomorphic forms (Eichler/Deligne, via the
Jacquet–Langlands correspondence) applied to the `p+1` generators' free
structure as Hecke operators — not a spectral computation on the graph
itself. `X^{p,r}` also has large girth, `>= (4/3) log_p N` for `N` the vertex
count — no short cycles, which was part of the original motivation (best
known explicit large-girth expanders at time of publication).

## `n` means qubit count, resolved

Settled by the user: **`n` always means the number of qubits**, project-wide.
Here the constructor's natural parameters are the two primes `(p, r)`, not a
single integer, and the qubit count falls out as the vertex count:

```
n(p, r) = r(r^2-1)/2   if p is a quadratic residue mod r      (PSL case)
n(p, r) = r(r^2-1)      if p is a quadratic non-residue mod r  (PGL case)
```

`n` is realized only at the discrete values this formula produces for valid
`(p, r)` — there is no `X^{p,r}` at an arbitrary qubit count, unlike every
other `graphs/*` cell. **The natural growth axis is: fix `p` (it sets the
regularity `p+1`, i.e. it plays the role a `graphs/*` family's own fixed
structural parameter plays), and grow `r` over primes `= 1 mod 4` with
`r != p`** — growing `p` instead would change the regularity at every step,
i.e. hop between different `(p+1)`-regular families rather than growing one
of them. Not yet decided: which small `p` to fix as the working family (`p=5`
is the smallest available, being the smallest prime `= 1 mod 4`).

## Notes for later generalization (not part of the base construction above)

The original LPS paper requires `r = 1 mod 4`. Morgenstern (1994) removed that
restriction and extended the construction to prime powers, giving
`(p+1)`-regular Ramanujan graphs for every prime power `r` (any residue mod
4) at the cost of a more involved generator set. Not needed unless the
`r = 1 mod 4` restriction turns out to matter for the numerics; recorded here
so it isn't rediscovered from scratch.

## Aliases elsewhere

`LPS graphs`; `Ramanujan graphs` (LPS is one construction among several —
Ramanujan is the spectral *property*, not synonymous with this family); the
graph is denoted `X^{p,q}` in the original paper and in most literature,
**with the literature's `q` being this README's `r`** — see the notation
warning above.

## Files

- `ensemble.py` -- the construction (`_validate` through `_build`), plus
  `n_qubits`, `edges`, `layers`, `LAYER_RULE`, and `routes()`.
- `tests/test_lps_ensemble.py` (repo-level `tests/`, not under this folder --
  see `CONVENTIONS.md`) -- the checked-in version of the docstring's
  "VERIFIED, not just implemented" claim.
- `theory.tex` -- statement of results; currently a stub, no results yet.
- `theory_working_notes.tex` -- derivations, assumptions, open questions;
  currently a stub.
- `optimizations.md` -- family-specific tricks; currently a stub.
- `working_notes.md` -- the long append-only record; currently a stub.
- `auditor_suggestions.md` -- correctness/speed findings; currently a stub.

Not yet present: `reference/`, `results/`. Per `families/README.md`'s
per-family convention, these are created on first use.
