# LPS (Lubotzky–Phillips–Sarnak) graphs

**Status:** Settled at `X^{5,3}` (`n=24`, `q=2`): direct eigensolve of the
exact `Stab(b)`-lumped chains (`eig_lumped.py`, `results/eig_b0.json`,
`results/eig_single_zero.json`) gives `lambda_1 = 0.9547579`,
`n(1-lambda_1) = 1.0858`, identical across sectors to ~1e-11
(`prop:sectorsim` confirmed exact on this family). This is the worst-sector top
with no class caveat, and `lambda_2 = 0.9547502` is the odd class's top
(`thm:glperron`, `theory/gap_lower_bound.tex`; both classes solved separately,
`families/graphs/walsh_consequences.py`). `|Aut(X^{5,3})| = 1152`
(structural, `autgroup.py`, confirmed by exhaustive search). Argmax over a
28-label symmetric sweep: `b=0` dominates anticoncentration/relative_weak
(same sector), the single-zero label dominates additive_strong (mixed
sector, prefactor ~300x the `b=0` same-sign prefactor); the sweep's earlier
apparent slower rate for single-zero/mixed was a transient, retracted. See
`theory.tex` for the full n=24 table and `working_notes.md` for the
eigensolve details. Open: no closed form yet for `lambda_1` on
`Cay(S4, 4-cycles)`; no second `n` exists below `n=2184` to fit against.
`ensemble.py` builds `X^{p,r}` (`_validate`, `_lipschitz_quadruples`,
`_generator_matrices`, `group_kind`, `is_bipartite`, `_group_elements`,
`_build`, `n_qubits`, `edges`, `layers`, `LAYER_RULE='edge_averaged'`) and now
also exposes `routes()` (one entry, `dense_2n`, the generic full-`2^n` route
-- no orbit reduction exists for this family yet).  `r = 1 mod 4` is no
longer required (see "General embedding" below); `_build` raises
`ValueError`, rather than returning a wrong graph, when the `p+1` generators
collide on a group too small to hold them (e.g. `(p,r)=(13,3)`).
`tests/test_lps_ensemble.py` checks vertex count, `(p+1)`-regularity,
connectivity, bipartiteness against `group_kind`, the `edge_averaged` layer
shape, and the Ramanujan bound `|lambda| <= 2 sqrt(p)`, for `(p,r) in
{(13,5), (5,13), (5,17), (13,17), (5,3)}`, plus the `(13,3)` `ValueError`
and `(5,3)`'s diameter and girth.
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

Fix two **distinct odd primes `p`, `r`**, with `p = 1 mod 4` (this sets the
Jacobi four-square parity trick in step 1 and is not relaxed). The
construction (Lubotzky, Phillips & Sarnak 1988, "Ramanujan graphs",
*Combinatorica*; extended below to `r = 3 mod 4` via the general quaternion-
algebra embedding) builds a `(p+1)`-regular Cayley graph `X^{p,r}` in three
steps.

1. **The `p+1` generators, from Jacobi's four-square theorem.** There are
   exactly `p+1` integer solutions of
   `p = a_0^2 + a_1^2 + a_2^2 + a_3^2` with `a_0` odd and positive and
   `a_1, a_2, a_3` even. Each solution is a Lipschitz quaternion of norm `p`.

2. **Reduce mod `r`.** The original paper's route needs `i = sqrt(-1) mod r`,
   which exists only for `r = 1 mod 4`:

   ```
   M(a_0,a_1,a_2,a_3) = [ a_0 + i a_1,   a_2 + i a_3  ]   mod r
                         [ -a_2 + i a_3, a_0 - i a_1  ]
   ```

   **General embedding (any odd prime `r != p`), implemented in
   `ensemble.py`'s `_generator_matrices`:** pick integers `(x, y)` with
   `x^2 + y^2 + 1 = 0 mod r` — always solvable for prime `r` (the sets
   `{x^2 mod r}` and `{-1-y^2 mod r}` each have `(r+1)/2` elements out of
   `r`, so they intersect) — and reduce each quadruple via

   ```
   M(a_0,a_1,a_2,a_3) = [ a_0 + a_1 x + a_3 y,   a_1 y - a_2 - a_3 x ]   mod r
                         [ a_1 y + a_2 - a_3 x,  a_0 - a_1 x - a_3 y ]
   ```

   This is a quaternion-multiplication homomorphism (`M(q_1) @ M(q_2) =
   M(q_1 q_2)`, verified numerically over random quaternions at `r = 3, 5, 7,
   11, 13, 19`) and reduces to the `r = 1 mod 4` matrix above at `y = 0, x =
   i`. `ensemble.py` keeps the original `i = sqrt(-1)`-based formula for
   `r = 1 mod 4` (so every graph built there is bit-for-bit unchanged) and
   uses the general `(x,y)` form only for `r = 3 mod 4`.

   In both cases, `det M = a_0^2+a_1^2+a_2^2+a_3^2 = p mod r` for every
   generator — `p != 0 mod r` since `p != r`, so every `M` is invertible and
   the images in `PGL(2,r)` are a `p+1`-element symmetric generating set `S`
   (no self-inverse element, since `p` is not itself a square of a rational).
   `S` generates a genuinely `(p+1)`-regular, simple graph **unless `p+1` is
   comparable to `|PSL/PGL(2,r)|`**, in which case distinct generators can
   collide at a vertex (e.g. `(p,r)=(13,3)`, `p+1=14 > |PSL(2,3)|=12`);
   `_build` detects this by checking the resulting degree sequence and
   raises `ValueError` rather than returning an under-regular graph.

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
structural parameter plays), and grow `r` over odd primes `!= p`** (any
residue mod 4, since the general embedding above lifts the old `r = 1 mod 4`
restriction) — growing `p` instead would change the regularity at every
step, i.e. hop between different `(p+1)`-regular families rather than
growing one of them. Not yet decided: which small `p` to fix as the working
family (`p=5` is the smallest available, being the smallest prime `= 1 mod
4`). With `r = 3 mod 4` now allowed, the smallest member of the `p=5` family
is `X^{5,3}` (`p=5` a quadratic non-residue mod `r=3`, `PGL` case,
`n = 3*(9-1) = 24`), ahead of the next-smallest `X^{5,13}` (`PGL`,
`n = 13*(169-1) = 2184`).

## Notes for later generalization (not part of the base construction above)

The original LPS paper requires `r = 1 mod 4`; this is no longer a
restriction here — see the general `(x,y)` embedding in the Definition above,
which handles `r = 3 mod 4` directly (verified as a quaternion-multiplication
homomorphism, and load-bearing tested via `tests/test_lps_ensemble.py`'s
`(5,3)` and `(13,3)` cases). Morgenstern (1994) additionally extended the
construction to prime-power `r` (not just prime `r`); that further extension
is not implemented here and is recorded so it isn't rediscovered from
scratch if prime-power `r` turns out to matter for the numerics.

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
