# Optimizations — row of cliques

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

**Direct tensor-contraction lumped route (`lumped.py`).** The two
additive_strong query-label orbit spaces (`b=0`: weight vectors, `(k+1)^m`
states; single-zero-in-clique-j: `(k+1)^{m-1}*2k` states) are built as a
STATE TENSOR (one axis per clique, size `k+1`, or two axes -- a size-2 `s`
axis and a size-`k` `wp` axis -- for the distinguished clique) rather than by
`shared.orbits.canonical_labels`'s label enumeration. One layer's action is a
short sum, over the O(m) edge TYPES (intra-clique generic, intra-clique
special/regular, inter-clique generic/generic, inter-clique with one side
distinguished), of a small dense local transition contracted against 1 or 2
axes of the tensor -- `shared.orbits`'s `2^n`-label route is used only to
VALIDATE this one (`lumped.validate_against_generic`), never to run it, so
the reach at `(7,7)` (`n=49`) costs the same `3.7e6`-state chain a smaller
instance would.

**`np.tensordot`, not `moveaxis`-then-`reshape`.** The first version of
`_apply1`/`_apply2` built the axis contraction by hand
(`np.moveaxis(d, axis, 0)` then `.reshape(D, -1)` then a matmul), which
forces an actual copy whenever the moved axis was not already leading.
Letting `np.tensordot` do the axis selection itself measured ~2x faster per
contraction at `(m,k)=(7,7)` (`0.44s` -> `0.24s` per layer, 13 contraction
terms over a `2.1e6`-element tensor) -- the fix that keeps the `(7,7)`
battery inside the compute budget (`working_notes.md`, wall times per
instance).

**`pi` in closed form, no `2^n` array.** The orbit-lumped Haar row factors as
a RANK-1 tensor across clique axes (`lumped._pi_mass`): same-sector
`pi(a) prop ((q+1)/2)^{n-|a|}((q-1)/2)^{|a|}` and mixed-sector
`pi(a) prop (q^2-1)^{n-|a|}` both depend on a label only through its total
Hamming weight, which is additive over cliques, so each clique contributes
one small vector and the whole tensor is their outer product -- no
`shared.kernels.stationary`/`haar_row` call (both `O(2^n)`) anywhere in the
direct route.
