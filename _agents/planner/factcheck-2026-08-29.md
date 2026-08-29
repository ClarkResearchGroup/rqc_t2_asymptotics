# PATTERN.md fact-check, 2026-08-29

*Working record. Produced by a fact-checking agent the Planner spawned, checking
`PATTERN.md` against `theory/`. Findings verbatim where quoted. Two errors
(§A's `pi_min`, §B's reduction-vs-scheme confusion) were fixed mid-review and
are not listed.*

**Unfolded at time of writing** — the Planner's task closed before these landed.

---

## 1. §0.2 says the same-sign diagonal collapse "always holds", then contradicts itself
Most consequential finding, and in the **under-reporting direction**.

> "**It collapses to the diagonal `a = b`.** In the same-sign sector this
> collapse always holds…"

against its own third rider ("brickwork: A1'' proved at odd depth only, so the
diagonal route is unlicensed there at even depth") and against
`convergence_reductions.tex` §2.4(c)/(d): *"we do not have a proof of the
same-sign collapse without A1'' and do not treat one as available."*

"Always holds" comes from `convergence_notions.tex` `prop:rel`'s note, which the
reductions document **supersedes** — attaching a licensing assumption to each
reduction is that file's whole purpose. A reader who stops at the bolded first
sentence, which is where the procedure is, carries away the unlicensed route.

## 2. §D reverses a normative instruction about the mixed all-ones row
PATTERN says exclude it from row functionals, following `numerics.tex` §8.3 —
which flags itself as non-normative. The normative text
(`convergence_reductions.tex` §1):

> "**Include it in the row functionals too, and assert that it contributes 0 —
> do not exclude it.** With the correct reference its TVD is exactly zero, so
> including it changes no number; excluding it means **no row functional ever
> exercises the reference at the one label where a closed form is most likely to
> be wrong.**"

The source converts a masked case into a standing assertion; PATTERN keeps it
masked.

## 3. The chi^2 bridge dispute is reported open; it is settled, in the auditor's favour
`rem:onesided` already accepts it, with mechanism and a measured witness (PM n=4
same-sign, true TVD 1.1866e-1 vs dropped 6.9218e-2, assertion passes at
T=2,4,6,8). PATTERN's operational advice matches the settled answer, so no wrong
number follows — but the Coverage table lists an open item that is closed.

## 4. §C repeats the reduction-vs-scheme error just fixed in §B
"`additive_weak`/`measurable_weak` need A3 alone … so they are available at even
brickwork depth" is the **reduction's** assumption list. The rank-r estimate §C
itself writes is `approximations.tex` eq:additiveamp, read off `lem:revexp`, so
it needs **A6 + A7** — and A6 fails for brickwork at even depth. The exact
quantity is computable there; the scheme on top of it is not. §B now spells this
out; §C is the section that actually contains the scheme and never makes it.

## 5. §0.3 attributes the rank-3 blow-up to the quadratic readout, where it cannot happen
The 3.9e5 figure is measured on the **strong additive** error. For a quadratic
readout `prop:nocutinside` says cutting inside a cluster is "merely loose …
deficient by at most 1+R_r". A 3.9e5 relative error there would contradict
§0.4's own sign rule and §0.3's own `M_r <= M`. §C states it correctly; §0.3 is
where a reader goes to choose `r`.

## 6. §A G1 says take parity blocks in the mixed sector, which has none
> "**Do:** restrict `K^same` to each parity block of `|b|`… **For the strong
> version do the same in the mixed sector.**"

Mixed conserves **nothing**; it has an absorbing state (the identity Pauli). Its
two closed classes are the absorbing all-ones label and its complement — not
parity classes. G1's "Done when" and G3's "within the block" both inherit it. A
reader following §A literally either errors or **silently computes a `lambda_2`
that is 1**, which is what G1's own failure branch warns about.

## 7. A7 is dropped from the assumption table and appears nowhere in PATTERN.md
`grep -n "A7" PATTERN.md` returns nothing. A7 is the assumption naming **which
π you mean** — the sources call its violation *"the project's most-repeated
error class, now on its fourth sighting"*, with a worked case where every
identity held to 1e-15 against the wrong measure while the error curve sat
pinned flat at every depth. §0.1 states the two-stationary-measures fact but
gives no label and no row where it is load-bearing.

Correct lists: expansion / `c_i = u_i^2` needs **A6 + A7**; diagonal collapse
needs **A1'' + A6 + A7** (`approximations.tex`), or **A1'', A3, A5, A7** with no
A6 (`convergence_reductions.tex` §2.4(d)). PATTERN's "A1'' + A6" matches neither.

## 8. §0.3 states the master spectral sum as unconditional
Phrasing, not content: "exactly" with no hypothesis, and "are non-negative
**because** … is PSD" in the indicative, is how a [DERIVED-under-A1''] claim
becomes a fact in a reader's head. A2 is not cited at all in §0.3 though the
table lists it for that row.

## 9. §0.3's "exact rational arithmetic" gap table quotes the float64 numbers
PATTERN quotes 1.5e-2 / 4.0e-6 / **1.1e-14** / 8.7e-24. The exact-arithmetic
table reads 1.48e-2 / 3.96e-6 / **1.00e-14** / 8.66e-24. The quoted n=64 entry is
off by 10% and comes from the Davis-Kahan float64 row — **a provenance label
belonging to a different measurement.**

## 10. §0.3's handover formula is a small-gap approximation presented as the source's
Source: `s ≳ ln(R_0/η)/ln(λ_1/λ_2)`. PATTERN uses `/g_out`, the `g_out << 1`
limit. That is the clustered case but **not** the isolated case the same-sign
sector is in: at `g_out = 0.20–0.24`, the true denominator is 0.223–0.274, so
PATTERN's is 10–14% low and the handover depth correspondingly high. §2.5 asks
you to quote that depth, so the number reaches a deliverable.

## 11. GENUINE HOLE — `C` cannot be computed by the route §C mandates
`C = sum_{i>r} |u_i(b)| ||u_i||_{L1(pi)}` needs **every** eigenvector above the
cut. §0.3 and 2.5 forbid exactly that ("at r > 1, compute the projector; never
two amplitudes and a difference"; "never form S in any basis"). §C mandates
reporting `C/A` with every number at every n and gives no route to `C`
consistent with its own conditioning advice — **and `approximations.tex`
`prop:l1err` gives none either.** The theory does not resolve this. Needs the
Theorist, not the Planner.

## 12. §B gives two unreconciled regime conditions for one question
"argmax is all-zeros only for T >= 3" (a depth condition) and "below n = 7 and 2
gates per site the source reports no general pattern" (a size-and-gate-count
condition), presented as one regime. A reader told to "state the regime before
quoting it" cannot tell whether both must hold.

## 13. Minor
- §A G2 upgrades an epistemic status: the source **flags an inference as
  unproven**; PATTERN calls it *invalid*. Its conclusion (compute both) is right.
- The §A–D preamble says A1 failing costs `additive_strong`/`measurable_strong`.
  True only for `brickwork/open_boundary` — **periodic is rescued by its shift
  automorphism.** §C says so 180 lines later; the preamble, read first, does not.
- §D: "2 GB of live float64 at n = 12". `2^12 x 2^12 x 8B = 134 MB`; 2.1 GB is
  n = 14. PATTERN faithfully reproduces an arithmetic slip in
  `convergence_reductions.tex` §2.4(e) — **so the source needs fixing too.**

## Checked and clean
§0.4 (readout table, Cauchy-Schwarz, l1 caveat), §0.5 (separability, the
inverted attribution test, the two inputs the shared layer must refuse to
default, the N<=24 and false-at-large-depth cells), §0.6 item 6 (verbatim-correct
compression of `numerics.tex` §5), and §C's readout and error-term material
throughout.
