# Handover — Theo, r=2 splitting step (2026-09-01)

Follow-on to `HANDOVER-rank2.md` (Percy). Same branch: §2.5b's `r > 1`.

## What landed in PATTERN.md
Both additions are in the `r > 1` branch, inserted after the reduced-member
check and before the per-member done-when.

1. **The missing step** — get the splitting from the canonical basis. Opens with
   the unconditional identity `(lam_1-lam_2)^2 = (d_1-d_2)^2 + 4V^2`, names the
   two canonical bases that realise its two extremes (symmetry split: `V = 0`;
   localized/smooth: `d_1 = d_2`), gives the single-matrix-element form with the
   instruction to **count live neighbours** rather than inherit "one term", and
   then the `l1` consequence: `eps_a = lam_1^T b(n) (T - T_0)` with the
   `sqrt(pi(supp t))` cancellation shown.
2. **The third artefact of the apparatus** — a fitted constant that is a property
   of the `n` grid, with the flatness discriminator as its done-when. Written to
   sit with the two already in the branch (basis read off the solver; wall quoted
   at one `(n,q)`), so the trio is "numbers describing the measurement".

Two pointers added, no duplication: §0.3's "carry the members' eigenvalues for
the curve" now says where they come from; §C's `r = 1` `l1` closed form now says
the `r = 2` localized case has one too and is `T`-linear.

## The correction the verification forced, and it is load-bearing
The report's stated reason for `d_1 = d_2` — the degeneracy identity
`theta_1 = 2 w0` — does **not** license the step. The identity is leading-order
in `1/n`; the condition needs exponential accuracy. On the pair a reader would
naturally check (Dirichlet member vs bare shell indicator) the diagonals differ
by `O(1/n^2)`, which is four decades above `V` at `n = 32` and eleven at
`n = 48`. It holds only after the localized direction is **dressed** to
`P e_{n-1}`. A paragraph saying exactly this now sits under the degeneracy-
identity paragraph, and the step states the condition on the dressed pair.

**Unproven and recorded as such:** that the dressed mismatch is `O(n V^2)` — the
two wells degenerate to all polynomial orders in `1/n`, not just leading — is
measured (`1.1e-5, 1.1e-9, 5.1e-14` at `n = 16, 24, 32` by the exact secular
route) and not proved. Everything the branch instructs is checkable without it;
it is the reason the instruction works.

## Verified independently before writing (not taken from the report)
splitting vs `eigh` ratio `1.040/1.020/1.013` at `n = 16/24/32`; `eigh` returns
`0.0` from `n = 64`, `q = 2`; `c_q` re-derived from the binomial limit;
`b_derived/b_fit` at `n = 128` = `1.005/1.001/0.997/0.997/1.001/1.002` for
`q = 2..7`; flatness columns `7.395..7.172` (derived) vs `7.521..9.065`
(`sqrt(pi/2)`); modulation detrended `1.8/3.4/5.1/6.9%` at `q = 2..5` and
localised entirely in `E_pi|u_bulk|`, amplitude `Theta(1/n)`;
`graphs/path`'s mixed doublet exactly two-fold to 15 digits.

## State
Suite 510 passed / 14 skipped (baseline held). Nothing owed inside PATTERN.md.
**Owed to `theory/`** (not editable this pass): the `2x2` identity and the
three-way canonical-basis taxonomy are family-independent and belong beside
`approximations.tex`'s `rem:exactdegen` / `lem:cutbasis`, with the localized/
smooth `d_1 = d_2` carried there as measured, not proved.

## Theory pass (same day, on the Manager's go-ahead)
`theory/convergence_reductions.tex` gains `sec:planesplit` beside `lem:cutbasis`
(`lem:planesplit`, `cor:balancedsplit`, `rem:baredressed`, `rem:balancedunproved`,
`rem:splittingpastwall`); `theory/approximations.tex` gains `rem:planetaxonomy`
beside `rem:exactdegen`; `theory/README.md` rows extended, and two cells' literal
`|` inside code spans escaped (pre-existing, was breaking those two rows).

Unplanned finding, recorded there: `rem:exactdegen`'s "individual eigenvectors
are undefined" needs the eigenspace to be **isotypic**. Where it splits into
distinct characters the decomposition is canonical and the members are well
posed — measured on `graphs/path`'s doublet, reflection eigenvalues `{+1,-1}`,
trace `<= 1.7e-15`, computed from the dense kernel so it does not depend on that
family's closed-form claim (under audit).

**Owed:** no checked-in generator for `sec:planesplit`'s numbers; they are tagged
`[VERIFIED here]` with the gap stated in the text. Suite 510 passed / 14 skipped.
