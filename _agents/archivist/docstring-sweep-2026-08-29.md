# Docstring sweep — `graph_t2_simplified`, 2026-08-29

*Working record. Raw survey output from task A2c. Read-only pass: nothing was
written to or executed in the source repo.*

**Why this sweep happened.** The two-gauge/conditioning explanation was lost in
the A1 survey because it lives in a module docstring, not in any `.md` or
`.tex`. A file-level survey can see that a distinction exists without seeing
what it means. This pass went looking for the rest of that class.

**Status of this file:** unpromoted findings. Items marked PROMOTE below belong
in `theory/numerics.tex` or a family theory doc. Until promoted, they exist only
here and in the source repo.

---

## The five most load-bearing pieces of reasoning that are in no `.md` or `.tex`

### 1. The deviation trajectory + mass-zero reprojection — PROMOTE
`strong_pcg/fastchains.py:250-258`, `:268-286`

> "That is not a micro-optimisation: rho_T and pi agree to 1e-12 by depth ~25,
> so every functional of the deviation — the TVD, and above all the mean offset
> that defines D_1 — is a catastrophic cancellation when read off rho_T.
> Measured at n = 1024, the mean offset read off rho_T floors at 4e-12 and the
> amplitude A(T) = D_1/lam^2T diverges past T = 22; read off w_T it is flat to
> eleven digits out to any depth."

And separately load-bearing, the reprojection (`:281-286`):

> "That projection is a no-op in exact arithmetic … but pi is only known to
> 1e-16, so without it w acquires an O(1e-16) STATIONARY component that never
> decays and the trajectory stops contracting once the true deviation falls
> below it (it flattens out around depth 30)."

Code: `w = w - w.sum()*self._pi  # kill the numerical mass drift`

**A port that drops either half silently produces a *plausible* wrong
amplitude.** Nothing outside this file says so.

### 2. Boundary Koenigs evaluation — why `pcg_formula.Lam` can't serve the mixed sector — PROMOTE
`strong_pcg/koenigs.py:21-38`

> "Two things go wrong with the naive product there. (i) The orbit v_k needs
> ~log_m(1/delta) steps to escape the neighbourhood of q^2, and each step …
> represents a number of size delta as a difference of numbers of size q^2, so
> it loses a relative eps/delta. (ii) Lam itself overflows for small enough
> delta. Both are fixed by iterating the EXACT delta-recursion delta_{k+1} =
> delta_k (2q^2 - delta_k)/(q^2 + 1) … — no cancellation, since q^2 - F(v) =
> (q^2-v)(q^2+v)/(q^2+1) — while delta is small, handing over to the d = v-1
> recursion once the orbit has escaped, and accumulating log Lam rather than Lam."

This is the entire reason two Koenigs implementations exist. `:40-44` adds that
the handover is a *conditioning* choice, not a mathematical necessity.

### 3. The u-chain, with its honest caveat — why `n ~ 40` is reachable — PROMOTE
`strong_pcg/reduced_notions.py:42-51`

> "**u has MIXED SIGNS** … so the matvec does cancel and the claim is not
> 'nothing cancels'. The claim is that the single subtraction against the
> reference happens ONCE, exactly, in the initial condition, instead of once per
> depth against a P that has itself decayed — so the floor is O(eps_mach)
> ABSOLUTE IN u and independent of n, rather than the 2^n eps_mach of
> `eight_notions.row_functional_floor`. Measured at n = 12: clean from 1e6 down
> to 1.6e-12 at depth 60, freezes at 4.6e-15, about 20 eps. That is what makes
> the deep tail reachable; the full-space route dies around depth 35."

Paired with `:13-26` ("MULTIPLICITIES CANCEL … a statement about THIS
architecture, not about the label kernel"), this justifies the whole
`Omega(n)`-vs-`O(log n)` separation result.

### 4. The float32 slow-axis summation trap — PROMOTE
`tests/test_float32.py:3-9`

> "reducing along axis 0 of a C-ordered array is the slow axis, where numpy sums
> naively rather than pairwise. In float32 that loses ~n_terms*eps — measured
> 8e-3 relative at N=16 and 0.25 at N=20, **moving the threshold crossing by 20
> layers, while every value still looked entirely plausible**."

A property of numpy's reduction order, not of the mathematics. It reappears
verbatim in any port reusing the symmetrised-basis readout at reduced dtype.

### 5. `symmetrise` via `sqrt(K_ij K_ji)` — the only stable route to these spectra — PROMOTE
`strong_pcg/fastchains.py:435-448`

> "built as S_ij = sqrt(K_ij K_ji) rather than from pi … **pi spans e^{-177} at
> n = 128, so forming sqrt(pi_i/pi_j) explicitly multiplies each entry's
> ABSOLUTE error by up to 1e38**; and going at the raw non-Hermitian K with
> `eig`/`svd` costs several digits on the clustered top of the spectrum, which
> is exactly where this chain's structure lives (**the mixed sector's dominant
> eigenvalue is doubly degenerate to 1e-14**). A geometric mean of two
> probabilities cannot blow up, and `eigh` on the result is backward-stable."

This is the **constructive counterpart** to the gauge story already in
`theory/numerics.tex`. That says the symmetrised form is ill-conditioned; this
says how to build it anyway without ever touching pi. `pm_core.py:402-409`
gives the *other* remedy for the same disease — subspace iteration with
Rayleigh–Ritz in the stationary inner product, never forming the symmetrised
matrix.

**Note the tie-in to T9a:** "the mixed sector's dominant eigenvalue is doubly
degenerate to 1e-14" is the near-degenerate pair, found independently here.

> **CORRECTION appended 2026-08-29 17:30.** The sentence above is wrong twice
> over. A newer upstream note shows the mixed dominant eigenvalue is **simple at
> every finite n**, gap closing like `q^{-N}`. And this sighting was never
> independent: it is a float64 measurement at the sizes that code runs — correct
> as a number, wrong as a description.
>
> **The operational conclusion of this item survives intact and is
> strengthened.** Build `S_ij = sqrt(K_ij K_ji)`, never from `pi`. A gap of
> `1e-14` that is real rather than degenerate makes the conditioning argument
> more pressing, not less.

### Runners-up worth carrying into a port
- Trap 9: do **not** port `diagonal_relative_error` across architectures
  (`chain.py:142-148`).
- "h = 0 is the maximising label is verified exhaustively only to N = 44"
  (`pcg_formula.py:67-69`).
- The `lam_star` `1/N` vs `1/(N-1)` calibration disagreement between
  `koenigs.py:74-78` and `pcg_formula.lam`.
- The three-dead-ends graveyard at `tests/test_complete_chain.py:10-15`.

---

## Per-file findings

### `pm_ensemble/pm_core.py`

**Design rationale.** Three representations kept deliberately redundant and
cross-checked (`kbar_dense` closed form, `chi_block`, `orbit_matrix`, L15-26).
`chi_weight_chain` (L306) exists *purely* as redundancy — the j=0 block written
a second independent way. `shell_chain` (L374-381) picks the row-stochastic
*function* gauge deliberately: "its lam = 1 right eigenvector is the constant
vector and every other right eigenvector is automatically in the 'relative to
stationary' gauge that the label amplitudes want."

**Why-this-not-that.** `parity_modes` (L402-409) — **"A DENSE NON-SYMMETRIC
EIGENSOLVE DOES NOT WORK HERE"**: similarity to the symmetric form is
`diag(sqrt(B))`, condition number `e^O(N)`, past N~200 `eig` returns pure-noise
tails, "which is exactly the part of the eigenvector the label amplitudes read."
The remedy: subspace iteration + Rayleigh–Ritz in the stationary inner product,
never forming the symmetrised matrix. `koenigs` (L506-512) iterates on the
deviation `d = x - x*` rather than `x`, because "x and x* agree to 16 digits
near the fixed point." `koenigs_v` (L570) carries a running product rather than
a ratio limit, which "**silently returns 0** past ~N iterations." `x_block` vs
`chi_block` (L627-630): `chi_block` "is fine for eigenvalues and useless for
modes" — it annihilates odd shells, has a kernel, is exponentially non-normal.

**Conditioning.** `_G` overflows float64 past N~300, so ratios of big integers
are taken exactly before conversion (L98). Modified Gram-Schmidt run twice
"for stability" (L421). `overlap_all_zeros` returned as a LOG because it is
`e^{-O(N)}` — "**the whole reason the published eps = 1e-2 crossings are nowhere
near the single-exponential regime**" (L610).

**Conventions.** Site 0 = MSB. `pi(x) ~ s^|x|`, `s = (q-1)/(q+1)`, **normalised
inside each parity sector**. `v = q(1 - 2h/N)`, labels in `[-q, q]`.

### `pm_ensemble/pcg_formula.py`
Stdlib only, stands alone. **"FOR QUBITS, DEFINE NOTHING"** — `gamma(2)` is a
universal constant. Four equivalent definitions of `gamma(2)` given with a
ranking: the middle form "**cancels catastrophically (loses 6 digits)**". **No
closed form for gamma** — PSLQ to 190 digits found no integer polynomial
relation of degree ≤12. Quote 4-5 digits only: "the formula's own accuracy is
~0.5% in the amplitude." Verified: depth to eps=0.01 reproduced to better than
0.006 layers for N = 48..4096; `h=0` maximising **verified exhaustively only to
N = 44**.

### `pm_ensemble/checks.py`
"**Run this before trusting anything downstream.**" Twelve checks. The one pure
warning (L209-211): two distinct stationary measures coexist in the codebase —
plain product-Bernoulli vs. parity-sector-normalised — and picking the wrong one
breaks the autocorrelation identity at order `q^{-N}`. `gamma(q)` validated by
Richardson extrapolation with a deliberately loose 2e-3 bar, because the closed
form is the N→∞ limit.

### `strong_pcg/moments.py`
Now a pure re-export whose only content is convention — the most
convention-dense file in the survey. Site-major layout. **The marked-bit
convention flips between sectors** (`MARKED_BIT = {'mixed': 0, 'same': 1}`).
The conjugate sector `(0,2)` is not computed separately, "**but only because the
gate ensemble is closed under complex conjugation. That is a property of the
ensemble, not a theorem, so it is checked rather than assumed.**" And: inter-layer
local invariance "is what licenses `K^T = (K)^T` … **FALSE for a fixed gate
set**."

### `strong_pcg/chain.py`
"**slow, stupid, and the ground truth for everything after it.**"
`additive_error` returns **HALF** the sector's additive error. Against the
measurable (adaptive) error it is "a lower bound in general … in the same-sign
sector equality is **open**." Trap 9 (L135-148): Theorem 1's diagonal collapse
is a **same-sign theorem**; in the mixed sector the test ensemble beats the
diagonal by ~5x at odd T. `diagonal_relative_error` "exists so that the collapse
can be TESTED rather than assumed."

### `strong_pcg/lumped.py`
Strong lumpability on `(i,j) = (|A∩B|, |A\B|)`. **The key decision that avoids
trap 12:** `haar_ij` **aggregates the reference** rather than de-aggregating the
state. Built in logs; TVD as a sum of non-negative terms only.

### `strong_pcg/fasth.py`
Marked-set size is itself Markov, "because the number of 'active' edges depends
on the matching only through c = the number of edges internal to the marked
set." Same-sign worst rows are `h ∈ {0, n}`; **the mixed sector's worst row is
h = 1**, needing a 2(n+1)-state chain.

### `strong_pcg/fastchains.py`
See load-bearing items 1 and 5 above. Also: `log_pi_mixed` "never exponentiated
(**it underflows at n > 530**)"; `log_D1` is the mean-offset reading, **NOT a
chi²** — "Defining the mixed amplitude through any chi² picks up the singleton
atom and returns something exponential"; `measured_amplitude` reports **drift as
an honest error bar**, visible until T ~ N in the mixed sector.

### `strong_pcg/reduced_notions.py`
See load-bearing item 3. `U_FLOOR = 1e-13` is **measured, not derived** — and
below it "every row class ties there, so a tie count read below the floor
reports 'all n+1 classes are optimal'." The two spectral-gap notions are **not**
computable here. Cached arrays are frozen (`writeable = False`) because "a shared
cached array a caller can mutate is a bug waiting to happen."

### `tests/` — the bug graveyard

`test_kernels.py`: written after the module was accidentally clobbered and
restored. "A stale bytecode variant had `* haar` there, which grows instead of
decays, so `error_histories` never reaches thresh and **loops forever**."

`test_mps_t2.py` — densest graveyard in the repo. "**two separate wrong versions
of this code once passed every aggregate check.**" Labels are chosen with mixed
weight and no reflection symmetry because "the two historical bugs both survived
every symmetric/product input." Specific graves: a transposed gate passed every
diagonal-observable test because `(K^t)[b,b]` is transpose-invariant; a
site-swapped L/R placement passed every reflection-symmetric test;
`subtract_limit=True` was "**silently wrong by up to 74%** while this exact
comparison was never run." And the meta-lesson (L594-599): "**A route that
silently falls through to another one still returns correct numbers — it just
does not do what it says. That has now happened twice in this module.** … So
assert the dispatch itself."

`test_eight_notions.py`: contains a **correction to a written plan document
recorded only in a test** — the plan's "30-500x" cross-sector ratio "does not
reproduce and is inconsistent with the plan's own section 5 numbers"; true
values 1.79/2.79/3.31/5.12 at n=4,6,8,10. Also the **n=4 anomaly**: the
same-sign argmax is a weight-2 label, all six attain it, "**there is no canonical
'the' worst label.**" And a floor gotcha with a twist: "roundoff is not
monotone: at depth 90 the n=4 curve has drifted back ABOVE the floor while being
pure noise, and **only the plateau check rejects it**."

`test_eight_notions_reference.py`: "**A bare `H > 0` support mask admits
numerical zeros and manufactures a spurious eps_r.** PCG at n=2 is exactly Haar,
so eps_r is exactly 0; with `> 0` this returned 1.078."

`test_route_guards.py`: "**Three implementations of the same quantity live in
this repo and agree to 1e-12, so choosing the wrong one is invisible in the
output and shows up only on the clock.**" Also: past N~500 curves carrying the
error itself (not its log) saturate to inf — "**That is not loud: inf/inf is
NaN, threshold comparisons go False, and crossing detection silently reports the
wrong depth.**"

`test_log_matmul.py`: the balancing is the point; forbidden transitions arrive as
`-inf` and "must stay `-inf` without poisoning their neighbours"; and **direct
convolution, not FFT** — "an FFT convolution sprays roundoff at 1e-15 across the
whole plane, which cannot be told apart from a genuine tiny coefficient."

### `plots/check_*.py`
Validation harnesses worth studying for their *guard* patterns rather than their
content. Recurring idea: **a spread guard against the curve's own scale**,
because "a realization's error is deterministic at the first depths … so the
sample standard error is pure rounding noise and a z-score against it is
meaningless." `check_spectral_modes.py` checks *bracket containment*, not
equality, and asserts monotonicity of the guarantee: "more modes must never
widen the bracket materially."
