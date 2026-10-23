# Theorist log

Append-only. Derivations, dead ends, and the reasoning behind calls whose
*conclusions* live in `theory/*.tex`. Two-tier rule: if it is a conclusion it
belongs in the `.tex`, not here; if it is how we got there, or how we failed to,
it belongs here.

---

## 2026-08-29 — Task T1, `convergence_reductions.tex` §1, §2, §4

### Method
Read `theory/` in full (both `.tex`, three finding aids), the snapshot
`theory/sources/eight_notions_plan_2026-08-29-snapshot.md` in full,
`families/perfect_matching/theory.tex`, and the Archivist's notes and log.
Four targeted read-only greps into `../graph_t2_simplified` (the log-domain
GEMM, the Koenigs `delta`-recursion, the two depth-accuracy figures, the
`erf` bridge). Source repo not modified; no script from it executed. One
script of our own, in the scratchpad, stdlib only, ~1 s.

---

### 1. Adjudication of A0 / A1 / A1″ — **endorsed, and strengthened**

The Archivist flagged the split (transposition invariance vs PSD
vectorization) as her reading, stated by no source, and asked for a ruling.

**Endorsed, on the grounds that they are statements of different logical
type.** A1 is a symmetry of the *ensemble* — a group action, $U \mapsto U^T$,
preserving a distribution. A1″ is an operator inequality on one *derived
object*, $\operatorname{vec}\Phi \succeq 0$. Neither is derivable from the
other by type. The operative asymmetry, which is stronger than any of the
prose arguments: **A1″ can turn on and off with depth for a fixed
architecture** (the upstream witness ensemble has $\lambda_{\min} < 0$ at odd
$T$, $=0$ at even $T$), whereas an ensemble symmetry for a fixed layer rule
cannot vary with depth in that way. Two properties with different variance
behaviour in the same parameter are not the same property.

**Strengthening (the part that is mine, and is in the `.tex` as
Lemma `lem:palindrome`).** They are not *unrelated*: both, plus reversibility,
follow from one structural cause — the layer word being a **palindrome in
distribution**, given per-layer self-adjointness/PSD-ness. That is exactly the
argument Belkin uses for brickwork (`(L_O L_E)^d` "rearranges to `X†X`" at odd
`d`); generalising it explains every row of the `app:psd_circuits` table at
once, including PB's conditioning-on-the-middle-layer proof, which is the
randomised version of the same palindrome.

Two consequences I could not have got without writing the lemma:

- **The §3 coverage table's `brickwork | A1 | yes` is not supported by the
  reason given.** §3 licenses it with "automatic wherever A2 holds". Brickwork's
  layers are independent but **not identically distributed** — the even and odd
  pairings differ — so the i.i.d. argument does not reach it. The reversed
  depth-$2m$ word is $O$-first, and for a path on an even number of sites the
  reflection $i \mapsto n{+}1{-}i$ maps the even pairing *to itself* (check:
  $(1,2) \mapsto (n,n{-}1)$, which is the even pair $(n{-}1,n)$), so it does not
  exchange the layer types and the obvious rescue fails. **Recorded in the
  `.tex` as *unestablished at even depth*, not as false** — I have not built a
  counterexample and am not claiming one. What I am claiming is that the cited
  justification does not cover the case.
- **`brickwork/periodic_boundary` is rescued, by a different argument.** On a
  cycle with $n$ even the shift $i \mapsto i{+}1$ *does* exchange the even and
  odd pairings ($(1,2) \mapsto (2,3)$), so $U^T$ is distributed as a globally
  relabelled copy of $U$. Every functional we compute is a max over all labels
  and is blind to a global relabelling, so the sector collapse survives.
  Generalises to: **A1 need only hold up to a symmetry the functional cannot
  see**, which A1 as written in §3 would refuse.

Net: A1, A1″ and A6 restrict to odd depth together for
`brickwork/open_boundary`; for `brickwork/periodic_boundary` only A1″ and A6 do.

**Dead end, recorded because it nearly went into the document.** For the other
non-implication (A1″ without A1) I built: take a locally invariant, non-i.i.d.
ensemble $\cE$; the symmetrised ensemble $\{UV^\dagger : U,V \sim \cE\
\text{i.i.d.}\}$ has $\operatorname{vec}\Phi = MM^\dagger \succeq 0$, and local
invariance is preserved because $\operatorname{vec}(L \circ \Phi \circ L) = P
\operatorname{vec}(\Phi) P$ with $P$ an orthogonal projector; but $(UV^\dagger)^T
= \bar V U^T$ is generically not distributed as $UV^\dagger$, so A1 fails.
**Not put in the `.tex`.** It is an argument, not a proof — I have not checked
the "generically" step on a concrete ensemble, and Belkin's own remark that any
locally invariant ensemble can be *forced* into hypothesis (ii) this way is what
suggested it, which makes it suspiciously convenient. The endorsement of A0 does
not need it.

---

### 2. Promotion candidate: gap-to-TVD — **yes, promote**

Ruling: **it is a relation between notions, so it belongs in
`convergence_notions.tex` §3, specifically §3.4**, which already makes the
qualitative version of the point. It is not a reduction — nothing is being
rearranged for computation — so it does not belong in this document except as
the (c) entry of the spectral-gap notion, which is where I put a copy.

The quantitative form, for §3.4:

> For a reversible sector kernel,
> $\TVD(R_b,\pi_b) \le \frac12 \sqrt{(1-\pi_b(b))/\pi_b(b)}\ \lambda_2^T$, so
> $T_\varepsilon \le [\ln \frac{1}{2\varepsilon} + \frac12 \ln \frac{1}{\pi_{\min}}]/\ln(1/\lambda_2)$.
> $\pi_{\min}$ is exponentially small in $n$ in **both** sectors —
> $\sim q^{-2n}$ mixed (giving $\sqrt{1/\pi_{\min}} \sim 2^n$ at $q=2$),
> $\propto ((q{-}1)/(q{+}1))^n$ same-sign — so a constant gap certifies only
> $T = O(n)$.

**The rider that must travel with it**, and the reason I would not paste it in
unqualified: it is an **upper** bound on the error, hence a *sufficient* depth.
What is loose is the certificate, not the rate. "A constant gap only gives
$O(n)$" is a statement about the bound; it is not evidence that the gap is the
wrong object, and measuring the gap more accurately cannot repair it. It also
needs reversibility, which was not an assumption in §3 (see A6 below).

---

### 3. The four traps — placement

- Trap 11 (mixed has an absorbing state, same-sign a conserved parity): split.
  The absorbing state's consequence for the *Haar reference row* went to §1
  (it is a fact about the object, not a reduction); the conserved parity went
  to the spectral-gap subsection, where it is load-bearing — it is why the
  second-largest eigenvalue of the unrestricted same-sign kernel is $1$ and
  not the gap.
- Trap 12 (class multiplicities) — see below, it got the most work.
- Trap 13 ($\cK^T \ne (\cK)^T$): became reduction R1, split into R1(A5) and
  R1(A2). Writing it as one step is what makes it losable; A5 gives you a
  *product* of layer kernels, A2 upgrades that to a *power*. The reductions in
  §2 need only the product.
- Trap 14 ($t>2$ out of scope): folded into the measurable-error subsection
  next to the $k=2$ accident, rather than given its own home, because the two
  are the same fact and separating them is how the caveat gets detached from
  the statement it qualifies.

**Trap 12, and making the error impossible to make silently.** The failure is
that a lumped TVD with the multiplicities dropped is a sum of positive numbers
that decays with depth, has the right order of magnitude, and fits an
exponential. It looks right. My answer, in §2.10:

1. **State the reduction in mass coordinates**, $P[C] = \sum_{a \in C} R_b(a)
   = m(C) R_b(a_C)$. In those coordinates the multiplicities *do not appear in
   the TVD formula at all* — there is nothing to forget. The error is only
   available to someone who carries per-representative values, which is what a
   reader who has just seen the unlumped formula will naturally write.
2. **Give it a guard that fires on the first occurrence**: $\sum_C P[C] = 1$.
   Dropping $m(C)$ breaks normalisation by a factor that is not close to 1.
   Assert it every depth, not once in development.
3. **State that the guard does not transfer to the ratio route.** For
   $\varepsilon_r$ the multiplicities cancel between state and reference
   (trap 23), which is the only reason the relative error is lumpable — and
   correspondingly $\sum_C P[C]/\Pi[C] \ne 1$, so there is no cheap check and a
   ratio route needs the full-space gate instead. Traps 12 and 23 are one rule
   with two branches; carrying them as two independent warnings is how one gets
   generalised onto the other.

Also recorded there: lumpability is an **architecture** property (trap 26) with
no §3 label, because it is not a shared assumption — it is a per-family
hypothesis. Every fixed graph in our taxonomy fails both of its conditions, so
the lumped route's reach numbers are not available to most of our families. That
is worth more than the trap itself.

> **[FALSE NEGATIVE — corrected 2026-08-29, see the correction entry at the end
> of this log.]** The sentence "every fixed graph in our taxonomy fails both of
> its conditions" is **wrong**. It generalised from the *Hamming-weight*
> partition, which does fail, to *all* partitions. The path's **reflection**
> partition is an exact lumping. Read the paragraph as: the partitions that
> would buy *reach* fail; a small-index symmetry lumping may still exist and
> must be looked for per family.

---

### 4. `rem:disagreement` — **both halves adjudicated**

**(a) The cross-sector magnitude: resolved in favour of $O(1)$.** The
Archivist's three grounds hold up. I add a fourth, which is internal
consistency and did not need the source repo:

The retracted claim and the surviving Phase-E amplitude table look like they
contradict each other — Phase E gives $C_{\rm rel}/C_{\rm add} = 5.06, 21.8,
76.0, 272.7$ at $n=4,6,8,10$, i.e. the *relative* amplitude is the larger, while
trap 15 reports the mixed $2\TVD$ *exceeding* the same-sign $\varepsilon_r$ by
$1.79$–$5.12$. They are consistent, but only under the weak/strong reading:
Phase E's $C_{\rm rel}$ is the **strong** relative error (which includes the
mixed sector's pair max), trap 15's denominator is the **weak** one. Under the
retracted "30–500×" figure no such reconciliation exists — the two tables would
have to disagree by an order of magnitude. So the corrected figure is the one
that makes the surviving numbers cohere, independently of the retraction notice.

Recommendation: `rem:disagreement`'s first paragraph can be downgraded from
"recorded, not resolved" to resolved. **The remark should not be deleted** — the
fact that a superseded `.tex` carries no pointer to its own correction is the
durable lesson, and the two further superseded claims (the squeeze-crossover
table, the star-graph naming) are still live warnings.

**(b) The 0.006 vs 0.02 depth accuracies: not a disagreement at all.** Two
findings, in order of confidence.

*First, an argument that needs no sources.* The two $\lambda_*$ forms differ by
$\frac{1}{N-1} - \frac1N = \frac{1}{N(N-1)} = O(N^{-2})$. Propagating that
through $T = (\ln C + \ln\frac1\varepsilon)/\ln(1/\lambda)$ gives
$\Delta T = T\,\Delta\lambda/(\lambda \ln(1/\lambda))$, which at $n = 8192$,
$\lambda \approx 0.4$, $T \approx 30$ is $\approx 10^{-6}$ **layers** — four
orders of magnitude below either quoted figure. **So the $0.006$/$0.02$ gap
cannot be caused by, and cannot adjudicate between, the two $\lambda$ forms.**
That alone closes the coupling between the two open items.

*Second, the source settles it outright, and the Archivist's "may not be the
same quantity" turns out to be the wrong guess in an instructive way.*
`pcg_notes.tex` states **both** figures itself, in a remark titled "Which
$1/N$ to use, and a cancellation". They are the **same quantity** — worst
residual in the crossing depth to $\varepsilon = 10^{-2}$ over
$48 \le N \le 4096$ at $q=2$ — measured for **two different combinations**:

| combination | worst residual |
|---|---|
| $\lambda = \lambda_\infty + 1/N$, with $\varepsilon$ in place of $\ln(1+\varepsilon)$ | 0.006 layers |
| $\lambda = \lambda_\infty + 1/(N{-}1)$, with $\ln(1+\varepsilon)$ | 0.018 layers |

and the crude combination wins **because two errors partly cancel**, not
because $1/N$ is the better $\lambda$. The same remark says $1/(N-1)$ *is* the
better $\lambda$ in isolation, and warns that the depth formula "should be used
as a combination and not decomposed into separately accurate pieces".

**Consequence for `families/perfect_matching/theory.tex`** (family-side, so not
mine to edit): the recorded-discrepancy subsection can close its last bullet,
and its recommendation "use $1/(N-1)$" needs the rider that **the pairing
matters** — with $1/(N-1)$ you must also use $\ln(1+\varepsilon)$, and you get
0.018 layers, not 0.006. Reported to the Manager rather than edited.

---

### 5. Derivation: the $\chi^2$ bridge (now Lemma `lem:chi2`)

Wanted a statement of what the legacy diagonal-only routes can certify about
the row notions. Two standard ingredients:

- Reversibility gives $R_b(a)/\pi(a) = \cK^T(a,b)/\pi(b)$, hence
  $\chi^2_b(T) = \sum_a \cK^T(b,a)\cK^T(a,b)/\pi(b) - 1 = \cK^{2T}(b,b)/\pi(b) - 1$.
  This reproduces the upstream "free $\chi^2$ identity" (verified there to
  $7\times10^{-12}$), which is a good sign that the reasoning is right.
- Cauchy–Schwarz: $2\TVD \le \sqrt{\chi^2}$.

Together: $\varepsilon_a(T) \le \sqrt{\varepsilon_r^{\rm diag}(2T)}$.

**Why it is worth having:** it is strictly tighter than the ordering relation
$\varepsilon_a \le \varepsilon_r$ (notions Prop. `prop:squeeze`) throughout the
informative range. With $\varepsilon_r(t) \simeq C\lambda_*^t$, the bridge gives
$\sqrt{C}\lambda_*^T$ against $C\lambda_*^T$ — better by $\sqrt C$, and $C$ is
the amplitude, which is large. Measured $6\times$ tighter at a representative
depth on the toy chain.

**It forced A6 into existence.** Reversibility of the sector kernel is used by
this lemma and by the gap conversion, and it was **not in the §3 audit**. Under
the standing rule an uncited reduction is unfinished, so I wrote the audit entry
— but put it at the end of §2 rather than into §3, since §3 is the Archivist's
and a shared list silently edited by two hands is worse than one entry
temporarily in the wrong section. Flagged for promotion.

A6's per-family status came out of the same palindrome lemma: one layer is
reversible for every architecture here (per-edge kernels reversible w.r.t. a
site-product measure; products over disjoint edges and convex combinations over
edge sets preserve it), powers of one reversible kernel stay reversible, but a
product of two *different* self-adjoint kernels is not self-adjoint — so
brickwork gets A6 exactly at odd depth, same cause as A1″.

### Numerical check (the only computation we ran)

`scratchpad/readout_check.py`, stdlib only, ~1 s. A product of $n$ independent
two-state reversible chains — deliberately not any circuit family, since the
claims are supposed to be consequences of reversibility and product structure
and nothing else. At $n = 10, 14$ and $T = 2,3,4,6$, two parameter settings:

- the $\chi^2$ identity holds to a relative $10^{-11}$ or better (mostly
  $10^{-14}$);
- $\TVD \le \frac12\sqrt{\chi^2}$ in all 16 cases;
- bound/truth $= 1.24$–$1.29$ in the weak-per-site regime, against the
  predicted $\sqrt{\pi/2} = 1.2533$ — the $\ell^1$-to-$\ell^2$ ratio for a
  Gaussian — and blowing up to $78\times$ once the per-site deviation is large;
- $\operatorname{erf}(\frac12\sqrt{D/2})$ reproduces the true TVD to 2% in the
  weak regime and runs 7–9% low outside it.

That last line is the honest calibration of the `erf` closed form: it is a
fitted asymptotic with a regime, not an identity.

---

### 6. Correction found: the $\ell^1$-vs-$\ell^2$ display in
`convergence_notions.tex` §3.4

§3.4 closes with $\varepsilon_r(t) = e^D - 1$ and
$\Err(t) = \operatorname{erf}(\frac12\sqrt{D/2})$ at the **same** argument $t$,
with $D(t) = A\lambda_*^{2t}$. Read literally that gives $\varepsilon_r$ the
decay $\lambda_*^{2t}$ — **twice its true rate**. Three independent checks that
the true rate is $\lambda_*^t$:

1. `pcg_formula.tex` states $\epsilon(t) = \gamma(q) N \lambda^t$ — a single
   power, explicitly.
2. The same upstream note that is the origin of the display *also* carries the
   exact bridge $\Err^{\rm same}(T) = \operatorname{erf}(\frac12\sqrt{\frac12
   \ln(1+\varepsilon_r(2T))})$, which forces $D(T) = \ln(1+\varepsilon_r(2T))$,
   i.e. one family $D(s) = A\lambda_*^s$ read at $s = t$ by one notion and at
   $s = 2T$ by the other.
3. Phase E verifies both strong notions decay at the *same* rate $\lambda_2$
   (plateau to $10^{-3}$), which the literal reading contradicts.

So the note is right and its own one-line summary is what dropped the depth
doubling; the one-liner is what got imported. **The doubling is not
bookkeeping — it is exactly Lemma `lem:chi2`**, since $D(2T) \simeq \chi^2(T)$
and the $\chi^2$ at depth $T$ *is* the diagonal ratio at depth $2T$. The
`erf` is then the sharp Gaussian form of that lemma's Cauchy–Schwarz step,
sitting the same $\sqrt{\pi/2}$ below it. Corrected form written into §4.1 with
the depth arguments explicit; the §3.4 edit is flagged, not made.

`families/perfect_matching/theory.tex` eq. `eq:closedform` is **not** affected —
it writes $D^{(s)}(T) = A\lambda_*^{2T}$ as a function of the measurable
error's own depth argument, which is correct.

---

### Not chased, and why

- **Whether A1 actually fails for `brickwork/open_boundary` at even depth.**
  Would need a computation on a depth-2 open brickwork at $n=4$ comparing the
  $EO$ and $OE$ orientation-word values. Cheap, and worth doing before anyone
  computes a strong notion in that folder. Left as unestablished rather than
  guessed in either direction.
- **Whether the same-sign diagonal collapse survives without A1″ in general.**
  Upstream observes it does on one witness ensemble at odd $T$. That is one
  ensemble and a handful of depths. Recorded in the `.tex` as observed, not
  proved, and explicitly not relied on.
- **Whether Belkin's PSD-of-$\operatorname{vec}\Phi$ and the review's
  PSD-of-$\bar K$ are the same fact in different gauges** — inherited open
  item, still open. My palindrome lemma applies to both objects separately,
  which is a partial answer to why they track each other, but not a proof that
  they are the same statement.
- **Cost and reach figures.** Every one in §2 is an inherited upstream
  measurement on upstream hardware. Re-running them is a Speed Auditor task,
  not a theory task, and I have labelled them as unverified rather than
  quietly adopting them as ours.

---

## 2026-08-29 — T6, brickwork A1 at even depth: settled

`scratchpad/brickwork_a1.py`, stdlib, ~1 s. n = 4 and 6, both boundary
conditions, depths 2 and 3, same-sign sector. The per-edge kernel is **derived
in the script from Schur–Weyl** rather than imported — `K_edge(b→a) =
T_a(1+σ_bσ_a)/(2 D_{σ_b})` — and self-checks against the upstream
`gate_weights` (it must give 0.9/0.1 at q=2; it does, and row sums are 1).
Deriving rather than importing mattered: it is what made the detailed-balance
ratio `r/p = s²` in T8 an independent confirmation instead of a restatement.

**Result: A1 is FALSE at even depth, for both boundary conditions.** Mechanism,
verified to 1.1e-16: each layer kernel is self-adjoint in L²(π), so the reversed
word is *exactly the L²(π)-adjoint* of the forward word. A non-self-adjoint
operator differs from its adjoint, so U^T is not distributed as U. At depth 3
(palindrome) forward and reversed agree to 0 exactly and the self-adjointness
residual is ≤7e-15 — Lemma `lem:palindrome` confirmed on both sides.

**I had this wrong in two places and both are now corrected.** I recorded open
boundary as "unestablished" (it is false) and periodic as "keeps A1 at every
depth" (A1 is false there too — what survives is the *functional*, not the
assumption). The corrected statement is sharper than either:

The adjoint preserves the spectrum (traces of powers agree to 4e-16), every
diagonal entry, and the pair-ratio multiset (it transposes the set onto itself).
So **notions #1, #2, #2′, #3, #4 survive A1's failure for free** — every one is
a function of the spectrum, a diagonal, or the pair multiset. The row ℓ¹
functionals are the only things the adjoint does not preserve, so **the cost is
exactly #6 and #8**, and only where no symmetry rescues them:

| depth-2 word | max_b TVD fwd / rev |
|---|---|
| open, n=4 | 0.41176 / 0.63529 — differ, 1.54× |
| open, n=6 | 0.53077 / 0.63692 — differ, 1.20× |
| periodic, n=4 | 0.23529 / 0.23529 — agree exactly |
| periodic, n=6 | 0.24923 / 0.24923 — agree exactly |

The cycle's shift automorphism exchanges the two pairings, so the reversed
kernel is the forward one relabelled: rows *permute*, the max does not move.
That the rescue is a permutation is visible in the data — individual rows move
by up to 0.15 while the maximum moves by 0. The open chain has no such
automorphism and the argmax label itself moves, 0101 → 1001.

**Qualification I was careful to keep.** What is measured is that the same-sign
class fails to collapse, by 1.54×. Whether the *reported strong number* is wrong
by that much depends on whether the mixed sector dominates it, which I did not
compute and which is open in general. Settled: the premise of R2 is false.
Not settled: the magnitude of the consequence.

**The generalisable principle, now with witnesses on both sides:** A1 need only
hold up to a symmetry the functional is blind to. §3's A1 asks for equality of
distributions, which condemns the cycle unnecessarily and still does not explain
why the open chain is worse. Written into the A1 entry.

## 2026-08-29 — T8, the two gauges

Read `tools/spectral_t2.py` header and `pm_ensemble/findings.md` §2.2 rather
than working from the summary. Written up as §4.3.

**Three bases, not two, and that is why the wrong version was available.** The
permutation/cobasis is non-orthogonal and the moment operator is not symmetric
in it (Belkin summary §6). That is true, and it is *not* the reason symmetric
eigensolvers are dangerous — it is a fact about a third basis. The real choice
is stochastic vs symmetrized, and it is decided by conditioning. Recording the
distinction because the wrong summary was not false, just about the wrong
object, which is the hardest kind of error to notice.

### Q1 — is N ~ 200 general? **No. The phenomenon and the constant are shared; the crossover is not.**

`scratchpad/gauge_cond.py`. The symmetrizer is diagonal, so
κ(D^{1/2}) = sqrt(π_max/π_min) — fixed **entirely by the sector's stationary
measure**, which is a shared object, with nothing about the architecture
entering. Explicit shared constants: ((q+1)/(q−1))^{n/2} same-sign,
(q²−1)^{n/2} mixed, both 3^{n/2} at q=2.

Two conclusions worth more than the transcription:

1. **Conditioning never binds on the full-space route.** At its reach n≈12,
   κ = 730 and the induced floor is 1.6e-13 — comparable to the 2^n·eps floor
   that route already carries. Exhaustion is at n≈66 (q=2). So the hazard is
   purely a large-n, reduced-route problem.
2. **I could not reproduce N ~ 200, and the failure is informative.** Applying
   the shared formula to a binomially-weighted shell measure predicts n≈54 and
   gives κ ≈ 4e59 at n=200 — wildly more pessimistic than observed. So the
   formula is a **worst-case bound over the whole spectrum, not a predictor of
   the crossover**: what degrades is the few eigenvector components a readout
   actually touches, and for PCG rows h and N−h coincide, halving the effective
   range. Written into §4.3 as an explicit "do not re-derive a family's
   crossover from this formula — measure it". Better than silently letting
   someone treat the bound as the answer.

### Q2 — does this change the `lem:chi2` answer? **It sharpens it in the same direction.**

No, the gauge hazard does not touch the lemma: the diagonal it needs comes from
*propagation* in the stochastic gauge, which is the well-conditioned one. The
hazard is specific to dense symmetric eigensolves.

But working through it surfaced a stronger limitation I had missed, now in the
(e) entry. The bridge reads depth 2T, and χ²(T) ~ λ^{2T} decays at twice the
rate of ε_a(T) ~ λ^T, so **the bridge exhausts its numerical range at roughly
half the depth of the direct row route** — and the deep tail it gives up first
is exactly where the amplitudes are read.

So the answer to "is a playbook step doing unnecessary work" is **no, and the
playbook should gain a step rather than lose one.** The row functional costs one
extra O(2^n) reduction on a step already costing O(|E|2^n) — replacing an exact
value with a bound buys nothing and loses the tail. What the lemma is worth is
a *free assertion* on any row route (both quantities come off the same
propagation), which catches a transposed applier, dropped class multiplicities,
and a wrong reference row — all silent otherwise. Plus a retrofit for legacy
diagonal curves whose rows were discarded. And it needs A6, which T6 shows fails
for brickwork at even depth, so it is not universally available either.

## 2026-08-29 — T9 / T9a, `theory/approximations.tex` finished

Picked up the predecessor's 427-line draft rather than restarting. Read the
new upstream note `theory/claude/eigenstructure_notes_2026-08-29.md` directly
(read-only) before the Manager's correction arrived, and had independently
reached the same conclusion: the "doubly degenerate" framing is wrong.

### The retraction, and why I would have caught it anyway

The Manager relayed the `fastchains.py:435-448` docstring as an *independent
confirmation* of a doubly-degenerate top eigenvalue, then retracted. Two
reasons it was never a confirmation, both visible without the retraction:

1. `1e-14` is exactly the float64 resolution of a quantity that the exact
   table gives as `1.0023e-14` at n=64. A number equal to the noise floor of
   the tool that measured it is not evidence of a structural fact.
2. The docstring was arguing *for* `sqrt(K_ij K_ji)` and *against* `eig`/`svd`
   — i.e. it was a conditioning argument. A conditioning argument whose
   conclusion is "degenerate" has already contradicted itself: degeneracy is a
   basis ambiguity and costs nothing numerically.

Recorded because this is the third instance of the project's standing shape
(right number, wrong reason) and the first where the wrong reason came through
the Manager. Standing correction applied: treat relayed framings as claims.

### What I derived that was not in any source

- **The sign rule (`prop:signrule`).** eq. (1) has `c_i >= 0`, so *no*
  truncation can exceed the truth. Upstream's rank-1 mixed estimate exceeds
  the truth by 1.2e13. That is therefore not an eigenvector error and not a
  modelling error — it is a **proof that the mixed additive amplitude is not
  of the form eq. (1)**. Chasing this down gave the missing §1.2: `l^1` and
  signed-linear readouts (#5-#8) do not have a non-negative spectral
  expansion, quadratic ones (#1/#3/#4) do. That distinction was nowhere in the
  repo and it decides the *sign* of every DEV error term. The draft's abstract
  asserted "both approximations under-report" flatly; it is true for DL
  unconditionally and for DEV only on the quadratic notions.
- **Cluster truncation with two gaps (`prop:cluster`, `prop:nocutinside`).**
  Truncating at rank r replaces the *inner* gap by the *outer* one in the
  error exponent. Corollary that cutting inside a cluster is merely loose in
  the non-negative case and catastrophic in the signed case — which is the
  one statement that explains both "rank 2 is essentially exact" and "rank 3
  blows up by 3.9e5" from the same inequality.
- **The pointwise-amplification lemma (`lem:pointwise`).** If `||u-u^||_{L2(pi)}
  <= eta||u||` and x carries share `sigma` of the norm, the relative error at
  x can be `eta/sqrt(sigma)`, attained. Makes T9a item 3's "structurally
  unable" precise: Davis-Kahan / Rayleigh / residual enclosures are all L^2
  statements and lose `sigma^{-1/2}`. Numbers: measured `1-|cos| ~ 0.16/N`
  gives eta ~ 4.5e-2 at n=128; share 1e-29 permits a relative amplitude error
  of 1e13 — **the same order as the observed cancellation**. So the
  eigenvector accuracy and the amplitude uncertainty were never in tension.
  The generalisation that made this worth a lemma: *every* amplitude in this
  project is read at the extreme of the stationary law, so this applies to the
  relative-error notions too, not just the mixed additive one. It is also why
  PM's open question 2 (uniform Koenigs convergence down to h=0) is the one
  that matters.

### The one numerical check I ran (scratchpad, stdlib, ~1 s)

The two-mode model predicts cancellation `= 1/(gT)`, not `1/g`. Against the
upstream exact gaps and measured cancellations at T=14, n=16..64:

| n | 16 | 24 | 32 | 48 | 64 |
| measured/(1/(gT)) | 2.08 | 2.58 | 2.94 | 3.67 | 4.05 |

Twelve decades explained, one residual factor left, and that factor is
`0.52 sqrt(n)` to 3% on all five points. Also: `1/g` alone (what the upstream
prose says) overshoots by a *drifting* 3.4-6.8x. Immaterial to conclusions —
recorded because `1/g` is depth-independent and `1/(gT)` is not, so the prose
version predicts the wrong depth dependence. Put in the doc as a small
correction to the source's own summary, not as a finding.

Calibration check done first: `lam_inf + 1/N + a2/N^2` with N = n (qubits, not
2n) reproduces the exact 40-digit lam_1 to 3.6e-5 at n=32 and 1.0e-5 at n=96.

### Not derived, and marked as such in the doc

- **The Theta(N) timescale.** The two-mode model gives local rate
  `lam(1 + 1/(T-T_0))` with `T_0 = eps_0/g` set by the *initial coefficients*.
  So "descends to lam_* only at T = Theta(N)" is an empirical determination of
  T_0, not a consequence of the near-degeneracy. Upstream states it as though
  the mechanism implies it. It does not. Tagged [FITTED] for the timescale,
  [VERIFIED] for the shape.
- **Whether close stationary measures force close spectra.** This is the step
  the "mechanism" needs and it is false as a general statement — two invariant
  subspaces of one operator can carry unrelated spectra. What *is* shared and
  unconditional is that the two parity classes' stationary measures differ by
  a relative O(q^-n) for every family, since pi is a shared object. So the
  cross-family prediction is a plausibility argument, tagged [CONJECTURED],
  and no second family has been looked at.
- **`||P w_0||` in closed form.** Upstream tags it [O] and not attempted; I
  kept that tag. It is a proposal for the *shape* of a formula.

### Placement calls

- The general cluster theory (both propositions, Davis-Kahan two-gap,
  pointwise lemma, sign rule, the local-rate diagnostic) is family-independent
  and went in `theory/approximations.tex`. PM's numbers appear there only as
  the witness that the hazard is real, always named as PM's, with a
  §"Which families and sectors this applies to" saying no other family has
  been checked.
- PM's own eigenstructure — the exact gap table, the rank table with its layer
  costs, the parity-block mechanism, the projector proposal for kappa, the
  eigenvector accuracy — went to `families/perfect_matching/theory.tex` as a
  new subsection that points *up* to the shared document for the argument and
  explicitly says "do not restate the general argument here, do not move these
  numbers up".
- Section order inside `approximations.tex`: the cluster section sits between
  DEV and DL, not at the end, because it is a correction to DEV's error term
  rather than a separate topic. A reader who takes DEV's rank-1 statement away
  without it walks off with a vacuous bound. Recorded in a source comment so
  nobody "tidies" it to the back.

### Things I changed in the draft that were not wrong, only unhedged

- `eq:totalerr`'s "geometric versus flat" attribution test **inverts** under an
  unresolved cluster: the DEV error then looks flat in depth and would be read
  as a DL error. Added as a remark, with the local-rate diagnostic as the way
  to tell them apart. This is the kind of thing that would have produced a
  confident wrong attribution.
- §"Why one is separable" gained a second qualification: the family must supply
  **the rank, per sector**, not only the mean map. It differs between the two
  sectors of the same family. This does not break the seam (the rank is read
  off the operator the seam already carries) but the shared layer has to ask.

### Noticed, not acted on

`families/perfect_matching/theory.tex` uses the label **A6** for an upstream
assumption ("the max over labels is attained at k=0") while shared **A6** is
reversibility of the sector kernel. Two different assumptions, one label, in
documents that cite each other. Reported to the Manager rather than renamed,
since the family doc has another editor active in it.

## 2026-08-29 — T11, promoting the docstring-sweep items into `numerics.tex`

Checked all five against what was already there before writing anything. **Two
were already covered** — item 2 (the Koenigs `delta`-recursion) is §6
"Evaluating near a repelling fixed point", including the "handover is a
conditioning choice, not a necessity" rider; item 3 (the u-chain) is §5.1,
including the honest "u has mixed signs" caveat. So T11 was really items 1, 4,
5, and I added two of the runners-up that are plainly shared.

### The promotions worth more than their transcription

**Item 5 generalised into a rule.** `S_ij = sqrt(K_ij K_ji)` and `S_ij =
sqrt(pi_i/pi_j) K_ij` are equal in exact arithmetic and unequal in floats, and
the good one never mentions `pi`. Written up next to the two others of the same
shape already in the file — `delta = v* - v` (§6) and carrying `u` instead of
`R` (§5.1) — as *choose the formula that never forms the bad object*. Three
instances make it a rule; one makes it a trick.

Also recorded the boundary that the sweep did not state: `sqrt(K_ij K_ji)`
fixes the **construction** of S and does nothing about the **eigenvectors** of
S when the top of the spectrum is clustered. Those are two independent
exponential factors and they compound (`kappa * eps / g_in`), which is the
cross-reference to what I wrote in `approximations.tex` for T9.

**Item 1's second half was the one worth chasing.** The sweep quotes
`w -= w.sum()*pi`. In the ratio gauge the same guard is `u -= pi.dot(u)`, and
the two are duals: the kernel's lambda=1 right eigenvector is `1` and its left
eigenvector is `pi`, and each deviation gauge has to stay orthogonal to the one
it is *not* carried in. Neither the source nor the sweep states the u-gauge
form. Put both in a table so a port cannot take the additive guard and think
the ratio route needs nothing.

The part I would not have predicted, and which is why this belongs in the file
rather than in a code comment: **an un-projected stationary component defeats
the plateau check that §4 makes primary.** A roundoff floor is noisy and fails
the plateau test; an un-projected stationary component is one eigenvector times
one coefficient, so the curve flattens *smoothly* and the plateau test passes.
A route missing the reprojection looks better behaved than a correct one.
There is no downstream check for this; the projection has to be the guard.

**Item 4** went into §8 as a subsection on reduction order. The generalisable
core is not "numpy is naive on axis 0" but "the library picks the summation
algorithm from the memory layout, not from what the sum is for", plus the
consequence that what a reduced dtype changes is the error *growth rate*, so a
float64 validation does not transfer.

### Two runners-up added, both clearly shared

- `-inf` must survive balancing without poisoning neighbours; and **direct
  convolution, not FFT** — the FFT sprays 1e-15 across the plane and a spurious
  1e-15 is indistinguishable from a genuine tiny coefficient in a log-domain
  route. A case where the better complexity is the worse algorithm.
- Curves must be carried in logs, not just amplitudes. Saturation to `inf`
  gives `inf/inf = NaN`, `NaN` comparisons are `False`, and a crossing detector
  scanning for "first True" therefore *skips* the saturated region and reports
  a wrong depth with no exception anywhere.

### Deliberately not promoted

Everything family-shaped: trap 9 (`diagonal_relative_error` across
architectures), the `h=0`-to-N=44 range, the `lam_star` calibration, `U_FLOOR =
1e-13`, the marked-bit convention flip. These are `families/` material and the
sweep already tags most of them as such. The one I hesitated over is
`U_FLOOR` — it is a *measured* floor for a shared technique — but the number is
architecture-dependent and §4 already says to measure floors rather than
compute them, so a shared doc quoting one family's number would be the exact
mistake `rem:crossover` warns about.

## 2026-08-29 — T10, the scheme for the other notions

The draft's §"other notions" was a schematic table plus four paragraphs, which
is a coverage map, not theory. What turned it into theory was writing down the
one expansion the whole section is read off, which I had been using implicitly
since T9 without stating.

### The lemma, and the two things it proved that I did not expect

`lem:revexp`: under A6, `K^T(b,a)/pi(a) - 1 = sum_{i>=1} lam_i^T u_i(a)u_i(b)`
with `u_i` orthonormal in L^2(pi). Two lines from the spectral theorem.

**(1) The amplitude of #1 and #3 is literally `u_1(b)^2`.** Comparing with
eq. (1), `c_i(b) = u_i(b)^2`. So the family-specific object DEV needs is not an
abstract projection-norm ratio — it is one pointwise value of the dominant
eigenvector, squared. That makes my T9 pointwise lemma apply *directly* rather
than by analogy, and it upgrades what I had written as a warning about one
sector's additive amplitude into a statement about the project's main notion:
the amplitude's relative accuracy is `2 eta / sqrt(sigma(b))` with
`sigma(b) = c_1(b) pi(b)`, and the extremal label is in the tail of pi by
construction. I had this the weak way round in T9 and the lemma fixed it.

**(2) The diagonal collapse and the sign rule are the same fact.** On the
diagonal the coefficients are `u_i(b)^2`, squares. Off it they are products
`u_i(a)u_i(b)`, signed. And Cauchy-Schwarz with weights `lam_i^T >= 0` gives
`|off-diagonal| <= sqrt(D(a)D(b)) <= max D` — i.e. **the collapse is a two-line
consequence of A1''**, and the only step that can fail is the non-negativity of
the weights.

That explains an observation `convergence_reductions.tex` records without a
mechanism: on the witness ensemble the collapse holds *exactly* at the depths
where A1'' holds. Recorded carefully, because it would be easy to overstate:

- It is **not** the licensing argument in the reductions doc, which uses
  A1'' plus the parity split and does **not** assume A6. Mine assumes A6. So
  it is a *different sufficient condition*, not a proof of theirs.
- It assumes the reference row is the reversible kernel's stationary measure.
  True same-sign; **false for the mixed sector's absorbing all-ones row**,
  whose Haar reference is delta_b. That row contributes |1-1| = 0 to the pair
  max and must not be fed to the expansion. This is the same wrong-Haar-
  reference class that has now bitten three times, so I said so explicitly.

Corrected my own T9 table on the strength of it: I had `#4 | of form (1)? |
yes under A1''`. Wrong — #4 is of form (1) exactly where the collapse is
licensed, and a signed sum where it is not, which is the mixed sector, which is
the case #4 exists for. Fixed.

The useful consequence for #4 is a redirection: the question worth asking about
a new family is not "is there a dominant-pair theorem" (nobody has one, for any
family) but "does A1'' hold in the mixed sector", which is already in the
shared assumption audit.

### The l1 error term — I had understated what is available

In T9 I wrote that DEV's direction is "uncontrolled" for #5-#8. That is true of
the *sign* and false of the *magnitude*. TVD is 1/2-Lipschitz in L^1(pi), so

    |eps_a - eps_a_hat| <= C lam_1^T (1 - g_out(r))^T

with C the l1 mass of the discarded modes: **the absolute error is governed by
the same outer gap as the quadratic case.** What differs is the relative error,
`(C/A)(1-g_out)^T`, where A is the amplitude *after* whatever cancellation
occurs among the retained modes and C is a sum of absolute values that knows
nothing about it. **The cancellation enters the relative error as a division,
not as a subtraction.**

Three payoffs, and the third is the one I would keep if I could keep only one:

1. At the right rank there is nothing wrong with the additive notions — C/A is
   an ordinary constant. The additive scheme is not intrinsically worse.
2. At the wrong rank it fails *differently*: a factor C/A rather than a factor
   1+R_r, and it can exceed the truth, so `prop:signrule`'s free check is gone.
3. **C/A is computable alongside the estimate** — same sum, absolute values,
   no positive part. A route reporting C/A has reported its own conditioning.
   That replaces the check that #5-#8 cannot have.

Also derived on the way: the rank-r additive amplitude is
`2 lam_1^T max_b ||(sum_{i<=r} u_i(b) u_i)^+||_{L1(pi)}` — which is
`eq:projform`, i.e. the projector-norm object I proposed in T9 as an escape
from the cancellation. **It arrives here from the notion rather than from the
pathology**, which is a much better reason to believe it is the right object.

### One thing I demoted

The draft's per-notion table gave `e^D - 1` and `erf(...)` as "the readout".
They are not the scheme's readout — they are **closures**, a third
approximation replacing the exact functionals by smooth functions of one scalar
statistic on the strength of a concentration argument, family-side, carrying
their own error (a fitted constant of about 20 for one family). The scheme's
readouts are exact: eq. (1) for the relative notions, the l1 functional for the
additive ones. Written as `rem:closures`. Worth doing because "the readout is
erf" invites treating the closure's error as part of an already-bounded scheme,
which `rem:totalerr_hyp` explicitly says it is not.

### Added because the standing rule demanded it

A per-notion assumption table for the *approximation*, distinct from the
reductions doc's table for the *reduction*. Two rows say "none shared" — DL,
and the cluster rank — and those two rows are this document's entire
shared/family boundary. Said explicitly: a shared implementation that silently
defaults either is not making a simplifying assumption, it is making an
unrecorded family claim.

A6's row is worth noting: without reversibility eq. (1) survives (via the
vectorized operator's projectors, under A1'') but `c_i = u_i^2` does not, so
the amplitude stops being readable off an eigenvector. Since A6 fails for
brickwork at even depth, that is a live distinction and not a formality.

### Not done, and why

I did not write the #4 pair-max scheme, because there isn't one — no family has
a dominant-pair theorem and I did not find an argument for one. Left in Open,
with the redirection to A1'' as the tractable substitute question.

## 2026-08-29 — Adam's C2/C3/C4 audit: worked

Read `families/perfect_matching/auditor_suggestions.md` in full. Twelve
findings; nine are against `theory/` and therefore mine. **All nine accepted**,
two of them with the fix sharpened rather than taken as offered. Three of the
twelve (F3 shared code, and the code halves of F10) are not mine.

Verified independently before accepting, rather than deferring:

- **F4** — derived `pi_min = 2((q-1)/2q)^n/(1+q^-n)` from
  `pi(a) ∝ s^|a|` normalised on a parity block, algebraically, and it
  reproduces his four measured values exactly. His finding is right and the old
  entry was `pi_min/pi_max`. Cost low by `(4/3)^{n/2}`; conclusion unaffected,
  which is why it survived. Also propagated to `convergence_notions.tex` §3.4,
  which carried the same wrong expression.
- **F9** — recomputed the exhaustion column under the corrected exponent. The
  mixed `q=3` entry comes out **36**, which is the number already printed, so
  the table stands. Said so, because "the table is unchanged" is worth more
  than leaving a reader to wonder.

### F2 — his finding is right, and the Manager's summary of it is not

The Manager relayed it as "the guard you wrote for trap 12 doesn't guard what
it says it guards". **That is not what F2 says and it is not true.** The trap-12
guard is the mass-coordinates statement plus `sum_C P[C] = 1`, and Adam
*confirms* it fires (0.768 vs 1.000, immediately, every depth). What is wrong is
a *different* sentence, in §2.8, that additionally advertised the chi-squared
assertion as catching multiplicities and a wrong reference. That over-claim is
mine and is now struck. Worth separating: had I accepted the summary as given I
would have gone looking for a defect in a guard that works.

His directional argument checks out and I verified it independently: dropping
`m(C) >= 1` replaces `|P[C]-Pi[C]|` by `|P[C]-Pi[C]|/m(C)`, so the route
**always under-reports**, and an under-report satisfies an upper bound
trivially. Not "usually misses" — *cannot* catch, by the sign.

The generalisation is what I actually put in the document, as `rem:onesided`:
**a one-sided assertion catches only errors that push the bounded quantity
through the inequality.** An error that deflates the left side, or that
transforms both sides consistently, is invisible by construction. So before
listing what an assertion catches, ask of each failure mode which way it moves
the two sides. That rule would have stopped me writing the original sentence,
and it generalises past this lemma, which the individual finding does not.

### F1/F8 — the two that are really one, and the sharpest thing in the audit

"Reversible with respect to its stationary measure" does not denote a measure:
two ergodic classes means a two-parameter family of reversing measures, and
**the chi-squared identity and the bound hold for all of them**. He verified it
with the sector trace measure — identity to 1e-15, bound passes, `eps_a` pinned
flat at 1.0625/1.9922 at every depth.

**A hypothesis satisfied by a family of objects cannot tell you which member you
used.** That is the general form of the wrong-Haar-reference class, now on its
fourth sighting, and it is a better statement of it than the three previous
instances produced between them. In the doc as `rem:whichpi`.

F8 is the structural fix: added **A7** (ergodic-class decomposition,
`rank K_Haar = 2`) to §3 with a one-line check, and cited it in `lem:chi2` (d),
`eq:gaptotvd` (d) and `#3` (d). Under our own standing rule those three were
unfinished — "the parity split" was named in `#3`'s prose and absent from its
label list, which is exactly the failure mode the rule exists to prevent, so it
is worth noting the rule caught it only when someone went looking.

Marked the A7 column as **the weakest column in the coverage table** — every
entry is an `n <= 5` measurement, `graphs/star` and `graphs/path` were not
tested at all and inherit the row on reasoning, not evidence.

**Transferred to my own new work, unprompted.** `approximations.tex`'s
`lem:revexp` had the identical defect, and worse, since I derived
`c_i = u_i(b)^2` from it. Restated on an ergodic class with `pi_b` the Haar row,
plus `rem:classhyp` recording the second half: on the full sector kernel
`lambda_0 = 1` has multiplicity 2, so subtracting the `i=0` term does not remove
the whole unit eigenspace. Also flagged there that this doubled unit eigenvalue
must **not** be conflated with §"cluster"'s near-degenerate sub-unit pair — one
is exact and removed by conditioning on a class, the other closes like `q^-n`
and is removed by a cluster projector. Both are "two eigenvalues that should be
one", which is why they need separating out loud.

### F6 — accepted, and turned into a mechanism

He is right that `sqrt(pi/2)` is not reproduced. Strictly his n=4,5 data do not
*contradict* my claim, which was conditional on the Gaussian regime and n=4 is
not many sites — but the structural point is right and better than the
conditional claim, so I replaced rather than defended.

Derived the general form: with `u_T = R_b/pi_b - 1`, `2TVD = ||u_T||_{L1(pi)}`
and `chi^2 = ||u_T||^2_{L2(pi)}`, so

    bound/truth = ||u_T||_2 / ||u_T||_1  ->  ||u_1||_2 / ||u_1||_1

as T grows, since `u_T -> gamma_1 lam_1^T u_1` and the ratio is scale-free.
**The asymptotic overshoot is a property of the dominant eigenfunction alone.**

Three things fall out that the measurement alone does not give:

1. It **predicts the plateau** he measured — the ratio must be flat in T. It is
   (T = 6..20, 6..40, 10..60 across his rows). A confirmed prediction, not a fit.
2. Same-sign 1.0195 -> 1.0060 means `|u_1|` is becoming near-constant, i.e.
   approaching Cauchy-Schwarz *saturation* — **better** than Gaussian, not a
   degradation. Reading it as "the constant is wrong" gets the sign of the
   finding backwards.
3. It explains why my toy chain gave 1.24-1.29: a product of n two-state chains
   has `u_1` a sum of independent per-site terms, so it is Gaussian by
   construction. **The check verified its own hypothesis** and was structurally
   unable to sample any other regime. Recorded in those words.

Kept his caveat prominently: the mixed trend is two points, n=4 and n=5, and
must not be extrapolated. But the mixed sector is where the strong notions live,
so a possibly-growing loss matters there.

### F7 — accepted, fix sharpened

His fix ("identically distributed — implied by A2; independence alone does
not") is right about the bug and still slightly loose. Identical *marginals*
alone do not give A1 either: a dependent layer sequence with equal one-layer
laws need not be reversible in distribution. The condition that is exactly right
is the one my own `lem:palindrome`(3) already proves — **the layer sequence is a
palindrome in distribution** — so I named that in both places instead of either
half of A2, and listed the two failures separately (brickwork = independent,
different marginals; dependent layers = identical marginals, no independence).

### F11 — accepted; it widens the lemma rather than restricting it

He is right that `lem:palindrome`(3) argues about the unitary word while the
hypothesis is stated on moment operators, and that two ensembles can share a
moment operator. Split the hypothesis into (P_Lambda) at the second-moment level
and (P_L) at the ensemble level; (1) and (2) need only the former, (3) needs the
latter. Nothing in our taxonomy changes — Haar layers make them coincide — but
(1) and (2) becoming usable from a moment operator alone is exactly how an
exchangeable family arrives at the shared seam, so the split makes the lemma
**more** applicable, not less. Said so, because a hypothesis being weakened
reads as a retraction otherwise.

### F12 — the most useful of the small ones

The unlicensed collapse is numerically **exact** at n=4, every depth, both
boundary conditions, both sectors. That is evidence *for* the doc's position
(unlicensed, not false) that reads as evidence against it unless written down
next to the restriction. Added his table verbatim with "which does not license
it".

His second half is better than his first: the pair max is attained by a **tie**
between diagonal and off-diagonal pairs (open brickwork depth 2 at
`(0101,1111)`; PM n=4 T=4 at `(1001,0110)`), not by the diagonal dominating.
Same shape as the `h <-> N-h` tie already recorded under A1'. So a tie count is
required alongside any diagonal-collapse argmax, for the same reason the lumped
route needs one.

### Not mine, flagged to the Manager

F3 (`apply_row_transfer` implements `edge_averaged` and a PM caller silently
gets a different decay rate) is shared code. It is the single most dangerous
item in the audit — the wrong kernel is row-stochastic, non-negative, and
converges to the same Haar rows, so every oracle in `kernels.py` passes.

### Two gaps in what can be tested, recorded so nobody reads them as clearance

- The **non-PCG witness ensemble** is not in this repo. Three live claims rest
  on it, including the one that A1'' is sufficient-but-not-necessary for the
  same-sign collapse, which I rely on in `#3`. Anna is porting it.
- The **N~200 gauge crossover** is unverified here; the shell chain does not
  exist yet. `rem:crossover` already says "measure it, do not compute it", which
  is the right posture, but it is now also literally unverified by us.

## 2026-08-29 — T14 / T13 / findings 11 and 13, resumed after an API error

### What was already done, checked before restarting anything

The previous run died mid-task but its work was swept into commit `10e779b`.
Verified against the files rather than against the README, which is how I found
the one thing the README claimed and the file did not have. State on arrival:

- **T14 — done** in `convergence_reductions.tex`: `lem:period` (palindromic
  depths from the layer word's period), the parity table with both
  instantiations, `prop:iidparity`, `prop:haarlayerpsd`, `prop:a1ppkernel`
  (A1$''\Rightarrow$A6), the "what depth counts" paragraph, and the rewritten
  §3 A1$''$ entry. Re-read all of it; the derivations check out and the parity
  is derived rather than tabulated, which was the ask.
- **T13 — done** in `convergence_notions.tex` §1, and the sweep was real: every
  `lambda_2` remaining in `theory/*.tex` means the *third* eigenvalue, which is
  correct under the settled convention.
- **Finding 13 — done**, §2.4(e), including the part the finding did not ask
  for: what actually binds at `n≈12` (time under the 120 s cap, one factor of
  `2^n` over the single-label route), so the corrected entry replaces the wrong
  cause rather than deleting it.
- **Finding 11 — the README said done; it was not.** `approximations.tex` had
  not been touched since `f44a737`. It in fact had `prop:l1computable`, so the
  work existed — and it is wrong. Below.

### The one real finding: `prop:l1computable` was not an upper bound

As written it was
`E_r² = χ²_b(T) − λ_1^{2T}‖P_r e_b‖²`, i.e. the retained modes subtracted **at
the cluster's single rate**. For `i ≤ r`, `μ_i ≤ μ_1`, so that term
*overstates* the retained energy and the difference *understates* the discarded
energy. **The inequality points the wrong way**, and the radicand can go
negative — surfacing as a `NaN`, not as a warning. It also silently dropped the
second error source entirely: the retained modes do not actually share the rate
`λ_1`, and the mismatch `Σ_{i≤r}(λ_i^T − λ_1^T)u_i(b)u_i` is part of the
residual being bounded.

Measured on random reversible chains with prescribed spectra (scratchpad,
`m ≤ 12`, numpy, ~1 s):

| case | r | T | true `‖·‖_1` | old `E_r` |
|---|---|---|---|---|
| generic spectrum | 2 | 5 | 2.33e-4 | 1.85e-4 |
| generic spectrum | 2 | 8 | 1.35e-6 | `NaN` |
| retained pair `+0.500 / −0.4999` | 2 | 3 | **5.4e-1** | **6.3e-3** |

The third row is the one that matters: an understatement by two orders of
magnitude, in exactly the near-degenerate-pair configuration the section exists
for.

**Why it survived being written down, which is the part worth keeping.** At
`r = 1` the two forms are *identical* (`μ_r = μ_1`, `s_r = 0`), and `r = 1` is
the only rank this project has licensed. The formula was checked where it is
right, and it is wrong precisely in the case it was introduced to handle. That
is the house failure shape (right conclusion, wrong derivation) arriving in my
own predecessor's work, so it is worth being explicit that reading it as
"already done" and moving on was the available mistake.

**Replacement**, verified on four spectrum families (tight cluster of 3,
sign-straddling pair, generic, exact 3-fold degeneracy), every `b`, `r ≤ 5`,
`T ≤ 16`:

    E_r(T,b) = sqrt( χ²_b(T) − μ_r^{2T} N_r(b)² ) + s_r(T) N_r(b)
    N_r(b) = ‖P_r e_b‖_{L²(π)},   s_r(T) = max_{i≤r} |λ_1^T − λ_i^T|

`true/E_r` lands between 0.90 and 0.95 at the tight ranks, and the radicand is
provably non-negative, so the `NaN` failure mode is gone as well.

Three things I had to establish to keep it inside the playbook's conditioning
rules, since a bound nobody may compute is what finding 11 was about:

1. `N_r(b)² = (Π_r)_{bb}/π(b)` — **one diagonal entry of the retained
   projector**, not the eigenvectors. So "compute the projector, never two
   amplitudes and a difference" is satisfied literally.
2. `s_r(T)` needs the retained **eigenvalues** individually. That is legal where
   using the retained eigenvectors individually is not: eigenvalues of a
   symmetric matrix are perfectly conditioned by Weyl whatever the gaps, while
   the eigenvectors inside a cluster are not conditioned at all. This is the one
   piece of within-cluster information that survives being clustered, and I had
   not seen it stated anywhere in our documents.
3. The floor. The existing bullet said "below `~eps_mach·χ²` the subtraction
   reports roundoff". The floor is on `E_r²`, so **the floor on `E_r` is its
   square root** — `sqrt(eps_mach)·sqrt(χ²) ≈ 1.5e-8 ‖u_T‖_2`, a
   half-precision floor. The exact-3-fold-degeneracy run is what exposed this:
   there the *reference* computation (`matrix_power` at `T=9`) was the noisy
   one at `1.2e-9` while `E_r` correctly reported `1.6e-16`.

Two structural readings I kept in the document because they are worth more than
the formula:

- The two summands **are** `sec:twogaps`'s two gaps, arriving as two terms of
  one bound. Term (b) decays like `μ_{r+1}^T`; term (a) *grows* like
  `T·g_in·μ_1^T` before saturating. So `E_r` need not decrease when `r`
  increases — a wider cluster buys outer decay and pays inner spread. Observed
  in the runs (tight cluster of 3: `E_1 < E_3` while the true residual runs the
  other way).
- **If the retained set straddles zero** — a `±` pair, which a modulus-ordered
  cut produces without complaint — then `s_r(T) ≈ 2μ_1^T` at odd `T` and the
  bound is as large as the estimate. That is not pessimism; the single-rate
  treatment is *false* there, because the two modes alternate between adding and
  cancelling with parity. Added "check the signs of the retained eigenvalues
  before treating a modulus cluster as one rate". PM's mixed pair is same-sign,
  so this has not bitten, and that is luck rather than design.

### The `0.20`–`0.24` window: a second right-number-wrong-object

Chased because the Implementer reported reproducing it independently at
`n = 4,6,8`, and the number is quoted in three places.

Provenance: upstream `theory/claude/eigenstructure_notes_2026-08-29.md` §6,
"the top mode is isolated (gap 0.20–0.24)", for the **same-sign** sector; and
the mixed sector's pair-to-rest gap, `0.13/0.17/0.20/0.22/0.23` at
`n = 16..64`. Those are the same number for PM because the mixed block's
spectrum is the union of the two same-sign parity blocks' — so both are
**`n = 32`–`64` figures**.

What was measured here: same-sign `λ_1 − λ_2 = 0.320, 0.384, 0.339` at
`n = 4,6,8` — outside the window and not settling — while `λ_2` *alone* is
`0.227, 0.200, 0.234`, which is inside it. **The window was matched by the
wrong object**: a gap and an eigenvalue, coinciding because `λ_1 ≈ 2λ_2` at
these sizes, which stops being true as `λ_1` falls to its asymptote.

The `r = 1` licence is unaffected and I said so — it rests on `g_out(1) ≈ 0.6`
flat and on `ρ(T)` constant to seven digits from `T = 14`, both dimensionless,
both self-contained. The inherited number adds nothing to it and should not be
cited as corroboration.

Also corrected on the way: `approximations.tex` said the mixed pair-to-rest gap
"does not move with `n`" while the table four pages later shows it moving
`0.13 → 0.23`, a 77% rise. The content is that it does not *close*. `PATTERN.md`
reproduces the stronger phrasing faithfully.

### Absorbed from the Implementer

- **Non-monotone `λ_1`** (`0.5467, 0.5840, 0.5736, 0.5492`, still moving at
  `n = 10`, against `λ_* ≈ 0.400`): written into `rem:gapwindow` as a standing
  qualification — no large-`n` statement in `approximations.tex` is visible at
  `n ≤ 10` for PM, and a depth-to-reach slope taken there is pre-asymptotic.
- **Exact degeneracy in the odd parity block** (`λ_1 = λ_2 = λ_3`, `n = 4,6`):
  `rem:exactdegen`, placed next to `rem:notdegenerate` because the two are
  opposite objects and the document previously only had the word "degenerate"
  as something to argue *against*. Exact degeneracy is the **easy** case for
  truncation (`s_r = 0`, single rate exact) and the **impossible** case for
  eigenvector reading (undefined in exact arithmetic, so precision does not
  help), and it forces `r ≥ m`, making `r = 1` vacuous rather than merely
  loose. The measurement stays in the family's notes; only the trichotomy is
  shared.

### T13, second pass

The sweep is real inside `theory/` and PM. Two places are not swept and are not
mine to edit, recorded in the `%%` comment in `convergence_notions.tex` §1:

- **`PATTERN.md` carries both conventions at once** — §A "lambda_2(K) — the
  largest non-unit eigenvalue" (textbook) and G3 "`g_out(1) = 1 -
  lambda_2/lambda_1`" (ours). The two readings of G3 both produce a plausible
  `O(1)` number and neither errors: at PM same-sign `n = 4` they give `0.585`
  (intended) and `0.453` (textbook reading). This is T13's exact failure shape,
  inside the document that is most likely to be followed literally.
- `shared/notions.py`'s `subdominant_modulus` docstring says "lambda_2 within
  the class". The function *name* is convention-free and right; only the prose
  is on the other convention.

### Not done

- The §3 A1$''$ inherited table still prints the brickwork row's
  `(L_O L_E)^{2k+1}` display, with the letter-drop correction stated beneath it
  rather than in the cell. Left as is: the cell is a faithful quotation of the
  source and the correction is adjacent. Flagged in case anyone prefers the
  cell corrected and the quotation demoted to a footnote.
- Nothing has been done about `#4`'s pair-max scheme (still open from T10) and
  nothing here changes that.

## 2026-08-29 — T15: three filed corrections + the Manager's two items

Everything below was re-measured on `/opt/miniconda3/envs/rqc-t2/bin/python`
(3.14.7, numpy 2.5.2, sympy) with **embeddings written from scratch** rather
than through `shared/`, so the checks are independent of the code under audit.
Scratch scripts under the session scratchpad; none is production.

### Item 1 — the relative-error readout. Verdict: `theory/` was already right.

I went looking for the `eps_r ~ D = A lam^{2t}` claim in all four documents and
**it is not in any of them**. The l1-vs-l2 correction (log item 6, earlier
today) already replaced it with the two-argument form. The wrong text lives in
`PATTERN.md` §0.7 only — and §0.7 is contradicted by `PATTERN.md`'s own Phase 1,
which carries the corrected form *and says* "use that form, not the relative
one, in §0.7's 30-second slope self-check". So §0.7 is a stale block, not a
disagreement.

**Origin.** Upstream is self-consistent: `strong_designs_code/asymptotics.py`
uses `D(T) = A lam^{2T}` only ever inside the additive `erf`, i.e. its `D` is
our `D(2T)`; and `pcg_formula.depth_exp` gives the relative law explicitly as
`log1p(eps_r) = gamma(q) N lam^T` — a *single* power with amplitude linear in
`N`. The error was made in an upstream **one-line summary** that put `e^D - 1`
next to `erf(sqrt(D/2)/2)` "with the same D"; the one-liner is what got
imported into `convergence_notions.tex` §3.4, was corrected there, and had
already been copied to `PATTERN.md` §0.7 before the correction.

**What I could add rather than fix: the reconciliation, which is a real check.**
The Implementer's `eps_r = c(n) sqrt(D)` and the doc's `eps_r ~ A lam^T` are the
same statement with `c = sqrt(A)`, because his `D` is our `D(2T)`. Then
`A = gamma(2) n` predicts, with **no fitting**:

- `c(64) = 11.76` vs measured `11.54`; `c(200) = 20.78` vs `20.60` (1.9%, 0.9%,
  improving with `n`);
- `eps_r/Err = sqrt(2 pi A)` = `28.92`, `51.64` vs separately measured `29.46`,
  `52.05` (1.8%, 0.8%, same direction);
- `dT/dln n` = `1.0915` relative, `0.5457` additive — the family's two quoted
  numbers, and their ratio of exactly 2 is `cor:sloperatio`, which holds for
  *any* `A(n)`.

Three independent measurements, two of them nobody had connected. That is a
much better reason to believe `eq:readouts` than "we corrected it once".

Wrote the corrected self-check into `numerics.tex` §3 (three tests, none of
which is "compare a slope to a predicted constant") and `cor:sloperatio` into
`convergence_notions.tex` §3.4. Flagged, but did not fix, `PATTERN.md` §0.7.

### Item 2 — §2.2. The retraction, and the thing I nearly got wrong about it.

Verified `(m (x) m) K_same = K_mixed (m (x) m)` symbolically (exact zero, all
`q`) and then, independently, the *lift*: my own dense embedding, all edges,
`n = 3,4,5`, `q = 2,3,5`; full PM layer `n = 4,6`, `q = 2,3` at `<= 1e-15`
relative; unit-modulus multiplicity `2` in both sectors everywhere.

**The near-miss.** My first instinct was to write "the two sectors are the
same". They are not — a similarity is not an isometry. Everything spectral
transfers and nothing metric does, and `convergence_notions.tex` §3.2 already
contains a *proof* that the metric statement is false across sectors (the
partial transpose is not positive). So the retraction had to be paired with a
sentence saying where the theorem stops, or it would have licensed exactly the
cross-sector ordering that §3.2 refutes. Added there.

**And a new consequence I did not expect.** Same-sign is parity block-diagonal
and is similar to mixed, so
`spec(mixed) = spec(same,even) U spec(same,odd)`, exactly, every family
(`prop:mixedparity`). That converts the path Implementer's "mixed subdominant is
exactly two-fold" from an observation into a corollary, and predicts more than
he measured: the path's parity blocks are isospectral as **full multisets**
(`<= 6e-15`, `n = 4..8`, `q = 2,3`, two layer rules), so his *entire* mixed
spectrum is two-fold.

**A relayed number that is wrong, and worth catching before it propagates.**
"PM's parity blocks differ by `O(q^-n)`" — they differ by `0.213 / 0.256 /
0.156` at `n = 4,6,8`, `q = 2`. `O(1)` and not shrinking; tops `0.5467` against
`0.3333`. So PM's near-degenerate pair (T9a) is **not** a parity-block
splitting. Also tested whether isospectrality follows connectivity: it holds for
path and for a single fixed matching, and fails for cycle, star, complete
(i.i.d. rule) and the uniform PM mixture. **No mechanism.** Recorded as open
rather than attributed, because an attribution would be inherited by
`graphs/cycle`, where the measurement already says no.

### Item 3 — `rem:exactdegen`. Confirmed F28, with one number different.

Re-measured: odd-block top multiplicity `3 / 6 / 1` at `n = 4,6,8`. F28 says the
`n=8` second level `0.31687915` is six-fold; I get **seven**, stable at
tolerances `1e-12 .. 1e-6`. Reported.

Two things worth more than the correction:

- The multiplicities are **`q`-independent** (`q = 2,3,5` give `3,6,{1,7}`), so
  they are structural.
- They are **exchangeability degeneracies**. Replacing the uniform matching
  distribution by a generic one — breaking `S_n`, changing nothing else —
  splits the `n=6` six-fold top into six simple eigenvalues. So exact degeneracy
  is what a large symmetry group buys, it is not generic, and **a
  non-exchangeable family reverts to the *cluster* case, which is the harder
  arm.** That is the sentence that matters for `graphs/path`, and it is the
  reason this belongs in `theory/` and not in PM's folder.

Left open honestly: `6` is not an `S_6` irrep dimension (`1,5,9,10,16`), so the
`n=6` top is a merger of at least two isotypic levels that persists across `q`
and that I cannot explain. Said so in the remark rather than rounding it to
"by a symmetry".

### Item 4 — the lumpability condition. The Implementer's claim is *not* general.

He proposes: lumpability is not sufficient for a relative-error readout, it also
needs `pi` constant on classes. **Directionally right, and not the condition.**
Counterexample, built and checked: `pi = (0.2,0.3,0.5)`, classes `{0},{1,2}`,
a reversible strongly-lumpable 3x3 kernel with `pi` *not* constant on `{1,2}` —
the lumped route reproduces `eps_r` **and** `TVD` exactly at every depth.

The sharp condition is that the **density** `h = R/pi` be class-constant.
Two different mechanisms deliver it: symmetry (`Stab_G(b)`-orbits — PM's case,
where `pi`-constancy is a *consequence*, which is why PM cannot tell the two
apart), or lumpability + **reversibility** (A6 makes one lumpability check serve
the forward and adjoint directions; without it the *time-reversed* kernel must
be checked separately). Wrote as `lem:lumpreadout` with both bounds
unconditional and one-sided.

Two things I learned building the counterexamples:

- The deficit is **always downward**, both readouts, by convexity. Which lines
  up with the multiplicity-dropping result already in the doc: *every* lumping
  defect this project has met under-reports, which is exactly why the `chi^2`
  bridge (an upper bound) catches none of them.
- The failure is a **wrong rate, not a wrong constant**. The lumped spectrum is
  a sub-multiset of the full one, so a lumping that discards the dominant mode
  deletes the decay rate. My first example reports `eps_r = 0` and `TVD = 0` at
  every depth against a true `0.875 -> 1.4e-3`. I had expected an amplitude
  error and went looking for one; it is worse than that.

### The Manager's item 1 — indexing vs multiplicity. The user is half right, and
it is the important half.

The `0.5854`/`0.4533` symptom is **purely a start-index clash** — both
conventions list repeats separately, and no multiplicity enters that pair of
numbers. So the hypothesis does not explain the symptom that prompted the sweep.

But it does explain the defect that produced a *wrong theorem*: our display
opens `1 = lambda_0 > lambda_1` with a **strict** inequality, and that
strictness is a hypothesis (unit eigenvalue simple), not notation. It is false
on every unrestricted sector kernel here — multiplicity 2 in both — and is
discharged only by A7. Three live errors are multiplicity claims wearing index
clothing: the retracted gap claim, the rank rule, and the strictness itself.

So: two defects travelling as one, and the actionable half is that **an index is
not a place to put a multiplicity**. Written into §1 with the recommendation to
report `(value, multiplicity)` pairs, which is also `ORDERING.md` E4's third
field.

I did **not** touch the Manager's banner in
`families/perfect_matching/working_notes.md` (not mine to edit) — but on the
reading above it is *correct as written*: `0.5854` is right, `0.4533` is the
textbook misreading, and no multiplicity is involved. It should gain a second
sentence saying that, so the next reader does not re-open it.

### Not done

- `PATTERN.md` §0.7, `ORDERING.md` E4, `shared/notions.py` docstrings — all
  outside my write scope; reported.
- No mechanism for parity-block isospectrality; no explanation of the `n=6`
  six-fold. Both left as stated open questions, not smoothed over.
- Nobody has read the relative and additive depth-slopes over a **common**
  window of `n`, so `cor:sloperatio`'s factor-2 test has never actually been
  run. That is the cheapest outstanding check in this area.

---

## 2026-08-29 — PARKED: the path free-fermion structure, proved rather than measured

**Status: parked by the Manager mid-derivation (user defers all non-PCG work).**
Nothing below went into `theory/` or `families/`. It is recorded here so it is
recoverable. Everything marked *[proved]* is pen-and-paper and was then
re-checked numerically by me, from an independently written kernel (scratchpad
`ff_check.py`, ~2 s, `n=4,6,8`, `q=2,3`).

### The setting, fixed precisely, because two conventions collide here

The rule in `families/graphs/path/theory.tex` §2.3 is for `K` acting on
**functions** (`(Kf)(b) = sum_a K[b,a] f(a)`), i.e. the column-carrying
convention of `shared.kernels.edge_transfer`, not the row-stochastic one. I
re-derived it from `edge_kernel(q,'same')` to be sure: with `p - r = 2c` and
`c = q/(q^2+1)`, one edge sends `chi_{1} -> c(chi_emptyset + chi_{12})`. Matches.
Anyone re-deriving in the row convention gets the transpose and will find the
triangularity pointing the other way.

Write `A ⊆ [n]` for the character index, `w(A)` for the number of internal edges
where the bit string changes. Layer `K = (1/(n-1)) sum_e M_e`.

### 1. Prop:ff is provable in four lines. *[proved + verified]*

Two facts about one edge `e`, both immediate from the character rule:

- if there is **no** wall at `e`, `M_e` is the identity on `chi_A`;
- if there **is** one, `M_e chi_A = c(chi_{A'} + chi_{A''})` with **no diagonal
  term**, where `A'`/`A''` are the wall hopped left / hopped right (a hop onto
  an occupied edge annihilates both walls; a hop off an end deletes one).

Hence (i) `w` is non-increasing, so the character matrix is block **triangular**
in `w` — measured `<= 7.9e-16` in the forbidden corner, `n=4..8` — and the
spectrum is the union of the diagonal blocks'; and (ii) the diagonal `w=m` block
is exactly
```
    (1/(n-1)) [ (n-1-m) I  +  c T_m ],
```
`T_m` = hard-core nearest-neighbour hopping of `m` particles on an **open** chain
of `n-1` edge-sites. The diagonal constant `n-1-m` is the count of wall-free
edges and is the same for **every** configuration with `m` walls, which is the
step that makes this work; if it depended on the configuration there would be an
interaction term and no free-fermion answer.

1D nearest-neighbour hard-core hopping is free fermions with no sign subtlety
(the Jordan-Wigner string between adjacent sites is empty), so `T_m` has
eigenvalues `sum_{k in S} 2cos(k pi/n)`, `|S| = m`, from the open-chain
adjacency on `n-1` sites. Substituting,
```
    eigenvalue = 1 - sum_{k in S} (1 - 2c cos(k pi/n))/(n-1) = 1 - sum_{k in S} e_k .
```
Verified: every `w`-diagonal block's spectrum equals the predicted `|S|=m`
subset-sum multiset to `<= 4.8e-15`, `n=4,6,8`, `q=2,3`.

**So `prop:ff` can be retagged [D] from [V].** It is *not* an empirical match; it
is a theorem about hard-core hopping, and the Implementer's 2.9e-14 whole-multiset
agreement is a confirmation of arithmetic rather than the evidence for the claim.

**Where the hypothesis actually enters** — worth stating, because this is the
thing that decides transfer: the free-fermion answer needs (a) the graph to be a
**path of edges** so the hopping is 1D-nearest-neighbour, and (b) the diagonal
`n-1-m` to be configuration-independent, which needs **every edge to be in the
layer mixture with equal weight**. (b) is a property of the `edge_averaged` layer
rule, not of the graph. A non-uniform edge mixture breaks the free-fermion
structure while leaving the graph a path.

### 2. Parity-block isospectrality: mechanism found. *[proved + verified]*

This was an **open question in this log** ("no mechanism", T15 item 2). It is
closed for the path, and the mechanism says exactly why the cycle differs.

`A` and its complement `Ā` have the **same** walls, so the wall description is
2-to-1 and each `w=m` character block has dimension `2 binom(n-1,m)` — the
doubling is visible in the numerics. The involution `C: chi_A -> chi_Ā`
**commutes with `K` exactly** (measured `[C,K] = 0.00e+00`, not merely small:
the edge rule is complementation-covariant term by term). The two `C`-eigenblocks
are the family's "parity blocks", dimension `2^{n-1}` each. This also explains
`shared/kernels.py`'s note that same-sign rows `00` and `11` are identical: that
is `C` in the label basis.

Fix representatives by `A_1 = 0`. Then every move is representative-preserving
**except** a wall falling off the **left end**, which flips `A_1` and so carries
a factor `-1` in the `C`-odd block. Those are the only sign differences between
the two blocks — and they **lower** `w` by one, hence live strictly below the
diagonal of the triangular structure. **The diagonal blocks of the two parity
blocks are identical, so the blocks are isospectral.** Measured `<= 6.2e-15`.

### 3. Why the cycle fails, as a testable prediction rather than a story

*[conjecture, mechanism stated, not tested — do not use]* Same construction on a
cycle: `C` still commutes, representatives still need `A_1 = 0`, but on a ring
the sign-carrying moves are the **hops across site 1**, which are
wall-number-**preserving** and therefore sit *inside* the diagonal blocks. So the
two parity blocks become the **periodic** and **antiperiodic** free-fermion
problems — different bands, not the same one. That predicts, all at once:

- parity blocks **not** isospectral (measured: true, 2.0e-1 -> 2.2e-2);
- the path's subset-sum over `2cos(k pi/n)` **fails** (measured: true);
- but a *two-band* subset-sum should succeed: `theta_k = 2 pi k/n` for one block
  and `pi(2k+1)/n` for the other, restricted to even `|S|` (walls on a cycle come
  in pairs — the Implementer's own structural remark, which is the `(-1)^N`
  Jordan-Wigner twist in disguise);
- the gap being larger on the cycle, since the lowest excitation is two walls.

This is one line of numpy against spectra that already exist. **It is not tested
and must not be quoted.** If it holds, `graphs/cycle` also gets a closed-form
spectrum and the "loops destroy the free-fermion structure" line inherited from
upstream is wrong as stated — loops *twist* it.

### 4. The amplitude: what I got before the stop, and the one correction that matters

**Correction to `families/graphs/path/theory.tex` §5 item 1, and it is
load-bearing for the whole determinant plan.** The doc says "the eigenvectors
are Slater determinants over the one-wall modes". They are **not**. `K` is block
**triangular** in wall number, not block diagonal, so a Slater determinant is an
eigenvector of a *diagonal block* only. The true eigenvectors are Slater
determinants **dressed** by strictly-lower-wall-number corrections, obtained by
solving a triangular chain of Sylvester equations; the true *left* eigenvectors
carry the dressing in the opposite direction. Both are needed for an amplitude,
which is a left-times-right object. Taking the undressed determinant and calling
it the eigenvector is exactly the shape of error this project catalogues: right
leading term, wrong object, and the discrepancy shows up only in the amplitude,
which is the quantity being computed.

Two things this does not kill, and one it makes easier:

- The dressing is **finite and graded** — at most `n-1` descents — so an
  amplitude is a finite sum of divided differences of diagonal-block spectra.
  Polynomial-in-`n` many terms; whether each stays a determinant is the open part.
- **The dominant mode needs no determinant at all.** `lambda_1 = 1 - e_1` sits in
  the **one-wall** sector, so its right eigenvector is the single-particle mode
  `phi_1(p) = sqrt(2/n) sin(p pi/n)` dressed by one zero-wall (stationary)
  component. That amplitude is closed form, elementary, at any `n`. The reason
  this does not finish the job is `sec:cluster`: rank 1 is true and vacuous here,
  so it is the `|S| >= 2` modes — the determinants — that the deliverable needs.
- Determinants are **pointwise** objects, so if they land they clear
  `prop:l2blind`, which no `L^2` route can. That remains the reason the route is
  worth resuming.

**Honest verdict at the stop: not closed and not obstructed.** I found no
obstruction, and I did not find the formula. Anyone resuming should start from
the triangular dressing, not from the undressed determinants.


---

## 2026-08-29 — T16: the cross-document contradiction, two PCG items, one relay correction

All four items are arithmetic or textual on existing numbers. No new runs except
one 2 s free-fermion verification (previous entry) and one arithmetic script.

### 1. `approximations.tex` vs `prop:sectorsim`. Fixed, and the diagnosis is the part worth keeping.

The surviving text was the notion-\#2$'$ bullet: "Do not infer the strong gap
from the weak one... Compute both." Replaced by the positive statement,
`lambda_1(mixed) = max_parity lambda_1(same,parity)` exactly, cited to
`prop:sectorsim` **and** `prop:mixedparity` (the old bullet cited nothing), with
`prop:sectorsim`'s one real hypothesis spelled out inline (layers built from the
per-edge kernels with sector-independent mixing weights).

I added a guard the Manager did not ask for and that I think is the more likely
next error: **"the strong gap is free" must not widen into "the mixed sector need
never be computed."** The similarity is not an isometry; \#4 still needs the
mixed sector. \#2$'$ is the only strong notion this makes free. Without that
sentence the fix trades one over-generalisation for another.

**Why the citation rule missed it.** Two independent gaps, both fixable in the
rule rather than by vigilance:

1. **Forward-only.** Reductions name assumptions; assumptions name no
   dependants. Retractions travel backwards along links that did not exist.
   Fix: `rem:gapretraction` now carries a "where this propagated" list, and that
   is now the convention.
2. **Scope missed the shape.** The rule binds "every reduction in
   `convergence_reductions.tex` §2". The survivor was a *warning* in a *different
   file*. But "do not infer X from Y" is theorem-shaped — asserting no
   implication holds is strictly harder than asserting the implication — and it
   was sitting uncited in a bulleted warnings list, where uncited looks normal.
   Fix: the rule now covers **negative inference claims in any `theory/` file**.

Both written into `theory/README.md` as well, because the rule is stated there.

### 2. The `eps_r/TVD` check — the Manager is right, and my own numbers were the wrong ones.

`convergence_notions.tex` §3.4 had "predicted `sqrt(2 pi A)` = 28.92 and 51.64
vs measured 29.46 and 52.05 (1.8%, 0.8%, same direction, same improvement)".
**Those "predictions" were not predictions.** `28.92 = sqrt(2 pi) * 11.54` and
`51.64 = sqrt(2 pi) * 20.60` — built from the *measured* `c(n)`. So I had
labelled a consistency check between two measurements as a parameter-free test,
and it was the weaker of the two tests available. My own error, from the T15
entry; the Manager caught it via the formula compiler.

The parameter-free numbers, `A = gamma(2) n`, `gamma(2) = 2.15934`, nothing
fitted: `sqrt(2 pi A)` = **29.467** vs 29.46 (**-0.025%**) and **52.091** vs
52.05 (**-0.079%**). Three orders of magnitude better than I had recorded.

**Two things fell out that are worth more than the correction:**

- **The two routes disagree about `A` and cannot both be unbiased.** Solving
  each: ratio route gives `A = 138.13, 431.18` against `gamma n = 138.20,
  431.87`; the `c(n)` route gives `c^2 = 133.17, 424.36`. A **3.7% and 1.6%**
  shortfall in the same quantity. One-signed and shrinking in `n` — the
  signature of a finite-`n`/finite-depth correction in the fitted `c`, not an
  error in `gamma`. So **`c(n)` must not be quoted as confirming `gamma`**;
  it was, by me, in T15.
- **The ratio's own residual does not improve with `n`** (0.025% -> 0.079%),
  opposite to the `c(n)` route, and 0.079% is ~8x the precision `52.05` is
  quoted to, so it is not rounding. Excellent agreement, but its `n`-trend is
  *not* evidence of convergence and I said so in the doc rather than letting
  "improving with n" survive from the old text.

Also stated the *reason* the ratio is the better test, which is shared and not
PCG: `eps_r/Err = sqrt(2 pi A)` is **constant in depth**, so it isolates the
amplitude with the decay divided out, whereas a depth-to-reach compresses an
`x%` amplitude error to `ln(1+x)/ln(1/lam_*)` layers.

### 3. `kappa`'s missing uncertainty. Generalised into a lemma, and the headline turns out to be the defect.

The family docs already carry the honest note; the Manager wanted it in the
theory. What is shared is not the number but the impossibility, so I wrote
`lem:kappaeps` in `approximations.tex`:

> for a readout `F(A lam^{2T})` with `F` strictly monotone, replacing `A -> kappa A`
> shifts `T_eps` by `ln kappa / (2 ln(1/lam_*))` — **the same for every `eps`,
> whatever `F` is**, because `F` and `eps` enter only through `F^{-1}(eps)` and
> `kappa` only through `ln A`, additively separated. Hence if the residual spans
> `sigma` layers across an `eps` window, **no** `kappa` gets below `sigma/2`.

Then the arithmetic, which I had not expected to be this clean. PCG's residuals
at `n=8192` are `+1.225, +1.761, +2.104` layers. Span `0.879`; minimax floor
`+/-0.4395`; the unweighted-mean fit actually used leaves `+/-0.472`.
**The family's quoted "+/-0.5 layers over three decades of eps" is that spread,
essentially exactly.** So the headline accuracy figure is not an accuracy: it is
the model-class defect measured, and no refit can improve it. Improving it needs
an `eps`-dependent term — a correction to `F` or to the `D(2T)` form — not a
better constant. Recorded in `rem:kappaunc`.

I did **not** touch `families/perfect_matching/` (not mine); the family text is
already honest, it just did not know the floor was provable.

### 4. The `anticoncentration == relative_weak` relay error. The theory said it; it did not say it *sharply*.

Checked all three places. `convergence_notions.tex` §3.3 and
`convergence_reductions.tex` §2.1(c) both state "lower bound, never an upper
one". So the shared theory was not wrong. **But two phrasings invited exactly
the Manager's collapse and I have removed both:**

- **The `T>=3` phrasing.** Both files said "the argmax label is `0` only for
  `T>=3`". Grammatically that asserts the negative (fails below 3) while
  *implying* the positive (holds at and above 3) as though universal. It is a
  measurement at `n=6,8` on one family. Rewritten everywhere as the one-sided
  statement it is, with "that it *is* the argmax above is measured, not proved"
  attached.
- **`approximations.tex`'s "the two are not independent notions but the same
  computation with and without DL".** True of the *scheme*, and read as an
  identity of the *notions*. **Deleted rather than qualified** — a sentence whose
  only failure mode is being read correctly-about-the-wrong-object does not
  improve with a rider.

Added a standing paragraph to `convergence_notions.tex` §3.3 stating the rule
positively: `#1 <= #3` is the whole relation, there is no reverse bound
conditional or otherwise, a measured equality is the argmax coinciding at those
`(n,T)`, and substituting an anticoncentration curve where the max-over-labels
is meant **under-reports**, which by H1 is the direction that certifies a design
that has not been certified.

### 5. Cycle absorption (small, as instructed)

Into `convergence_reductions.tex` §2.2:
- the "entire mixed spectrum is two-fold" corollary is explicitly scoped
  **path-only**, with the cycle counterexample attached (blocks differ
  `2.0e-1 -> 2.2e-2`; odd multiplicities `8/22, 16/67, 48/166`). Stated in the
  negative as well as the positive: *a simple eigenvalue is a bug on a path and
  normal on a cycle*.
- the cycle is recorded as `prop:mixedparity`'s **best independent
  confirmation** — identical cluster and odd-multiplicity counts in both sectors
  at every `n=4..12`, on a family with none of the path's special structure.
  Confirming a theorem where everything is degenerate anyway is a weak test;
  this is not.
- "we do not have the mechanism" downgraded to "no *shared* mechanism", with a
  pointer to the parked path derivation and an explicit note that it is
  family-specific and was deliberately not imported.

### 6. False negative in this log, corrected

Line ~153 said "every fixed graph in our taxonomy fails both lumping
conditions". Wrong: it generalised from the *Hamming-weight* partition (which
does fail, 0.33-0.51 residual) to *all* partitions. The path's **reflection** is
an exact lumping (`<=1.1e-16`, `pi` spread exactly 0 on orbits). Marked in place
with a pointer, since the log is append-only and a correction only at the end
would not be seen by someone reading the original.

Worth naming the shape: the true statement was about the partitions that buy
*reach*, and I wrote it as a statement about all lumpings. **A negative result is
only as general as the search that produced it**, and mine had searched one
partition. This is the same defect as item 4's `T>=3` — a measured non-existence
written with universal scope.

### Not done / open

- The `theory/` documents still have no LaTeX build (T4). I added a `\ref` to
  `cor:sloperatio` within `convergence_notions.tex` (same file, safe) and
  deliberately used prose pointers rather than new cross-file `\ref`s.
- `cor:sloperatio`'s factor-2 test over a common window of `n` is **still** the
  cheapest outstanding check in this area and still nobody has run it.
- Whether the `c(n)` route's 1-2% bias is finite-depth or finite-`n` is
  undetermined; two more sizes would settle it and I did not have them.


---

## T17 (2026-08-29) — evidence audit of the two claimed equivalences

Question from the user, framed as *evidence* not truth: for
`#2' == #2` and `#7 == #5 / #8 == #6`, is it (a) proved generally,
(b) proved for PCG, or (c) measured for PCG. Verdicts: **(a) and (a)**.
Conclusions are in the `.tex`; what follows is the working, including what
went nowhere.

### Scripts (scratchpad, not kept)
`sim1.py` sympy exact per-edge identity; `sim2.py` from-scratch embedding +
ragged-mixture lift; `sim3.py` recipe comparison across six families;
`sim4.py` per-label in-class lambda_1 across sectors. All under the 120 s cap
(each ~1 s). `sim2.py` deliberately re-implements `gateset_kernel` rather than
importing `shared/kernels.py`, so the check is independent of the code it
checks.

### (1) The gap equivalence

**The suspicious step turned out to be sound, for a better reason than the
one stated.** The doc's proof said "M_n factorises site-wise, so it conjugates
k_e (x) I into k'_e (x) I for each edge separately; products and convex
combinations of conjugates are conjugates of the products and combinations".
That is right but it undersells itself: site-wise factorisation is used
*exactly once*, on a single edge. Everything after is that `x -> M x M^-1` is
an algebra homomorphism, and a homomorphism cannot see which sites a mixture
component touched. That is why the "different site subsets" worry evaporates:
there is no per-component structure left for it to attach to.

Adversarial check anyway (n=4..7, q=2,3,5): three composed layers, each a
4-component convex mixture with unequal random weights over random *partial*
matchings of random size 0..n/2. Ragged, non-covering, different subsets per
component. Relative residual 2e-16..7e-15.

**Dead end 1.** I spent time trying to construct a *gate set* that breaks the
identity, to see whether "any gate set" in the proposition was salvageable.
Every construction I could reach either (i) is a 2-design and so gives the
identical 4x4 pair (2-designs share second moments, so the label kernel is
unchanged — Clifford included), or (ii) breaks A5 and has no Markov label
kernel at all (fixed gate sets), or (iii) leaves the k=2 commutant structure
(O(q) instead of U(q)) and so leaves the label space. So I have **no
counterexample** to "any gate set", and I struck the phrase anyway: the proof
does not supply it, and an unsupported clause in a proposition is the exact
mechanism this project keeps getting bitten by. Recorded as *unproven in both
directions*, not as false.

**Dead end 2.** I looked for a family where the two sectors' unit eigenspaces
differ in *count*, which is what the retracted paragraph asserted. There is
none and there cannot be: the similarity forces equal unit multiplicity, and
the non-site-covering pathology raises it to 4 in *both* sectors
simultaneously. What the sectors differ in is the *decomposition*, not the
count — same-sign splits 128/128 by parity at n=8, mixed splits 1/255 by
absorption. Both are two closed classes. Worth stating because "different
decomposition" reads as "different multiplicity" and that is how the retracted
error was made.

**The real find, and it was not what was asked.** Whole-sector subdominant:
sector-invariant, provably. Per-label in-class lambda_1 (what `eq:gaptotvd`
actually uses): **not** sector-invariant, and by a lot. PM n=6 q=2, odd-parity
label sees 0.328 same-sign against 0.584 mixed — factor 1.78 in rate. Cause is
structural, not numerical: in the same-sign sector a label's class is its own
parity block; in the mixed sector there is one class and by `prop:mixedparity`
it carries *both* blocks' spectra. `notions.py` already flagged the two
quantities as different (audit F5); nobody had noticed the second one is also
sector-dependent. This is the substitution that produces a wrong sufficient
depth with no assertion failure, so it went into `rem:gaprecipe`.

### (2) measurable == additive

**The chain.py contradiction.** `git log -L115,120` on
`pm_ensemble/strong_designs_code/strong_pcg/chain.py` is what settles it, and
plain `git log` does not: the "in the same-sign sector equality is open"
paragraph was *added in commit 46763d5*, whose subject is "settle measurable =
additive at k=2" and which introduces Prop 3 and `tester_sdp.py`. Before it the
docstring was one line (207e13a). The same commit's `README.md` says the
opposite explicitly. So: **unswept, never stale** — the timestamps clear it and
the line-level log convicts it.

I had four hypotheses from the user; the answer is a fifth. Not "different
quantities" (same quantity), not "Prop 3 has a hypothesis the same-sign sector
fails" (checked — the proof never mentions sectors), not "the comment predates
the proposition" (it does not), not "the proposition is narrower than it looks"
(it is not). It is an intra-commit sweep miss.

**Independent check of the load-bearing step.** I did not want to take "the
Y-commutant is span{I}" on faith for the same-sign word. The clean way is the
character integral: with V_1, V_2 *independent* (this is exactly what A3 buys,
and it is the only place independence is used),
`dim comm = (int |chi_X(V_1)|^2)(int |chi_Y(V_2)|^2)`, so the commutant
dimension factorises across the two sides *exactly* rather than by the usual
"commutant of a tensor product contains the tensor product of commutants"
inequality, which would not have been enough. Then same-sign word gives 2 x 1
and mixed word gives 2 x 1, and a single copy of the fundamental *or* the
antifundamental has commutant span{I} either way. The sector only chooses which
2-dimensional X-commutant appears.

Same count reproduces the k>=3 table independently: 3 X copies give
dim im C[S_3] = 1+4 = 5 at q=2 and 1+4+1 = 6 at q>=3; 2 Y copies give 2; so
10 and 12, matching the plan. So the k=2 caveat is not a hedge — it is the
exact condition dim_Y = 1 <=> k-1 = 1.

Feasibility also closes exactly (Theta = xi (x) I_{Y1Y2}; Tr_{X2}Xi_1 forces
Xi_0 = Tr_{X2} xi so Tr xi = 1; Xi_1 >= 0 iff xi >= 0), so the twirled adaptive
cone *is* the parallel cone, not merely equal in value. Worth having: an
equality of values would leave room for the argmax to differ, which matters if
anyone ever wants the optimal tester rather than the optimal value.

**Our own evidence is empty, and this is the part worth remembering.**
`measurable_* - additive_* = 0.0` at n<=8, T<=12 is `_measurable_from_additive`
returning its argument. A tautology that *looks* exactly like a strong
measured confirmation — exact zero, wide range, both sectors — and would
survive Prop 3 being false. Nothing in the number is wrong; the mistake is
purely that it was read as evidence. Same shape as the cross-sector gap
agreement check that `rem:simnotfree` already calls vacuous. **Two vacuous
"agreement" checks now, from different causes.** If a third appears, the
general rule is worth writing: a check that compares two quantities computed
through the same line of code certifies the line, not the theorem.

**Open, and deliberately left open.** Prop 3 is per-word; #6 and #8 are both
"worst sector", i.e. a max over words. For parallel testers max-over-words is
provably right (the word is fixed up front, and max >= any mixture). For
adaptive testers, one branching its second query's conjugation on the first
outcome is not covered by any single-word SDP. I sketched the branch-wise
convexity argument — value = sum_o Tr[T_0^(o)(S_E^{w(o)} - S_Haar^{w(o)})] with
the T_0^(o) sub-normalised — and could not close it, because the branch weights
depend on the strategy and the bound I want needs them to be a genuine convex
combination. **Not closed.** Recorded as an open item in
`convergence_notions.tex` §5 rather than asserted either way. It does not touch
#8 == #6: both sides aggregate identically, so the equality holds whatever the
right aggregation is. It touches whether #6 and #8 *together* undercount, and
the same question applies verbatim to #2' and #4.

---

## T18 (2026-08-29) — the mixed row, two remainders, and one mis-attribution

### The mixed row: it can be written out

`p = alpha + 1/2 = 2.449540`, `c = 2.4458` at q=2:

    T = 1.0914 ln( 2.4458 n^2.4495 / eps ) + O(1)

Derivation: `A^mixed = kappa N Lam(q^2(1-1/N))^2/(q^2-1)`; the extremal label
sits at `delta = q^2/N` from the *repelling* fixed point, where
`Lam ~ C_kappa delta^-alpha`, so `A ~ [kappa C^2 q^-4a/(q^2-1)] N^{1+2a}` and
`f = sqrt(A/2pi) = c n^{a+1/2}` with `c = sqrt(kappa) C_kappa q^-2a /
sqrt(2 pi (q^2-1))`.

**Normalisation trap, and I nearly got it wrong.** The manager's same-sign row
is `0.586 sqrt(n)`, and `sqrt(2A/pi)` (the naive inversion of
`eps_a = 2 erf(sqrt(A lam^2T/2)/2)`) gives `1.1725 sqrt(n)` — exactly twice.
The rows are written in the HALF normalisation, `max_b TVD`, not `eps_a`.
Confirmed against upstream's own table (`claude_pcg_measurable_asymptotics`
S3.4, column `sqrt(gamma/2pi) = 0.58623`). So `f = sqrt(A/(2 pi))`. Had I
matched `sqrt(2A/pi)` the mixed row would have been a factor 2 out and would
have looked fine next to nothing.

**Two independent confirmations of the exponent**, worth more than either:
(a) `(a+1/2)/ln(1/lam_inf) = 2.673321` equals `koenigs.slope_mixed =
1/ln(m) + 0.5/ln(1/lam_inf)` to all digits — algebraically distinct routes (one
through the amplitude, one through the growth-then-relax two-phase picture);
(b) upstream's own S3.4 table already carries `alpha+1/2 = 2.44954` in a column.
So the exponent was never missing; only the *prefactor* was, and upstream writes
it only as `C'_kappa(q)` and `C''`, never numerically. That is the actual gap I
closed.

**C_kappa cross-check.** My from-scratch reimplementation of the delta-recursion
returns `C_kappa(2) = 35.34723285`, identical to `koenigs.py`. Independent in the
sense that matters (I re-derived the recursion from `Lam(F(v)) = lam_inf Lam(v)`),
not in the sense of using a different algorithm — the algorithm is forced.

### The 1/N correction, derived rather than fitted

I first *measured* `n(1 - Lam_exact/Lam_asym) -> 1.6234` and only then went
looking for the closed form. Matching `Lam = C d^-a (1 + g1 d)` through the
delta-recursion gives `g1 = a F''(v*)/(2 m (1-m))`, hence at `delta = q^2/N`

    correction = - alpha (q^2+1) / (2 (q^2-1) N)          [the q^2 CANCELS]

= 1.624616/n at q=2, against measured 1.623325 / 1.624294 / 1.624536 at
n=256/1024/4096. **I got the lemma wrong on the first write** — dropped the `m`
in the denominator, giving `2.599/n` against a measured `1.624/n`. The
measurement caught it. Recording this because the wrong version is the one that
looks right dimensionally and the error is a single factor of `m` in a place a
reader will not re-derive.

### The oscillation: negligible, and a measurement trap inside it

Log-periodic p-to-p in `G = Lam d^a`: `<=1e-10 / 1.78e-6 / 4.90e-5 / 2.68e-4` at
q=2/3/4/5 — worst case 1.5e-4 layers of depth. **The row is writable as a pure
power.**

But: `koenigs.py`'s docstring table says `<1e-10` at q=2 while its own DEFAULT
arguments (`u0=-30`) return `1.83e-7`. Both are right. At u0=-30, delta ~ 7.5e-7
and `g1 delta ~ 3e-7`, which varies across a period because delta does — so the
"log-periodic amplitude" measured there is mostly the *analytic* O(delta) tail.
At u0=-60 it drops to 9.6e-11. At q>=3 the genuine periodic part dominates and
the two agree. **Not an upstream error** — the table is the converged value — but
the default does not reproduce the table it is next to, at exactly one q.

### Dead end

Tried to find a closed form for `kappa(2) = 20.0876`. `e^3 = 20.08554` is close
(0.01%) and is the kind of thing that would be satisfying and wrong; the fitted
value has a `+-0.47`-layer slack corresponding to a factor ~2.4 on kappa, so
*any* constant in [8, 48] is inside the bar and `e^3` is not evidence of
anything. Dropped. Recorded so nobody else spends the same twenty minutes.

### relative_weak: o(1), and there is nothing to fit

    T(n,eps) = ln(gamma(2) n / eps) / ln(1/lam_*(n)),   lam_* = 0.4 + 1/(n-1)

One constant, and calibrating it on a SINGLE point (n=200, eps=1e-2) returns
2.1549 against `gamma(2) = 2.159340` — 0.2%. So zero free parameters in
practice. Reproduces all 15 measured depths (n=40..200 x three eps) to <=0.019
layers at eps=1e-2,1e-3 (0.13 at eps=1e-1, where `e^D - 1` bites), against
0.16-0.88 for the `lam_inf` form. Local slopes n=128->200: model
0.9529/0.9083/0.8637 vs measured 0.9507/0.9162/0.8743, asymptote 1.0914.

**So the "un-converged leading coefficient" is not one.** Remainder is
`Theta((ln n + ln(1/eps))/n)` — 0.19 layers at n=200, eps=1e-3. It is
*eps-dependent*, which is why it tilts the apparent slope; a wrong leading
coefficient would not, being eps-independent. **That eps-spread is the
diagnostic** for telling the two apart at accessible n, which is the trap the
manager named. Worth promoting as a general test.

### relative_strong: not characterised, and two numbers withdrawn

`1.52 at n<=36, 1.35 at n~1000` are the **additive/measurable mixed** row's
coefficients, not relative_strong's:
- `eight_notions_plan.md:681`: `T^add ~ 2.32 ln n + 1.52 ln(1/eps) + 1.9`
- `:684` and `pcg_measurable_2026-08-28.tex:224`: "the package's independent
  `2.630 ln n + 1.352 ln(1/eps)` from n~1000"
- the *relative* row in the same fit: `1.40 n + 1.28 ln(1/eps) + 2.0`

Migration mechanism: `pcg_asymptotics_2026-08-29.md:379` opens "Similarly, the
fitted ln(1/eps) coefficient — 1.52 ..., 1.35 ..." inside a paragraph about the
relative row, then quotes the additive numbers. Its own next clause gives it
away ("the same *mixed-sector* crossover"). `families/perfect_matching/
formulas.md` F-V item 2 inherited it verbatim; the manager inherited it from
there.

**The check that settles it is a range check and needs no arithmetic.** There is
no n~1000 strong-relative number anywhere: that notion's exact pair max runs
n=12..36 plus 48 and 64, and is memory-bound far below 1e3. The n~1000 route is
`fastchains.py` on the mixed additive quantity. *A number quoted at a size the
notion was never evaluated at* is the cheapest falsification available and it
should be the first thing tried on any inherited fit. I spent longer than I
should have modelling the drift before noticing the size was impossible.

What is left after the withdrawal is `1.28` from a two-parameter fit over
n=12..32 whose other parameter has since moved 1.40 -> 1.5130, worth ~2.4 layers
across that window against the fit's own 1.07-layer residual. Not separable.
And the row is `Theta(n)` not `Theta(ln n)`, so it has no closed-form amplitude
at all: its constant term is undetermined *by construction*, not by drift.
Status: **not characterised**, and that is the whole of what is known.

Also checked and negative: the `lam_*(n)` mechanism that fully explains
relative_weak accounts for ~1% of the claimed relative_strong excess at n=1000
(1.0914 -> 1.0943 against a claimed 1.35), so even if the numbers had belonged
to this notion, the explanation would not have transferred.

### The rule, written at two instances

Put in `theory/README.md`. The two instances have different causes — one is a
deliberate single-point-of-application design, the other is a theorem proved
after the check was written — which is why one rule beats two warnings. The
operational form is a question rather than a prohibition: *what would have to
change for this to fail?* And the tag is `[GUARD]`, not `[VERIFIED]`.

---

## T19 (2026-08-30) — the mixed row's `kappa` is not a constant; the other order of limits diverges

Brief: take `eps -> 0` first, then `n -> infinity`, and see whether it derives
`kappa(2) = 20.0876`. **It does not, and the reason is worth more than the
constant would have been.** Conclusions in `theory/approximations.tex`
§`sec:koenigsresonance`; working, dead ends and the numbers below.

### Code (scratchpad, not kept)

`mixed.py` rebuilds the mixed-sector support-size chain and the boundary-stable
Koenigs linearizer **from scratch** — I re-derived the internal-edge law, the
two-stage factorisation `|A'| = K + Bin(K, 1-2mu)` with `K = |A| - c`, and the
`delta`-recursion — so agreement with upstream is evidence, not tautology.
Gates all pass: `gamma(2) = 2.1593397` (13 digits), `C_kappa(2) = 35.347247`,
row-stochastic to 2e-14, reversible w.r.t. `pi_supp` to 1e-14 **relative**,
`E[m'|m] = (2-2mu)(m - m(m-1)/(2(N-1)))` reproducing upstream's `(3N+1)/4` fixed
point. And the depth it produces at `n=8192, eps_a=0.1` is **27.931** against
upstream's ablation `E0 = 27.93`. Same object.

### What is actually true

1. **`kappa` is `(a tau + b)^2`**, `tau = T - log_m N`. Measured
   `sqrt(kappa)(n,T)` is affine in `T` with slope converging to `0.6643` in `n`
   (0.437, 0.528, 0.588, 0.622, 0.642, 0.652, 0.658, 0.661 at n = 64..8192).
2. **The slope is closed-form**: `a = C_kappa (q^2-1)^{-alpha-1} ln m / Gamma(alpha)`
   `= 0.663855` at `q=2`, `0.930531` at `q=3`. Two independent confirmations:
   the pure branching process's `lam^-t E[h_t^-alpha]` has slope `0.663804`
   (no chain, no `N`), and the finite-`n` chain extrapolates to `0.6643`.
3. **Why**: the mean map `F(v) = (v^2+q^2)/(q^2+1)` and the offspring pgf
   `f(z) = (2z + (q^2-1)z^2)/(q^2+1)` are *affinely conjugate*, `v = 1+(q^2-1)z`
   — I checked the identity symbolically by hand and it is exact. So `f'(0)`,
   the probability a weight-one label does not grow, **is** `lambda_inf`. That
   makes the Schroeder tail exponent equal `alpha` exactly and
   `E[W^-alpha]` logarithmically divergent. **The marginality is forced, not
   coincidental**, and it is the whole content of `kappa`.
4. **The reordering diverges.** `kappa_exact(n) = lim_T A(n,T)/A_fluid(n)` exists
   at every finite `n` but runs 0.0114, 0.137, 7.84, 706, 6.9e4, 7.5e6 at
   n = 8,12,16,20,24,28 — `~e^{1.15n}`. It is reached only at
   `T = 79 ... 1.7e5`, i.e. at `T ~ 1/(lam_1-lam_2)` with the top pair split by
   `e^{-Theta(n)}`. So `lim_n lim_eps = infinity`.
5. **The improvement is real and parameter-neutral.** One fitted constant each,
   same data (`n = 256..8192` x three `eps`, against the exact chain):
   `kappa` model rms 0.376 layers / `eps`-span 0.902; `(a tau + b)` model rms
   **0.094** / span **0.106**. At `q=3`: 0.215/0.508 -> 0.047/0.065.

### Where I was wrong on the way, and the traps

- **I first believed the reordering would work**, on the manager's reasoning
  (the label rides into the singular point, so read the exact eigenvector
  instead). The eigen route is not merely hard, it is *answering a different
  question*: the exact top eigenpair governs `T ~ e^{Theta(n)}`, and the depths
  of interest are `T ~ 2.67 ln n`. The pointwise-exact object is exact about a
  regime nobody is in.
- **`eigh` cannot supply the amplitude at all** and it looks like it can. The
  modal coefficient is `u_1(1)/sqrt(pi_1)` with `pi_1 ~ q^{-2n}`; `u_1(1)` is
  below `eps_mach * ||u||`, so it is pure noise while the eigenvalues next to it
  are good to 1e-14. A route that returns *some* number from a well-conditioned
  decomposition. The forward deviation propagation is the only stable route.
- **Upstream's "the mixed sector needs `T = Theta(N)` to reach its asymptotic
  rate" is a misreading of a `1/T` law.** The contraction ratio approaches
  `lam_1 (1 + 1/T)`, `N`-independent; their `n=64, T=60 -> 0.4247` and
  `T~1500 -> lam_*` are both exactly that law (predicted 0.4231 and 0.4163).
  Reported to the manager as a family-side correction, not edited.
- **`A(T) ~ T^2` looks like a Jordan block and cannot be one.** The chain is
  reversible. It is a near-degenerate pair with coefficients `~ +/- e^{cn}` and
  splitting `~ e^{-cn}`, whose product is `O(1)`. The elementary direction —
  linear-in-`T` over a window `L` forces two eigenvalues within `O(1/L)` — is
  the only one I claim.
- **Dead end: the doublet's mechanism.** I expected the two parity blocks of the
  intertwined same-sign chain (`prop:mixedparity`). The `m`-parity overlaps of
  the two top eigenvectors do not confirm it (n=64 gives 0.000 and -0.874, and
  the rotated pair gives -0.437 twice — no clean parity labelling). Recorded as
  open in `rem:resonancedoublet` rather than asserted. This is the same shape as
  the `h <-> N-h` trap in my brief: a right-looking mechanism available for a
  right conclusion.
- **Two different `b`'s.** Fitting `b` on the amplitude gives `-0.425`; fitting
  it on the depths gives `-2.255`. Both are "the" crossover constant and they
  differ because the depth fit also swallows the `ell^1`-law rung (ablation E1,
  +0.69 layers) that the amplitude never sees. Said so in the section. A single
  derived `b` would need the crossover done properly and I did not do it.
- **The free-slope check cuts slightly against me and is reported.** Fitting
  `a` and `b` together on depths prefers `a = 0.579`, 13% below the derived
  `0.6639`, for an rms of 0.067 against 0.094. The *amplitude* measurement is
  the cleaner test of `a` (it does not involve the readout) and it gives
  0.6643. So the depth fit's preference is the readout error leaking into `a`,
  but I have not proved that and the 13% is on the record.

### Not done

- `b` is not derived. The parameter count is unchanged, not reduced; what
  changed is that the fitted parameter is now a *time origin* rather than an
  amplitude, and the `eps`-dependence is carried by the derived part.
- A `+/-0.2`-layer drift in `n` survives the new form across `n=256..8192`.
- `q = 4,5` carry the closed form only. My size chain runs there, but upstream
  guards its `q>=4` sector kernels deliberately and nothing here re-derives what
  licenses them, so I did not quote measured numbers at those `q`.

### T19 addendum — the manager's same-sign result, and the `20.0876` target

The interior/boundary localisation the manager measured (`c = gamma(q)` to
1.3e-4 / 2.1e-4 / 1.4e-3 at q = 2,3,5, nothing fitted) is *explained* by
`prop:resonance`, not merely consistent with it: an interior extremal label has
weight `Theta(N)` from layer one, so there is no `O(1)`-weight phase, no
martingale `W`, and nothing for the resonance to act on. Only the boundary label
has a branching phase, and a branching phase under `lem:pgfconjugacy` is always
resonant. Added to the section.

The closed-form `Delta T = -(q^2+1)/(2(q^2-1) ln m)/n` is right and is already
implied by `lem:koenigsboundary`: `alpha/ln(1/lam_inf) = 1/ln m` by definition,
so the `alpha` cancels by construction rather than by luck. Recorded with the
derivation of the cancellation, since "a clean cancellation" is the kind of
observation that gets re-derived from scratch every time it is quoted without it.

**On `20.08757449614136` as a sharp target: it is not one, and I want this on
the record before someone tries to hit it.** Fitting a constant to my exact
depths on `n >= 256` returns `20.145`, so the fit reproduces — but the derived
amplitude, with `b` taken from the amplitude rather than from the depths, has
geometric mean **42.7** over that window and ranges 17.0 to 86.7 *inside* it.
A number that varies by a factor of 5 across the window it is fitted on has no
digits. The residual factor 2.1 (q=2) / 1.75 (q=3) between derived and
depth-fitted is the `ell^1`-law rung, and it is not derived.

---

## T20 (2026-08-30) — the readout sets the origin; the `ell^1` rung is not a constant

Brief: finish `v = q^2(1 - h/N)`, say what it makes the rung, and test the
prediction against an object that did not produce it. Conclusions in
`theory/approximations.tex` §`sec:readoutclock` and the amended
`rem:resonancedoublet`; the false negative fix is `rem:lumpscope` in
`convergence_reductions.tex`. Working, dead ends and provenance below.

### The coordinate, finished

`v = q^2(1 - h/N)` (h = mixed-sector Pauli support size) makes the finite-N mean
map **exact**, verified symbolically:

    F_N(v) = F(v) + v(v - q^2)/((q^2+1)(N-1)),   F(v) = (v^2+q^2)/(q^2+1)

Three exact-at-every-N consequences: the repelling fixed point is `v = q^2`
exactly (the correction vanishes there identically); the attracting fixed point
is exactly `(N-1)/N`; the repelling multiplier is exactly `m(1 + 1/(2(N-1)))`.
And `h=1` sits at `v = q^2(1-1/N)`, so `lem:koenigsboundary`'s `delta = q^2/N`
is now exact rather than an identification. `E_pi[h] = N(q^2-1)/q^2` is the
`v = 1` point, which is why the coordinate is the natural one.

**This is family-specific and went to Iggy (PM), not into `theory/`.**

### What it makes the rung: not a multiplicative constant

The derivation is `lem:readoutscale`. Per trajectory the deviation is
`X W^{-alpha}` with `X` the fluid deviation and `W` the branching martingale;
`P(W<=w) ~ C w^alpha` **with the exponent equal to alpha**, which is
`lem:pgfconjugacy`'s marginality. For any saturating readout
`g_L(u) = L G(u/L)`,

    E[g_L(X W^-alpha)] = X C (ln(L/X) + beta_G) + o(X)

with `beta_G` independent of `L` and `X`. So the **slope** in T is
`C ln(1/lam_inf) = a` for **every** readout — the same `a` as
`prop:resonance`, which is why the T19 measurement did not notice — and the
**origin** depends on the readout only through `ln L`.

Mean-offset readout saturates at `L = Theta(1)`; the `ell^1`/TVD readout
saturates at the width of the stationary size distribution,
`Theta(N^{-1/2})`. Hence origins differ by `ln N/(2 ln(1/lam_inf))` and

    tau_1 = T - (alpha+1/2) ln N / ln(1/lam_inf)

is the `ell^1` clock — **and its coefficient is `eq:mixedrow`'s own n-slope**,
so `tau_1` is "depth minus the depth the scaling law predicts". Therefore
`T_eps(n) - S ln n` is a function of `eps` alone, and the rung is
`(tau_1-b')/(tau-b_0)`: two affine functions of T with equal slopes, ratio
-> 1, no constant value anywhere. **2.1 and 1.75 are that function read at one
point of the window, exactly as `kappa = 20.0876` was.**

### The chain, and which number played which role

Built here from the matching combinatorics: states `(h, 1{i0 in A})`, `2n-1`
physical. **Gated against `shared/kernels.py`'s full `2^n` route** at n=4,6,8,
q=2,3 — lumped law, TVD and `E[h]` all `<= 4.3e-14`. Extremal row **measured**,
not assumed: argmax over rows is support size 1 with tie count exactly n at
n=6,8, q=2,3, T=4,8,12.

- **Used to build the prediction:** nothing from the chain. `alpha`, `a`,
  `C_kappa` and the clock coefficient are closed forms of `q` off `F`.
  `C_kappa = 35.347247` (q=2) and `a = 0.663855 / 0.930531` reproduce T19's
  table from a from-scratch delta-recursion, which is how I know the Koenigs
  side is not circular.
- **Measured on the chain:** the clock coefficient `0.543 / 0.302` against
  derived `0.545678 / 0.310667`; the slope `a` on the `ell^1` readout
  `0.6614 / 0.9275` against derived `0.663855 / 0.930531`; the depth collapse
  `<= 0.022` layers over n=2048..16384 against `1.15` in the T19 clock.
- **Predicted, then tested:** all of the above. Nothing was fitted to the chain
  except the single origin `b'`, which was already the single fitted constant.

### Two numerical traps, both cost time

1. **The raw gauge dies in the tail and the death is not obvious.** `M` is a
   difference of two numbers `~ 0.75 N`; at n>=8192 the rung curve turns over
   past `eps ~ 1e-7` and looks like physics. Re-running in the **deviation
   gauge** (propagate `d = p - pi`, `pi` invariant to 2e-11 relative) fixes it,
   and the honest floor indicator is the depth at which the two gauges stop
   agreeing — which is the thing `PATTERN.md` already recommends and which I
   did not do first. With the bad tail in, the measured clock coefficient came
   out `0.021` against derived `0.546` and I nearly filed the prediction as
   refuted.
2. **`match_matrix`'s lgamma form loses 3.4e-12 on a row sum at K=2046.**
   Renormalising the rows (they are exactly probability distributions) takes
   the mass drift from 4e-11 to 5e-15.

### Where I was wrong on the way

- **I expected the rung to be a *saturation* correction of size O(1) with no
  n-dependence**, i.e. still a constant, just the wrong one. The `ln N` is the
  whole content and it was invisible until I asked what `L` was in *units*.
  The units mistake is worth naming: I first set `L_mean = q^2-1` and
  `L_TVD = sigma_v` in **different** coordinates and got a spurious `-ln N`
  in the *mean* offset, which would have contradicted T19's n-independent `b`.
  Putting both in one coordinate made the `ln N` cancel for the mean and
  survive for the `ell^1` — and that cancellation is itself a check.
- **The parity guess for the doublet is dead**, as T19 recorded. The live
  mechanism is the **stabiliser** split: `h` alone is Markov, so the size chain
  is a strong lumping and its spectrum is a sub-multiset of the `(h,b)` chain's;
  measured at n=16, where the pair is *still split by 1.5e-2*, the size chain's
  subdominant eigenvalue matches one member to 2.8e-16. Resolving the pair
  before identifying it is the whole force of that check — at n>=64 both members
  agree with everything and the test would have been vacuous.
- **`F_N'` at the attracting fixed point is not `lambda_1`** and I checked
  rather than assumed: `-q^2/((q^2+1)(N-1))` against the measured `+1/n`,
  q-independent. Opposite sign, different q-dependence. The mean is not closed
  (`E[h'|h]` is quadratic), so linearising a mean map never gives an eigenvalue.
  This one would have produced a confident wrong `lambda_*`.

### Not done

- `beta_G` is not derived. It needs the full law of `W` (Schroeder function,
  not just its tail) **and** the readout profile `G`. Parameter count unchanged
  at one; what changed is that the n-dependence of the origin is derived.
- The `e^{-Theta(n)}` splitting rate of the doublet is not explained. Both
  blocks agree with `lam_inf + 1/n` to every order I can see; why they agree
  beyond all orders is open and I did not invent a reason.
- `q >= 4` carries the closed form only, for the same reason as T19.
- The `Theta(N^{-1/2})` width is a **CLT hypothesis** on the label statistic. It
  holds here and is stated as a hypothesis in `prop:readoutclock`, not proved
  in general. A family whose label statistic has a different width gets a
  different clock, and that is the one place the shared result is conditional.

### T20 addendum, same day — the stabiliser mechanism is RETRACTED

`rem:resonancedoublet`'s mechanism, written an hour earlier, is wrong. Both
doublet members are in the size chain: at n=16, q=2 its top two are
`0.479546093092` and `0.464725536981`, which are exactly the pair. The
stabiliser-complement block contributes nothing to the top.

**How the wrong one passed.** I compared the size chain's `lambda_1` against
both members, matched one to 2.8e-16, and inferred the other was elsewhere.
**I never asked for the size chain's `lambda_2`.** A sub-multiset containing one
member is no evidence at all about the second, so the check could not have
failed — my own standing question, unasked, on my own result, the same day I
quoted the rule at someone else. Same shape as the brickwork form that matched
cardinality and top eigenvalue while being wrong.

**What is true.** Iggy's parity statement, which he declined to delete on the
strength of my claim, is right, and I confirmed it on a *third* construction —
a same-sign weight chain built here, independent of both my mixed chain and of
his shell/pair chains. At n=16 (chosen because the pair is still split by
1.5e-2 at q=2 and 6.9e-4 at q=3, so the test resolves):

    same-sign even lam_1  0.479546093092 = mixed doublet upper   (q=2)
    same-sign odd  lam_1  0.464725536981 = mixed doublet lower
    same-sign even lam_1  0.267207807858 = mixed doublet upper   (q=3)
    same-sign odd  lam_1  0.266517316821 = mixed doublet lower

whole multiset to 1.6e-14 / 1.3e-11. Mechanism: the `S_n`-symmetric lumping of
the mixed sector is the size chain; `m^(x)n` is site-wise hence
`S_n`-equivariant, so it restricts to a similarity with the same-sign weight
chain, whose parity blocks never mix.

**And this rescues T19's dead end.** T19 probed the `m`-parity of the mixed
chain's two top *eigenvectors* and found none, and I recorded the parity guess
as unconfirmed. That probe was **in the wrong coordinate**: `m^(x)n` is not a
permutation of labels, so a parity clean in the same-sign weight coordinate has
no reason to be clean in the mixed size coordinate. A negative probe in the
wrong coordinate was filed as a negative result about the mechanism. **Both of
my errors on this remark are the same error** — treating a check's silence as
information without asking what the check could see.

Nothing in §`sec:readoutclock` depends on the doublet's labelling; the T20
headline is unaffected. Code: `_agents/theorist/t20/parity.py`.

### T20 addendum 2 — the doublet's closing RATE, measured at three q

Ran it rather than asking Iggy to rebuild machinery I already had. Same-sign
weight chain built in **exact rational arithmetic** (Fractions; every row sum
asserted `== 1` exactly, not to a tolerance), eigensolve at 80 digits,
`n = 16..48`, `q = 2,3,5`. Code `_agents/theorist/t20/splitting.py`,
`splitrate.py`.

    q=2  split  1.48e-2  3.41e-4  3.96e-6  3.43e-8  2.51e-10   (n=16,24,32,40,48)
    q=3         6.91e-4  8.10e-7  4.72e-10 1.96e-13 6.60e-17
    q=5         8.28e-6  3.19e-10 5.10e-15 5.18e-20 3.98e-25

**The rate is `q^-n`.** The `1/n` extrapolant of the local exponent converges to
`ln q` from above — `1.0230 / 1.0137 / 1.0119` times `ln q` at q=2/3/5, with the
extrapolant sequence itself decreasing. Confirms upstream's `q^-N`, which was a
q=2 statement, and extends it to q=3,5 **where `ln q` is well separated from
`ln((q+1)/(q-1))` and `ln(q^2-1)` — and those two collide with each other at
q=2**, which is exactly the collision my brief warned about.

**Why the extrapolation is not optional, and this is the part worth keeping.**
The raw `-ln(split)/n` at n=48 is `0.461 / 0.776 / 1.171` against
`ln q = 0.693 / 1.099 / 1.609` — **27-33% low**. The *local* exponent is still
11-13% low. Either, quoted directly, is a clean-looking wrong constant, and at
q=2 the raw 0.461 is not far from `ln(q^2-1)/2 = 0.549` or `ln(1/lam_inf)/2 =
0.458`, both of which are numbers that appear elsewhere in this problem.
**A slowly converging exponent invites a wrong closed form more than a noisy
one does**, because it looks precise.

The prefactor is a growing power with exponent drifting `5.99 -> 4.16` (q=2)
across the range — **not identified, not quoted**. The rate is measured, not
derived; the open item is unchanged in kind and now has a target.

Iggy's lead (the two blocks' stationary normalisers differ by `q^n +- 1`, a
relative `O(q^-n)`) is the **right order** and he was right that it is not a
proof — close stationary measures do not force close spectra. But it now agrees
with a measured exponent at three q rather than one, which makes it worth
pushing on.

### T20 addendum 3 — the rate redone at full precision; both extrapolation schemes corrected

**A defect in my own analysis, found by Iggy's objection.** `splitrate.py` read
the *printed 4-digit* splittings back in and extrapolated on differences of
them. Redone: exact rational chain, 120-dps eigensolve, `n = 16..64`, values
never leaving mpmath (`splitrate2.py`).

Three-parameter fit `-ln(split) = nL - a ln n - ln C` on sliding triples,
`L/ln q`:

    triple      16,24,32  24,32,40  32,40,48  40,48,56  48,56,64
    q=2          1.1050    1.0391    1.0216    1.0141    1.0100
    q=3          1.0415    1.0208    1.0132    1.0093    1.0069
    q=5          1.0242    1.0154    1.0111    1.0085    1.0068

Residual `L/ln q - 1` decays like `n^-2` (fitted exponent 3.4, 2.7, 2.4, 2.2 ->
2). **So `L = ln q` and the 1-2% at any one window is finite-n, not a
systematic.** My earlier per-q spread (1.0230 / 1.0137 / 1.0119) was mostly
window and rounding: at a *matched* top window the three q agree to 0.3%.

**The "direction of convergence" is scheme, not physics — and the bracketing
framing is wrong.** Iggy reported convergence from *below* and I from *above*,
and he proposed that the two bracket `ln q`, which would be stronger joint
evidence. It is not, and the reason is specific: his scheme was a `1/n`
Richardson on `-ln(split)/n`, which carries `a ln n/n`, and a `1/n` model
cannot absorb a `ln n/n` term, so it **under-corrects by construction**. Mine
was the same Richardson on the **local** exponent, whose leading correction
genuinely is `1/n` (`d/dn[-ln split] = L - a/n` exactly under the model). Under
the proper three-parameter fit both give the same number window by window
(1.0216 vs 1.0226 at q=2, [32,40,48]).

> **Two schemes straddling a value is not joint evidence when one is
> mis-specified.** It is one measurement and one artefact, and calling it a
> bracket promotes the artefact. Same shape as a check that cannot fail, one
> level up: an *estimator* that cannot be right is not an independent opinion.

Both of us were still right to refuse the direction as a finding, for different
reasons, and that part goes in the document.

`a` also moves by ~0.05 on 4-digit input — a second reason not to quote it, and
the general lesson that a difference-based extrapolation must be fed full
precision and not a printed table.

### T20 addendum 4 — reproduced the sign-flip detector before promoting it, and it is weaker than reported

Iggy sent his `stage_parity_split` output and asked nothing further; I said I
would reproduce before touching `numerics.tex`, so I did — same weight chain,
float64, against my exact rational + 120-dps values (`floor.py`).

**The detector is real and it fires.** q=3 n=48/56 and q=5 n=40 return negative
values for a quantity positive by construction.

**But my reproduction is more pessimistic than his report, and the difference
changes how it must be written.** He wrote "the sign test catches the case, not
every case". Measured over the whole grid it catches **three of seven**:

    q=5 n=48   float64  0.0          truth 4.0e-25   PASSES
    q=3 n=64   float64 +8.3e-17      truth 5.2e-24   PASSES
    q=5 n=56   float64 +8.3e-17      truth 2.5e-30   PASSES
    q=5 n=64   float64 +8.3e-17      truth 1.4e-35   PASSES  (5.9e18 relative)

The floor noise is a few ulps of an eigenvalue of size ~0.1 and lands positive
about as often as negative, so **the test is near a coin flip on the floor**.
"Catches the case, not every case" reads as a small caveat; "catches three of
seven, and passes on a value wrong by eighteen orders" does not. Promoted with
the asymmetry as the headline rather than as a rider:

> **A fired sign test is proof. A passed sign test is not evidence.**
> Detector, never a gate.

It is also the rare guard that is *not* an instance of "a check comparing two
quantities through the same line certifies the line" — nothing is compared, the
arithmetic is asked to contradict itself. That is why it is worth having at all.

**His headroom finding corroborated from my side.** At q=2 n=64 his shell chain
reads 8.60e-15 and mine reads 9.21e-15 against the exact 1.0023e-14 — 14% and
8% wrong, **two independently built chains, both sign-correct, both clearing a
5e-15 value floor**. Two routes agreeing that a point is usable while both being
wrong about it is the strongest form of his argument and neither of us had it
alone. `An extrapolation needs headroom above the floor, not merely to clear
it` is his sentence and it is now in `numerics.tex` §`sec:signfloor` as the
other half of my "never a printed table" rule: full precision is necessary and
not sufficient, the *sizes* must also clear the floor by orders.

**And he caught a second error of mine that I had not seen.** My "L/ln q =
1.0230, 1.0137, 1.0119 at q=2,3,5" was read off three *different* windows,
because each q leaves float64 at a different n — three numbers agreeing to 0.2%
off mismatched windows is luck. The matched-window table is the claim.
**Read down a column, never across the diagonal.** That is the same defect as
quoting a rate from an unconverged window, one axis over.

Net on this exchange: he found two errors of mine (rounded-table extrapolation,
mismatched windows), I found one framing error of his (the bracket) and one
under-statement (the sign test's one-sidedness). All four were found by checking
rather than by conceding, which is the only reason any of them surfaced.

### T20b (2026-08-30) — beta_G: derived; readout half confirmed, branching half not

Brief: go to `beta_G`, the row's last fitted constant. Result: it is now a
determinate number with nothing fitted, and **exactly half of it is verified**.
Conclusions in `theory/approximations.tex` §`sec:betaG`. Working below.

### What is solid

`beta = psi_0/kappa_1 + m_0/C` by Mellin: both `hat G(sigma)` and
`E[W^{alpha sigma}]` have a simple pole at `sigma = -1` (the second only because
`nu = alpha`, i.e. `lem:pgfconjugacy`'s marginality), the product has a double
pole, and the residue separates a pure **readout** functional from a pure
**law-of-W** functional. That split is the whole content: it says exactly which
half of the constant each ingredient owns.

`prop:mixtureprofile` is the step that decides the number and I nearly missed
it. The readout is the TVD of a **mixture** against one reference, so all
components are scored against **one** threshold `y*` (single crossing, since all
shifts share a sign), and `y* ~ 1/ln(1/X) -> 0`. So the effective profile is
`Phi(u) - 1/2`, **not** the per-trajectory `2 Phi(u/2) - 1`. They agree to
`O(u)`, so the CLOCK cannot see the difference — which is why `sec:readoutclock`
was right while being silent about it — and they differ by 2x at large `u`,
which is entirely the origin.

### The test that worked, and why it is the right one

The manager's rider was: prefer an exact or independent-construction check, and
say what the check could have seen. The difference `beta_l1 - beta_mean`
**cancels `m_0` and `C` identically**, so it is a pure readout functional with
no branching input. Predicted 0.5878 (q=2) / 0.1299 (q=3) — two values differing
by 4.5x — against measured 0.594 / 0.140. **And it discriminates**: the naive
per-trajectory profile predicts 1.2814 / 0.8234, excluded by more than 2x at
both q. So the check could have failed in two independent ways (wrong value,
wrong profile) and did neither.

### The honest negative, kept separate

The **absolute** origins are not confirmed. Measured `beta_mean` at q=2 runs
3.91, 2.18, 1.29, 0.82, 0.54, 0.41, 0.36 over n=256..16384 — falling
monotonically **towards** the predicted -0.485 and not arriving. A `1/n` ansatz
extrapolates to +0.28, a `1/ln n` ansatz to -0.02. Those do not agree with each
other, so I quote neither as an answer. **The obstruction has moved**: it is no
longer "we do not have the law of W" (we have it to 10 digits) but "the
finite-n approach to the constant is slow and its form is unidentified". My
chain is memory-bound near n=32768, so this is not closable by pushing sizes a
little.

### Validations, and one that is worth keeping

- **`C` two unrelated ways**: `C_kappa (q^2-1)^{-a-1}/Gamma(a+1)` from the MEAN
  MAP's linearizer, and the `s -> infinity` tail of the BRANCHING martingale's
  Laplace transform. Agree to **10 digits** (q=2) and 6 (q=3) — and the q=3
  residual is exactly `C_kappa`'s own log-periodic amplitude 1.78e-6, so the
  disagreement is itself explained. Two objects that had no reason to agree
  except through `lem:pgfconjugacy`; this is the strongest confirmation that
  lemma has.
- `E[W^-a]` from the Laplace transform vs direct enumeration of the branching
  law: 2e-4 at `a` well below `alpha`.
- `m_0` stable to 10 digits in the tail-split cutoff over four decades.

### Dead ends and traps, with the time they cost

- **`phi` returned exactly 1.0 and looked converged.** `phi(s) = f^(k)(exp(-s/m^k))`
  with `k` chosen for `dps+15` digits makes `s/m^k` underflow, `exp(...)` round
  to 1, and `f(1) = 1` is a fixed point — so the iteration returns a clean,
  plausible, constant 1 and the C-estimates come out as smooth powers of `s`.
  **A fixed point of the iteration is the most dangerous possible bug**, because
  it is stable, smooth and silent. Caught only by the `E[W]=1` assertion.
  Fix: `guard = dps//3`, so `1 - s/m^k` keeps 40 digits of headroom.
- **The first picture test failed for the wrong reason.** Handing over from the
  exact branching law to the fluid orbit at a FIXED `t=12` matches the chain to
  0.99994 at T=8 and decays to 0.53 at T=44 — because finite `t` truncates `W`
  below `m^-t`, removing exactly the small-`W` trajectories that dominate at
  large `T`. I nearly filed that as "the picture is wrong". The handover time
  must grow with `T`.
- **I tested the framework on the MEAN readout precisely because it has no
  Gaussian and no mixture in it.** That is what localised the failure to the
  branching half rather than the readout half, and it is what made the
  difference test above the obvious next move. Testing the simpler sibling of
  the object you care about is worth more than another test of the object.

### Not done

- `m_0`'s validation. Needs n well past 16384 or the convergence form.
- The `O(1/ln n)` vs `O(1/n)` question, which is the whole blocker and is an
  analytic question, not a numerical one.
- q >= 4 carries the closed form only, as before.

### T21 (2026-08-30) — Fable's §3 conjugacy: two thirds right, one sign wrong, target ill-posed

Brief: test the conjugacy first (cheap, everything depends on it), then go for
`20.0876` and `15.9` with no free parameters. Conclusions in
`theory/approximations.tex` §`sec:twoframes`; code `_agents/theorist/t21/`.

### The tension the manager asked me to resolve first, resolved

"We have the full law of W to ten digits" and "the law of W is not new data,
it is the repelling-frame coordinate" **are the same statement**, and it is the
same `W`. Checked, not assumed: Fable's `f(s) = lam_inf s + (1-lam_inf)s^2` is
character-for-character our `f(z) = (2z + (q^2-1)z^2)/(q^2+1)` (sympy), and its
`varphi(u) = lim f^oT(1 - u M^-T)` agrees with our
`phi(s) = lim f^ok(exp(-s/m^k))` to **1e-20** at `u = 1e-3 .. 1e8`, both q. The
two seeds are two approximants of the same Poincare function. Its per-edge rule
`(3/5,1/5,1/5)` is consistent with our `gate_weights(2) = (0.9, 0.1)`: Fable's
row-1 form `2cx(1-x)+r` needs `r = (q-1)^2/(2(q^2+1))`, and our
`r = (1-2c)/2` is that expression identically.

**Both spellings of the underflow trap were guarded.** `varphi` has exactly the
shape that bit me in T20b — `f(1) = 1` is a fixed point and the seed rounds to
1 — so I asserted `E[W] = 1` on Fable's form as well as ours before comparing
anything. Both return 1.0.

### The conjugacy is real, and the identity offered as its evidence is vacuous

All three quadratics conjugate to `w -> w^2 + c^2` with `c = q/(q^2+1)`, which
is `shared/kernels.py::gate_coefficient`. Verified symbolically, all three rows,
residual identically 0, and `s=1 |-> w_+ = m/2`.

**But `lam_inf * Lambda_+ = 4c^2` is Vieta.** For `w^2+k` the fixed points
multiply to `k` and the multipliers are `2w_pm`, so `lam*m = 4k` for *every*
quadratic. It is satisfied by the whole one-parameter family and has not checked
which member you are holding — the manager's warning, landing exactly on the
piece of evidence the document leads with. The content is that the *same* `k`
serves all three constructions, and that is `lem:pgfconjugacy`, already ours.

Same shape for `tau = beta`: `tau = ln(1/p_1)/ln m` equals `alpha` *because*
`p_1 = lam_inf`, which is `lem:pgfconjugacy`'s marginality and is the hypothesis
of `prop:resonance`. So it restates the resonance rather than corroborating it.
I measured it anyway in the one form that is not circular — the log-log slope of
`phi` at large `s`, exponent read off rather than assumed: `alpha` to 1.3e-11
(q=2), 1.9e-7 (q=3), the q=3 residual being the 1.78e-6 oscillation at the right
size.

### What the document was right about, and it is now a proved lemma

`h := chi o phi` satisfies `h(ms) = lam h(s)` **exactly** — one line from the
two functional equations — so `h(s)s^alpha` is exactly 1-periodic; matching
`s -> 0` identifies it with `C_chi` and matching `s -> infty` gives
`phi(s) ~ s^-alpha C_chi(log_m s)`. That **proves** T20b's ten-digit
`C_kappa`-vs-`phi`-tail agreement, which I had only measured, and it says why
two objects with no reason to agree do.

Verified two ways beyond the mean, because a mean-only check is satisfied by
every pair with that mean:

- **phase-locked**, ten phases per period, half-period shift as discriminator:
  aligned 1.2e-13, shifted 1.78e-6, oscillation 1.78e-6 (q=3). 1.5e7 of dynamic
  range. q=2 is weaker (4.0e-12 vs 9.5e-11, ~23x) because the oscillation there
  is nearly at the floor.
- **exact, not asymptotic**: `h(s)s^alpha` agrees at `s, ms, m^2s, m^3s` to
  5e-16 at `s = 0.05, 0.5, 2, 7, 40` — moderate `s`, where neither asymptotic
  is in force.

### Where it is wrong, and both errors are in the same bullet

1. **The sign on `W`.** Fable: the time shift `Delta = log_m W` multiplies the
   Koenigs displacement by `lam_inf^{-Delta} = W^{+beta}`. It is
   `lam_inf^{+Delta} = W^{-alpha}`: being *ahead* on an orbit along which
   `Lambda` *decreases* multiplies by `lam_inf^{+Delta}`. Cross-checked by the
   effective-initial-condition route (`delta_0 ~ W/N` not `1/N`). The sign is
   the whole of `prop:resonance`: `E[W^-alpha] = infty` gives an amplitude
   linear in depth, `E[W^+alpha] < infty` gives a constant. **And the document
   contradicts itself here** — its own §2(c) states `E[W^-beta] = infinity`.
2. **"the moments the l^1 readout needs are finite".** `lem:readoutscale`: every
   saturating readout needs the same divergent `E[W^-alpha]`; the readout enters
   only through `ln L`, i.e. the origin. The chi^2 diagonal and the kappa
   amplitude *are* different objects, but not for the reason offered. Right
   conclusion, wrong reason, and the wrong reason is the load-bearing one.

Also corrected: "the C_kappa oscillation and W's log-periodic tail modulation
are the same 1-periodic function seen from two frames". Same period, same
Fourier support, **different function**: residue matching gives
`pi_k = Gamma(alpha+1+2 pi i k/ln m) Q_k`, and at q=3 that amplifies by 1.5e4 —
W's left tail wobbles 1.4% peak-to-peak where `phi`'s modulation is 9e-7. So
`sec:koenigsboundary`'s "write the row as a pure power, oscillation <= 1e-10"
is a statement about `Pi` and does **not** transfer to anything governed by `Q`.
Measured `|pi_2/pi_0| = 1e-14`, i.e. at the floor, so the k=1 factor is the
whole correction.

### The falsifiable target: refused, with the reason and the numbers

`kappa := A/A_fluid = (a tau + b)^2` (`prop:resonance`). It is a function of
depth. Over `n >= 256` — where a constant fit returns 20.145 and so reproduces
the family's 20.0876 — the derived amplitude ranges 17.0 .. 86.7. And
`kappa_exact(n)` diverges like `e^{1.15n}` (`rem:epsfirstdiverges`). **So no
parameter-free functional of `phi` can equal 20.0876, and one that did would be
evidence of a fresh constant.** I did not produce a formula.

Ran the specific candidate anyway, because a number refutes better than an
argument. `E[W^2alpha] = 2.7384439 / 2.4623949` at q=2/3 against 20.0876 / 15.9;
times the width `sqrt(2 pi (q^2-1))`, 11.889 / 17.458. The bare moment falls
with q as kappa does but by 11% against kappa's 26%; the width-normalised one
rises, wrong direction outright.

**The well-posed half of the target was already met and I should say so plainly
rather than only refusing**: `a = C_chi ln m / Gamma(alpha)` with
`C_chi = lim s^alpha phi(s)/Gamma(alpha+1)` *is* an explicit functional of
`phi`, no free parameters, two q, ten digits. The open item is `b`'s finite-n
approach, exactly as at the end of T20b. The obstruction has not moved.

### Traps, with what caught them

- **My first Mellin continuation returned `E[W^2] = -1.8e31`.** Putting the
  `[0,1]` piece under `mp.quad` on the subtracted integrand `phi(u) - sum
  mu_j(-u)^j/j!` loses every digit at 30 dps near `u = 1e-8`, where the true
  remainder is 1e-32 and the terms are O(1). Caught by the gate that the
  continuation must reproduce the exact integer-moment recursion when evaluated
  a hair off an integer. The fix is to do that piece analytically: the whole
  alternating sum `sum_j (-1)^j mu_j/(j!(z+j))`, no quadrature at all.
  *A continuation is worth exactly the gate you put on it*, and the gate that
  worked was the one comparing against an object built a different way.
- I nearly reported the mean-only `C` agreement as confirmation of
  `lem:twoframes`. It is not: it fixes one Fourier coefficient of a function.
  The phase-locked version is the check with teeth, and the half-period shift is
  what makes it a check at all.

### Not done

- `Q`, W's left-tail modulation, is **predicted** at 1.4% peak-to-peak (q=3)
  via `eq:gammafactor` and is **not measured**. That is a genuine open
  prediction and the cheapest remaining falsification of `lem:twoframes`.
- Fable's §1 and §2 (mixed-sector Prop A', the chi^2/relative_strong route) are
  the family agent's; I checked only §2(c) and §3 and only where they touch
  `theory/`.

---

## T22 — the eps-scaling of the strong additive depth (2026-08-31)

Deliverable: `theory/epsilon_scaling.tex`, standalone, three parts as asked.
This section is the working: what I tried, what failed, and the arithmetic that
did not make it into the .tex.

### The thing that made it work: change coordinate

The residual table was handed to me as depths. I spent the first pass fitting
depth models and got the same indecisive answer everybody else got. The move
that settled it is one line:

    sqrt(kappa)(n,eps) = eps / ( sqrt(A_fluid(n)/2pi) * lamstar(n)^T_exact )

No fitting. A depth residual is `-ln(sqrt kappa)/ln(1/lam*)` plus a constant, so
the depth coordinate is the **logarithm** of the quantity the candidate models
disagree about, and a log crushes exactly the difference you are trying to see.
In the amplitude coordinate `sqrt kappa` is affine in `tau_1` to 0.28% of range
over nine decades and three n. That is `prop:resonance` read directly, on the
object it is a statement about.

Generalisable and now in the .tex as `sec:coordinate` + `rem:diagnostic`.

### Dead ends, in order

1. **One-parameter fit with the derived `a = 0.663855` fixed.** rms 0.31, max
   0.69 layers — bad, and I nearly concluded the resonance model was wrong.
   It is not: with `a` fixed, the single free `b'` has to set both the shape and
   the offset, and it cannot. The shape is governed by `b'` alone and the offset
   by `ln a`; they are different jobs. Freeing both: rms 0.073 joint, 0.004 per n.
   *A two-parameter model whose parameters do different jobs cannot be tested by
   fixing one of them.*
2. **"The closure is missing the notion's factor 2."** `additive_error` returns
   `2.0*max(TVD)` and `erf(0.5 sqrt(D/2))` is the TVD of two Gaussians, not
   twice it, so this is the first explanation anyone reaches for and it is what
   I believed for about twenty minutes. **Refuted** by the same-sign weak row:
   same closure, same normalisation, zero free parameters, and the recorded
   `additive_weak` at n=8 matches the no-2 amplitude (1.586 measured vs 1.658
   predicted; with a 2 it would be 3.316). The 2 is already absorbed in how `A`
   is defined and cannot be spent twice. Recorded in the .tex as a refutation
   because it will be re-proposed.
3. **`P = P @ M.T`**, as the note I was given describes the readout. Wrong by a
   transpose: the gate against `all_notions.json` fails by 21x to 474x. With
   `P = P @ M` it reproduces 1.656e-13 at n=8, exactly the figure quoted. Almost
   certainly the code says `M.T @ P` on a column vector, which is the same thing;
   the note transcribed it into the wrong side. Flagged in the .tex.

### Arithmetic not in the .tex

- My pipeline reproduces the two ad-hoc fits to the digit (`a - b ln k`:
  0.0247/0.0435; `a + b r^k`: 0.0256/0.0422 at n=4096). That is the gate that my
  reconstruction of `T_exact` from the residual table is faithful, and it is why
  the model-comparison table is apples to apples.
- `Lambda` by the product formula reproduces `C_kappa` = 35.347 (q=2) and
  5991.80 (q=3) with the expected 1/n approach, so the linearizer machinery in
  my scripts is the document's.
- Fitted saturating model in the AMPLITUDE coordinate: maxdev 0.44 against
  linear's 0.078, i.e. 6x. I did **not** put that in the .tex as the model
  comparison, because least squares in two coordinates is two different
  weightings and the comparison would be unfair. The fair table (everything
  fitted in layers) is the one in the document and it says the same thing for a
  reason that survives the objection.
- Plateau limit at fixed n: `-ln kappa_exact(n)/(2 ln(1/lam*))` with
  `kappa_exact ~ e^{1.15n}` is `-0.63 n` layers. At n=256 that is -162, against
  the fitted convergent model's claimed limit -3.483. The fitted limit is a
  property of the window; neither ad-hoc model is asymptotically right.

### Not done

- Everything is q=2. The mechanism's discriminating prediction is at q=3
  (`a = 0.930531` vs `0.663855`, factor 1.4) and the residual table does not
  exist there. Until it does, every [V] in `epsilon_scaling.tex` is a q=2 [V].
- The factor 1.977 between measured and derived `a`. Localised, in the .tex, to
  a disagreement between two *measurements* (T20's l^1 slope 0.6614, doubled, is
  1.3228 against my 1.3125 — 0.8%), not to the derivation of `a` from `C`. I did
  not open the T20 measurement code. Second candidate, untested: the subdominant
  doublet of `rem:resonancedoublet` — a parity-blind mean-map derivation would
  account for one member and the measurement sees both. Attractive, unverified,
  and exactly the shape of a plausible mechanism attached to a right number, so
  it is in the .tex as [I] and nothing rests on it.
- The 2n-state chain in 50-digit arithmetic would move the readout floor from
  4e-13 to ~1e-47 and make the eps-scaling *observable* rather than derived. It
  is seconds of compute at n=256 and I did not do it.

---

## T24 — verifying the T23 zero-parameter row (2026-08-31)

Conclusions are in `theory/epsilon_scaling.tex` (sec:retractions, sec:units,
sec:gauge, sec:slopeD, sec:zerohonest, sec:samesign). This is only the part
that went nowhere or went wrong on the way, kept so it is not re-derived.

**Two wrong guesses of mine, both corrected by measuring instead of arguing.**

1. *The G3 floor sign.* I predicted the raw gauge's round-off floor is a
   POSITIVE additive bias (positive-part / absolute-value sums pick up
   |round-off|), so the raw route should cross eps late, T_exact too large,
   residual too negative — and therefore that Fable's attribution of the
   n=4096/1e-9 cell had the sign backwards. Measured: the raw-minus-clean
   absolute residual at n=4096 is **-2.42e-12 at T=50** and +2.4e-12 at T=60.
   It is a fixed round-off VECTOR whose contribution to sum|P-Pi| takes the
   sign of its overlap with the true deviation's sign pattern, and that overlap
   flips with T. So the bias is not one-signed and the naive argument has no
   content. Fable's attribution is right; I confirmed it by running T22's own
   route rather than by reasoning about it.

2. *Why n=8 lied about the same-sign factor 2.* My first diagnosis was "the
   n=8 amplitude fit is meaningless — the rate is 6% off lambda_*, so a
   30-layer back-extrapolation is worthless." **Wrong.** The n=8 fit is clean:
   its rate 0.573610 is that chain's own lambda_1 to six digits. lambda_*(8) =
   0.5429 is what is wrong at n=8, not the fit — and using lambda_* as the
   rate is what produced my garbage first pass (ratio 18.8, which is just
   (0.5736/0.5429)^54). Fable's diagnosis is the correct one and is now in
   rem:n8lied: what is not asymptotic at n=8 is the amplitude's CONTENT
   (interior Koenigs value only 47.9% built), and 0.479 x 2 = 0.958 is the
   coincidence. Lesson kept: when a small-n amplitude disagrees, check whether
   the asymptotic RATE or the asymptotic AMPLITUDE is the thing not yet in
   force; they fail at different n and the diagnosis differs.

**Dead end.** I tried to extend the mpmath control (G1) to n=1024/4096 by a
double-double compensated matvec in numpy. Abandoned on cost: an 8192^2 dd
matvec over ~130 steps is well past the 120 s cap, and the numpy-loop form is
worse. Replaced by the round-off-INJECTION test (inject iid relative noise eta
per step, check the crossing shift is linear in eta and extrapolate to
eta = eps_mach). That is cheap at every n, reaches n=4096 and eps=1e-30, and
answers the actual question (is there non-normal amplification with n?) rather
than the proxy. Scripts in the session scratchpad; the numbers are in sec:gauge.

**Not checked, and flagged as such in the document.** Fable's mechanism for the
same-sign mode (E_pi|u_1| sqrt(2pi) -> 2, corr(u_1, (w-mu)/sigma) -> -1). The
amplitude ratio is measured directly, so nothing in sec:samesign rests on it.

---

## T23 — the Gram step, the S_n reduction, and the general-h (j,i) chain

Three proofs written. Where they landed:

- `theory/convergence_reductions.tex` §`sec:gramcollapse` (new, after
  `sec:a1ppkernel`): `lem:gramcollapse`, `cor:gramgaterule`,
  `rem:rowvsglobal`, `rem:witnessreconciled`, `rem:witnesssamesign`.
- `theory/convergence_reductions.tex` §`sec:lumped`: `lem:equivariance`,
  inserted immediately after the unproved `(b)` it proves. `(S1)` and `(d)`
  now cite it.
- `sec:relstrong` (c) and `sec:relweak` (c) now cite `cor:gramgaterule`;
  the A1'' assumption section gains a "what it buys, exactly" bullet.

### The symmetrisation check the Manager asked me to check rather than reproduce

**It holds, and it holds identically rather than up to a constant.** With
`S_T = D^{1/2} K_Delta D^{-1/2}` the matrix of `Delta_T` in the orthonormal
commutant basis, and `u_T = K_Delta / pi`, the relation is

    u_T|_C  =  Z_C * D^{-1/2} S_T|_C D^{-1/2},

a symmetric congruence by an invertible diagonal. So `u_T` — the array
`shared/notions.py::pair_functional` actually forms, `|K/H - 1|` before the
`abs` — is ITSELF the Gram matrix, not a reweighting of one. In the
Cauchy--Schwarz step the prefactor `sqrt(t_b t_a)/Z_C` appears on both sides and
cancels. Had it not, the equality would have degraded to a bound carrying
`max sqrt(t_b t_a)/min(...) = 3^n` at q=2, i.e. to nothing.

Checked without going through the gauge at all (`scratchpad/ucheck.py`): `u_T`
built as `(K-H)/H` from the shipped kernels is symmetric to 5.5e-12, has
`lam_min >= -3.5e-10`, `min_b u(b,b) >= -2.7e-15`, and
`|u(b,a)| - sqrt(u_bb u_aa) <= +1.5e-11`. PM, both sectors, q=2,3, n=6,8,
T=1..12. The drift with n is the `e^{Theta(n)}` gauge conditioning.

### What I got wrong in the inherited numbers, and it is one row of a table

The auditor's witness table (`_agents/correctness-auditor/notes.md` ~l.1630)
records **witness same-sign `lam_min = +8.605e-2` (PSD)**. Re-measured: the
same-sign sector has TWO parity blocks and +8.605e-2 is the TOP eigenvalue of
one of them. Blocks: parity 0 (labels 00,11) `{0, +8.605e-2}` PSD; parity 1
(labels 01,10) `{-7.855e-2, 0}` NOT PSD. So the witness same-sign sector is not
PSD either, and its ratio is 1.00 anyway — an instance of
`rem:collapse_nonnec`, not of a two-directional detector. The table's
conclusion that `eigvalsh` "separates every case anyone has met, in both
directions" is withdrawn in `rem:witnesssamesign`.

Worse, the surviving case is **vacuous**: that non-PSD block is 2x2 with equal
weights, so `u = [[2a-1, 1-2a],[1-2a, 2a-1]]` has constant modulus and
pairmax = diagmax identically, for every ensemble. Nothing could have made it
fail. The witness has therefore never tested the same-sign collapse against a
negative eigenvalue at all.

Positive control that DOES work (`scratchpad/wit3.py`): project the single
negative eigenvalue out of the witness's mixed `Delta` and re-propagate —
4.84/1.00/5.10/1.00/4.63/1.00 becomes 1.00 at every T=1..6. The mechanism is
confirmed by deletion, not by inference.

### The general-h (j,i) chain: it generalises, and the transition law is explicit

PM-specific, so it does NOT go in `theory/`. It belongs in
`families/perfect_matching/theory.tex`, which I must not edit today (Iggy and
William are live there). Sent to Iggy; recorded here so it is not lost.

Correctness is `lem:equivariance`(3): `Stab_{S_n}(b) = S_h x S_{n-h}` orbits are
strongly lumpable because the layer measure is `S_n`-invariant, and `(h,0)` is
the singleton `{b}`, so `M^T[(h,0),(h,0)] = K^T(b,b)` with no multiplicity.

The explicit kernel. Blocks `A = supp(a) & S` (size j), `B = supp(a) \ S` (i),
`C = S \ supp(a)` (h-j), `D = rest` (n-h-i), `S = supp(b)`. For a uniform
perfect matching the four-block pairing profile `m` (six cross counts `m_uv`,
`u<v`, plus within-block counts `k_u = r_u/2`) has

    N(m) = prod_u size_u! / ( prod_{u<v} m_uv! * prod_u 2^{k_u} k_u! ),
    P(m) = N(m)/(n-1)!!

**The transition depends on the profile only through three numbers**, not six:

    t2 = k_A + m_AC     touched edges with BOTH ends in S
    t1 = m_AB + m_AD + m_BC    touched edges with ONE end in S
    t0 = k_B + m_BD     touched edges with NEITHER end in S

(an edge is touched iff at least one end is in `A u B`; edges inside `C u D` are
fixed by the mixed edge kernel). Per touched edge, with `w0 = (q^2-1)/(q^2+1)`,
`w1 = 1/(q^2+1)`, `w0 + 2 w1 = 1`, the `(dj, di)` law is

    t2-type: (2,0) w.p. w0 ; (1,0) w.p. 2 w1
    t1-type: (1,1) w.p. w0 ; (1,0) w.p. w1 ; (0,1) w.p. w1
    t0-type: (0,2) w.p. w0 ; (0,1) w.p. 2 w1

and `(j',i')` is the independent sum. States `(h+1)(n-h+1) = O(n^2)`.
`h=1` reproduces `mixed_chain.py`'s `(k,s)` under `(j,i) = (s, k-s)`: `t2 = 0`
always (S has one site), `t1 = 1` when `j=1`, and `t0` is `cross_pair_law`.

Gated (`scratchpad/ji.py`, ~60 s): against the full `2^n` mixed kernel at
n=6,8, q=2,3, EVERY h=1..n-1, and n=10, q=2,3, h=1,2,3,n/2 —
strong-lumpability residual <= 3.1e-16, closed-form vs empirical lumped kernel
<= 3.1e-16, `max_T |M^T[(h,0),(h,0)] - K^T(b,b)| <= 3.1e-16` over T=1..12, row
sums to 6.7e-16, and detailed balance against
`Pi[(j,i)] ~ C(h,j) C(n-h,i) (q^2-1)^{j+i}` to 2.8e-17 — so the chain is
reversible and the ratio gauge propagates in the function direction, same as
`mixed_chain.py`.

**What I could not prove.** Nothing new is claimed about WHICH label is
extremal. `lem:equivariance` reduces that max from `2^n` to `n+1` exactly and
says nothing about where it lands; the `h=1` claim remains a measurement with a
range, and the auditor's Rayleigh ceiling for it is loose by a factor of order
`n` (recorded above, do not re-derive).

### T23b — Adam is right twice, and my "strengthening" was a confounded experiment

**Retracted: the deletion experiment in `rem:witnessreconciled`.** I reported
that projecting the single NEGATIVE eigenvalue out of the witness's mixed
`Delta` restores ratio 1.00 at every T=1..6, and offered it as "confirmed by
deletion, not by inference". Adam (F53): deleting the POSITIVE one does the same.
Re-run side by side (`scratchpad/rank.py`), and he is right:

    full          : 4.8352 / 1.0000 / 5.1029 / 1.0000 / 4.6275 / 1.0000
    NEGATIVE gone : 1.0000 / 1.0000 / 1.0000 / 1.0000 / 1.0000 / 1.0000
    POSITIVE gone : 1.0000 / 1.0000 / 1.0000 / 1.0000 / 1.0000 / 1.0000

Mixed `u` has rank 2; either deletion leaves rank one; rank one collapses
whatever the sign. **The experiment measured the rank it destroyed, not the sign
it removed.** The conclusion is unaffected -- the even-T restoration at fixed
ensemble is the argument, and it holds rank at 2 while varying only the parity
of T -- but the sentence claiming a stronger kind of evidence was wrong and is
withdrawn in the document.

*Why I made it.* I designed the experiment to confirm a hypothesis I already
believed, and never asked what ELSE the manipulation changed. The repo's own
standing question ("what would have to change for this to fail?") is written for
checks; it applies to experiments too, in the form **"what else did I vary?"**.
A one-line control -- do the opposite deletion -- would have caught it, and cost
nothing.

**Corrected: `rem:witnesssamesign`'s vacuity argument.** I argued the
equal-weight 2x2 block is vacuous by constant modulus, and inferred that the 9/1
block (whose `u` is NOT constant modulus) was the non-vacuous one. Wrong in both
halves. The right reason is rank, and it covers both blocks:

`lem:rankone` + `cor:twostate` (both now in the document): row-stochasticity
gives `S_{K^T} v = v` for `v = sqrt(t)/sqrt(Z)`, and A7 gives
`S_Haar = v v^T`, so `S_Delta v = 0` and `rank u <= |C| - 1`. A 2-state class
therefore has rank-one `u`, and a symmetric rank-one `u = c f f^T` satisfies
`|u(b,a)| = |c||f_b||f_a| <= max_c |u(c,c)|` **for either sign of c**. A6 is
free there too (every 2-state chain is reversible). Zero margin, measured:
`0.086050 = sqrt(0.009561 x 0.774454)` to 2.9e-16.

Consequence I had not drawn: **`rem:collapse_nonnec`'s evidence was the same
vacuity**, so it was resting on nothing. Replaced (see below).

**Reproduced independently: Adam's n=3 COE control (F54).** I wrote my own
n-site same-sign label kernel from per-site invariant theory
(`scratchpad/coe.py`), gated it against `tests/witness.py` at n=2 to 8e-16, then
ran n=3:

| gate | asym(S) | lam_min | same-sign pair/diag T=1..8 |
|---|---|---|---|
| generic (non-symmetric), seed 7 | 1.3e-1 | -0.0729 | 2.6117/1.0000/3.9269/1.0000/2.4172/1.2959/1.5801/1.8288 |
| COE `G=UU^T`, seed 101 | 1.7e-16 | -0.1382 | 1.0000/1.0000/1.0000/1.0000/**1.1347**/1.0000/**1.0550**/1.0000 |

Both rows match his to every digit he printed. Over 30 COE gates: 8 fail at odd
T; **even T is 1.000000000000 at every gate and depth**, with blocks 4x4 and
rank(u)=3, so it could have failed. First non-vacuous confirmation of
`lem:palindrome`(2) in the repo.

**One number I could not reproduce and did not adopt.** He reports the worst odd
ratio over 30 COE gates as `5.32x`; I get **`4.3287`** over seeds 0..29 with my
own gate construction. Almost certainly a different gate sample (his seeds/RNG
are not mine), not a disagreement about anything structural -- the count, 8 of
30, matches exactly. The document quotes MY number with MY range. Do not merge
the two.

**New evidence for `rem:collapse_nonnec`**, replacing the vacuous n=2 line: over
the same 30 COE gates the one-layer `lam_min` is negative for ALL of them
(range [-0.1237, -0.0030]), so A1'' fails at every odd T; and the collapse
**holds for 22 and fails for 8**. Same hypothesis violated, both outcomes
realised, at a rank where either was possible. That is what
sufficient-but-not-necessary should look like.

---

## T28 log — path weak amplitudes (working detail, dead ends, and the draft
## PATTERN bullet the Manager asked me not to install)

**Route taken.** Rebuilt the kernel from the projector argument first (30 min,
and it paid for itself: it fixed `c = q/(q^2+1)` independently and it is what
lets me say the eigenvector theorem is confirmed rather than reproduced). Then
the Ising reduction, then the lattice sum in closed form, then the char.\ fn.

**Dead end 1 — the KMS inverse.** First attempt at `sum phi_j phi_l rho^|j-l|`
went through the tridiagonal inverse of the Kac--Murdock--Szego matrix, on the
grounds that `sin(pi m/n)` is a Dirichlet eigenvector of the tridiagonal. It is
not an eigenvector of the *inverse* because the two boundary rows differ, and
the correction terms are exactly the ones that matter. Abandoned for solving
the recurrence directly with the ansatz `g(m) = kappa sin(theta m) + A rho^m +
B rho^{n-m}`, which is four lines and exact. Keep the ansatz, not the inverse.

**Dead end 2 — Monte Carlo for `E|u_1|`.** Forward-backward sampling of the
Ising chain would need `~1e8` samples for the `1/n` coefficient at `n = 256`.
Replaced by `E|X| = (2/pi) int_0^inf (1 - Re psi(t))/t^2 dt` with `psi` a
transfer-matrix product: exact up to quadrature, `~1e-8` relative, and it made
the coefficient check possible at all. The first version looped in Python over
`t` and blew the 120 s cap at `n = 12`; vectorising over `t` (shape `(M,2)`)
took it to `n = 512`. **The `1/T` tail term is not optional** — dropping it is a
`0.2%` error at `X = 400`, which is the size of the effect being measured.

**A false alarm worth recording.** Direct brute-force `kappa_4` at `n <= 16`
gives `-60.6` against the predicted `C_4 = -78` at `q = 2` and reads like a
refutation (22% off). It is not: the deficit is `O(1/n)` on top of an `O(n)`
quantity and the approach is slow. Confirmed by the transfer-matrix `cgf` at
`n = 512` (`-77.979`), and independently by the `E|u_1|` residual scaling as
`n^-2` rather than `n^-1` over four doublings. **Reading a slowly converging
`O(n)` cumulant at `n <= 16` and calling it a constant is the same error shape
as fitting inside an elbow.**

**The `exp log` hazard did not bite, and here is why.** At `k = 1` every
`sin(pi(j+1)/n) > 0`, so nothing in the norm or the argmax ever takes the
absolute value of a sign-alternating quantity. It *would* bite at `k >= 2`, and
the place it would bite is the argmax, not the norm — the norm is quadratic and
sign-blind. Recorded as `rem:argmaxsign` rather than as a numerics note,
because it is a mathematical error and not an arithmetic one.

### Draft `PATTERN` bullet 21b — NOT installed (the file is frozen this pass)

> **21b. The amplitude is a ratio: pointwise numerator, class-wide
> denominator.** A closed form for `u_1` arrives unnormalised, so
> `c_1(b) = f(b)^2 / E_pi[f^2]` and *all* of the `n`-dependence sits in a sum
> over the whole class — an exact eigenvector shortens that sum by nothing.
> Where the class has a coordinate that is a bijection **onto** a product set,
> `pi` is a Markov field in it, and `f` is affine in it, every moment,
> `max_b|f|`, its argmax and `E_pi|f|` are `O(n)` transfer-matrix objects
> (`sec:labelsum`); the offset in `f` is then forced by `E_pi[f] = 0`
> (`lem:zeromean`) and the argmax is `sgn(phi_j)`, single-signed only at the top
> mode. `E_pi|f|` is a **distributional** claim, not a moment: its Gaussian
> value carries a `-gamma_2/24` correction and errs low (`lem:kurtosisratio`).
> **Done when** the leading term and one correction are checked against the
> exact ratio at three `n` and three `q`, and the *relative* remainder scales at
> the predicted power of `n` — a tolerance passes on a wrong correction, a
> scaling does not.

---

## T-prism-1 (2026-09-02). Prism rung-transfer-matrix attempt: dead end at
rank 1, recorded here per two-tier discipline (conclusions are in
`families/graphs/prism/theory_transfer_matrix.tex`).

Task PATTERN.md 13-19: generalise `graphs/cycle`'s closed-form `lambda_1(n,q)`
to `graphs/prism` (`Y_m = C_m x K_2`) via an `m`-rung transfer matrix, 4-state
alphabet `(a_i, a_{m+i})` per rung. Two things checked out and one did not.

**What worked**: weight-parity conservation generalises trivially (the
argument is per-edge and graph-independent — never used connectivity, so of
course the rung structure adds nothing to it). The ring-swap involution
(`Aut(Y_m)`'s extra `Z_2` factor beyond `D_m`) commutes with the layer kernel
and the dominant eigenvector is an exact `+1` eigenvector of it, checked to
`1e-15` at `n=6,8,10`.

**What failed, and why it matters**: the natural next step — that
swap-symmetry collapses the per-rung alphabet enough that `u_1` is a function
of the coarse rung-difference variable `d_i = a_i XOR a_{m+i}` alone, hence a
rank-1 object in a scalar transfer matrix, mirroring the cycle's single
domain-wall sine profile — is FALSE. Grouping `n=6` even-parity labels by
their `d`-pattern shows `u_1`'s within-group spread is 34-100% of its total
range (table in the `.tex`). So swap-symmetry buys a factor of 2, not the
collapse to a scalar the ansatz needed; a genuine 2-band (at least)
per-rung structure survives. I did not find the further reduction in the
time budgeted (LOW effort task) and did not force one — a `4x4` (or smaller)
transfer eigenproblem was set up conceptually but never solved in closed
form, because the ansatz that would have made it tractable (rank-1 in a
scalar coordinate) is the thing that's false.

**Numerics instead**: `n(1-lambda_1)` at `q=2`, `n=6..16` (dense to `n=10`,
matrix-free ARPACK via `shared.kernels.apply_layer` as a `LinearOperator`
beyond that — machine has no numpy on the default `python3`, used
`/opt/miniconda3/bin/python3`): `0.7811, 0.7890, 0.7890, 0.7881, 0.7874,
0.7868`. Not monotone (rises to a plateau at `n=8,10`, then falls), and two
natural closed-form guesses both fail it: `a(2) = 2 a_cycle(2) = 0.8` is
close at `q=2` (2%) but wrong by 17% at `q=3` (predicts 1.6, measures
1.32-1.33 at `n=10,12`, not shrinking) — a coincidence, not a law. A plain
`a + b/n^2` fit (the cycle's own correction order) is internally
inconsistent across the last three points (`b=0.41` vs `0.53`, 30% apart).
**No `a(q)` is asserted.** The second cluster of eigenvalues below `lambda_1`
comes in EXACT real degenerate pairs at every `n` tested (not complex
conjugates — checked before discarding the imaginary part), consistent with
a two-band dispersion; whether that pairing is what's aliasing the
`n(1-lambda_1)` sequence into non-monotonicity is unexamined.

**Handover, if anyone picks this back up**: the right next move is probably
not more rung-transfer-matrix algebra but a direct check of whether `u_1`
is a bilinear (pair-of-domain-walls) object like the cycle's `eq:evec`, built
separately on the outer and inner rings plus a rung-coupling term — i.e. try
the cycle's own two-body ansatz (not a single-mode one) on each ring and see
if a swap-symmetrised combination of the two matches `u_1` pointwise before
trying to resolve the 2-band problem abstractly. That was not attempted here
for lack of budget, not because it looks wrong.

---

## T29 (2026-09-03). `theory/lightcone.tex` — dead ends and things tried and dropped

**The task.** User reported a lightcone-argument result (recorded `[GUARD]`,
verbatim, at the top of the new file) and asked for the `edge_averaged`
version of the existing worst-case bound in `lightcone_lower_bound_tight.tex`
(fixed graph-metric ball, arbitrary schedule) --- the new content needed is
that `LAYER_RULE=edge_averaged` fires one *random* edge per layer, so the
realized lightcone is typically much smaller than the metric ball, and a
tighter, probabilistic statement should be extractable.

**What I tried and dropped: bounding `P[graph fully covered]` directly.**
The natural-looking target is `q_T := P[R_T(x) != V]`. A union-bound event
"some site `y != x` is untouched" looked like the right fixed (`H`-independent)
test event to plug into the trace-distance/TVD machinery. It is *not*: that
event equals `{x(T) != V}` (support not everything), and its Haar-reference
probability `pi({y : y != V})` -> 1 exponentially fast in `n` (a Haar-typical
label misses ~`1/q^2` of all sites already). So the test has *zero*
asymptotic separation power --- both the ensemble row and the Haar reference
put mass ~1 on it for large `n`. This is why the theorem is stated per fixed
witness set `S` (`thm:edgeavg`) rather than as a bound on `q_T`: `p_y(T) <=
q_T` is the only relation available, `rem:coverage` states it and does not try
to invert it. Do not re-attempt the union-bound route without a genuinely
different test statistic (a coupling argument over the witness set, not the
"some site anywhere" event).

**What I tried and dropped: mean-field boundary growth for the tree.** The
same `sum |E|/delta(s)` mean-field estimator used for cycle/complete/
star/expander/ladder does *not* apply cleanly to a tree: growing outward
from the root, `delta(radius r)` is the number of tree edges leaving the first
`r` levels, which is exponentially large in `r` for a balanced binary tree
(each covered leaf contributes an outgoing edge), not the small/bounded
`delta` the other rows have. So instead of running the boundary-growth sum,
`lightcone.tex` uses a cruder "worst single path" estimate (need each of
`D=log2 n` *specific* edges on the root-to-farthest-leaf path to fire, each a
`Geom(1/|E|)` wait) to get `T/n -> c ln n`, `c=1/ln2`. This is flagged in the
document as a genuinely different (weaker) type of estimate from the other
five rows, not silently presented as the same formula with a different
`delta`. If someone wants a real mean-field number for the tree, the right
move is probably a level-by-level coupon-collector recursion (cover level
`r+1`'s `2^{r+1}`-edge boundary, then move to level `r+1`), not the naive sum
-- not attempted here for budget.

**Prism is flagged, not resolved** (`rem:prismopen` in the tex): the measured
`T/n` ratio to the *expander* heuristic (`ln n`) is flat across `n=6..20`
essentially identical to `random_regular`'s, while the ratio to the *ladder*
heuristic (`n/4`, which is the geometrically-motivated one given prism's
2026-09-02 reclassification as quasi-1D/local) falls sharply and in the wrong
direction for a genuine `Theta(n^2)` family. I did not chase this further; it
reads as evidence the epidemic heuristic's `delta(s)~3` guess for prism's
boundary is simply wrong (prism's rungs may give it an effectively larger,
`n`-growing boundary despite being planar), but I have not derived prism's
actual boundary structure and did not want to assert a corrected constant
without doing that work.

---

## T29b (2026-09-03). Correction to `rem:prismopen`, on the coordinator's flag

The earlier `rem:prismopen` compared prism's measured `T/n` at `n<=20` against
the *asymptotic* hand-derived forms (`ln n` and `n/4`) and read the mismatch
as prism behaving like an expander. Wrong comparison: the Monte Carlo
(`families/graphs/lightcone/`) shows prism's cover time is linear in `n`
(`R^2(n)=1.0000`, `n=6..128`), same scaling class as the cycle, but the
finite-`n` curve is far below any asymptotic extrapolation at `n<=20`
(worst-site cover/n only `4.59` at `n=16`, vs `n/4=4` — close by coincidence
at that one point, then diverging). Against its own finite-`n` MC value the
measured/MC ratio is `4.92 -> 3.60` over `n=6..16`, in step with cycle
(`4.91->3.90`), star and random_regular (`4.86->3.38`) — not anomalous.
Rewrote `rem:prismopen` accordingly, added a finite-`n`-vs-asymptotic caveat
to the epidemic section's lead paragraph, replaced the old predicted-vs-measured
table with one carrying the MC's own finite-`n` fit and ratio numbers, and
updated `sec:gap`'s summary ratio from the old (wrong-comparator) "5-6x" to
the MC-anchored "~3.4-4.9x, falling, common across four families; complete
2.5-2.75". Source: `families/graphs/lightcone/README.md` and
`results/lightcone_cover.json`.

---

## T-tree-1 (2026-09-03). `graphs/tree` rate attempt: dead ends

Assigned: attempt $\lambda_1(n,q)$ for `graphs/tree`'s label kernel; wrote up
what I have in `families/graphs/tree/theory_rate_attempt.tex` (not
`theory.tex`, which I was not permitted to edit and left as the empty
scaffold it was).

**Dead end 1 — naive real-space wall conservation.** Guessed the same-sign
edge kernel would conserve $w_e = a_i\oplus a_j$ on its own edge $e$ and only
move it to neighbours, mirroring `path`'s wall-hopping picture. Checked
directly against `shared.kernels.edge_kernel(q,'same')`: it DOES conserve
$w_e$ on its own edge exactly (rows 00/11 stay in {00,11}; rows 01/10 stay in
{01,10}) — so a wall literally never crosses the edge it sits on in this
coordinate. That's not a partial win, it kills the naive hopping picture
outright: movement, if any, has to come from the flip of the VALUE at $i$ or
$j$ propagating to a DIFFERENT edge, and that flip probability depends on
which value the pair agreed on ($f=r$ at $00$, $f=p$ at $11$), not a clean
Z2-symmetric wall rule. Concluded (write-up section 3) that path's
wall-hopping is a genuinely Fourier/character-space fact
(`wall_form.py`'s own derivation already says this — I just hadn't checked
whether it also held in real space, and it doesn't), so the tree analogue
needs the line-graph eigenproblem, not a direct generalization of
`sigma_j`. Did not attempt the line-graph eigenproblem itself this session —
flagged as the open item most likely to close it.

**Dead end 2 — two clean bottleneck constants, both rejected by data.**
Single-edge bottleneck ($1-2c=0.2$ at $q=2$, `path`'s own limit) and
root-degree-2 bottleneck ($2(1-2c)=0.4$, `cycle`'s own limit) bracket the
measured plateau ($\approx0.35$) but neither matches it — residuals $-0.15$
and $+0.05$ respectively, and the $+0.05$ gap does not visibly close from
$n=12$ to $n=21$ (rank8 data), so it isn't a slow-converging $0.4$ either.
No mechanism found that lands at $0.35$; the near-coincidence
$0.35=\tfrac75(1-2c)$ at $q=2$ is recorded ONLY as flagged-not-a-claim in the
write-up, per the standing rule against reporting unmechanized numerical
coincidences.

**What worked:** a from-scratch dense eigensolve at $n=3..10$ (scratchpad,
`shared.kernels.apply_row_transfer` on `ensemble.edges(n)`), gated against
the existing `rank8_maxsite_n{12,16..21}.json` data at $n\ge12$ — same
plateau, both independently. $n=3$ matches `path`'s exact $e_1$ formula
exactly (the $n=3$ tree literally IS the 3-site path), which is a clean
[VERIFIED] sanity check on the whole pipeline, not evidence about the tree
family past $n=3$.

---

## 2026-10-22 — hypercube gap theory (round after audit F-hc-16..18)

Conclusions are in `theory/gap_upper_bound.tex` and
`families/graphs/hypercube/theory_working_notes.tex` §`sec:hcgap`. Only the
side-roads are here.

**Why the product-measure forms undershoot at small m (F-hc-17), worked out
before writing it down.** The product measure nu is p_e pi_even + p_o pi_odd,
which is stationary for the *full* same-sign kernel. That kernel has a doubly
degenerate eigenvalue 1, so its "gap" is 0, and a nu-Rayleigh quotient bounds
nothing. Concretely, Var_nu f = p_e Var_e + p_o Var_o + p_e p_o (E_e f - E_o f)^2.
Without that last term the nu-quotient of each f would be a mediant of the two
class quotients, hence >= the slower class's gap. The between-class term breaks
even that: k = |a| has class means 0.82 vs 1.20 at n=4 (O(n 2^-n) in general),
and at m=2 the product V2a value 0.800 is below both class gaps. This is not a numerical
accident to be patched by m >= 4. It is the reason the product form is an
approximation and never a bound.

**Lower bound on the gap: not attempted beyond a sketch.** The obvious route
is Diaconis--Saloff-Coste comparison of Q_m against K_n. Write each K_n pair
move (swap if unequal, flip-both if equal) as a <= 3-step word of Q_m edge
moves along a bit-fixing path. The pair (i,k) with j between them works: for
(x,x,x), flip(j,k) then swap(i,j); for (x,xbar,x), swap(i,j) then flip(j,k).
Path length O(m) and edge congestion O(n) suggest a constant A = O(m^2), so
n(1-lambda_1) >= c/m^2. Not done, for two reasons. The moves have unequal
weights (1/10 vs 9/10 on flips), so the comparison constant needs the pi-weights
of every intermediate state. And K_n's own gap is known only numerically, from
the weight chain, so the result would be conditional on an import anyway.
Recorded as the route most likely to give *some* lower bound. No claim made.

**Checked and discarded:** reading the summary-table PM value lambda_* = 0.4 as
saturating the commuting-gate bound at finite n. At n = 4, 6, 8 the even-class
per-layer gap is 0.453, 0.416, 0.426, well below 0.6. The 0.4 is an n -> infinity
value with a large O(1/n) correction, so "saturates" is asymptotic only. The
shared doc says so.

## 2026-10-22 -- hypercube amplitudes (sec:hcamp), dead ends only

**Discarded: "trap band" reading of the n=16 mixed modes 3,4 (0.92388, 0.92327).**
Their n(1-lambda) = 1.218, 1.228 sits next to the single-zero escape rate 2 w0 = 6/5
(graph-independent on any regular graph: 0.6 x 2/n), so I read them as the k=0
trap mode detuned from a sub-6/5 bulk. The similarity check says otherwise: they
are the SECOND Stab(v)-visible modes of the odd/even same-sector classes, not
Aut-invariant (Aut-covariance formula gives 1e-20). Whether they approach the
top pair (D_pair 0.44 -> 0.25) is recorded as open in sec:hcamp, without the
trap story.

**Discarded: perturbative estimate that the b=0 amplitude ratio diverges.**
P_w K_Q P_w = K_K on weight functions (Dirichlet forms agree, thm:gbweight), so
alpha_j (lambda - lambda_j^K) = <(K_Q - K_K) u_j^K, h>. Counting the edge-count
fluctuation Var(N_11 | k) = (nm/2) p^2 (1-p)^2 gave ||h|| ~ m^{-1/2}, alpha_2 ~ 1/m,
and with u_2^K(0)/u_1^K(0) ~ 0.61 sqrt n a divergent correction sqrt(n)/m. Wrong
step: a smooth O(1/m) modulation of u_1^K has alpha_2 ~ 1/(m sqrt n) in the Hermite
basis, and the tail sum resums to the pointwise modulation. Net: ratio 1 + O(1/m)
IF the modulation is O(1/m) pointwise down to y=0, which is the unproved
pointwise statement. Kept in the tex only as "heuristic, unproved".

## 2026-10-22 hypercube F-hc-37: n=32 member L1 amplitude (dead end)
Wanted A_mem(32) on Q_m to turn b = delta A_mem / lambda into a number rather than the
2.07-2.34 range. The mixed top pair is M_n f_j with f_j Aut-invariant, so g_j is Aut-invariant
and E_pi|g_j| would live on Aut orbits. But M_n = m^{(x)n} does not lump to a sparse orbit
operator (dense orbit x orbit, or a 2^32 fast transform at ~32 GB), and there is no Aut-lumped
mixed chain in lumped_aut.py. Not pursued; the range uses n=8,16 member ratios and sqrt(theta ratio).
Also: the auditor's Q/K amplitude ratios 1.206/1.240 at n=16 came from Delta T * ln(1/lambda); evaluating
the rescaled K_n curve directly at Q's crossing gives 1.184/1.226 (the local log-slope is not ln lambda
in the b(T - T0) regime). Conclusion unchanged.

## 2026-10-23 hypercube ladder: per-shell splitting from linear density waves (dead end)
Tried to get delta_S/delta_0 at large m from the K_n tunnelling formula delta = 2 sqrt(pi_sh) dn |u_bulk(weight 2)|
with u_S ~ Y_S/sqrt(Var) (linear density wave). Trap_S escapes only through the m-k non-S directions,
and Y_S at a weight-2 (adjacent-pair) label is 2 chi_S(v)/sqrt(3n/16) against u_0 ~ sqrt(3n): predicts
delta_1/delta_0 ~ (1-1/m) 8/(3n) = 0.07 at n=32. Measured 0.37 (n=32), 0.50 (n=16). Wrong step: the
bulk modes' values at extremal labels are not the linear density wave (tilt / Hermite tail, PATTERN 18),
same failure as the b=0 amplitude. So q (the ladder's power of n in strong additive) is not derivable this
way; it stays [GUARD]. Also noted: the old "no Aut-lumped mixed chain" wall (2026-10-22 entry) is gone:
ladder_theory.py --stage aut_build builds it at n=32 from lumped_aut's even+odd reps (1,228,157 orbits,
83M nnz, ~160 s in 8 parts); A_mem(32) via eigsh on it is possible but the pair (delta 7.6e-8) needs
residuals below that. Not attempted.

## 2026-10-23 ladder revision for F-hc-50/51 (audit round)
Looked for a derived upper bound on the ladder's L1 effect. Got only Delta <= rho_h = L1(w_h)/L1(w_0)
(triangle inequality; the flip-set identity prop:hcsymlb(iv) gives the same ceiling, no better: using
sum sign(w0) w_h = 0, 2 sum_{opposed}|w_h| = L1(w_h)). Bounding rho_h itself: Cauchy-Schwarz on
L1(w_h) is useless (auditor), and per-momentum L1(w_S)/L1(w_0) has no handle. Not pursued further.
Side note: the auditor's "s-scan drifts toward linear" holds at n=16 T=205 (2.84 -> 1.65) but not at
T=100 (1.84 -> 2.51) or n=8 T=40 (1.53, 1.33, 2.30, 2.35). (iv) makes Delta(s) convex with slope -> rho_h,
so linear eventually is forced; at s ~ 1 the exponent is T-dependent. Recorded in the tex as "superlinear,
not a clean s^2". The regime threshold for q: I use q ln n >~ 1, i.e. log2 n >~ 2/ln(1+beta^2 x) (87 at
beta^2 = 0.094, 10 at beta = 1); the auditor's 43 is the same order with a different "much greater" convention.
