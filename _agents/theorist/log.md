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
