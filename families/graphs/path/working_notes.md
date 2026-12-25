> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — Path graph

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Detailed records go here: what was tried, what failed and why, parameter sweeps
that went nowhere, half-finished derivations, reasoning that was superseded.
Dead ends are worth writing down precisely because they are dead ends — the next
agent should not re-walk them.

Discipline, so this stays useful rather than becoming a swamp:
- **Append; never rewrite.** Correct an earlier entry with a later one.
- **Timestamp and sign every entry** (`## 2026-08-29 — Iggy Implementer`).
- **Nothing here is authoritative.** When something settles, promote it into
  `theory.tex`, `optimizations.md`, or `README.md`, and leave the raw record
  here. A reader must never need this file to understand the family.
- **Don't summarise.** The short docs are the summary; that's their job.

---

## 2026-08-29 — Iggy Implementer (path) — Step 1: what a path actually lumps to

Written **before any family code**, per the launching brief: the PM Implementer's
parting note says lumpability of the kernel is not sufficient for a
relative-error readout — `pi` must also be constant on classes — and that
`graphs/path` is not exchangeable, so its lumping will be a different object.
That turned out to be right, and the shape of the difference is the finding.

All numbers below: `python`, 2026-08-29, machine
otherwise idle-ish, single process, every probe < 2 s. Probes were throwaway
scripts in the session scratchpad (nothing in the repo reads them); the family
code that reproduces these numbers is the next commit's job. **These are
`[V]` numerical facts at the stated `(q, n)` and nothing else.**

The kernel used throughout is one **edge-averaged** layer on the path —
`shared.kernels.apply_row_transfer(S, [(i,i+1) ...], q, sector)`, i.e. one
uniformly random edge of the `n-1` per layer. That is the `graphs/path` cell,
**not** `brickwork/open_boundary`; same connectivity, different layer rule.
Full `2^n` kernel built by starting from the identity and reading columns as
rows (`out.reshape(N,N).T`), which is the direction `apply_layer` documents.

### 1. Hamming weight is NOT a lumping. Reflection is, and buys a factor 2.

Kemeny–Snell strong lumpability residual = `max over (C,C')` of the spread of
`sum_{a in C'} K(b,a)` across `b in C`.

| n | sector | row-stoch. residual | lump by \|a\| | lump by reflection orbit |
|---|---|---|---|---|
| 4 | same | 1.1e-16 | **3.33e-01** | 0.0 |
| 4 | mixed | 1.1e-16 | **4.00e-01** | 5.6e-17 |
| 6 | same | 2.2e-16 | **4.00e-01** | 1.1e-16 |
| 6 | mixed | 2.2e-16 | **4.80e-01** | 1.1e-16 |
| 8 | same | 4.4e-16 | **4.29e-01** | 1.1e-16 |
| 8 | mixed | 2.2e-16 | **5.14e-01** | 1.1e-16 |

(n=5,7 also run, same picture.) Verified range: `q=2`, `n=4..8`, both sectors.

Weight is not even nearly a lumping — the residual is O(1) and *grows* with `n`.
Concrete witness at `n=4`: `0101` has three mixed edges so its weight never
moves, while `0011` has a `00`, a `01` and an `11` edge and its weight moves at
every step. Both are weight 2. **PM's `S_h x S_{n-h}` route does not transfer,
and there is no weaker weight-based substitute.**

Reflection (`Aut(path) = Z_2`) *is* an exact lumping, and `pi` **is** constant
on its orbits — relative spread exactly `0.00e+00` at `n=4,6,8`, both sectors,
both parity blocks, because `pi` depends on the label only through `|a|` and
reflection preserves `|a|`. So the PM Implementer's test passes here: this
lumping supports `eps_r`, not only TVD. It is also worth almost nothing — a
factor of 2. **Reach is not going to come from a lumping.**

### 2. Where the reach does come from: block-triangularity by domain-wall number

Derived from the same-sign edge kernel in `shared/kernels.py`, not read out of
`theory/`. That kernel sends `00 -> p*00 + r*11`, `11 -> p*00 + r*11`,
`01 -> (01+10)/2`, `10 -> (01+10)/2`, so **`a_i XOR a_j` is conserved by the
gate on `(i,j)`**. On the characters `chi_A(a) = (-1)^{|A & a|}`, with
`c = q/(q^2+1)` (`gate_coefficient`), one edge `e=(i,j)` acts as

```
  A cap e in {empty, e}   ->  chi_A                              (fixed)
  A cap e = {i}           ->  c ( chi_{A minus i} + chi_{A union j} )
```

Read `A` as a bit string on sites and put a **domain wall** on each of the `n-1`
edges where `A` changes value. The rule above says: a wall at edge `e` hops to
`e-1` or `e+1` with weight `c` each, annihilating on contact and falling off the
open ends. Wall number is non-increasing, so `M = H K H / N` is **block lower
triangular** in wall number.

Measured, `q=2`, same-sign, `n=4..10`: `max |M[B,A]|` over `wall(B) > wall(A)` is
`7.3e-17 ... 7.0e-16`. Verified range `q=2`, `n=4..10`.

Consequences, all checked:

- **0-wall block** = `{chi_empty, chi_[n]}`, both fixed: the eigenvalue `1` of
  multiplicity 2. This *is* `A7`'s two closed classes, in the character basis.
- **1-wall diagonal block** = `(1/(n-1)) [ (n-2) I + c T ]`, `T` the adjacency of
  a path on `n-1` positions (Dirichlet at both ends — a wall falling off lands in
  the 0-wall block, which is what makes the structure triangular rather than
  block diagonal). Eigenvalues of `T` are `2 cos(j pi / n)`, so

```
  lambda_j  =  1  -  ( 1 - 2 c cos(j pi / n) ) / (n - 1),    j = 1 .. n-1,
  c = q/(q^2+1)
```

  Matched to `<= 5.1e-15` against the numerically-extracted 1-wall block for
  `q=2`, `n=4..10`.

### 3. `lambda_1` and `lambda_2` in closed form — verified range, stated

`lambda_1` and `lambda_2` **within a parity class** (the `A7`/G1 restriction)
against the `j=1,2` closed forms above:

| q | n range | max \|d lambda_1\| | max \|d lambda_2\| |
|---|---|---|---|
| 2 | 4..10 | 5.3e-15 | 3.6e-15 |
| 3 | 4..10 | 1.3e-14 | 3.3e-15 |
| 4 | 4..10 | 6.0e-15 | 3.6e-15 |

**Do not extend this to `j >= 3`.** The full ordered in-class spectrum stops
agreeing with the 1-wall list at a `j` that depends on `q` and `n`, because
2-wall eigenvalues interleave from there down: first disagreement at `j=3`
(`q=2`, `n=4..7`), `j=4` (`q=2`, `n=8..10`; `q=3`, `n=5..7`), `j=5` (`q=3`,
`n=8..10`; `q=4`, `n=6..7`), `j=6..7` (`q=4`, `n=8..10`). So the closed form is
`[V]` for the **top two in-class eigenvalues** over `q in {2,3,4}`, `n in 4..10`,
and is a statement about the 1-wall block — not about the ordered spectrum — for
anything below that.

### 4. `A6` holds at every depth (unlike brickwork), and the sectors are isospectral

- **Detailed balance of `K^5`** against `stationary(n,q,sector,parity)`:
  `<= 1.7e-17` at `n=4,6,8`, both sectors. Layers are i.i.d. and every layer is
  reversible w.r.t. the same `pi`, so `A6` holds at *every* depth here. The
  brickwork palindrome restriction (`PATTERN.md` §0.6 item 4) does not bite.
- **Same vs mixed full spectra** agree as multisets to `8.9e-15` at `n=4,6,8`,
  consistent with the similarity theorem relayed to me (F26).

### 5. The rank question, and it does not go PM's way

`PATTERN.md` §2.4 says "same-sign has been isolated wherever anyone has looked"
and open question 2 asks whether any family other than `perfect_matching` has a
clustered *mixed* sector. For `graphs/path` the answer is worse than that on
both counts.

**Same-sign, in-class (parity block), `q=2`:**

| n | lambda_1 | 1 - lambda_1 | `g_out(1) = 1 - lambda_2/lambda_1` |
|---|---|---|---|
| 4 | 0.85522847 | 1.45e-01 | 2.205e-01 |
| 5 | 0.91180340 | 8.82e-02 | 1.097e-01 |
| 6 | 0.93856406 | 6.14e-02 | 6.240e-02 |
| 7 | 0.95346252 | 4.65e-02 | 3.880e-02 |
| 8 | 0.96272909 | 3.73e-02 | 2.573e-02 |
| 9 | 0.96896926 | 3.10e-02 | 1.792e-02 |
| 10 | 0.97342725 | 2.66e-02 | 1.297e-02 |

Identical for both parity blocks. `PM` same-sign has `g_out = 0.20..0.24` and
**flat in n**; here it **decays**, as `g_out(1) ~ 3 pi^2 c / (n^2 (n-1))`
(`11.84/(n^2(n-1))` at `q=2`; predicted `1.316e-2` vs measured `1.297e-2` at
`n=10`). This is the diffusive continuum a 1D chain has to have: level spacing
at the top of the spectrum is `O(n^-3)` while the gap itself is `O(n^-1)`.

The ratio that decides whether rank 1 is usable is
`(lambda_1 - lambda_2)/(1 - lambda_1) ~ 3 pi^2 c / (n^2 (1-2c))`, which at `q=2`
is `~29.6/n^2` — `0.30` at `n=10`. In words: **the second mode decays only ~30%
faster than the first per relaxation time at `n=10`, and that margin shrinks like
`n^-2`.** The handover depth `ln(R_r/eta)/ln(lambda_1/lambda_2)` therefore grows
like `n^3`, while depth-to-reach `eps = 1e-1` grows like `n`. Rank 1 is *true*
and, at the depths a deliverable is quoted at, **vacuous** — §0.3's hazard in
polynomial rather than exponential form.

**Mixed, in-class (delete the absorbing all-ones row/column), `q=2`:** the top
non-unit eigenvalue is **exactly two-fold degenerate**, `g_out(1)` measured
`6.7e-16 / 2.0e-15 / 1.6e-15 / 1.8e-14` at `n=4,6,8,10`. Not near-degenerate as
in PM (`1.5e-2` at `n=16` falling to `8.7e-24` at `n=96`) — degenerate at every
`n` we can compute. Rank 1 is flatly wrong in the mixed sector; the cluster is
`r >= 2` with `g_in = 0` exactly, so §0.3's "compute the projector, never two
amplitudes and a difference" is mandatory here rather than advisable.

The mechanism, and it also explains the mixed degeneracy: **the two same-sign
parity blocks are exactly isospectral**, whole spectrum, not just `lambda_1` —
equal dimension `2^{n-1}` and max spectral difference `1.8e-15 .. 1.2e-14` at
`n=4..10`, `q=2`. PM's two blocks differ by `O(q^-n)`; the path's do not differ
at all at any `n` measured. Transported through the same/mixed similarity, that
exact same-sign doubling is what appears in the mixed sector as an exact
degeneracy after the absorbing label is removed.

### 6. Where the relative-error readout comes from, since it is not a lumping

The amplitude needs `u_1(b)` pointwise at the extremal label, and §0.3 is
emphatic that an `L2`-accurate eigenvector will not do. The wall structure gives
it without an eigenvector approximation at all: the `lambda_1` eigenspace of the
full `2^n` kernel is contained in the span of the `2n` characters with
`wall(A) <= 1`. Measured, comparing the orthogonal projector onto the eigenspace
computed from the `2n x 2n` block against the one from the dense `2^n` solve,
entrywise over all `2^n` labels:

| n | block dim | 2^n | multiplicity (block / dense) | max projector difference |
|---|---|---|---|---|
| 4 | 8 | 16 | 2 / 2 | 1.6e-15 |
| 6 | 12 | 64 | 2 / 2 | 2.5e-15 |
| 8 | 16 | 256 | 2 / 2 | 1.6e-15 |
| 10 | 20 | 1024 | 2 / 2 | 2.9e-15 |

(`n=5,7,9` also run; same.) Verified range `q=2`, `n=4..10`, same-sign.

So the route to large `n` here is a **basis change with a triangular block
structure**, not a state lumping. That distinction has a practical edge worth
recording: a lumping needs `pi` constant on classes to support `eps_r`, and this
does not, because nothing is being aggregated — every label's value is still
individually recoverable as an explicit `O(n)`-term character sum.

**Caveat not yet discharged:** that table is an *absolute* entrywise comparison.
The amplitude is read at the extremal label, which sits in the tail of `pi`, and
`3e-15` absolute says nothing about relative accuracy at a tiny entry. The
pointwise-relative check at the argmax label is owed before any amplitude is
quoted, and is not done here.

### Dead ends / things not tried yet

- Lumping to `(#00-edges, #11-edges, |a|)`: not tried. Applying a gate to a `00`
  edge makes it `11` and changes the *neighbouring* edges' types, which depends
  on sites two away, so it should fail for the same reason weight does. Untested.
- MPS/bond-dimension truncation of the row: rejected for now. It is a second
  approximation on top of the two `PATTERN.md` sanctions, and the wall
  decomposition looks like it makes it unnecessary.

## 2026-08-29 — Iggy Implementer (path) — running record on `PATTERN.md`

Second reader ever; first on a non-exchangeable family. Kept per the launching
brief. **Headline: I did not open anything in `theory/` to get through step 1.**
Everything I needed about the object came from `PATTERN.md` §0 plus the
docstrings and closed forms in `shared/kernels.py`. The self-sufficiency claim
held.

### What worked, specifically

- **§0.1's `A7` table.** The two-closed-classes statement *with the per-sector
  table* is what let me write G1's restriction correctly in both sectors on the
  first try — parity blocks in same-sign, delete-the-absorbing-label in mixed. I
  then measured the trap it warns about (unrestricted mixed `lambda_2 = 1.00000000`,
  in-class `0.96272909` at `n=8`) as a *confirmation* rather than as a bug I had
  to diagnose. Compressing the assumption into the playbook is earning its
  keep.
- **§2.4's "report `lambda_2/lambda_1`, not only `lambda_1`; the eigensolve
  already has it".** This is the single instruction that turned a routine gap
  probe into the finding in §5 above. I would not have looked otherwise.
- **§0.6 item 1 + `apply_layer`'s docstring.** I built the kernel row-carrying
  without hesitating, and knew why `out.reshape(N,N).T` and not `out.reshape(N,N)`.
- **§1.3's "look for a coarse statistic the chain is a function of".** Named the
  right test (Kemeny–Snell) even though the answer was no.
- **Rule 5 (flat/shrinking vs growing in `n`)** already paid off before any
  fitting: it is why I looked at `g_out(1)` *as a function of n* rather than at
  one `n`, which is the whole content of §5.

### Where the playbook did not give me what I needed

**D1 — §1.3 knows two kinds of reduction and the path's is a third.**
§1.3 offers exchangeability and lumpability. Both are **state-space
aggregations**. The path's reduction is neither: it is a **similarity transform**
(to the character basis) under which the operator is block *triangular*, with the
top block `O(n)`. Nothing in `PATTERN.md` names that class. Consequences that
actually bit:
  - §1.3's failure branch ("check the class multiplicities first") is
    inapplicable — there are no classes and no multiplicities, so C1 Class 1
    cannot occur on this route, and the corresponding guard has nothing to guard.
  - The PM Implementer's `pi`-constant-on-classes test likewise does not apply.
    It is not that the path fails it; the question does not arise, because
    nothing is aggregated and every label's value stays individually
    recoverable.
  - The failure mode a similarity route *does* have is different and unnamed:
    conditioning of the transform. Here the transform is Hadamard
    (`kappa = 1`), so it is free — but that is luck, and a family whose block
    structure needed an ill-conditioned change of basis would be in C1 Class 2
    territory with no step telling it to check.
  **Suggested fix:** a third bullet in §1.3, "a conserved *statistic of a
  transformed coordinate*", with the conditioning of the transform as its
  standing check, replacing multiplicities.
  *Which fact sent me elsewhere:* none — I derived it from the closed-form
  `edge_kernel` in `shared/kernels.py`. But I derived it because §1.3's two
  options had both failed and it did not offer a third, so the alternative to
  deriving was stopping.

**D2 — §A G2 is stale, and it tells you not to believe something that is now a
theorem.** G2 says the equal-spectra-implies-equal-gaps inference "is not valid
as stated, and the shared theory flags it as unproven ... do not build on it",
and gives a concrete-sounding reason (unequal unit multiplicities). My launching
brief relayed F26: the sectors' label kernels are *similar*, `k_mixed = (m ox m)
k_same (m ox m)^{-1}`, so `spectral_gap_strong == spectral_gap_weak` identically
at every `n` for every family in the grid. I computed both anyway (G2's positive
instruction is still right for a different reason — it is nearly free) and
measured `8.9e-15`. **The prose around it needs replacing, and the surviving
caveat — eigen*vector* transport is conditioned like `2.618^n`, so this is about
spectra and not modes — has no home in `PATTERN.md` at all.** That caveat is the
one a reader of §2.5 and §2.7 needs, since those steps want a vector.

**D3 — §2.4 points at the wrong sector, with a mechanism that does not
generalise.** "Same-sign has been isolated wherever anyone has looked" and the
proposed mechanism (the mixed block being the union of two parity blocks whose
stationary laws differ by the `q^n ± 1` normalisers) frame clustering as a
mixed-sector phenomenon with a sector-flavoured cause. On `graphs/path` the
**same-sign** sector is clustered, and the cause is not that one: it is that a
1D chain's spectral density is continuous at the top, so level spacing is
`O(n^-3)` while the gap is `O(n^-1)`. That is a property of the **connectivity**,
and it should be expected of `graphs/path`, `graphs/cycle` and both brickwork
cells alike. The existing paragraph sent me to look in the mixed sector first;
I found the same-sign cluster only because §2.4's other instruction (report
`lambda_2/lambda_1` per sector) made me compute it anyway.
  **Suggested fix:** state two independent clustering mechanisms — (i) a
  continuous spectral density near the top, which is generic in low dimension
  and is a connectivity fact; (ii) the near-isospectral parity blocks, which is
  the PM-mixed story. Note that (i) is the one that hits the *weak* notion.

**D4 — there is no branch for a *polynomially* tight cluster, and the right
response differs from both existing branches.** §0.3's rank-1 test is written as
a dichotomy: an isolated top (`g_out = 0.20..0.24`, flat) or `1 - Theta(q^-n)`
(handover depth `Theta(q^n)`, "true and vacuous"). The path is a third case,
`g_out ~ 3 pi^2 c / (n^2(n-1))`, handover depth `Theta(n^3)` against a
depth-to-reach of `Theta(n)`. The prescribed remedy does not transfer either:
for PM-mixed the fix is rank 2, because the pair is tight and *isolated* from
the rest (`g_out` from the pair down is `0.20..0.24`). Here `lambda_3` is as
close to `lambda_2` as `lambda_2` is to `lambda_1` — a continuum, not a pair —
so there is no cluster boundary to cut at, and rule 6 ("truncate by clusters,
never inside one") gives no legal cut except `r ~ n`.
  **What I think the playbook is missing:** a step that says *when the top of the
  spectrum is a continuum, the functional form is not a sum of exponentials and
  fitting one is the error* — the deliverable wants a scaling collapse over
  `j pi/n`, not an amplitude times `lambda_1^T`. §2.7 currently assumes the
  answer is "amplitude x eigenvalue^T" and has no alternative shape.
  This is the biggest gap I hit and it is the one that will decide whether this
  family's Phase 2 works at all. Flagged upward rather than worked around.

**D5 — §0.7's normalisation section has no row for a one-gate layer.** It gives
three conventions and anchors on "one layer of a perfect-matching-style family
is `n/2` gates". For `graphs/*` the edge-averaged layer is **one gate**, so
`s` (gates) and `T` (layers) coincide and there is no factor to reconcile. The
30-second self-check is still right; the surrounding text reads as though a
factor of order `n` is always in play, and on this family a reader could go
hunting for one that is 1. One clause fixes it. (Related and already filed:
TASKS P12, "§1.1's reach number is wrong for mixture-type layer rules" — live
for me too, since a `graphs/path` layer costs `O(n 2^n)` against PM's
`O((n-1)!! (n/2) 2^n)`, so the `n ~ 12` orientation figure is pessimistic here
by a large and family-dependent factor.)

**D6 — missing infrastructure, reported per §0.8 rule 3 rather than worked
around.** `shared/budget.py` does not exist. The only working in-process 120 s
cap is `families/perfect_matching/cap.py`, in **another family's folder**, marked
by its own docstring for promotion. Every route out is bad: importing it is a
family-to-family dependency the taxonomy exists to prevent; copying it is
duplicated *infrastructure*, which `CONVENTIONS.md` §9 forbids outright; going
without it means reporting cap compliance from arithmetic, which is exactly the
failure the PM Implementer recorded. **No step in `PATTERN.md` covers "the
prerequisite exists but in a place I am not allowed to take it from"**, which is
a third case beside rule 14's "missing" and "returns the wrong thing".
Reported upward; not resolved here.

## 2026-08-29 — Iggy Implementer (path) — three corrections to the entry above

Append, not rewrite. The entry of earlier today stands as a record of what I
measured; three things I *said around* those measurements were wrong, and the
measurements are unaffected by all three.

**C1 — "PM's two parity blocks differ by `O(q^-n)`" is false and was not mine to
assert.** I took it from `PATTERN.md` §2.4's proposed mechanism and used it as
the contrast for the path's exact isospectrality. Measured by the Theorist:
PM's parity-block tops are `0.213 / 0.256 / 0.156` at `n = 4, 6, 8` against a
`0.5467` / `0.3333` pair — `O(1)` and not shrinking. **So PM's near-degenerate
pair is not a parity-block splitting**, and the sentence "PM's two blocks differ
by `O(q^-n)` and the path's do not differ at all" must not be quoted. What
survives: the path's two same-sign parity blocks are exactly isospectral as full
multisets (`1.8e-15 .. 1.2e-14`, `n = 4..10`, `q = 2`), measured here, still
true. The PM half of the comparison is withdrawn.

**C2 — `pi` constant on classes is not the sharp condition for a relative-error
readout, and it is not what licenses mine.** I inherited the framing from the PM
Implementer's parting note and repeated it. The Theorist's counterexample:
`pi = (0.2, 0.3, 0.5)`, classes `{0}, {1,2}`, a reversible strongly-lumpable
`3x3` kernel with `pi` badly non-constant on `{1,2}`, whose lumped route
reproduces **both** `eps_r` and TVD exactly at every depth. The sharp condition
is that the **density `h = R/pi`** be class-constant, and two mechanisms deliver
it: **symmetry** (`Stab_G(b)`-orbits, PM's case, where `pi`-constancy is a
*consequence* — which is exactly why PM cannot tell the two apart), or
**lumpability plus reversibility** (`lem:lumpreadout`,
`convergence_reductions.tex` §2.10).
  For this family that is not a technicality: I measured `A6` holding at
**every** depth (detailed balance of `K^5` at `<= 1.7e-17`, both sectors, because
layers are i.i.d. and each is reversible w.r.t. the same `pi`), so the path sits
in the **second** mechanism. **Reversibility is what licenses the reflection
lumping's `eps_r` readout, not the `pi`-constancy I reported.** The `pi`-spread
measurement (exactly `0.00e+00` on reflection orbits) is correct and is now a
by-product rather than the licence.
  Two by-products worth keeping: every lumping defect **under-reports**, by
convexity, for both readouts — which is *why* the `chi^2` bridge catches none of
them; and the failure is **a wrong rate, not a wrong constant**, because the
lumped spectrum is a sub-multiset of the full one, so a lumping that discards the
dominant mode deletes the decay rate outright.

**C3 — isospectrality of the parity blocks is not a connectivity fact, so my
`graphs/cycle` prediction is a claim to falsify and not a mechanism.** The
Theorist: it holds for the path *and* for a single fixed matching, and **fails
for cycle, star, complete and the uniform PM mixture.** So the `n^-3` continuum
statement I offered for `graphs/cycle` and the brickwork cells is recorded as a
**prediction awaiting falsification**, with its reasoning (1D level spacing
against an `O(n^-1)` gap) attached so it is cheap to kill. It is not licensed by
anything measured here, and the cycle measurement already says the *isospectral*
half of it is wrong there.

## 2026-08-29 — Iggy Implementer (path) — the Theorist's prediction, tested

`prop:mixedparity`: `spec(mixed) = spec(same, even) u spec(same, odd)` exactly,
every family. Combined with the path's isospectral parity blocks it predicts
that **every** mixed eigenvalue is two-fold, not only the subdominant — so *a
simple mixed eigenvalue anywhere on a path is a bug*. Tested in the falsifiable
form: cluster the spectrum and require every multiplicity to be **even**.

| q | n | clusters | multiplicities present | odd-multiplicity clusters |
|---|---|---|---|---|
| 2 | 4 | 8 | {2} | **0** |
| 2 | 6 | 30 | {2,4} | **0** |
| 2 | 8 | 108 | {2,4,6} | **0** |
| 2 | 10 | 378 | {2,4,6,8,12} | **0** |
| 3 | 10 | 378 | {2,4,6,8,12} | **0** |

`n = 5, 7, 9` and `q = 3` at every `n` also run; identical picture, zero odd
multiplicities anywhere. **And it holds in the same-sign sector too**, with the
identical multiplicity multiset at every `(q, n)` — which it must, the two
sectors being similar, and which is a free consistency check on the similarity.

**Not a tolerance artifact.** The cluster count at `n = 10`, `q = 2` is `378` for
every clustering tolerance from `1e-13` to `1e-5` — eight orders of magnitude,
both sectors, zero odd multiplicities throughout. Max intra-pair split is
`2.4e-14` (`q=2`) / `5.9e-14` (`q=3`) at `n = 10`.

Verified range: `q in {2,3}`, `n = 4..10`, both sectors. Prediction **confirmed
and strengthened** — multiplicities reach 12, so the doubling is a floor rather
than the whole story.

## 2026-08-29 — Iggy Implementer (path) — Phase 0 and Phase 0b: PASSED

`families/graphs/path/phase0.py`, record in `reference/phase0.json`. 36.2 s
against a predicted 38.6 s (ratio 0.94). Interpreter
`python`.

**Phase 0 — production vs the independent construction** (`tests/test_independent_kernel.py`,
which is family-general and takes a `gatesets` mixture, so no second oracle was
written): `|dK|_max <= 7.7e-15` over `n=3,4 (q=2)`, `n=3 (q=3)`, `n=5 (q=2)`,
both sectors, depths 1–3, against tolerances `1.1e-13 .. 4.5e-13`. The `q=3`
case is there to catch a `q=2` baked into a gate constant.

**Assert-oracles.** `rank K_Haar = 2` with `K_Haar^2 = K_Haar` and
`K K_Haar = K_Haar = K_Haar K` to `<= 1.7e-16`; `|K^Tmix - K_Haar| <= 1.7e-14`;
detailed balance of `K^5` `<= 1.7e-17`.

**Phase 0b — the teeth. Every corruption caught; the margins are the output.**

| corruption | full kernel | diagonal alone |
|---|---|---|
| wrong layer rule (`alternating_disjoint` on the same path edges) | 2.15e-1 .. 5.90e-1 | **1.98e-1 .. 5.88e-1 — also caught** |
| transposed applier | 1.67e-1 .. 3.72e-1 | **0.00e+00 at n=6,8; 5.6e-17 at n=4 — MISSED** |
| stationary measure as the Haar reference | 2.98e-1 (same) / 1.00e+00 (mixed) | rank 1 against 2 — caught twice over |
| the whole path as one simultaneous gate set | `apply_layer` disjointness guard **FIRED** | — |

`n = 4` against the oracle; `n = 6, 8` against the already-gated production route
(the oracle is `134 MB` per label at `n = 6`) and labelled as such.

Two things worth having from that table. **The transposed applier is exactly
invisible to the diagonal on this family** — `0.00e+00`, not merely small — so
§0.6 item 1 is now a measured number for `graphs/path` and not an inherited
claim. And **the wrong-layer-rule corruption *is* visible on the diagonal here**,
at `2.0e-1` to `5.9e-1`, which is the opposite of the transposed applier and
means the two corruptions are not redundant: they probe different blindnesses.

**The first corruption had to be redesigned for this family, and the redesign is
the finding.** `PATTERN.md` Phase 0b names "an edge-averaged mixture over the
same edges" as *the* wrong-layer-rule corruption. For `graphs/path`
edge-averaging is the RIGHT rule, so that corruption is a no-op here and the
stage would have passed while testing nothing. The wrong rule on this
connectivity is `alternating_disjoint` — `brickwork/open_boundary`. **Phase 0b
names an instance where it means a shape**, and the named instance is inert on
four of the seven cells of the grid. Filed as defect D7.

**The cap fired, in production, on the first full run — recorded rather than
quietly fixed.** `stage_predict` modelled the Phase 0 gate plan and not
`stage_teeth`, which then ran the oracle at `n = 6` (`134 MB` per label against
`0.5 MB` at `n = 4`, times 64 labels, times three depths, times two sectors) and
hit the 120 s cap from inside `np.einsum`. **The prediction was not wrong about
what it modelled; it did not model the stage that blew the cap** — which is the
more common shape and the one arithmetic alone does not catch, since the
arithmetic was over the wrong set of runs. Fixed two ways: the cost model now
derives its call list from the stages (`_oracle_calls`), and the oracle
comparison in Phase 0b moved to `n = 4`. `shared/budget.py` landed
mid-debugging, so the written exemption for importing another family's `cap.py`
was deleted rather than left as residue.

**A tolerance that had to be diagnosed rather than loosened.** The
`T -> infinity gives Haar` check failed at `1.2e-13` against `tol(3) = 1.1e-13`.
It is not non-convergence: the residual **doubles at every doubling of `T`**
(`n=3 same`: `4.0e-15` at `T=128` through `1.2e-13` at `T=4096`), because
`matrix_power` squares repeatedly and squaring a row-stochastic `K` carrying
absolute error `E` gives `KE + EK`, again `O(|E|)` per row — so the error grows
like `T * eps_mach`, linearly in depth. A fixed large power makes the check fail
for accumulation rather than for the failure it exists for. Fixed by taking `T`
from the measured subdominant modulus and scaling the tolerance with it.
  *An assert I wrote and removed, kept as a comment because the wrong version is
  the plausible one:* I also asserted the residual had plateaued by `T/2`,
  reasoning that a chain which had not finished mixing could pass by being run
  longer. Wrong, and it failed immediately — a wrong reference gives an `O(1)`
  residual at **every** depth (measured above: `2.98e-1` / `1.00e+00`), so
  running longer cannot make one look right and the assert had nothing to catch.

**First Phase 2.1 sighting, free from Phase 0.** At `n=4, q=2` the weak
relative-error argmax is label `11` (binary `1011`) with **2 ties** at `T = 1, 2`
and label `9` (`1001`) with **1 tie** from `T = 3` on. So the dominant label
changes identity with depth on this family too, exactly as §2.1 says to expect,
and the tie count changes with it. `eps_r` runs `13.67, 7.00, 4.53, 3.54, 2.35,
1.66` at `T = 1,2,3,4,6,8`.

**D7 (new PATTERN defect).** Phase 0b names one corruption instance where it
means a shape. Suggested wording: *"the layer rule from a different cell of the
grid on the same connectivity"*, with the edge-averaged mixture given as the
instance for `perfect_matching` and `alternating_disjoint` as the instance for
`graphs/path` and `graphs/cycle`.

**D8 (new, from `shared/budget.py`'s own slow-marked test).** The cap does not
bound a single long BLAS call — SIGALRM lands between bytecodes and one GEMM is
atomic; its test measures a `6000x6000` GEMM under a `0.20 s` cap overshooting by
`17x`. My character-basis route computes `H @ K @ H`, which is exactly one large
matmul, so **the cap will not bound it and a size check before the call is
required** — `2^n` cubed is `1.1e9` flops at `n = 10` and `7e10` at `n = 13`.
Noted before the route is written, not after.

## 2026-08-29 — Iggy Implementer (path) — the free-fermion spectrum: CONFIRMED, and it is the whole spectrum

Relayed by the Manager from the Archivist's upstream sweep, explicitly as *his*
inference rather than a measurement, with the conventions unreconciled and a
request to check before building further. Checked. **It holds, exactly, and my
one-wall closed form is the single-particle case of it.**

### Conventions reconciled first, as asked

```
  mine (one-wall block):   lambda_j = 1 - (1 - 2c cos(j pi/n))/(n-1),  j = 1..n-1
  upstream:                eps_k    =     (1 + 2c cos(k pi/N))/(N-1),  k = 1..N-1
```

`cos((n-k) pi/n) = -cos(k pi/n)`, so **as multisets over `k = 1..n-1` the two
brackets are the same set**, and `eps_k = 1 - lambda_{n-k}`. Upstream's
single-particle *energies* are my one-wall *decay rates*, relabelled `k -> n-k`.
Nothing else differs; there is no sign or normalisation discrepancy once that
relabelling is applied.

### The statement, and it is exact

Write `c = q/(q^2+1)` and the **single-particle band**

```
  e_k  =  ( 1 - 2 c cos(k pi / n) ) / (n - 1),        k = 1, ..., n-1
```

Then the spectrum of **one same-sign parity block** is exactly

```
  spec  =  { 1 - sum_{k in S} e_k  :  S subset of {1, ..., n-1} }
```

— all `2^{n-1}` subsets, which is exactly the block's dimension, so this is a
bijection and not a containment. Free fermions: `S` is the set of occupied
one-wall momenta, and `|S|` is the wall number of my triangular decomposition.

**Measured, `max |sorted difference|` over the whole block spectrum:**

| q | n = 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| 2 | 8.9e-16 | 4.2e-15 | 4.4e-15 | 1.4e-14 | 2.9e-14 |
| 3 | 5.6e-16 | 2.4e-15 | 6.6e-15 | 1.1e-14 | 2.6e-14 |

`n = 5, 7, 9, 11` also run at `q = 2, 3`; `q = 4, 5, 7` run at `n = 6, 8, 10`
(`<= 1.4e-14`). Block dimension reaches `2048` at `n = 12`, so this is a
`2048`-eigenvalue multiset match, not a check of the top few.

**Both sectors.** The mixed sector with the absorbing all-ones row and column
deleted matches the **doubled** multiset with exactly one unit eigenvalue
removed: `<= 2.4e-14` at `q = 2`, `n = 6, 8, 10`. *My first attempt at this row
reported `6.1e-2` and was my bug, not a refutation* — I had truncated the
doubled multiset at the small end instead of removing one eigenvalue `1`.
Recorded because the wrong version looked like a clean refutation of the mixed
half. The mixed residual does grow with `q` (`5.4e-12` at `q = 5`, `n = 10`
against `2.4e-14` at `q = 2`), which is the mixed sector's own conditioning —
its stationary measure has dynamic range `(q^2-1)^n` — and is worth watching
before any `q >= 5` mixed number is quoted.

**Verified range: `q in {2,3}` for `n = 4..12`; `q in {4,5,7}` for `n = 6,8,10`;
same-sign parity block and mixed-minus-absorbing.** Not checked above `n = 12`,
where the dense eigensolve stops being the affordable side.

### What this does to the earlier entries

- **It does not refute finding 3; it explains it.** I measured the top as a
  continuum with `g_out(1) ~ 3 pi^2 c / (n^2(n-1))` and no cluster boundary to cut
  at. **A subset-sum spectrum over a smooth single-particle band is exactly what
  a continuum with no cluster boundary looks like.** The empirical finding is now
  structural: `g_out(1) = (e_2 - e_1)/(1 - e_1)`, and the band is smooth in
  `k pi/n` by construction.
- **My "the closed form stops describing the ordered spectrum at `j = 3..7`"
  table was the one-particle/two-particle boundary, not a limitation of the
  formula.** The Manager guessed this and he is right: what interleaves there is
  `|S| = 2`, and the formula covers it. The crossover table stands as a
  measurement of *where the two-particle sector reaches the top of the spectrum*,
  which is a more useful reading of the same numbers.
- **`lambda_1 = 1 - e_1` needs no eigensolve at any `n`.** Neither does any other
  eigenvalue. The spectrum of this family is `n-1` numbers and a subset rule.

### What is now open, and it is the interesting part

The **eigenvalues** are exact and free. The **amplitudes** are not yet: the
eigenvectors are Slater determinants over the one-wall modes, and upstream's own
note says implementing the determinant-formula label curves "would make linear
graphs exact and polynomial at any `N`" — and that **they never implemented it**.
So the remaining work is exactly the pointwise amplitude at the extremal label
that §0.3 insists cannot be certified from an `L2`-accurate eigenvector, and the
determinant formula is a *pointwise* object, which is the right shape.

If that lands, this family's Phase 2 is not semi-empirical at all: exact and
polynomial in `n`. **That is a different asymptotic class from `perfect_matching`,
not a harder instance of it**, and it is why the wall-number route was worth
checking before fitting anything.

Upstream's note also says loops kill the structure, so this is **path-only** —
`graphs/cycle` should NOT inherit it, which is consistent with the Theorist's
finding that the parity-block isospectrality fails there.

## 2026-08-29 — Iggy Implementer (path) — `graphs/cycle`: measured, not built

Requested by the Manager as the go/no-go for half the grid. **Cycle is not my
family and nothing was written into `families/graphs/cycle/`** — this is a
measurement I ran because I own the machinery and because the prediction being
tested is mine. It is recorded here so it is not lost; whoever activates that
cell should re-derive rather than inherit it, and it belongs in their folder.
Same-sign sector, in-class (even-parity block), `q = 2`, one eigensolve per
size, 12.9 s total. `edge_averaged` on `n` edges `(i, i+1 mod n)`.

### The verdict: the continuum recurs. My prediction survives one test.

| n | path `1-lam_1` | path `g_out(1)` | cycle `1-lam_1` | cycle `g_out(1)` |
|---|---|---|---|---|
| 4 | 1.448e-1 | 2.205e-1 | 2.172e-1 | 3.613e-1 |
| 6 | 6.144e-2 | 6.240e-2 | 1.024e-1 | 1.286e-1 |
| 8 | 3.727e-2 | 2.573e-2 | 6.522e-2 | 5.790e-2 |
| 10 | 2.657e-2 | 1.297e-2 | 4.783e-2 | 3.052e-2 |
| 12 | 2.066e-2 | 7.419e-3 | 3.788e-2 | 1.793e-2 |

`n = 5, 7, 9, 11` also run. Local exponent `-d ln g_out / d ln n` over successive
pairs: **path `3.13 -> 3.06`, cycle `2.47 -> 2.93`** — both heading to `3`, the
cycle from below. `g_out * n^3` tends to `~12.8` on the path and `~31` on the
cycle, so the *scaling* is shared and the *constant* is not (cycle `~2.4x`
path's).

The number that decides whether rank 1 is usable, `(lam_1-lam_2)/(1-lam_1)`:
path `1.30, 0.95, 0.67, 0.48, 0.35` and cycle `1.30, 1.13, 0.83, 0.61, 0.46` at
`n = 4, 6, 8, 10, 12`. Both fall below `1` by `n ~ 7-8` and keep falling.
**So `graphs/cycle` has the same problem the path has: no cluster boundary at any
rank, and `PATTERN.md` §2.7's `amplitude x lambda_1^T` shape does not apply.**

**Status: a second data point, not a law.** Two of seven cells. The brickwork
cells share the two connectivities and are untested; a connectivity mechanism has
already been refuted once on this project for a neighbouring property (below), so
this is worth exactly what two measurements are worth.

### Three things that are path-specific, and the cycle kills all three

Useful because they sharpen what the shared mechanism can be — it is *not* the
free-fermion structure and it is *not* the degeneracy.

| property | path | cycle |
|---|---|---|
| parity blocks isospectral | `<= 1.2e-14` (exact) | **2.0e-1, 8.5e-2, 4.0e-2, 2.2e-2** at `n=4,6,8,10` — not exact |
| free-fermion subset-sum spectrum | `<= 1.4e-14` | **9.8e-2, 5.7e-2, 3.8e-2** at `n=6,8,10` — fails |
| every multiplicity even | 0 odd out of 378 at `n=10` | **8/22, 16/67, 48/166** odd at `n=6,8,10` — fails |

The first confirms the Theorist (isospectrality is not a connectivity fact); the
second confirms upstream (loops kill the free-fermion structure); the third
follows from the first via `prop:mixedparity`. **So "a simple eigenvalue is a
bug" is path-only and must not travel.**

*Structural reason for the second and third, offered as explanation not as
result:* domain walls on a cycle always come in even numbers — there are no ends
to fall off — so there is no one-wall sector at all, the lowest non-trivial
sector is two walls, and the block-triangular ladder that makes the path's
spectrum a subset sum does not close the same way. Consistent with the cycle's
gap being `~1.8x` the path's at every `n`. Not verified as a mechanism.

*Free consistency check, taken while there:* the cycle's same and mixed sectors
give **identical** cluster counts and identical odd-multiplicity counts at every
`n` (`22/22`, `67/67`, `166/166`), which is the sector-similarity theorem holding
on a family whose spectrum has none of the path's special structure.

### Recorded correction to the Theorist's log

His notes say "every fixed graph in our taxonomy fails both lumping conditions."
My reflection measurement is a counterexample on the path: an exact
strong lumping (residual `<= 1.1e-16`, `n = 4..8`, both sectors) with `pi`
constant on classes (spread exactly `0`). Worth a factor of 2 and no more — but a
false negative in that sentence would stop the next family looking. Routed to him
by the Manager; noted here so the counterexample has a home.

### Carried forward from the Planner: a guard is only a guard on the routes whose objects it names

My D1 has a consequence I had not drawn: §1.3's failure branch, "check the class
multiplicities first", is **vacuously green on a similarity route** — it cannot
fire where there are no classes. Second check-that-cannot-fail found in a day,
from the opposite cause to `assert_reversible`'s (that one is constant in its
arguments; this one has no object to name). Worth carrying because my route is
what exposed it.

## 2026-08-29 — Iggy Implementer (path) — Phase 1.1 / 1.2: the informative failure, and it is sharper than I predicted

`families/graphs/path/phase1.py`. `n = 4..10`, `q = 2`, same-sign, all `2^n`
rows, exact, no approximation. 25.8 s against a predicted 27.8 s (0.93x).
Curve in `results/path__relative_weak__same.json`, record in `results/phase1.json`.

**Gauge choice, and it went the other way from the obvious reading.** §0.6
item 6 offers two gauges and the usual reason to pick the additive one is that
the ratio gauge needs `A6` — but `A6` holds at every depth here, so that argument
is unavailable. I picked additive anyway, for a different reason: the ratio-gauge
recursion is `u -> K u` with `K` acting on **functions**, and
`shared.kernels.apply_layer` carries **rows**. Using it there would have needed a
transposed applier, which is §0.6 item 1's error and is measured on this family
at exactly `0.00e+00` on every diagonal readout. The additive recursion
`w_{t+1} = w_t K` is the row direction, needs only `pi K = pi`, and reuses the
audited applier. *Reaching for the conditionally-licensed gauge and writing a new
applier to use it would have traded a real assumption for a silent bug.*

### 1.1 — the curve

| n | T(1e-1) | T(1e-2) | T(1e-3) | plateau drift (last 20) | pair/diag |
|---|---|---|---|---|---|
| 4 | 25.81 | 40.54 | 55.26 | 1.3e-11 | 1.0000 |
| 6 | 59.91 | 96.22 | 132.54 | 2.0e-09 | 1.0000 |
| 8 | 98.57 | 159.10 | 219.72 | 4.7e-08 | 1.0000 |
| 10 | 140.15 | 225.27 | 310.75 | 7.8e-07 | 1.0000 |

Floor-and-plateau passed at every `n` kept. **The diagonal collapse is exact
here** — the max over label *pairs* equals the max over the diagonal to
`1.0000` at every `n` and every depth, which is a measured positive for `A1''`
in this sector and means the pair max cost nothing to compute honestly.

### 1.2 — the three slopes disagree by 77x what the step allows, and neither of its two diagnoses is the cause

```
  eps=1e-1: dT/d ln n = 124.26 (r=0.9849)   dT/dn = 19.13 (r=0.9991)
  eps=1e-2: dT/d ln n = 201.25 (r=0.9858)   dT/dn = 30.96 (r=0.9993)
  eps=1e-3: dT/d ln n = 278.58 (r=0.9861)   dT/dn = 42.84 (r=0.9994)
  relative spread 0.766 in both coordinates; PATTERN 1.2 wants ~0.01
```

§1.2 says there are "exactly two diagnoses and they are easy to tell apart":
not asymptotic yet, or a normalisation error. **It is neither.** I ran §0.7's
30-second self-check first, as instructed, and there is no convention mismatch —
one layer is one gate here, so `s` and `T` coincide and there is no factor to
find. And it is not "not asymptotic yet": the curve is a *clean* single
exponential at the exact closed-form rate. Test:

```
   T_reach(eps, n)  =  ln( A(n) / eps ) / ( -ln lambda_1(n) )
```

so `alpha(n) := [T(1e-3) - T(1e-1)] / ln(100)` must equal `1/(-ln lambda_1)`:

| n | alpha measured | `1/(-ln lambda_1)` closed form | rel. err | A(n) |
|---|---|---|---|---|
| 4 | 6.3944 | 6.3944 | 7.2e-07 | 5.67 |
| 6 | 15.7701 | 15.7718 | 1.1e-04 | 4.46 |
| 8 | 26.3077 | 26.3274 | 7.5e-04 | 4.21 |
| 10 | 37.0459 | 37.1303 | 2.3e-03 | 4.31 |

**The asymptotic regime is fully present and the rate is exactly the closed form
`lambda_1 = 1 - e_1`. The test fails anyway.**

### Why it must fail, and why more `n` cannot fix it — D9

`T_reach` depends on `eps` through `ln(1/eps) / (-ln lambda_1(n))`, and
`-ln lambda_1 ~ (1-2c)/(n-1) = 0.2/(n-1)` at `q=2`. So the slope for each `eps`
differs from the next decade's by

```
   ln(10) * d[ 1/(-ln lambda_1) ]/dn  =  ln(10) * 5  =  11.51   per decade
```

**Measured separations: 11.83 and 11.88.** The slopes are *supposed* to differ,
by a computable amount, and the gap between them **grows** with `n`.

> **§1.2's three-slope test presumes that the `eps`-dependence of `T_reach` is
> `n`-independent — an additive constant. That holds when the gap is
> `Theta(1)`, as it is for `perfect_matching`. It is false whenever the gap
> carries an `n`-dependence, and then the test cannot pass however asymptotic
> the family is.**

The invariant that does work, and it is free: **`[T(eps_1) - T(eps_2)]/ln(eps_2/eps_1)`
must equal `1/(-ln lambda_1)`, per `n`.** That is a *collapse*, not an agreement
of slopes, and it passes here to `2.3e-3`. Filed as **D9** — the most
consequential of my defects so far, because the step's own failure branch sends
you to §1.3 to reach larger `n`, which on this family is pure wasted work.

### The part that matters for Phase 2, and it is invisible at every `n` Phase 1 can reach

Rank 1 is **fine at these sizes and fails at deliverable sizes.** With
`A ~ 4.3` fixed, `T_reach(1e-3) ~ ln(4300)/(-ln lambda_1)` and the second mode's
surviving weight at that depth is `exp(-g_out(1) * T_reach)`:

| n | 4 | 8 | 10 | 16 | 20 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| `g_out(1) * T_reach(1e-3)` | 12.0 | 5.8 | 4.1 | 1.8 | 1.2 | 0.48 | 0.12 |
| 2nd-mode residual | 0.0% | 0.3% | **1.7%** | **16%** | **30%** | **62%** | **89%** |

Because `g_out(1) ~ n^-3` while `T_reach ~ n`, the product **decreases** like
`n^-2`. So:

> **A rank-1 Phase 2 fit validated on `n <= 10` would look excellent — 1.7%
> residual at `n = 10` — and be wrong by a factor of order 1 at `n = 32`.** The
> continuum does not announce itself in the range Phase 1 can reach, and the
> plateau drift (`1.3e-11` at `n=4` rising to `7.8e-7` at `n=10`) is the only
> visible trace of it.

This is the same fact as my earlier finding 3, now in the deliverable's own
currency, and it is a sharper statement of the hazard than "the top is a
continuum": **the hazard is that the family looks well-behaved exactly where it
can be checked.** Recorded before any fit exists, per rule 2.

### Not yet done

Phase 2.1 (argmax table over the exact range with tie counts) and the
pointwise-relative amplitude check at the argmax label. The Phase 0 sighting
(`n=4`: label 11 with 2 ties at `T<=2`, label 9 with 1 tie from `T=3`) is a
sample, not the table.

## 2026-08-29 — Iggy Implementer (path) — the amplitude check I owed, and 2.1/2.2

### The pointwise-relative check at the argmax label. It passes, and it is not vacuous.

I owed this: my earlier "the wall block reproduces the eigenspace to `3e-15`"
was an *absolute* entrywise comparison, and §0.3 is right that absolute
agreement says nothing about relative accuracy at a label in the tail of `pi`.
Redone properly — normalise both eigenvectors in `L2(pi)` within one parity
block, fix the sign, and take the **relative** difference **at the argmax
label**, `q=2`:

| n | parity | argmax `b*` | `c_1(b*)` | `sigma(b*)` | rel. err at `b*` |
|---|---|---|---|---|---|
| 4 | even | `1001` | 5.666 | 3.75e-1 | 5.6e-16 |
| 6 | even | `100001` | 4.462 | 1.74e-1 | 1.2e-14 |
| 8 | even | `10000001` | 4.213 | 9.34e-2 | 3.3e-15 |
| 10 | even | `1000000001` | 4.312 | 5.39e-2 | 8.6e-15 |
| 10 | odd | `0000000001` | 3.172 | 1.19e-1 | 4.4e-15 |

**And the reason it passes is worth more than the fact that it does.**
`sigma(b*) = c_1(b*) pi(b*)`, the share of the `L2(pi)` norm carried at the
extremal label, runs `0.375, 0.249, 0.174, 0.126, 0.093, 0.071, 0.054` at
`n = 4..10` — **decaying like `1/n`, not exponentially.** For
`perfect_matching`'s mixed sector §0.3 records `sigma ~ 1e-29`, which is what
permits a relative amplitude error of `1e13` there. **The path's extremal label
is not in the deep tail of `pi`**, so the `2 eta / sqrt(sigma)` amplification is
`O(sqrt n)` rather than `e^{O(n)}`, and an eigenvector accurate in `L2` happens
to be enough here. That is a property of this family, not a repeal of §0.3, and
it should be re-measured on any family before the same conclusion is drawn.

*The check is not vacuous:* the max relative error over **all** labels does blow
up — `1.6e1`, `3.2e2` at some `n` — at labels where the eigenfunction has a node
and `u_dense(a) ~ 0`, where relative error is meaningless. Which is precisely why
the check has to be taken **at the argmax**, not as a max over labels, and why
reporting the max would have looked like a failure.

**Consistency that closes the loop with Phase 1.** `c_1(b*)` for even parity is
`5.666, 4.870, 4.462, 4.272, 4.213, 4.235, 4.312` at `n = 4..10`; Phase 1's
independently-extracted amplitude `A(n) = eps * lambda_1^{-T_reach}` is
`5.67, 4.87, 4.46, 4.27, 4.21, 4.24, 4.31`. **Identical.** So the rank-1
amplitude reproduces the exact curve's amplitude — §2.5's "Done when", by two
routes that share no code (a propagated deviation curve and a `2n`-character
eigenvector).

### 2.1 — the curve argmax table, with tie counts

Gated on the floor, per parity class, `q = 2`, `n = 4..9`, depths
`1,2,3,5,10,25,50,100,200`. Site 0 is the leftmost bit.

The structure is clean and the same at every `n`:

- **even parity:** shallow depth gives all-ones or a near-all-ones label with a
  large tie count (up to `x7` at `n=9`); the argmax then migrates to
  **`10...01`** — the two-endpoint label, `2^{n-1}+1` — with **tie count 1**,
  and stays there.
- **odd parity:** settles on **a single-endpoint label**, `0...01` / `10...0`,
  with **tie count 2** — the reflection pair.

Handover depth (where the identity stops moving): `T ~ 2` at `n=4` rising to
`T ~ 25` at `n=9` for even parity, `T ~ 10..50` for odd.

**The tie count is doing real work here and PATTERN is right to demand it.** At
`n=8` odd parity the bare argmax reports `00000001` at `T=50` and `10000000` at
`T=200`. Those are the same tie pair and the label has not changed; a table
without the tie count would record a spurious late-depth crossover. Same at
`n=9`.

**The curve argmax and the amplitude argmax agree above the handover depth** —
even parity `10...01`, odd parity the single endpoint — which is §2.5's other
"Done when" condition. Even parity wins the max over parities at every `n`
(`c_1 = 4.31` against `3.17` at `n=10`), so the delivered
`eps_r = max(eps_even, eps_odd)` is attained at `10...01`.

### 2.2 — the claim, as an interval with both ends

> **Claim (curve claim AND amplitude claim; they coincide here, and both are
> recorded).** Same-sign sector, `q = 2`. The weak relative error is attained at
> the **two-endpoint label `10...01`** in the even-parity class, tie count 1, and
> at a **single-endpoint label** in the odd-parity class, tie count 2 (reflection
> pair). Even parity attains the max over the two.
> **Verified range:** `n = 4..9`, `T >= T_hand(n)` with
> `T_hand = 2, 5, 10, 25, 25, 25` at `n = 4..9`; measured to `T = 200`
> (`n >= 7`) or until `eps_r < 1e-4`.
> **Exceptions, and they are the shallow-depth end:** below `T_hand` the argmax
> is all-ones or a near-all-ones label with tie counts up to 7 — `n=8` sits at
> all-ones `11111111` through `T=3`, and `n=9` through `T=3`. There is **no**
> late-depth exception in the measured range, unlike the calibration family.
> **Status: [V] over that box only.** Not checked at `q != 2`, not above `n = 9`,
> and no proof.

*Nothing here is coded as a shortcut yet, so there is no route to refuse outside
the range. When one is written it must refuse rather than extrapolate.*

## 2026-08-29 — Iggy Implementer (path) — CORRECTION: my hazard table was wrong by 1e3, and how it was caught

**The number I filed was wrong and I found it myself, by running §2.8's ablation
before fitting anything.** Recording the mechanism because the wrong version is
the plausible one and I will make it again otherwise.

**What I did.** I reported the second mode's residual at the deliverable depth as
`exp(-g_out(1) * T_reach)` — `1.7%` at `n=10` rising to `89%` at `n=64`. That is
the ratio of the **decay rates** `lambda_2^T / lambda_1^T` **with the amplitudes
discarded.**

**What is true.** The residual is
`sum_{i>=2} c_i(b*) lambda_i^T / (c_1(b*) lambda_1^T)`. Measured at
`T_reach(1e-3)`, even-parity block, at `b* = 10...01`:

| n | 6 | 8 | 10 | 11 | 12 |
|---|---|---|---|---|---|
| true residual | 2.5e-8 | 1.1e-6 | 1.8e-5 | 6.1e-5 | 1.7e-4 |
| what I filed | 2.7e-4 | 3.5e-3 | 1.8e-2 | 3.2e-2 | 5.1e-2 |
| overstated by | 1.1e4 | 3.3e3 | 1.0e3 | 5.3e2 | 2.9e2 |

**Why.** `b* = 10...01` is **reflection-symmetric**, and the one-wall
eigenfunction for momentum `k` goes like `sin(k pi (j+1)/n)`, which is
reflection-**anti**symmetric for even `k`. **So `u_k(b*) = 0` exactly for every
even `k`** — measured `|u_2(b*)| = 8.7e-15` against `|u_1(b*)| = 2.08` and
`|u_3(b*)| = 1.34` at `n=10`, and `c_2/c_1 ~ 1e-29` throughout `n=6..12`. The
competing mode is **`k=3`**, not `k=2`, and `lambda_3` is further down.

**What survives.** The qualitative conclusion is unchanged: rank 1 fails
eventually, because `g_out * T_reach` still decreases like `n^-2`. What moves is
the crossover — corrected model
`(c_3/c_1)(lambda_3/lambda_1)^{T_reach}` with `c_3/c_1 ~ 0.34`, giving `3e-3` at
`n=16`, `1.5e-2` at `n=20`, `9.6e-2` at `n=32`, `2.5e-1` at `n=64`. **[D], a
model, not a measurement**: it drops `k=5,7,...` and runs low against the
measurement by `1.5`–`20x` where both exist. Order of magnitude only.

**And the methodological sentence gets stronger, not weaker.** At `n<=12` the
residual is `<=1.7e-4` — perfect by any standard this project applies — and the
same fit is wrong by `10%` at `n=32`. The family looks well behaved exactly
where it can be checked, more so than I said.

**The general lesson, which is the reusable part:** *a ratio of decay rates is
not a residual.* `g_out` tells you how fast the competitor dies relative to the
survivor; it says nothing about whether the competitor was ever there. The check
is **whether the competing mode has any amplitude at the label you evaluate at**,
and on a symmetric label a symmetry can zero it exactly. `PATTERN.md` §0.3 and
§2.4 both frame the rank question in terms of `g_out` alone; on this family that
framing is off by `1e3`, in the conservative direction, and the correction is one
extra quantity the eigensolve already has. Filed as **D11**.

*How it was caught:* §2.8 says ablate before fitting. The ablation is what
disagreed with my table. Had I fitted first, a constant would have absorbed the
factor and the diagnosis with it — which is exactly what §2.8 exists to prevent,
demonstrated on a real error rather than argued.

---

# HANDOVER — 2026-09-01, Iggy (the `PATTERN.md` end-to-end pass on the seven open cells)

*Append-only. This heading is the live handover: if this session is cut off, read
from here down and everything above is settled record. Written as I go.*

**Task.** Run `PATTERN.md` end to end on `graphs/path` for the seven cells that
are not `spectral_gap_*`: `anticoncentration`, `relative_weak`,
`relative_strong`, `additive_weak`, `additive_strong`, and the two
`measurable_*` which equal the two `additive_*` at `k=2` by `prop:meas`. Five
derivations.

**State at the start of the pass.** Phase 0 + 0b done (`reference/phase0.json`),
Phase 1.1/1.2 done (`results/phase1.json`, `relative_weak`, `q=2`, `n=4..10`).
The folder had `ensemble.py`, `phase0.py`, `phase1.py` and nothing else — no
spectral module, no eigenvector, no amplitude, no notion modules. Auditor F76
(the multiplet-cut audit) is OPEN with no live consumer; the modules written in
this pass are its first consumers.

## Exploratory measurements taken before any module was written

All at `python` (3.14.7, numpy 2.5.2), dense
`2^n` route, `shared.kernels.apply_layer` over `ensemble.layers(n)`.

1. **Closed-form block spectrum re-gated.** One same-sign parity block's
   `2^(n-1)` eigenvalues are exactly the subset sums `1 - sum_{k in S} e_k` over
   `S subset {1..n-1}`, `e_k = (1 - 2c cos(k pi/n))/(n-1)`. Whole-multiset match
   to `<= 8.0e-15`, `n = 4..8`, `q = 2, 3`, **both** parity blocks.
2. **The two parity blocks are isospectral** to `<= 5.6e-15` at `n = 6, 8`
   (`q=2`), reproducing F76's `<= 8.7e-15` at `n = 6..12`, `q = 2,3,5`.
3. **Mixed complement = union of the two blocks minus one unit eigenvalue**, to
   `8.3e-15` at `n = 6` and `7.0e-15` at `n = 8`. So every non-unit mixed level
   is exactly two-fold and **only even ranks are legal in mixed** — F76
   confirmed independently here before writing a consumer.
4. **The stabiliser filter at `b* = 10...01`, measured, not inferred.** In the
   parity-0 block the top seven levels have the *same* live/dead pattern at
   every `n = 6, 8, 10, 11, 12`, `q = 2`:

   | level | subset `S` | `c_S(b*)` `n=10` | verdict |
   |---|---|---|---|
   | 1 | `{1}` | `4.31` | live |
   | 2 | `{2}` | `7.5e-29` | **dead** |
   | 3 | `{3}` | `1.79` | live |
   | 4 | `{1,2}` | `9.39` | live |
   | 5 | `{4}` | `1.5e-32` | **dead** |
   | 6 | `{1,3}` | `6.1e-29` | **dead** |
   | 7 | `{2,3}` | `1.1e-01` | live |

   So `lambda_next` (the largest **live** level below `lambda_1`) is
   `1 - min(e_3, e_1 + e_2)`, **not** `lambda_2 = 1 - e_2`.
5. **A tempting rule that is FALSE and is recorded so it is not re-derived.**
   "`S` is live iff `sum(S)` is odd" reproduces the top seven levels at every
   `(n,q)` above and **fails deeper and at odd `n`**: at `n = 7`, `q = 2`,
   `S = {1,2,3}` has `sum = 6` (even) and mass `6.57`, while `S = {1,2,4}` has
   `sum = 7` (odd) and mass `7.1e-29`. 26 of 54 distinct levels violate it
   there. `PATTERN.md` §2.4 test 2 says measure `c_i(a*)`, do not infer it from
   the group theory; this is what that instruction is worth on this family.
6. **`u_1` is not a one-body function of the label.** Least squares of `u_1`
   against `{1, a_j}`, `{1, (-1)^{a_j}}`, `{1, wall indicators}` and
   `{1, alternating-signed wall indicators}` leaves relative max residuals
   `0.20`–`0.85` at `n = 6, 8`, both parity blocks. So `PATTERN.md` §2.5b does
   **not** land here by any cheap form: the eigenvector is a genuine Slater
   determinant over the wall modes and the pointwise formula is the item this
   family's `README.md` already lists as unwritten. **Recorded as a negative
   result with its search space**, not as "not attempted".

## 2026-09-01 — Iggy Implementer (path) — 2.5b LANDS, and it lands exactly

Run 3 of this task (runs 1 and 2 died on machine sleep; run 2 left nothing on
disk and its note said "major result forming, verifying a closed form against
the dense eigensolve"). This is that result, re-derived from the notes above
rather than recovered. **It is not asymptotic. It is exact at finite `n`.**

### The form

Site 0 leftmost (`shared.kernels`' MSB convention). Write
`sigma_j(a) = (a_0 + ... + a_j) mod 2` for `j = 0..n-2` — the **prefix parity**
of the label. Then for `k = 1..n-1` and parity class `p`,

```
  raw_k(a) = sum_{j=0}^{n-2} sin(k pi (j+1)/n) (1 - 2 sigma_j(a))  +  w
  w        = -2 c sin(k pi/n) / (1 - 2 c cos(k pi/n))   if (k+p) odd,  else 0
  u_k      = raw_k / sqrt(E_pi[raw_k^2])
```

is **exactly** the parity-`p` block's eigenvector at `lambda_k = 1 - e_k`.

### Where it comes from — three lines, all already in this file above

1. The one-wall characters are `chi_{A_j}`, `A_j = {0..j}`, and
   `chi_{A_j}(a) = (-1)^{sigma_j(a)}` **identically**. So the "span of the `2n`
   characters with `wall(A) <= 1`" measurement of 2026-08-29 §6 *is* a pointwise
   formula; nobody had written the characters out as functions of the label.
2. The one-wall block is the Dirichlet path Laplacian on `n-1` positions
   (§2 above), whose modes are `sin(k pi (j+1)/n)`.
3. A wall falling off an end lands on `chi_empty` or `chi_[n]`, **both constant
   on a parity block**. Block triangularity then forces a zero-wall component,
   and the eigenvalue equation solves for it:
   `w (lambda_k - 1) = c (v_0 + (-1)^p v_{n-2})/(n-1)` with
   `v_0 + (-1)^p v_{n-2} = sin(k pi/n)(1 + (-1)^{p+k+1})`.

### The gate — `wall_form.stage_pointwise`, `results/wall_form.json`

| check | worst over `q = 2,3,5`, `n = 4..10`, both parities |
|---|---|
| componentwise eigenvalue-equation residual, **every** `k = 1..n-1` | `4.4e-16` |
| `k=1` vs dense `2^n` eigensolve, max relative | `2.7e-14` |
| `k=1` vs dense, **at the argmax label** | `9.3e-15` |

*An earlier version of this stage matched the closed form to solver columns by
eigenvalue and reported `1.0` deviations at `q = 3`, `n >= 8`. That was the
**matching** failing — two-wall levels interleave from `k ~ 3` (§3 above), so
the `k`-th one-wall level is not the `k`-th column — not the form. The
eigenvalue-equation residual has no such failure mode and is what the stage now
reports. Recorded because the wrong version looked exactly like a refutation of
the form at `q != 2`, i.e. like `PATTERN.md` 2.5b's "vary `q` before adding
digits" firing.*

### The coordinate change, which is what makes it cheap

Within one parity block `a -> (sigma_0, ..., sigma_{n-2})` is a **bijection**
onto `{0,1}^{n-1}` (`a_j = sigma_j XOR sigma_{j-1}`, `sigma_{-1} = 0`, and
`a_{n-1}` is forced by `sigma_{n-1} = p`). In those coordinates `u` is **affine
in the signs** `s_j = 1 - 2 sigma_j`, and `pi(a) ~ s^{|a|}`, `s = (q-1)/(q+1)`,
is an **Ising chain** on the `sigma` walk with both ends fixed. So:

- `max_b |u_1(b)| = (sum_j |c_j| + |w|)/norm`, at `s_j = sign(w) sign(c_j)`;
- every **moment** of `u` is a two-state transfer matrix, `O(n)`, no `2^n`;
- the normaliser, `A_rel`, `A_anti` and the ratio are `O(n)` closed forms.

### What that derives, that was previously measured

- **The dominant label.** `w < 0` for `k=1`, `p=0`, so the argmax signs are all
  `-1`: prefix parity odd at every site, i.e. `a_0 = 1`, `a_j = 0` in the bulk,
  and `a_{n-1} = 1` to close the parity — **`10...01`, tie count 1**. For
  `p = 1`, `w = 0` and the two global sign flips tie — **the endpoint pair
  `0...01` / `10...0`, tie count 2**. Both were measured at `n <= 9` in the
  2.1 entry above; they are now derived at every `n` and every `q`, and
  `stage_label_claim` re-sweeps the solved eigenvector at `n = 4..10`,
  `q = 2,3` and agrees on label, tie count and peak (`<= 8.2e-15`).
  **Tie unit: labels within one parity class.** On this family that equals the
  count of sign patterns, because the map is a bijection — which is a
  coincidence of this family, not a general fact.
- **Why `u_2(b*) = 0` exactly.** At `b* = 10...01` all signs are `-1`, so
  `raw_k(b*) = -sum_j sin(k pi (j+1)/n) + w`, and for even `k` **both** terms
  vanish (the sine sum cancels `j <-> n-j`, and `w = 0` since `k+p` is even).
  The `8.7e-15` measured in the CORRECTION entry above is an identity.
- **`<pi, u_1> = 0`** is a cancellation between the sine sum and `w`, not an
  assumption; `raw_moments` returns `E_pi[raw]` and it is `0` to `1e-16`.

### Teeth (`stage_teeth`, `n=8`, `q=2`, even parity)

| corruption | eigenvalue-equation residual | argmax |
|---|---|---|
| none | `3.2e-16` | `10000001` |
| `w -> +|w|` (right size, wrong sign) | `1.4e-2` | **`00000000` — moves to all-zeros** |
| `w -> 0` (drop the zero-wall term) | `8.7e-3` | — |
| `sigma_j -> a_j` (raw bit, not prefix parity) | `3.6e-1` | — |

The sign tooth is the one worth having: `w`'s **magnitude** is fixed by the
Laplacian and its **sign** only by the eigenvalue equation, and flipping it
leaves `max_b|u|` numerically unchanged (`sum|c_j| + |w|` either way) while
moving the dominant label from `10...01` to all-zeros — i.e. it converts the
`relative_weak` claim into the `anticoncentration` one. I had this backwards in
the first draft of `argmax_label` and the peak value did not notice.

## 2026-09-01 — Iggy Implementer (path) — the mixed sector, transported, and the strong notions

`families/graphs/path/mixed_form.py`, `results/mixed_form.json`, 2.4 s.

### The transport, and why no crossover measurement was needed

`PATTERN.md` 2.5 Test 1 splits the sector transport by whether the object is
**exact** or **asymptotic**, and the wall form is exact — the eigenvalue
equation closes at `4.4e-16`, not at `O(1/n)`. So the transport is symbolic and
`cond(M) = 2.618^n` never enters. I did not measure `A(b)`; it is not the branch
this lands in. *That distinction is the single most useful sentence in 2.5 for
this family and it did not exist a week ago.*

With `m^T e_0 = (1,-1)^T`, `m^T e_1 = (q+1,q-1)^T`, `M = m^{(x)n}`, characters
transport as

```
  (M chi_A)(b) = 2^n q^{n-|A|} 1{ Z(b) subset A },     Z(b) = {i : b_i = 0}
```

so a one-wall character survives only where every zero of `b` sits in a prefix
(or a suffix). Summing gives, for every `b` but the absorbing all-ones label,

```
  u^mix_{k,p}(b)  ~  (-1)^{k+1} F(R(b))  +  (-1)^p [ F(L(b)) + w ],
  F(t) = sum_{i=1}^{t} sin(k pi i / n) q^i
```

with `L`, `R` the counts of **leading and trailing ones**. *The mixed
eigenvector of this family is a function of two integers.*

| gate | worst over `q = 2,3,5`, `n = 4..10` |
|---|---|
| componentwise eigenvalue equation, `k = 1,2`, both `p` | `3.4e-16` |
| `<u_sym, u_anti>_{L2(pi)}` | `2.5e-16` |
| `u_sym^2 + u_anti^2` vs the dense rank-2 projector diagonal | `1.3e-13` |
| value at the absorbing all-ones label (must be 0) | `1.9e-16` |

The last one is worth flagging: it is an **identity** of the transported form,
not a boundary condition I imposed. The `w q^n` term that only that label sees
cancels the whole character sum.

### The canonical basis is a THIRD mechanism, and `PATTERN.md` 2.5b has two

2.5b's `r > 1` branch offers (i) a plane with a **localized** member — kill it
with a Dirichlet condition, `graphs/complete` — and (ii) two smooth profiles,
no canonical basis, quote projector-measurable things only. **This plane is
neither.** Its members are the images of the two same-sign parity blocks, which
in the mixed sector is the split by **reflection parity** (`p=0` gives
`F(R)+F(L)+w`, symmetric; `p=1` gives `F(R)-F(L)-w`, antisymmetric). Reflection
is a graph automorphism, so the operator commutes with it and the split is
fixed by the operator: **canonical, both members simple inside their own
symmetry sector, neither localized, and no solver involved.**

Suggested third bullet for that branch: *"if the operator commutes with a
symmetry that acts nontrivially on the plane, the isotypic split is canonical
and each member is simple within its symmetry sector — no localized direction
required. Check the automorphism group before reading the projector
diagonal."* This is cheaper than the projector-diagonal test and it applies to
any family with a nontrivial `Aut(G)`.

### Both strong notions, against exact

`stage_exact`, `n = 4,6,8`, `q = 2,3`, depths chosen from the roundoff floor:
`exact/estimate` reaches `1.000000` for **both** `relative_strong` (rank-2
projector diagonal) and `additive_strong` (rank-2 `l1`). The relative one
approaches `1` **from above** and the additive one **from below** — which is
`PATTERN.md` 0.4 exactly: the quadratic truncation is a lower bound and the
`l1` one is not a bound at all.

**A bug worth recording because the wrong version looked converged.** The first
version advanced depth by `matrix_power(K, 71)` applied repeatedly. The ratios
drifted to `1.04` (`n=8`) and `1.21` (`n=6`) and then sat **flat** there across
several depths — which reads exactly like a converged amplitude that is a few
percent wrong, i.e. like a real modelling error. It is accumulation: squaring a
row-stochastic `K` with absolute error `E` gives `KE + EK`, the error grows with
the depth of the squaring tree, and the deviation being measured is `1e-8` of
the row. Single-step iteration to the identical depths returns `1.000000`.
*A flat wrong ratio is not evidence of convergence.*

### `relative_strong` needed no `4^n` pair sweep

`PATTERN.md` D: `edge_averaged` is a mixture over gate sets of Haar gates on
**disjoint supports**, i.i.d. across depth, so `cor:gramgaterule` gives `A1''`
at every depth and the mixed pair max **equals** the mixed diagonal max. Cited,
not measured. The measurement was taken anyway because it is free —
`pair/diag = 1.000000` at every `n`, `q` and depth — and is recorded as an
**observation**, per D's third rider, not as confirmation.

### The numbers

`A_relative(mixed)` runs `3.9e1, 2.5e3, 2.2e5, 2.5e7, 1.4e16, 3.4e34` at
`n = 4, 8, 12, 16, 32, 64` (`q=2`) against `A_relative(same)` of `5.7 .. 17.5`.
The mixed argmax is the **single-zero label at an end of the chain**, `01...1`
and `1...10`, classes `(0,n-1)` and `(n-1,0)`, **2 labels**; the additive-strong
argmax is the same pair. Both tie counts are quoted in labels and the class
count is quoted beside them, because they differ in the bulk.

## 2026-09-01 — Iggy Implementer (path) — the three weak readouts, F44's ratio, and the erf price

`wall_form.stage_weak_exact` / `stage_erf_ablation`, 36 s total for the module.

### All three weak notions, off one propagation

`n = 4,6,8`, `q = 2,3`, depths from the floor. `exact/estimate` = `1.000000`
for `anticoncentration`, `relative_weak` and `additive_weak` at every depth
above the elbow and below the roundoff floor. The three share `lambda_1`
exactly and differ **only** in the amplitude — `u_1(0)^2`, `max_b u_1(b)^2`,
`max_b|u_1| E_pi|u_1|` — which is `PATTERN.md` C's "same rate, the separation is
in the amplitude" and B's "the deleted label step reappears as the gap",
measured as the same fact.

### Auditor F44 answered, including the part it declined to answer

F44 measured `anticoncentration/relative_weak` climbing with both `n` and `T`,
named the same argmax label I derive, and said explicitly **do not state the
ratio as converging to 1 — there is no evidence either way.** There is now:

```
  anticoncentration / relative_weak  ->  ( (S + w) / (S + |w|) )^2 ,
  S = sum_j sin(pi(j+1)/n) = cot(pi/2n),   w = -2c sin(pi/n)/(1 - 2c cos(pi/n))
```

because all-zeros is the all-`+1` sign pattern, the argmax is the all-`-1` one,
and the normaliser cancels. Measured against the exact curves it agrees to six
digits at every `(n, q, T)` above the elbow: `0.089472` at `n=4`, `0.232973` at
`n=6`, `0.386285` at `n=8` (`q=2`), `0.283331 / 0.508805 / 0.662747` at `q=3`.
`S ~ 2n/pi` and `|w| -> 2 pi c/(n(1-2c))`, so the ratio is
`1 - 4|w|/S + O(S^-2) = 1 - O(n^-2)`: **it converges to 1, from below, like
`n^-2`.** Closed-form values: `0.9272` at `n=32`, `0.9810` at `n=64`,
`0.9952` at `n=128` (`q=2`).

So on this family anticoncentration is a strict lower bound on `relative_weak`
at every finite `n` — F44's safe direction stands — and the two become the same
deliverable asymptotically. F44's suggestion 3 was the right call on the
evidence it had; the closed form is what changes it.

### `E_pi|u_1|` made deterministic, and the tail that is the whole accuracy

`E|X| = (2/pi) int_0^inf (1 - Re phi(t))/t^2 dt` with `phi` the characteristic
function of the Ising chain — a complex two-state transfer matrix, `O(n)` per
`t`. Split at `tmax`, integrate the tail's `1` **analytically** as
`(2/pi)(1/tmax)`.

**Without the analytic tail the quadrature is `1.2%` low at every `n` and `q`
tested** — a flat, `n`-independent, entirely plausible deficit which is
`2/(pi tmax)` exactly. With it: `<= 3.2e-4` against the dense `2^n` value at
`n = 6..12`, `q = 2,3,5`, and `0.017 s` at `n = 128`. A Monte Carlo route with
exact backward sampling is kept as an independent second opinion and agrees
within its stated standard error.

`phi` does **not** decay to zero here — the sine coefficients repeat
(`c_j = c_{n-1-j}`), so the label distribution has atoms and `|phi| ~ 0.1` at
`t = 2000` — so the stopping test is on `2|phi|/(pi tmax)`, the bound on the
dropped term, and not on `|phi|`.

### The `erf` closure, priced in layers, at two `q`

The closure is this family's rank-1 formula with `E_pi|u_1|` frozen at
`sqrt(2/pi)` and nothing else changed. `E_pi|u_1|` runs `0.854, 0.840, 0.829,
0.813, 0.805, 0.801` at `n = 8,12,16,32,64,128` (`q=2`) — decaying towards
`sqrt(2/pi) = 0.79789` but not there. Cost:

| `q` | `n = 8` | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| 2 | `-1.79` | `-2.64` | `-2.78` | `-2.76` | `-2.74` |
| 3 | `-0.80` | `-0.86` | `-0.87` | `-0.87` | `-0.86` |

layers, and the `l1` route costs `0.000` by construction. Two things to carry:
the cost **saturates** rather than growing, so it is a constant that could be
absorbed — and it is a **different** constant at each `q`, so it cannot be
(`PATTERN.md` 2.5b, vary `q` before adding digits). And the sign is negative:
the closure **under-states** the amplitude, hence the depth, which is the
direction that certifies a design that has not been certified.

*This is a different shape from `graphs/complete`, which reports `+0.57` layers
flat at `q=2` and sign-alternating at `q=3`. Same closure, different family,
different constant and different sign. Routes transfer; constants do not.*

## 2026-09-01 — Iggy Implementer (path) — Phase 3: the seven cells, and the weak/strong split

`families/graphs/path/deliverables.py`, `results/deliverables.json` plus one
`path__<notion>__<sector>__formula.json` per cell. 11 s.

Every notion on this family has the **same rate** and differs only in `A`, so
`T_reach(eps) = ln(A/eps)/(-ln lambda_1)` with `lambda_1` exact at every `n`.
Local log-log exponent of `T_reach(1e-3)` over `n = 48..128`:

| cell | `q=2` | `q=3` | shape |
|---|---|---|---|
| `relative_weak` | `1.13, 1.12, 1.11` | `1.13, 1.11, 1.11` | `n ln n` |
| `anticoncentration` | `1.14, 1.12, 1.11` | `1.13, 1.11, 1.11` | `n ln n` |
| `additive_weak` = `measurable_weak` | `1.09, 1.08, 1.07` | same | `n ln n` |
| `relative_strong` | `2.02, 2.02, 2.02` | `2.03, 2.03, 2.02` | **`n^2`** |
| `additive_strong` = `measurable_strong` | `1.91, 1.96, 1.99` | `1.99, 2.01, 2.02` | **`n^2`** |

**The strong/weak gap on this family is a power of `n`, not a constant factor**,
and the mechanism is visible in the closed form: the mixed eigenvector grows
like `q^{L}` in the number of leading ones, so `ln A_strong = Theta(n)` while
`ln A_weak = Theta(ln n)`, and both are multiplied by `(n-1)/(1-2c)`.

*Filename collision, recorded because it destroyed data.* The first run wrote
`path__<notion>__<sector>.json` per `CONVENTIONS.md` 7 and **overwrote
`path__relative_weak__same.json`, which is `phase1.py`'s exact curve.**
Restored from git; the formula rows now carry a `__formula` suffix. A measured
curve and a closed-form depth law are two objects and the naming convention as
proposed gives them one name. Reported as a `CONVENTIONS.md` gap.

## 2026-09-01 — Iggy Implementer (path) — how wrong rank 1 is at the depth the deliverable is quoted at

`wall_form.stage_rank1_residual`. This is the number D4 and `rem:invisible`
were about, computed rather than modelled.

The 2026-08-29 correction established that a ratio of decay *rates* is not a
residual, and that the model I put in its place (`(c_3/c_1)(lam_3/lam_1)^T`,
tagged `[D]`) ran low by `1.5`–`20x`. The closed form replaces both. Two
columns: `exact` sums **every** mode of the parity block from the dense
eigensolve (`n <= 12`); `one_wall` is the closed form's `k >= 2` sum, available
at every `n` and a **lower bound**, since the multi-wall levels are not written
in closed form here and at `b*` some carry more amplitude than `u_1` does.

| `q` | `n` | one-wall | exact | exact/one-wall | cost in **layers** |
|---|---|---|---|---|---|
| 2 | 6 | 2.7e-10 | 2.2e-8 | 81.3x | 0.00 |
| 2 | 8 | 2.1e-7 | 1.1e-6 | 5.1x | 0.00 |
| 2 | 10 | 1.2e-5 | 1.8e-5 | 1.5x | 0.00 |
| 2 | 12 | 1.4e-4 | 1.6e-4 | 1.1x | 0.01 |
| 2 | 32 | 4.2e-2 | — | — | 6.25 of 1382 |
| 2 | 64 | 1.07e-1 | — | — | 31.8 of 3059 |
| 2 | 128 | 1.59e-1 | — | — | 93.4 of 6626 |
| 3 | 12 | 8.1e-3 | 8.3e-3 | 1.0x | 0.21 |
| 3 | 128 | 1.84e-1 | — | — | 53.5 of 3440 |

**Two things settle here.**

1. **The one-wall column becomes the whole residual.** `exact/one_wall` runs
   `81.3, 5.1, 1.5, 1.1` at `n = 6,8,10,12` (`q=2`) and is `1.0` throughout at
   `q=3`. The multi-wall admixture dies with `n`, so the closed-form column is
   a lower bound that becomes tight, not a lower bound of unknown looseness.
2. **The hazard is real in the amplitude and small in the deliverable.** Rank 1
   is `16%` wrong in the *amplitude* at `n = 128` — which is what the earlier
   entries predicted qualitatively and is a genuine failure of rank 1 — and
   that costs `93` layers out of `6626`, i.e. **`1.4%` of the depth.** Because
   `T_reach = ln(A/eps)/(-ln lambda_1)`, an amplitude error enters
   logarithmically: `ln(1 + res)/(-ln lam_1)`.

So `PATTERN.md` D4's worry ("rank 1 is *true* and, at the depths a deliverable
is quoted at, vacuous") is **half right on this family and the half matters**:
the amplitude does degrade, at exactly the rate that entry predicted, and the
deliverable does not, because the deliverable is a logarithm of the amplitude.
*The currency the residual is quoted in decides whether the hazard is a
problem.* The `1.4%` is now attached to every `n >= 32` row this family reports.

*A `nan` that would have deleted the rows it appeared in.* The first version
computed `lambda_i^T` at a fractional `T`. Subset sums push levels deep in this
spectrum **negative**, and a fractional power of a negative eigenvalue is `nan`
which propagates through the sum — so the whole residual came back `nan` at
exactly the `(n, q)` where the first negative level appears, and at no other.
Rounding `T` to an integer fixes it and moves the ratio by `lambda^0.5`.
A check that fails only where the object is interesting is worse than one that
fails everywhere.

## 2026-09-01 — Iggy Implementer (path) — the handover depth is `n^3` and the deliverable band sits deep inside the elbow; the miss is still bounded

`deliverables.handover_depth`, added after the residual stage because the two
answer the same question in opposite currencies and only together are they the
answer.

`PATTERN.md` 2.5 asks for the handover depth `ln(R_r/eta)/ln(lam_1/lam_{r+1})`
with the **true** denominator, and warns (from `graphs/complete`) that it can
be `~2.2x` the depth-to-reach-`1e-3`, flat in `n`. Here, at `eta = 1%`, and
with the competitor being `k = 3` rather than `k = 2` (`u_2(b*) = 0` is an
identity):

| `n` | 8 | 32 | 128 |
|---|---|---|---|
| `T_reach(1e-3)` | 220 | 1382 | 6625 |
| handover (1%) | 57 | 2788 | 160294 |
| ratio | `0.26` | `2.0` | **`24`** |

**So the ratio is not flat here, it grows like `n^2/ln n`** — handover is
`Theta(n^3)` (the competitor gap `e_3 - e_1` is `Theta(n^-3)`) against
`T_reach = Theta(n ln n)`. That is `D4`, quantified: at every deliverable depth
from `n ~ 16` up, the family is **inside the elbow**, and by an increasing
margin.

**And the miss is bounded, which is the other half and is not obvious from
that table.** The residual at `T_reach` is
`R (lam_3/lam_1)^{T_reach}` with `R = (u_3(b*)/u_1(b*))^2`, and
`(e_3 - e_1) T_reach ~ n^-3 * n ln n -> 0`, so the exponential does **nothing**
asymptotically and the residual saturates at `R ~ 0.34`. Measured `4.2e-2`,
`1.07e-1`, `1.59e-1` at `n = 32, 64, 128` — climbing towards it slowly. In
layers that ceiling is `ln(1.34)/(-ln lam_1) = 1.5n` out of
`T_reach ~ 5n ln(A/eps)`, i.e. **`~3.4%` of the depth, and it saturates.**

> So the correct statement about this family is neither "rank 1 is fine" nor
> "rank 1 is vacuous". It is: **the band is inside the elbow at every size that
> matters, the amplitude error tends to `34%`, and the depth error tends to
> `3.4%` and stops.** The two numbers differ by `ln`, which is the whole reason
> the currency has to be named.

Both are now fields on every deliverable row (`handover_depth_1pct`,
`rank1_residual_at_T_reach`), so no row quotes an amplitude without the depth
it becomes valid at.

## 2026-09-01 — Iggy Implementer (path) — `C/A` is computable here, and the reason generalises

`PATTERN.md` C 2.3b marks itself **"Pending — the theory does not resolve this
yet"**: `C = sum_{i>r} |u_i(b)| ||u_i||_{L1(pi)}` needs *every* eigenvector
above the cut, which 0.3 and 2.5 forbid obtaining, and no cheap proxy is
allowed. **That obstruction is about a solver.** On a family whose eigenvectors
are a closed-form family indexed by a momentum, every `u_k` is an `O(n)`
evaluation and the sum is a sum. So this cell reports `C/A` rather than a gap:

| `q` | `n=6` | 8 | 12 | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|---|---|---|
| 2 | `0.710` | `1.149` | `1.703` | `2.047` | `2.432` | `2.655` | `2.924` | `3.094` |
| 3 | `0.666` | `0.933` | `1.267` | `1.476` | `1.733` | `1.900` | `2.121` | `2.272` |

**Scope, stated with the number:** one-wall modes only, so it is a **lower
bound** on the full `C`. No `L2` proxy is substituted anywhere.

**And it reads as condemning a rank that the direct measurement exonerates**,
which is worth recording as a fact about the diagnostic. `C/A ~ 3` at `n = 64`
says by 2.3b's own rule "you are at the wrong rank", and there is no legal
higher rank on this family (no cluster boundary at any `r`, established
2026-08-29). The direct residual at the same `(n, q)` is `0.107`. The two are
consistent — `C` is a sum of absolute values with no cancellation and no decay
factor, so it is a bound and a loose one — but the operational reading differs.
*On a family where the residual itself is computable, `C/A` is the weaker
statement and should not override it.* Suggested clause for 2.3b: "if you can
compute the residual directly, report both and say which one the verdict rests
on."

### Cap compliance, and one thing that broke it

Adding this stage put `wall_form.py` at `114.7 s` and `deliverables.py` at
`158 s` — over the 120 s project cap. Cause: `E_pi|u_k|` is an adaptive
quadrature and `deliverables.py` asked for the same `(n, q)` once per
additive/measurable notion, four times over. Fixed with a memo keyed on the
argument tuple (a cache, not a store of results — nothing reads it to
*establish* a number) and a cap on the adaptive `tmax`, which changed no
printed digit. Now `wall_form.py` `36.4 s`, `deliverables.py` `21.8 s`,
`mixed_form.py` `3.2 s`, all measured against **120 s**, not against the 600 s
`CAP_SECONDS` currently in force.

## 2026-09-01 — Iggy Implementer (path) — the seven blank summary cells are fillable; `rho = 1/q` is a theorem, not a fit

`theory.tex` carried, in a comment, the statement that "no closed asymptotic
amplitude exists to put there" and left seven cells blank. That was wrong. All
five distinct amplitudes have closed large-`n` forms, all five are derived
rather than fitted, and the derivations run through one fact.

### The fact, and it took ten minutes rather than an extrapolation

The lead handed to me was a two-point Richardson extrapolation of the measured
`relative_weak` amplitude landing on `rho = 0.500000` at `q = 2` and
`0.333333` at `q = 3`, with the (correct) instruction to check the mechanism
rather than the constant, because a two-point extrapolation hitting `1/2` is
exactly the shape that produced `graphs/complete`'s wrong `sqrt(pi/2)` the same
morning.

There is nothing to extrapolate. `wall_form.py`'s own module head already says
`pi(a) ~ s^{|a|}` becomes an Ising chain on the prefix-parity walk, and an
Ising chain's transfer matrix is `T = [[1,s],[s,1]]` with eigenvalues `1 +- s`.
The spin-spin correlation of a two-state chain is the ratio of those to the
`|j-l|`, i.e.

```
    rho = (1 - s)/(1 + s),        s = (q-1)/(q+1)   =>   rho = 1/q.
```

`s -> (1-s)/(1+s)` is an **involution**, so `s = (q-1)/(q+1)` and `rho = 1/q`
are each other's images, and the same involution run backwards is why `s`
reappears in `(1-rho)/(1+rho)` inside every weak amplitude. `1/2` and `1/3` are
`1/q`, exactly, for the reason that `s` is `(q-1)/(q+1)`.

With the fixed ends `sigma_{-1} = 0`, `sigma_{n-1} = p` the finite-`n` forms
come out of `T^m = ((1+s)^m/2)(1 + rho^m sigma_i sigma_j)` in four lines:

```
    E_pi[s_j]      = (rho^{j+1} + se rho^{n-1-j}) / (1 + se rho^n)
    E_pi[s_j s_l]  = (rho^{|j-l|} + se rho^{n-|j-l|}) / (1 + se rho^n),
                                                       se = (-1)^p
```

**exact at finite `n`**, not asymptotic. Gated two ways in
`asymptotics.stage_rho`: against an independent explicit transfer matrix at
every `(j,l)` (`1.0e-15`, `q = 2,3,5,7`, `n = 4..40`, both parities) and
against the dense `2^n` stationary measure (`1.4e-14`, `n <= 10`). The second
is the one that matters — a wrong `pi` is the failure class
`_agents/correctness-auditor/notes.md` C1 says no structural oracle catches.

### The rest of the weak rows is arithmetic, and I did it before measuring

`max_b|raw_1| = S + |w|`, `S = cot(pi/2n) = 2n/pi - pi/(6n) + ...`; the
normaliser is the lattice sum with the correlation above; and three facts
close it: `sum_{m=1}^{n-1} sin^2(pi m/n) = n/2` *exactly*, the Toeplitz
multiplier `(1-rho^2)/(1 - 2 rho cos(pi/n) + rho^2) -> 1/s`, and every
boundary defect being `O(n^-2)` absolute against an `O(n)` bulk because `sin`
vanishes linearly at both ends. So `E_pi[raw^2] -> (n/2)/s` and

```
    A_rw = (8/pi^2) s n [1 + K/n^2],   K = pi^2 (3q/(q-1)^2 - 1/6)
```

with the three pieces of `K` each traceable: `-pi^2/6` from `cot^2`,
`+2 pi^2 q/(q-1)^2` from `2|w|/S`, `+pi^2 q/(q-1)^2` from the `cos(pi/n)` in
the multiplier.

**`K` was written down before it was measured**, which is the whole point. The
flatness column `n^2(A/A_leading - 1)` gives

| `q` | 2 | 3 | 5 | 7 |
|---|---|---|---|---|
| predicted `K` | `57.5727` | `20.5617` | `7.6078` | `4.1123` |
| measured at `n = 512` | `57.5736` | `20.5617` | `7.6078` | `4.1123` |

and the column is flat from `n = 64` on. Checking `A/n -> (8/pi^2)s` instead
would have passed on any form with a wrong `1/n` term.

### `sqrt(2/pi)` was a closure; it is now a series with a computed coefficient

`PATTERN 24` says a readout closure is a separate approximation with its own
error, and `E_pi|u_1| -> sqrt(2/pi)` was carried here with no error at all.
It has one, at `O(1/n)`, and it is computable because the chain is.

`u_1` has mean `0` and variance `1` exactly. Odd cumulants vanish to the order
kept — the bulk chain is spin-flip symmetric and the boundary breaks that only
within `O(1)` sites, where `c_j = O(1/n)` — so Edgeworth on `E|X|` leaves only
`kappa_4`:

```
    E|X| = sqrt(2/pi) (1 - kappa_4/24 + kappa_3^2/24 + ...)
```

and `kappa_4` of the weighted chain sum is `(sum_j c_j^4) Lambda''''(0)` with
`Lambda(t) = ln[(cosh t + sqrt(s^2 + sinh^2 t))/(1+s)]` the chain's scaled
cumulant generating function. That expands to `Lambda''(0) = 1/s` (which is
the variance, so it is a free check on the algebra) and
`Lambda''''(0) = (s^2 - 3)/s^3`. With `sum_j sin^4 = 3n/8`,

```
    E_pi|u_1| = sqrt(2/pi) [1 + (3 - s^2)/(16 s n) + O(n^-2)]
```

Measured `n * (E|u_1| - sqrt(2/pi))` Richardson-extrapolated once:
`0.4322 / 0.2743 / 0.1912 / 0.1621` at `q = 2,3,5,7` against predicted
`0.43217 / 0.27431 / 0.19116 / 0.16207`. So

```
    A_aw = A_mw = (4/pi) sqrt(s n/pi) [1 + (3-s^2)/(16 s n) + O(n^-2)]
```

and this row's error term is genuinely one order worse than the relative
row's, which is a property of the `l1` readout and not of the fit.

### The strong rows admit exactly the same treatment, and one of them surprised me

I expected these to resist, since the amplitudes are exponential. They do not.
Two structural facts do the work, both of them already latent in
`mixed_form.py` and neither previously written down:

1. **The class mass is a product measure.** `mass(l,r) = p(l)p(r)` with
   `p(t) = (1-q^{-2})q^{-2t}`, up to the `l+r <= n-1` truncation, which is
   `O(q^{-2n})`. So `l` and `r` are independent geometrics and every class-grid
   expectation factorises.
2. **`F[n-1]` has an exact closed form**, `q sin(pi/n)(q^n+1)/(q^2 - 2q cos(pi/n) + 1)`,
   from summing `Im[z^i]`, `z = q e^{i pi/n}`, and the `n-1` endpoint
   collapsing to `z^{n-1} = -q^{n-1}e^{-i pi/n}`.

Then `E_pi[raw_p^2] -> n/s` for **both** parities (they are equal because
`E[F_r(F_l+w)] = 0`, which is factorisation plus `w = -2 m1` — measured at
`|N_0^2 - N_1^2|/N^2 <= 1.5e-16` from `n = 64` on), `E[F_r] = m1 =
q pi/(n(q-1)^2)`, and

```
    A_rel_strong = 2 F[n-1]^2/N^2 -> 2 pi^2 q^{2n+2} / ((q-1)^3 (q+1) n^3)
```

For the additive one the `r = 2` combination at the argmax class `(0, n-1)`
collapses, after the `w`-terms cancel between the two members, to

```
    g(l,r) = (2 F[n-1]/N^2) (F[r] - m1) + O(q^{-n})
```

— a function of `r` alone, and **centered**, which is the `<pi, g> = 0` that
`amp_additive_strong` already asserts as `mean_residual`. A centered
non-negative variable has `E|g| = 2 E[g^-]`, and the entire negative part sits
on `r = 0` alone because `F[0] = 0 < m1 <= F[1]` (`F[1]/m1 -> (q-1)^2`, which
is `1.0005` at `q = 2, n = 192` — marginal, and reported as a margin rather
than a pass, because a check that answers `1.000` is not a check). Hence
`E|F_r - m1| = 2 m1 (1 - q^{-2})` and

```
    A_add_strong = A_meas_strong -> 4 pi^2 q^n / ((q-1)^2 n^3)
```

**`q^n`, not `q^{2n}`.** The `l1` readout sees `F[n-1] m1 / N^2`, not
`F[n-1]^2/N^2`, so its exponential rate is *halved*. Both strong cells are
still `Theta(n^2)` in depth — the README's existing claim survives — but their
leading depth coefficients differ by exactly `2` (`10 ln q * n^2` against
`5 ln q * n^2`, in units of `1/(1-2c)`), and "all four strong cells are `n^2`"
hides that.

Flatness, `n^2(A/A_hat - 1)`, flat from `n = 64`:

| `q` | 2 | 3 | 5 | 7 |
|---|---|---|---|---|
| `relative_strong` | `-23.0` | `-10.69` | `-6.37` | `-5.21` |
| `additive_strong` | `-23.0` | `-10.69` | `-6.37` | `-5.21` |

### The two columns are identical, and that is a fact rather than a bug

I checked, expecting a copy-paste error. The two exact strong amplitudes are in
a closed ratio at **every finite `n`**:

```
    A_add_strong / A_rel_strong  =  2 (q^2 - 1) q^{-(n+2)} / (1 - q^{-2n})
```

worst relative deviation `6.2e-15` over `q in {2,3,4,5,7,11}`, `n = 4..64`.
The `1/(1-q^{-2n})` is `class_mass`'s own normaliser. So every power-of-`n`
correction is common to the two rows and the columns coinciding is a
consequence.

**This is measured, not derived.** The derivation above produces the ratio only
to leading order; that it is exact at `n = 4` is unexplained and is now an open
question in `README.md`. Recorded rather than smoothed over, because an
unexplained exact identity is either a theorem worth having or a shared
mistake, and I cannot tell which from here.

### Two overflows, both of which made reachable things unreachable

- `mixed_form.class_mass` formed `q**(2.0*n) - 1.0` and then divided by it.
  At `q = 5, n = 256` that is an `OverflowError` on a Python int; at
  `q = 5, n >= 110` it is `inf` in float64. Because `deliverables.amplitudes`
  calls the mixed route unconditionally, this made the **weak** amplitudes
  unreachable at `q = 5, 7` for a reason having nothing to do with them.
  Rewritten with the `q^{2n}` divided out algebraically —
  `x^2 q^{-2(l+r+2)}/(1-q^{-2n})` — bit-identical where the old expression was
  finite (gated in `tests/test_path_asymptotics.py`).
- `wall_form.raw_moments` and `_char_fn` accumulated the unnormalised chain
  mass `(1+s)^n`, which reaches `inf` near `n = 2048` for `q = 3,5,7` and then
  produces `nan` silently — the amplitude simply stopped existing, with a
  `RuntimeWarning` and no error. Rescaled by `(1+s)` per step; all three
  accumulators are linear in the measure and only ratios are read, so no
  printed digit moved.

`deliverables.amplitudes(n, q, weak_only=True)` now exists so a caller wanting
the weak rows cannot be stopped by the strong ones. That is a contract, not an
optimisation, and it is tested at the `(n,q)` that used to raise.

### What I did NOT do, and the caveat that has to travel with the strong rows

These are asymptotics of the **rank-1** (weak) and **rank-2** (strong)
amplitudes — the objects all seven cells of this family are already built on —
and not of the exact amplitude. The truncation deficit is F82's number and it
is the more dangerous one: `Theta(n)` and **not** saturating in the strong
amplitude (`1.79x` low at `n = 128`), against `~34%` and saturating in the
weak one. In the **depth** it is `0.2-0.34%` and `3.4%`. So a strong amplitude
row quoted alone is wrong by a growing factor; the depth row it feeds is right
to a third of a percent. Both belong in the table caption, and F82 is still
open.

### Where `PATTERN.md` sent me to `theory/`, as instructed to report

Nowhere — but the reason is worth saying, because it is not a compliment to the
document. `PATTERN.md` was rewritten to 126 bullets while I was working, and
the bullets it now carries (2, 22, 24, 27) named the right obligations: state
the order of limits, the amplitude is `u(b)^2`, a readout closure is a separate
approximation with its own error, ablate before fitting and vary `q` over three
values. Every one of those changed what I did. What I needed and got from
`families/graphs/path/` instead of from `PATTERN.md` was the *family* content —
that `pi` is an Ising chain in prefix-parity coordinates — and that is exactly
where it should live. **One gap:** bullet 24 says to declare a readout closure
as a separate approximation, and nothing in the document says that a closure
whose error is *computable* should be computed rather than declared. That is
the difference between `[F]` and `[D]` on this row, and it was a coin flip
whether I looked. Suggested addition to 24: "if the closure's leading error is
computable, compute it — a declared closure with an unpriced error is a fitted
constant wearing a derivation's clothes."

### Addendum, same day — the theorist's independent derivation, and where it lands

Theo derived the weak forms from the exact eigenvector without seeing either
the coordinator's extrapolated constants or mine. **Both `1/n^2` coefficients
agree exactly**, and the additive `1/n` coefficient agrees after one line of
algebra: his `(q^2+4q+1)/(8(q^2-1))` and my `(3-s^2)/(16 s)` are the same
number, since `3(q+1)^2 - (q-1)^2 = 2(q^2+4q+1)`. His `C_2 = A`,
`C_4 = A - 3A^3` with `A = (q+1)/(q-1)` is my `Lambda''(0) = 1/s`,
`Lambda''''(0) = (s^2-3)/s^3`, identically. Two derivations from different
starting points, agreeing on every coefficient.

**What his route has that mine did not: the normaliser is EXACT at finite `n`,
not asymptotic.** I had argued the boundary defects away as `O(n^-3)`
relative; in fact they cancel, and

```
    E_pi[raw_1^2] = (n/2) kappa (1 -+ nu)/(1 +- nu),   nu = q^-n,
    kappa = (q^2-1)/Delta,  Delta = q^2 - 2q cos(pi/n) + 1
```

with the upper signs on the even block. Adopted as the primary statement in
`asymptotics.exact_norm` / `exact_weak_closed`, because it upgrades every
expansion from "estimate the discarded term" to "expand a closed form", and
it makes `A_rw` and `A_ac` `O(1)` arithmetic at any `n`. **My contribution to
it is the overlap gate**, which is what an independent route is for: confirmed
against `wall_form`'s transfer matrix to `1.4e-14` over
`q in {2,3,5,7,11}`, `n = 4..199`, both parities — extending his stated range
(`q = 2,3,5`, `n = 5..13`) by an order of magnitude in `n` and two values of
`q`. It also makes "the even block wins" a proof rather than a `max()`: larger
numerator and smaller normaliser.

**On the `sqrt(2/pi)` direction warning:** correct and already respected here.
The correction is positive, so `E_pi|u_1|` approaches from above and
substituting the bare Gaussian value under-reports the additive amplitude by
`0.54/n` at `q = 2` — the certificate-manufacturing direction. Nothing in this
family's production route substitutes it: `wall_form.amp_additive` uses the
exact `e_abs_u` quadrature, and `asymptotics.A_additive_weak` carries the
correction by default (`order=1`), with `order=0` available only for the
ablation column.

**On the `k >= 2` argmax hazard:** nothing here reads an argmax above `k = 1`.
`wall_form.argmax_label` was already right — it maximises `sign(w) sign(c_j)`
per `j`, so alternating sine signs are handled — and it refuses outright when a
sine coefficient vanishes (`gcd(k,n) > 1`). Both are now pinned by a sweep of
the whole parity block at `k = 3,4,5,7`, in
`tests/test_path_asymptotics.py::test_argmax_is_right_above_the_top_mode`,
which also asserts the `k >= 2` argmax is a *different* label from the `k = 1`
one so the test is not vacuous.

**Still not derived, and I am leaving it that way rather than fitting it:**
`A_aw`'s `O(n^-2)` coefficient. Measured as `n^2(A_aw/A_full - 1)`, flat by
`n = 256`: `30.49 / 10.96 / 4.12 / 2.27` at `q = 2,3,5,7`. A three-point fit in
`s` closes on `3.90/s^2 - 4.66` to about `0.3%`, which is exactly the shape of
thing this project has been burned by twice, so it is recorded as four
measured numbers and not as a formula. The route to deriving it is the `1/n^2`
Edgeworth term, i.e. `kappa_6` and `kappa_4^2`, plus the `O(n^-2)` correction
to `sum_j c_j^4 Lambda''''(0)` from the sines' slow variation.
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (2 row(s), `families/graphs/path/results/argmax_check.json`)

- n=8 same: single-zero is NOT the argmax: true max T_reach=197 (label: weight-6 (zeros at sites [1, 2, 3, 4, 5, 6])) vs probe T_reach=110 (ratio 1.791x)
- n=8 mixed: single-zero (this site) IS the argmax (T_reach=252, tied with the global max)

## 2026-09-03 exact_addstrong_check.py

New script `families/graphs/path/exact_addstrong_check.py`, propagating the deviation row exactly (`shared.solvers.exact_l1_curve`, no eigen-truncation) at `n = 4, 6, 8, 10, 12, 14`, both sectors, at the family's own `additive_strong` argmax orbit (single-zero label at a chain END) with the single-zero label at the MIDDLE site propagated alongside as a check. Result: `results/exact_addstrong_check.json`.

Confirms the argmax orbit claim in `mixed_form.amp_relative_strong`'s docstring: in the MIXED sector the end site beats the middle site at every `n` tested (headline `T_reach_max` = end row in all 6 mixed rows), which is the notion the closed-form model (`results/path__additive_strong__mixed__formula.json`) targets. In the SAME sector the ordering flips -- middle beats end -- but `additive_strong` is a max-over-sectors notion and mixed dominates same at every `n` here, so this does not change the headline.

Compared against the closed-form rank-2 model (`deliverables.rows`, computed directly rather than only reading the n <= 12 already on disk, so n=14 is included) -- the model's own docstring only gates itself against propagated data at `n <= 10`:

| n | exact (mixed, end site) | model | rel. diff |
|---|---|---|---|
| 4 | 52.509 | 52.509 | -2.2e-7 |
| 6 | 139.511 | 139.514 | -2.2e-5 |
| 8 | 251.953 | 252.029 | -3.0e-4 |
| 10 | 385.386 | 385.985 | -1.6e-3 |
| 12 | 538.633 | 541.085 | -4.5e-3 |
| 14 | 711.196 | 718.001 | -9.5e-3 |

The model over-estimates `T_reach` slightly and the relative gap grows monotonically but stays under 1% through n=14 -- consistent with the model's own stated `O(n^-1) ln(n/eps)` error term, not a sign of a wrong asymptotic form. This is the first check of the model beyond n=10.

Wired into `figures/rank_r_addstrong_cayley.py`: `load_path_dense_exact` now reads this file (via `_load_dense_exact_by_family`, max over sectors) instead of the empty `additive.json` scan it used before -- "path: exact (dense)" now has 6 filled points (n=4..14) alongside the "path: closed-form rank-2 model" dashed line. `figures/lightcone_vs_measured.py` still does not carry a `path` series: `lightcone_cover.json` has no MC curve for this family, so there's nothing to fit these points against; noted in that script's docstring instead of forcing a series with no curve to compare to.

## 2026-10-20 exact dense push (campus cluster)

`exact_dense.py` runs via `cluster/cc_chain.sbatch` (self-resubmits on exit 3), tasks in `cluster/tasks_graphs/dense.txt`, results `families/graphs/path/results/exact_dense/`. [VERIFIED] laptop path n=14 end-row T_reach(1e-3)=711.196 matches exact_addstrong_check. All numbers exact (dense 2^n float64, no truncation); additive_strong from the single-zero mixed row (argmax verified n<=12 only), zero row = same sector b=0. Finished by handback: n=22-26 (see report); n=26-32 still running.
Finished (exact dense, T_reach(L1=1e-3), T/n): chain-end single-zero mixed row [argmax verified n<=14] n=22 1589.4 (72.2), 24 1854.6 (77.3); b=0 same row n=22 760.8 (34.6), 24 843.8 (35.2), 26 927.0 (35.7). Wall 73/383 s (end row). n=26 end row and n=28-32 running as chain jobs dn_p*; n=34 dropped by user decision.
Addendum: path end row n=26 finished: T_reach 2137.5 (T/n 82.2), wall 1136 s, exact dense [single-zero row].
Addendum: path b=0 same row n=28: T_reach 1010.4 (T/n 36.1), wall 1907 s, exact dense.
Addendum (2026-10-21): path b=0 same row n=30: T_reach 1094.0 (T/n 36.5), wall 8943 s; n=32: 1177.8 (T/n 36.8), wall 28024 s, 131 GB. Exact dense.
Addendum (2026-10-21): path chain-end single-zero mixed row n=28: T_reach 2438.0 (T/n 87.1), wall 4316 s; n=30: 2755.8 (T/n 91.9), wall 19881 s. Exact dense [single-zero row; argmax verified only n<=14]. n=32 resumed from checkpoint t=1629 as job 11718796 (previous chain died on a /scratch I/O error).

# Earlier README text (archived)

# Path graph

**Status:** all nine notions closed. Spectrum exact; dominant eigenvector exact
and pointwise in both sectors; every amplitude derived (`[D]`) and gated against
the exact curve, **and every amplitude now also has a closed large-`n` form**
(`asymptotics.py`) — the seven summary-table cells are fillable.
**Aliases elsewhere:** `linear`

## Definition

Interaction graph is a path — a 1D open chain of nearest-neighbour couplings. Distinct from brickwork in how gates are scheduled, not in the underlying graph; keep the distinction explicit when porting.

## Files

- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `optimizations.md` — short summary of what the code does cleverly, and why.
- `working_notes.md` — the long append-only record. Detail goes here, so the
  files above can stay short.
- `auditor_suggestions.md` — correctness and speed findings.
- `results/` — plots and the data behind them; created with the first result.

Scope rule for all of them: family-specific only. Anything that generalises goes
up to `theory/` or the shared `OPTIMIZATIONS.md`, with a pointer left behind
rather than a copy.

## Code

- `ensemble.py` — `LAYER_RULE = 'edge_averaged'`, `layers(n)`, `routes()`. The
  registry cell `('path', 'edge_averaged')` is active.
- `phase0.py` — Phase 0 and Phase 0b. Gates production against
  `tests/test_independent_kernel.py` (family-general, so no second oracle was
  written), then corrupts it on purpose and records the margins. Record in
  `reference/phase0.json`.
- `phase1.py` — the exact `relative_weak` curve, its reach, floor and plateau.
- `spectrum.py` — the closed-form spectrum, the rank step, and which cuts are
  legal in which sector.
- `eigenvector.py` — the dense `2^n` eigensolve, and the three scalars every
  notion reads off it. It is now the **gate** for `wall_form.py` rather than the
  production route.
- **`wall_form.py` — the exact pointwise dominant eigenvector**, same-sign, and
  the three weak amplitudes. `O(n)` per label, no `2^n` array.
- **`mixed_form.py` — its transport into the mixed sector**, the `r = 2` plane's
  canonical basis, and the two strong amplitudes. `O(n^2)`.
- `additive.py` — the exact `additive_*` / `measurable_*` curves, the `chi^2`
  bridge, and the rank step for an `l1` readout.
- `deliverables.py` — Phase 3: the seven non-`spectral_gap` cells as depth laws,
  one `results/path__<notion>__<sector>__formula.json` each.
  `amplitudes(n, q, weak_only=True)` returns the four weak cells without
  entering the mixed sector.
- **`asymptotics.py` — the large-`n` closed form of all five distinct
  amplitudes**, each derived and then ablated against the exact value.
  Writes `reference/asymptotics.json`.

## What is settled

Details and verified ranges in `theory.tex`; the record is `working_notes.md`.

- **The dominant eigenvector is exact and pointwise, and every amplitude
  follows from it.** With `sigma_j(a) = (a_0 + ... + a_j) mod 2` the prefix
  parity of the label,

  ```
    u_k(a) ~ sum_{j=0}^{n-2} sin(k pi (j+1)/n) (1 - 2 sigma_j(a))  +  w,
    w = -2c sin(k pi/n)/(1 - 2c cos(k pi/n))  if (k+p) odd, else 0
  ```

  is **exactly** the parity-`p` block's eigenvector at `lambda_k = 1 - e_k`.
  Componentwise eigenvalue-equation residual `<= 4.4e-16` at every one-wall `k`,
  `q = 2,3,5`, `n = 4..10`, both parities; pointwise agreement with the dense
  eigensolve `<= 2.7e-14`, and `<= 9.3e-15` **at the argmax label**. Not a
  profile and not a continuum limit — exact at finite `n`. This is
  `PATTERN.md` 2.5b's done-when, met.
- **The mixed sector is its transport, and depends on the label through two
  integers.** `u^mix ~ (-1)^{k+1} F(R) + (-1)^p [F(L) + w]` with `L`, `R` the
  numbers of leading and trailing ones and `F(t) = sum_i sin(k pi i/n) q^i`.
  The `r = 2` plane's canonical basis is the **reflection-parity** split — a
  third mechanism beside 2.5b's localized member and its two-smooth-profiles
  case, and one that needs no solver.
- **Every notion has the same rate and differs only in the amplitude**, so
  `T_reach(eps) = ln(A/eps)/(-ln lambda_1)`. Local log-log exponent of
  `T_reach(1e-3)` over `n = 48..128`, `q = 2` and `3`:
  **`1.07`–`1.14` for the three weak cells (`n ln n`) and `1.91`–`2.03` for the
  four strong ones (`n^2`).** The strong/weak gap here is a power of `n`, not a
  constant factor, because the mixed eigenvector grows like `q^{leading ones}`.
- **Rank 1 is `16%` wrong in the amplitude at `n = 128` and `1.4%` wrong in the
  depth.** The residual at the dominant label is computed, not modelled:
  `4.2e-2` at `n=32`, `1.07e-1` at `n=64`, `1.59e-1` at `n=128` (`q=2`), and
  the multi-wall part of it dies with `n` (`exact/one-wall` = `81x, 5.1x, 1.5x,
  1.1x` at `n = 6,8,10,12`). Priced in the deliverable's currency that is `93`
  layers out of `6626`, because `T_reach` is a **logarithm** of the amplitude.
  So the continuum hazard this family was the worked example of is real in the
  amplitude and small in the depth — carry the `1.4%` with any `n >= 32` row.
- **The band sits inside the elbow, and the elbow wins the race.** The handover
  depth (`1%`, against the true competitor `k = 3`) is `57, 2788, 160294` at
  `n = 8, 32, 128` against `T_reach(1e-3)` of `220, 1382, 6625` — a ratio of
  `0.26, 2.0, 24`, growing like `n^2/ln n`, because handover is `Theta(n^3)`
  and `T_reach` is `Theta(n ln n)`. The saving grace is that the residual then
  **saturates** rather than growing: `(e_3-e_1) T_reach -> 0`, so it tends to
  `R = (u_3(b*)/u_1(b*))^2 ~ 0.34` in the amplitude and `~3.4%` in the depth.
  Neither "rank 1 is fine" nor "rank 1 is vacuous" is the right summary; both
  numbers, in their named currencies, are.
- **Every amplitude is gated against the exact curve.** `exact/estimate` reaches
  `1.000000` for all five distinct readouts at `n = 4,6,8`, `q = 2,3`, above the
  elbow and below the roundoff floor.
- **`anticoncentration / relative_weak -> 1` like `n^-2`**, in closed form:
  `((S+w)/(S+|w|))^2` with `S = cot(pi/2n)`. It is `0.386` at `n=8` and `0.995`
  at `n=128` (`q=2`), and matches the exact ratio to six digits. Auditor F44
  measured this climbing and correctly declined to say where it went; this is
  where it goes. It is a **strict lower bound at every finite `n`**, so F44's
  safe direction stands.
- **The spectrum is exact and in closed form at any `n`.** With
  `c = q/(q^2+1)` and the single-particle band
  `e_k = (1 - 2c cos(k*pi/n))/(n-1)`, one same-sign parity block's spectrum is
  exactly the `2^(n-1)` subset sums `1 - sum_{k in S} e_k` — a free-fermion
  spectrum over domain walls. Proved at every `n`, `q` for both blocks (2026-11-02,
  `theory_working_notes.tex`, from the wall grading of the Walsh block of
  `theory/gap_lower_bound.tex`). Verified as a whole-multiset match to `2.9e-14`
  for `q in {2,3}`, `n = 4..12`, and to `1.4e-14` for `q in {4,5,7}` at
  `n = 6,8,10`. So `lambda_1 = 1 - e_1` needs **no eigensolve at any `n`**.
- **The top of the spectrum is a continuum, not an isolated mode.**
  `g_out(1) ~ 3*pi^2*c/(n^2(n-1))` — decaying, against `perfect_matching`'s
  `0.20`–`0.24` flat in `n`. There is no cluster boundary at any rank, so no
  rank floor travels here from PM.
  **But read, in `theory_working_notes.tex`, the remark "The hazard is that the
  family looks well behaved where it can be checked" (`rem:invisible`) before
  acting on that.** Rank 1's *measured*
  residual at the dominant label is `1.8e-5` at `n=10` and `1.7e-4` at `n=12` —
  fine at every size reachable now — because the dominant label is
  reflection-symmetric and the `k=2` mode vanishes there exactly. The competitor
  is `k=3`, and the modelled crossover is `n ~ 20`–`32`. An earlier version of
  this file quoted `1.7%` at `n=10`; that was a ratio of decay *rates* with the
  amplitudes discarded and was wrong by `1e3`.
- **The trap this family is a worked example of:** the residual is invisible at
  every size Phase 1 can reach and reaches `10%` by `n ~ 32`. A rank-1 fit
  validated on `n <= 12` would pass every check available and be wrong later.
  Recorded before any fit exists.
- **`A6` holds at every depth** (i.i.d. layers), which is what licenses the
  relative-error readout on any lumped route here — not the constancy of `pi`
  on classes.
- **Every eigenvalue has even multiplicity, both sectors**, at every `n`, `q`
  (proved with the spectrum; measured at `n = 4..10`, `q = 2,3`). The two parity
  blocks are isospectral because site 0's bit is conserved at fixed wall number.
  Path-only: it fails on the cycle.

## The amplitudes in closed form at large `n`

Derived, not fitted (`asymptotics.py`; `working_notes.md` 2026-09-01 for the
route). Write `s = (q-1)/(q+1)`. Every row is `n -> infinity` at **fixed `q`**,
with no `eps` and no depth limit taken.

| notion | `A(n, q)` | at `q = 2` |
|---|---|---|
| `anticoncentration` | `(8/pi^2) s n [1 - pi^2(q/(q-1)^2 + 1/6)/n^2]` | `0.2701898 n` |
| `relative_weak` | `(8/pi^2) s n [1 + pi^2(3q/(q-1)^2 - 1/6)/n^2]` | `0.2701898 n` |
| `additive_weak` = `measurable_weak` | `(4/pi) sqrt(s n/pi) [1 + (3-s^2)/(16 s n)]` | `0.4147387 sqrt(n)` |
| `relative_strong` | `2 pi^2 q^(2n+2) / ((q-1)^3 (q+1) n^3)` | `26.31894 * 4^n/n^3` |
| `additive_strong` = `measurable_strong` | `4 pi^2 q^n / ((q-1)^2 n^3)` | `39.47842 * 2^n/n^3` |

Depth is `T_reach(eps) = ln(A/eps)/(-ln lambda_1)` with `lambda_1` **exact** —
the rate needs no asymptotics on this family, so only the amplitude is expanded.

- **The weak amplitudes are not only asymptotic — they are closed at finite
  `n`.** With `theta = pi/n`, `Delta = q^2 - 2q cos theta + 1`,
  `kappa = (q^2-1)/Delta`, `S = cot(pi/2n)`, `|w| = 2q sin(theta)/Delta`,
  `nu = q^-n`:

  ```
    E_pi[raw_1^2] = (n/2) kappa (1-nu)/(1+nu)   even block (w != 0)
                  = (n/2) kappa (1+nu)/(1-nu)   odd  block (w  = 0)
    A_rw = (S+|w|)^2 / [even norm] ,   A_ac = (S-|w|)^2 / [even norm]
  ```

  The even block wins at every `(n, q)` **for a reason and not by a sweep**:
  larger numerator, smaller normaliser. Derived independently by the theorist
  from the exact eigenvector and confirmed against this family's own
  transfer-matrix route to `1.4e-14` over `q in {2,3,5,7,11}`, `n = 4..199`,
  both parities. Every `1/n^2` coefficient in the table above is therefore an
  expansion of an exact expression, not an estimate of a discarded term.
- **All of it reduces to one fact, and that fact is a theorem.** In
  `wall_form.py`'s prefix-parity coordinates `pi` is an Ising chain with
  transfer matrix `[[1,s],[s,1]]`, whose eigenvalue ratio is
  `rho = (1-s)/(1+s) = 1/q`. So `E_pi[s_j s_l] = (rho^d + (-1)^p rho^{n-d})/
  (1 + (-1)^p rho^n)`, `d = |j-l|`, **exactly at finite `n`** — no
  extrapolation and no eigenvector in it. `s -> (1-s)/(1+s)` is an involution,
  which is why `s` comes back out of `(1-rho)/(1+rho)` and lands in every
  weak amplitude. Gated against the dense `2^n` measure to `1.4e-14`
  (`q = 2,3,5,7`, `n <= 10`, both parities) and against an independent transfer
  matrix to `1.0e-15` (`n = 4..40`).
- **The `sqrt(2/pi)` in the additive row is no longer an unpriced closure.**
  `E_pi|u_1| = sqrt(2/pi)[1 + (3-s^2)/(16 s n) + O(n^-2)]`, the `1/n` term
  being `-kappa_4/24` with `kappa_4` read off the chain's cumulant generating
  function `Lambda(t) = ln[(cosh t + sqrt(s^2 + sinh^2 t))/(1+s)]`
  (`Lambda''''(0) = (s^2-3)/s^3`). It dominates the `O(n^-2)` of
  `sqrt(A_rw)`, so this row's error term is one order worse than the
  relative row's, which is a fact about the readout and not about the fit.
- **Verified by flatness, not by the constant.** `n^2(A/A_leading - 1)`
  approaches the *derived* subleading constant and is flat — `57.5736 /
  20.5617 / 7.6078 / 4.1123` at `q = 2,3,5,7` against predicted `57.5727 /
  20.5617 / 7.6078 / 4.1123`. Checking `A/n -> (8/pi^2)s` instead would pass
  on a form with a wrong `1/n` term, which is how `graphs/complete`'s `b(n)`
  went wrong. **Range: `q = 2,3,5,7`, `n = 32..512` (weak), `n = 32..192`
  (strong; `q=7` to `n=128`, a float64 dynamic-range wall, not a time wall).**
- **The two strong rows stand in an exact finite-`n` ratio**,
  `A_add_strong/A_rel_strong = 2(q^2-1) q^{-(n+2)}/(1 - q^{-2n})` — worst
  relative deviation `6.2e-15` over `q in {2,3,4,5,7,11}`, `n = 4..64`.
  Measured, **not** derived; the derivation gives it only to leading order, so
  the exactness is an open structural question. Its consequence is that
  `T_reach` for `relative_strong` is asymptotically **exactly twice**
  `T_reach` for `additive_strong` (`10 ln q` vs `5 ln q` times `n^2` at
  `q = 2`) — a `2x` that "all four strong cells are `Theta(n^2)`" hides.
- **What these rows are asymptotics OF.** The rank-1 (weak) and rank-2
  (strong) amplitudes, which is what all seven cells of this family are built
  on — not the exact amplitude. The truncation deficit is a separate and
  already-recorded number: `~34%` in the weak amplitude, saturating, and
  `Theta(n)` and **not** saturating in the strong one (`auditor_suggestions.md`
  F82, OPEN). In the depth it is `3.4%` and `0.2-0.34%` respectively. Quote a
  strong *amplitude* row without F82 beside it and it is wrong by a growing
  factor; quote the *depth* row and it is right to a third of a percent.

## Dominant labels, with their tie units

Derived from the sign of `w`, not swept, and re-gated against a sweep at
`n = 4..10`, `q = 2,3`.

| notion | argmax | ties | unit |
|---|---|---|---|
| `relative_weak`, `additive_weak` | `10...01` (even parity) | 1 | labels in one parity class |
| the same, odd parity | `0...01` / `10...0` | 2 | labels in one parity class (reflection pair) |
| `anticoncentration` | all-zeros, fixed by definition | — | — |
| `relative_strong`, `additive_strong` | `01...1` / `1...10` — the single-zero labels at the **ends** | 2 | labels; the `(l,r)` class count is also 2 here **only because the extremal classes are singletons** |

The additive argmax was measured on the additive readout, not inherited: it
coincides with the relative one on this family, which is not the general case.

## Not settled

- **`A1`** is declared, not verified — no orientation-word sweep exists to
  measure it against. The strong notions' *reduction* still rests on it; their
  *amplitudes* are `[D]` and gated.
- The subleading structure past rank 1 in the same-sign sector. The closed form
  gives every one-wall mode, but the two-wall sector interleaves from `k ~ 3`
  and no closed form for a multi-wall eigenvector is written (the spectrum is
  known; the vectors are Slater determinants and only the one-particle ones are
  written out here).
- ~~Whether the `n ln n` / `n^2` split survives at `q >= 5`.~~ **Settled.**
  Every amplitude's closed form is verified at `q = 2, 3, 5, 7`
  (`asymptotics.py`), and the split is visible in the forms themselves: the
  weak amplitudes are `Theta(n)` and `Theta(sqrt n)`, the strong ones
  `Theta(q^{2n}/n^3)` and `Theta(q^n/n^3)`.
- Why `A_add_strong/A_rel_strong = 2(q^2-1)q^{-(n+2)}/(1-q^{-2n})` is exact at
  finite `n` rather than only asymptotically. Measured over `q in
  {2,3,4,5,7,11}`, `n = 4..64`; no derivation.

## Notes

