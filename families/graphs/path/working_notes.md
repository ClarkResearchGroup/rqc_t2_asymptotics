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

All numbers below: `/opt/miniconda3/envs/rqc-t2/bin/python`, 2026-08-29, machine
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
