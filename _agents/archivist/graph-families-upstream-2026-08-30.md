# Upstream material for the graph families

*Recovered from a report that survived only as a message when the Archivist was
killed by a session limit. Source repo `../graph_t2_simplified`, READ-ONLY.*

## The user's steer holds for one family, half for a second, and not at all for two

*"Not so different from PCG other than the depth normalisation"* holds exactly
where the `S_N` argument holds. Upstream says so itself (`TODO.md` item 1):

> "this is the SAME reduction, specialized to a different architecture — a
> sibling, not a subset. … The complete graph lands in a far better regime
> because ONE gate fires per layer, so h moves by 0 or ±2 and the chain is
> **exactly tridiagonal** (verified: entries beyond |h−h'|<=2 are 0.0e+00, and it
> splits further into decoupled even-h and odd-h chains); PCG fires a whole
> matching per layer, so its chain is dense."

- **`complete`** — yes, and *better* than a rescaling. Same lumping, but the
  one-gate rule makes the chain **exactly tridiagonal**, split into decoupled
  even-h/odd-h chains. **Take the structure, not the numbers.**
- **`star`** — a different reduction of the same *kind*: `S_1 x S_{n-1}`, giving a
  4-index occupation grid rather than a weight chain. Not a rescaling.
- **`path`, `cycle`** — **no shared reduction at all.** No site-permutation
  symmetry to lump on. Free fermions (path) and momentum/BdG (cycle). Nothing
  carries from PCG but the transfer operator.

**Caveat even where it applies:** a PCG layer is a *perfect matching*
(disjoint); n/2 layers of `graphs/complete` are n/2 independent uniform edges
that **may collide**. "PCG at T layers = complete at Tn/2 gates" is
leading-order, not an identity — and tridiagonal-vs-dense is that discrepancy
surfacing.

## THREE walls upstream, and only one is time

| family | route | cost | reach | **binding resource** |
|---|---|---|---|---|
| complete, all N+1 labels | `complete_graph_t2.py` stencil | ~N^4 | **N=256** | time; memory <1 MB |
| complete, all-zeros only | tridiagonal birth-death, log space | O(N)/depth | **N=16384 in 7.4 s** | nothing binds |
| star | `bipartite_t2.py`, K(1,n-1) 4-D stencil | ~n^7 | **n=380, 1756 s** | time |
| path/cycle | `fast_histories.py` orbit route | orbits x 2^N | N>=15 "hours" | time |
| path/cycle | `spectral_t2.py` dense, two parity blocks | (2^N)^3 | **N~14-15 at 12 GiB** | **MEMORY** |
| path/cycle | `spectral_modes.py` certified ARPACK | nnz + k 2^N | **N~21** | **MEMORY** |
| star/complete, any | — | — | **n~20** | **float64 DYNAMIC RANGE** |

**Memory, stated upstream** (`curves.py:73`): *"three half-size 2^(N-1) x 2^(N-1)
doubles are live at once (matrix, eigenvectors, LAPACK workspace), **which is
what actually rules the spectral route out rather than its runtime**."*
`SPECTRAL_MAX_BYTES` defaults to 12 GiB — on our 24 GiB box shared across
sessions that is a *smaller* number, not the same one.

**THE THIRD RESOURCE HAS NO NAME IN OUR REPO.** Three upstream modules define an
identical `ErrorOverflow`, raised when the error is carried linearly and
`log_err >= 700`. Not memory, not time — **the dynamic range of the
representation**. It is why star's orbit route "overflows past n ~ 20".
Upstream `TODO.md` item 7 has the fix (carry `log(1+error)` end to end) and it is
**unimplemented**.

**If an implementer hits n~20 on star or n~500 on complete and calls it a time or
memory wall, they have misnamed it.** The failure is not loud: `inf/inf` is NaN,
threshold comparisons go False, and crossing detection silently reports the wrong
depth — measured wrong at n>=1536.

**And one number that is NOT a reach.** `figure_common.py:FIGURE_MAX_N` =
{linear 16, circle 16, complete 20, star 22}. Its own comment: *"the old curves
came off a cluster and simply stop where those runs stopped, so a figure's
right-hand edge is a fact about the data, not about the family."* Anyone grepping
for per-family limits finds this first and **is misled by more than an order of
magnitude on complete and star.**

## Closed forms, and what upstream considers solved

**`path` — spectrum SOLVED, label curves NOT.** Symmetrized operator on either
parity sector has spectrum `{ sum_{k in S} eps_k }`, `eps_k = [1 + 2c cos(k pi/N)]/(N-1)`,
`c = q/(q^2+1)`, verified exhaustively N=3..10 to <1e-7. Sum of levels = 1.
Hence **`lam_1(path,N) = [(N-2) + 2c cos(pi/N)]/(N-1)`** — closed form, matching
ARPACK to its own margin at N=8..16. **The eigensolver is retired on the path.**
Leader is the ends-up label `100...001`, measured exact at N=8,9,10 —
*conjecture, not proof*. Plus a rigorous label-independent bracket at ~2.8x slack,
O(1) to evaluate.

**`cycle` — least developed, and the refutation is load-bearing.** Ring N=4
spectrum `{0, .217157, .5 x4, .782843, 1}` — not a subset-sum family, so plain
additivity fails, but symmetric about 1/2 with paired deviations, i.e.
**BdG/Majorana pairing of k with -k**. Pfaffians are the stated next step and
**nothing is implemented**. Designed-never-built: **momentum block-diagonalisation
for vertex-transitive graphs**, blocks of parity x momentum x reflection each
~2^(N-1)/N, one `eigh` per block giving every label at every depth with no label
enumeration — projected to move the cycle from N=15 to N=20 inside the memory cap.
**The single highest-value unbuilt thing for the cycle.**

**`complete` — solved, WITH AN ASYMPTOTICS WARNING.** Exact tridiagonal `(d,e)`
construction in `complete_weight_chain`'s docstring: reversible w.r.t.
`mu_h ∝ C(N,h) s^h`, `s=(q-1)/(q+1)`, off-diagonal `sqrt(up_i * dn_{i+1})` — the
same sqrt-of-two-probabilities trick as PM's `symmetrise`, same reason.
Max-over-labels handover to the all-zeros curve: **verified exhaustively N<=24,
unproven generally**; two candidate proof routes on file plus a recorded dead end
(*"NAIVE ATTRACTIVITY FAILS … do not burn time on a plain FKG coupling"*).

> **The warning: gates-per-site local slope is 0.2–0.4 over N<=20 and roughly
> QUADRUPLES by N=256, still rising.** Extrapolation `s_inf = 0.834 +- 0.002`,
> conjectured 5/6. **The published N<=20 window is a plateau, not the
> asymptotics.** Any asymptotic form fitted on n<=20 for this family is fitting
> the crossover.

Also reusable: a **universal anticoncentration lower bound for any
Haar-two-site-gate architecture** (Dalzell Thm 4 restated in gates/site) —
applies to every one of our seven cells.

**`star` — solved numerically to n=380; the leader rule is measured, not proven.**
Leader is the heaviest **even-parity** label, which one set by n's parity, driven
by `lam_1(even) > lam_1(odd)` at n=6..11 with the gap closing like `1/n^2`. No
closed form for `lam_1`. **Caution:** the claim that the anticoncentration/2-design
gap *widens* with n rests on **n<=22** while the solver reaches 380 — cheaply
re-testable, never re-tested.

## Worth promoting to shared theory

> "the winner is the label that maximizes overlap with wherever the slowest modes
> localize, times initial norm; each graph localizes them somewhere different
> (weight origin for K_N, parity sector for star, boundary for path)."

The dominant-label approximation for the graph families in one sentence — and it
says explicitly that **the mechanism is not universal**, so a shared "worst label"
helper is the wrong abstraction and each family must supply its own. It predicts
the star's parity rule and the path's ends-up label as instances rather than
coincidences.

## Free fermions (the queued item)

`ideas/free_fermion_determinant_formulas.md`, 18.5 KB, four sessions. **Path-only.**
VERIFIED: exact per-site transform to a wall-monotone basis (residual 8e-28);
wall count never increases so the operator is block-upper-triangular; wall-count j
owns exactly the `|R| = m-j` subset sums, each twice; the one-wall chain is
tridiagonal with eigenvalues `{eps_k}` exactly; and an **exact adjoint rule on
characters validated to 3e-16** — a nearest-neighbour birth/death gas on subsets.

**REFUTED, four named dead ends not to retry:** Slater determinants of
wall-position modes; Karlin–McGregor/LGV for the 2-wall block; `dGamma(h)` in both
the wall and calm-bond bases; Slater or permanent products of calm-walk modes.
Session 4 refuted the whole `dGamma` hierarchy "in every tested frame".

Payoff if it lands: path label curves at `O(N^3 log T)` time and `O(N^2)` memory
at **any** N, against today's `2^N`. **A research problem, not an import.**

## Three decisions the Archivist did not take

1. **Does `graphs/complete` get the all-zeros chain, the full stencil, or both?**
   Different objects, different licences — the chain is free to N=16384, the
   stencil is the max-over-labels answer at `N^4`, and the handover between them
   is verified only to N<=24. **Porting only the cheap one and calling it the
   family's error is the trap.**
2. **Is momentum block-diagonalisation the cycle's first task?** Designed in
   prose, never built, and the only thing on file that materially moves its reach.
3. **Does the `ErrorOverflow` / log-space-carry discipline belong in `shared/`?**
   One guard, three upstream copies, and **the one resource our repo has no
   vocabulary for** — `shared/budget.predict_bytes` knows only memory and time.
