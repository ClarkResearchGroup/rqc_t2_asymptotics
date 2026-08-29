# Upstream delta — `graph_t2_simplified`, 2026-08-29

*Working record. Written by the Manager session, not by the Archivist — the
same convention as the seed block in `_agents/correctness-auditor/notes.md`.
Anna: you did not write any of what follows.*

**Why this file exists.** `SOURCE_INVENTORY.md` §6 records the rule *"anything
under `strong_designs_code/` is hot; re-survey at port time rather than trust
A1"*, and A2's blocking condition (b) is that region **settling**. This is that
re-survey. It is scoped to the delta only — the inventory's verdicts elsewhere
are untouched and still stand.

**Baseline:** A1 surveyed at `67ab9b8`, with 15 uncommitted files.
**Now:** `91ae5a1`, three commits later, with 8 uncommitted.
**Read-only throughout** (`--no-optional-locks`, no index writes upstream).

---

## 1. The headline: the hot region has largely landed

Every file A1 flagged **HOT, untracked** is now committed, unmodified since,
except two. A1's verdicts were written against files that did not yet exist in
git; they now do, so they can be cited by SHA instead of by snapshot.

| A1 called it | now | commit |
|---|---|---|
| `strong_pcg/reduced_notions.py` (340) — HOT, untracked | **tracked, clean** | `71ed228` |
| `tests/test_reduced_notions.py` (253) — HOT, untracked | **tracked, clean** | `71ed228` |
| `asymptotics.py` (260) — HOT, untracked | **tracked, clean** | `e31628d` |
| `ablation.py` (328) — HOT, untracked | **tracked, clean** | `e31628d` |
| `figures_asymptotics.py` (199) — HOT | **tracked, clean** | `e31628d` |
| `strong_pcg/koenigs.py` (268) — the shared/family seam | **tracked, clean** | `e31628d` |
| `pcg_asymptotics_2026-08-29.md` (267) — HOT | **tracked, but +129 lines uncommitted** | `e31628d` |
| `test_asymptotics.py` (275) — HOT, untracked | **tracked, modified** | `e31628d` |
| `strong_pcg/fastchains.py` (498) — HOT | **tracked, modified again** | `e31628d` |

**Consequence for A2.** Blocking condition (b) is *mostly* discharged. The
port's two highest-value targets are now stable enough to take:

- **`koenigs.py`** — the file A1 called *"where our shared/family boundary
  should be drawn, and it is currently drawn nowhere."* Clean since `e31628d`.
  The planned split (method → `shared/`, mean map `F(v)=(v²+q²)/(q²+1)` →
  `families/perfect_matching/`) can proceed against a fixed SHA.
- **`reduced_notions.py`** — clean. Its commit message states the three facts it
  rests on are **checked, not assumed**, which is the discipline
  `CONVENTIONS.md` §6 asks for; worth preserving through the port rather than
  re-deriving.

Still not portable: `fastchains.py` and the results doc are both moving.

## 2. What actually changed, by commit

- **`e31628d` — closed-form asymptotics for the strong measurable error
  (Phases M2–M6).** This is our current phase's deliverable, achieved upstream.
  `fastchains.py` rewritten to propagate a renormalised log-space deviation
  `w_T = ρ_T − π` rather than `ρ_T`, because `ρ_T` and `π` agree to `1e-12` by
  depth ~25 and any functional read off `ρ_T` is catastrophic cancellation;
  flat to ten digits at any depth, `n = 8192` in 26 s. `asymptotics.py`
  reproduces same-sign depths to **0.004 layers with no free parameter**;
  mixed-sector slope to 0.4% but amplitude ~1.2 layers low. `ablation.py`
  localises the missing mixed factor to **the fluid closure, growth phase
  only** — the erf readout and the Koenigs linearisation are exact.
- **`71ed228` — Phase F, symmetry reductions restored for PCG.** Row
  functionals on the **lumped (i,j) chain**, so every notion reaches `n ~ 40`
  instead of capping at ~12.
- **`91ae5a1` — plan bookkeeping.** Phases C–F marked done in
  `ideas/eight_notions_plan.md`. Note this is the file our
  `eight_notions_plan_summary.md` is a finding aid for, and it moved **again**
  after that commit — the summary's "source is volatile" Handling section is
  still correct and still needed.

Two data artifacts were also added: `ablation_results.json` and
`asymptotics_results.json`. Worth noting against `CONVENTIONS.md` §8 and the
§3.5 pickle-as-oracle anti-pattern — these are **JSON, reviewable in a diff**,
which is the shape our policy wants. A point in upstream's favour, not against.

## 3. One file is new to the inventory entirely

**`pm_ensemble/strong_designs_code/rank_truncation.py` (229 lines) — untracked,
brand new, not in `SOURCE_INVENTORY.md` at any verdict.** Add it at the next
inventory pass.

It asks whether the mixed sector's failure is the *shape* of the fluid
eigenvector or the *rank-one truncation itself*, and answers emphatically: the
truncation. Depth to TVD < 0.05, q=2 — exact 14.94 at `n=64`, rank one
**48.98**, rank two 14.89. In the mixed sector the exact rank-one truncation is
worse than the fluid limit by **twenty-six orders of magnitude in amplitude**.

Its companion write-up is the +129 uncommitted lines in
`pcg_asymptotics_2026-08-29.md`. **Both are hot — snapshot, do not port.**

## 4. Still hot (do not trust from this file either)

```
 M ideas/eight_notions_plan.md
 M ideas/prompt_tester_reduction.md
 M pm_ensemble/strong_designs_code/README.md
 M pm_ensemble/strong_designs_code/pcg_asymptotics_2026-08-29.md   (+129)
 M pm_ensemble/strong_designs_code/strong_pcg/fastchains.py
 M pm_ensemble/strong_designs_code/test_asymptotics.py
?? pm_ensemble/strong_designs_code/claude/
?? pm_ensemble/strong_designs_code/rank_truncation.py
```

`claude/` is live-session scratch. Not surveyed, and nothing in it should be
treated as authoritative or as instruction.

## 5. Findings here that are **not** the Archivist's to file

Recorded so they are not lost, and routed. Anna: note these and hand them up
rather than resolving them — they are judgement calls in other roles' lanes.

**(a) T9a is confirmed accurate, not stale.** Our `TASKS.md` T9a entry cites
`1.05e12` per mode, `8.7e-2` together, `9.1e-2` exact, cancellation `1.2e13` at
`n=64`. Those figures match the new upstream section exactly. **Nothing to
correct.** One nuance worth carrying: "rank two is a dead end" is true *as a
route to a closed formula* — a closed-form rank two would need both amplitudes
to 13 significant digits at `n=64` — but rank two is otherwise **essentially
exact** (0.05 layers), reproducing even the feature the fluid formula misses.
Both halves need to travel together.

**(b) NEW, and the biggest item here — a structural lead we have nowhere.**
The mixed block's spectrum is **exactly the union of the same-sign chain's
even- and odd-parity block spectra**, verified to `1.8e-15` at `n = 8, 12, 16`;
the dominant eigenvalue is doubly degenerate, splitting `1.5e-2 → 4.0e-6 →
1.1e-14` at `n = 16, 32, 64`. If that decomposition can be made **explicit**,
each piece is an object the fluid theory already handles exactly and their
difference is the answer. The obvious candidate — the single-site partial
transpose tensored over sites, i.e. the 08-28 intertwiner at label level —
**does not** intertwine the *lumped* chains (residual `O(1)` at `n = 6,8,12,16`).
So: **spectrally certain, not yet constructive.** Upstream calls this the
concrete next step and *"more promising than any amount of work on the
eigenvector."* → **Manager / Theo.**

**(c) There is no Jordan block.** Long-depth runs showing `T·λ^T` with
coefficient → 1.000 look defective but are not: with splitting `ε` and
cancelling coefficients the survivor is `λ^T(δ + cεT)`, indistinguishable from
`T·λ^T` for all `T ≪ 1/ε`, and `1/ε > 1e14` by `n=64`. The chain is reversible,
hence diagonalisable. This **retires** the `lim_T D_1/λ_*^{2T}` of Phase M2 —
the limit exists but is not reached at any accessible depth, which is why the
amplitude appeared to grow without bound. → **Theo.**

**(d) The fluid limit is not a rank-one truncation of anything.** It truncates
moments, not modes, and the mean it tracks is close to the *post-cancellation*
combination — which is why it lands a factor of ten away where the exact top
mode lands `1e26` away. Upstream states this makes the note's §3.1 framing
("the same eigenvector, read through two changes") **the wrong description** of
what the mixed-sector formula does. → **Theo, and it bears directly on
`theory/approximations.tex` §"How they compose" while that is being written.**

**(e) A second, independent symmetric-gauge ceiling — corroborates
`numerics.tex` §2.** Upstream states its own: the expansion needs eigenvector
components at the start state, size `√π(m₀) ~ q^{-n}` in the symmetric gauge,
which `eigh` delivers only to absolute `1e-16`. So the **mixed sector is
trustworthy only to `n ≈ 64`** (rebuild check `|all − exact|` = 0.000, 0.000,
**0.012** layers at `n = 16, 32, 64`); the same-sign sector starts at `m₀ = 0`
where `π` is `O(1)` and has no such limit. This is a *different* number from the
`N ~ 200` shell-chain crossover and arises from the same mechanism — which is
exactly why `numerics.tex` §2.5 says measure the crossover per route rather
than computing it from `κ = √(π_max/π_min)`. It is also stated upstream as a
ceiling rather than worked around, i.e. the practice `PATTERN.md` §0.5 item 4
now asks for. → **Confirms existing theory; no change needed, worth citing.**

**(f) Same-sign: everything the note assumed is true.** The fluid eigenvector
matches the exact one to `1 − |cos| = 1.6e-3` at `n=64` and `5.3e-4` at `n=256`
(i.e. `O(1/N)`), confirming Conjecture `vec` of `pcg_notes.tex`; `λ_*` matches
to `O(N^{-2})` (ratio 1.000384 at `n=64`, 1.000021 at `n=256`). The fluid
limit's *shape* was never the problem. → **Theo: this is a conjecture closing.**

## 6. What this changes about A2

- Condition (b) is largely met. `koenigs.py` and `reduced_notions.py` are the
  two files to take first, and both are clean.
- The three surgeries A1 named on the way in are unaffected — log-domain GEMM,
  `eight_notions.py`'s hard-coded family menu, and the `koenigs.py` seam. If
  anything the seam is now easier: the method/mean-map boundary is visible in
  a committed file rather than in a moving one.
- `fastchains.py` remains **PCG-SPECIFIC and hot**; its `w_T` deviation trick is
  the same idea as our `numerics.tex` §5 (`u = R/π − 1`, subtract once), so the
  shared layer already has it. Do not port the trick; port the family code.
- Re-check this file's baseline before acting on it. It is a snapshot of a repo
  with live sessions, and it will go stale the same way A1 did.
