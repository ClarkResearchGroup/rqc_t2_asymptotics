> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — Hypercube graphs

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (2 row(s), `families/graphs/hypercube/results/argmax_check.json`)

- n=8 same: single-zero is NOT the argmax: true max T_reach=71 (label: all-zero) vs probe T_reach=51 (ratio 1.392x)
- n=8 mixed: single-zero (this site) IS the argmax (T_reach=92, tied with the global max)

## 2026-10-21 exact curves, certified argmax, spectra, audit rounds 1-2 (n = 4, 8, 16; n = 32 running)

Consistent with the 2026-09-02 entry above: n=8 same b=0 is the same-sector
argmax (70.09 here; "71" there is the integer-rounded reach), n=8 mixed probe is
the mixed argmax.

**Labels.** "exact dense" = float64 dense `2^n` deviation-gauge propagation of
one row, no fit, no truncation. "exact lumped" = same row propagated on the
`Stab_Aut(b)`-orbit chain (b=0: `Aut(Q_m)`, 402 orbits at n=16; single-zero:
vertex stabiliser, 3984 orbits at n=16), agrees with dense to <= 7e-13 rel.
Units: L1 = sum_a |K^T(b,a) - pi(a)| = 2 TVD; rel = max_a |.|/pi(a); diag =
|.|(b)/pi(b); T in layers = gates. `q = 2`. Rows: same b=0 (all-zero label);
mixed single-zero `b = (1<<n) - 2` (hypercube is vertex-transitive, so any
single zero is equivalent).

### Coordinator edits to `families/graphs/cycle/exact_dense.py`

- `--family hypercube` added (choices, docstring; probe row `b=(1<<n)-2`).
- `--also-rel R`: a non-`zero` row stops only when L1 < `--stop-l1` AND rel < R.
- Default behaviour unchanged (audit: path n=10 end/mixed, path n=10 zero/same,
  cycle n=9 probe/mixed give bit-identical curves, all keys equal except
  `wall_s`, `peak_mem_MB`).
- Open (audit F-hc-2): the JSON records only `reached_stop`, not the stop flags
  (`stop_l1`, `stop_rel`, `also_rel`, `tmax`); `peak_mem_MB` is `ru_maxrss/1024`,
  which is bytes on macOS, so the stored ~1.2e5 "MB" is ~117 MB. Not fixed:
  the edit would change the JSON bytes while the path n=32 chain runs.
- The n=4,8,16 curves were run with non-default stops: T_final = 115 / 279 / 481
  (same b=0), 136 / 336 / 643 (mixed), final E down to 1.7e-13 (same), 2.7e-15
  (mixed L1) at n=16.

### Named rows, `T_reach` [exact dense; `results/exact_dense/*.json`, `argmax_orbits.json` reference_rows]

eps in L1 (= 2 TVD) units for L1, ratio units for rel/diag. Log-interpolated
between integer T. The mixed single-zero curves reproduce
`results/exact_addstrong.json` (n=16: 205.04449263570748 there vs 205.0444926357071).

| row | n | readout | 1e-1 | 1e-2 | 1e-3 | 1e-6 |
|---|---|---|---|---|---|---|
| same b=0 | 4 | L1 | 8.34 | 17.75 | 27.16 | 55.37 |
| | | rel | 10.60 | 20.01 | 29.41 | 57.63 |
| | | diag | 7.63 | 17.04 | 26.44 | 54.66 |
| same b=0 | 8 | L1 | 25.74 | 47.91 | 70.09 | 136.62 |
| | | rel = diag | 34.41 | 56.59 | 78.77 | 145.29 |
| same b=0 | 16 | L1 | 53.03 | 90.21 | 126.74 | 235.64 |
| | | rel = diag | 82.38 | 117.87 | 153.88 | 262.56 |
| mixed single-zero | 4 | L1 | 13.15 | 22.56 | 31.96 | 60.18 |
| | | rel = diag | 20.90 | 29.93 | 39.18 | 67.32 |
| mixed single-zero | 8 | L1 | 45.83 | 69.14 | 91.70 | 158.42 |
| | | rel = diag | 89.65 | 111.44 | 133.48 | 199.93 |
| mixed single-zero | 16 | L1 | 119.00 | 163.66 | 205.04 | 322.49 |
| | | rel = diag | 318.51 | 354.28 | 390.14 | 497.99 |

(Same b=0 n=4: rel and diag differ; n >= 8 they coincide. The exact_dense JSONs
list `T_reach` only at eps = 1e-1, 1e-2, 1e-3 (their curves go to ~1e-13); the
1e-6 column is from `argmax_orbits.json` `reference_rows`.)

Late behaviour (corrected; the coordinator's brief values in the left column):

| quantity | brief | exact | status |
|---|---|---|---|
| mixed late lambda, n=4 / 8 | 0.782843 / 0.901376 | 0.7828427 / 0.9013752 | n=8 brief value is pre-asymptotic (overshoot 8e-7) |
| mixed late lambda, n=16 | 0.940075 | **0.9384799196** | brief value is the L1 per-step ratio at T~510 (0.94007), 0.93959 at T=642; not a decay rate |
| mixed late rel/L1, n=4 / 8 | 5.74 / 74.3 | 5.742 / 74.30 | converged |
| mixed late rel/L1, n=16 | 3.79e4 | **1.214e4** | 3.44e4 at T=643 (dense, not converged), 2.27e4 at T=1000, 1.44e4 at T=2000, 1.214e4 at T=8000 [exact lumped]; 12138.07 from spectral amplitudes (audit, independent) |
| same b=0 late lambda, n=4 / 8 / 16 | 0.782843 / 0.901375 / 0.938480 | = lambda_1 | agree |
| same b=0 rel/L1 at T_final, n=4 / 8 / 16 | -- | 1.739 / 2.462 / 5.522 | local rate flat to 1e-3 well before T_final (n=16: from T=166 L1, 194 rel/diag); diag/L1 at n=4 is 0.8395 |

Mixed n=16 mechanism: two modes split by 1.3e-3, even-block 0.938480 and
odd-block 0.937281, both visible at the label with opposite-sign L1
coefficients (+2829, -3093); D(r=1) = 0.020, kappa_C ~ 22.4. Local rate flat to
1e-3 from T = 2456 (L1, E~1e-64) and 2365 (rel/diag, E~1e-57); to 1e-2 from
T = 933 (L1, E~1e-22) and 399 (rel/diag, E~1e-3.3) [exact lumped, 3984 orbits;
audit reproduced all four]. At the end of the dense run r_loc is 1.9% below
r = -ln(lambda_1) = 0.0634938 for L1 and 0.65% above for rel/diag. A 21-point
window (T 622-642) of mixed n=16 L1 is flat to 1e-3 against itself, at 0.06228:
1.9% off the true rate. PATTERN 15 truncation is not licensed at mixed n=16.
Flat-from-T table (|r_loc/r - 1| < 1e-3 through T_final; "L1 / rel-diag"):

| row | n=4 | n=8 | n=16 |
|---|---|---|---|
| same b=0 | 4 / 5 (diag 4) | 24 / 23 | 166 / 194 |
| mixed single-zero | 14 / 59 | 142 / 162 | none / none |

The tails at n=16 (1.7e-13 same, 2.7e-15 mixed L1) are below the raw-gauge
floor 2^n * 2.2e-16 = 1.4e-11; dense and lumped agree to <= 6.5e-13 rel there and
r_loc does not collapse, so no floor artefact.

### Certified argmax over ALL labels [exact dense per `Aut(Q_m)`-orbit representative; `argmax_orbits.json`]

Orbit counts (Burnside, audit): `Aut(Q_4/Q_8/Q_16)` 6 / 22 / 402 same-sector;
5 / 21 / 401 mixed (all-ones/identity-Pauli label excluded, pi = 0, contributes
exactly 0). Equivariance gate: T_reach of every label equals its representative's
to <= 1e-15 (exhaustive n=4, 8; 10 random labels n=16); a non-automorphism swap
gives 0.22, so the gate can fail. Tie counts are in **labels**.

T at eps = 1e-3, L1 / rel / diag:

| n, sector | argmax orbit (labels) | T | runner-up (labels) | gap |
|---|---|---|---|---|
| 4 same | checkerboard (2): zeros on one bipartition class | 30.13 / 32.39 / 32.39 | all-ones, all antisymmetric (1) | 1.20 / 1.20 / 2.40 |
| 8 same | b=0 (1) | 70.09 / 78.77 / 78.77 | checkerboard (2) | 4.91 / 4.91 / 9.82 |
| 16 same | b=0 (1) | 126.74 / 153.88 / 153.88 | all-ones (1) for L1, rel; single-one (16) for diag | 10.75 / 11.38 / 18.93 |
| 4 mixed | single-zero (4) | 31.96 / 39.18 / 39.18 | adjacent zero pair (4) | 5.26 / 5.16 / 9.91 |
| 8 mixed | single-zero (8) | 91.70 / 133.48 / 133.48 | adjacent zero pair (12) | 10.18 / 10.32 / 20.56 |
| 16 mixed | single-zero (16) | 205.04 / 390.14 / 390.14 | adjacent zero pair (32) | 22.64 / 27.34 / 54.57 |

- Argmax orbit identical at eps = 1e-1, 1e-2, 1e-3, 1e-6 in every cell (grid
  only). Audit extended the deciding pairs with exact lumped tails to
  eps = 1e-20: n=16 odd class, single-one minus single-zero converges to
  +0.217 / +0.217 / +0.433 (L1/rel/diag), a near-tie (~0.2% of T) that never
  flips; even class, b=0 minus all-ones: 11.057 / 11.057 / 22.113. Other orbits
  were not followed below 1e-6. Open (F-hc-7): record `margin_eps_to_0` in the JSON.
- Is b=0 / single-zero the argmax? Mixed single-zero: yes at every n, readout,
  eps. Same b=0: no at n=4 (checkerboard slower by 2.98 in L1 and rel, 5.95 in
  diag), yes at n=8, 16. (Older exact_addstrong "same" probe `b=(1<<n)-2` is an
  odd-class row: 10.81, 50.65, 115.05 at n=4, 8, 16, not the sector argmax.)
- rel and diag T agree at the argmax in all 12 closed-class cells at all four
  eps; per-row curves differ off the argmax (PATTERN 7).
- Parity split, same sector (even and odd are closed classes, each with its own
  pi). Even argmax: b=0 at n=8, 16; checkerboard at n=4. Odd argmax: single-one
  for rel/diag at all n and for L1 at n=4, 16; at n=8 the odd L1 argmax is a
  3-zero orbit (8 labels, no edges inside the zero set, gap 0.38 to
  single-one). Odd T(1e-3) L1 / rel: 19.37 / 21.61, 51.12 / 58.07,
  115.60 / 134.94 at n=4, 8, 16; even is slower, so the sector max is the even class.
- Parity, mixed sector: the layer leaks 0.6 row mass across popcount parity, so
  even/odd are label-subset maxima, not closed classes. Odd subset contains
  single-zero (global argmax). Even-subset argmax is the adjacent zero pair
  (orbit sizes 4, 12, 32), T_L1 = 26.70 / 81.51 / 182.41 at n=4, 8, 16.

### Collapse check, n=4, 8 [exact dense explicit K^T; `collapse_check.json`]

- max over (b,a) of |K^T/pi - 1| equals max over b of the diagonal readout at
  every T in all six blocks (same even, same odd, mixed; n=4, 8): ratio 1.0 to
  rounding; Gram min eigenvalue / dmax >= -2.4e-14; detailed balance residual
  <= 3.5e-17; lambda_min of the layer >= -1.7e-16. This is forced by
  lem:gramcollapse given PSD layers (a convex mix of PSD projectors, i.i.d.
  word), so it is a regression guard, not independent evidence (F-hc-5).
- Gauge: the recursion D_{T+1} = D_T K needs a row re-projection every step;
  without it noise / small pi gave spurious violations of 1e-5 to 7e-3 at late T.

| block | diagonal argmax by T |
|---|---|
| n=4 same even | all-ones at T=1, checkerboard from T=2 |
| n=4 same odd | single-zero for T <= 4, single-one after |
| n=8 same even | all-ones (T <= 3), antipodal zero-pair orbit (2 zeros, 4 labels) (T=4-6), checkerboard (7-16), b=0 from T=17 (dmax = 0.61) |
| n=8 same odd | single-one from T=16 |
| n=4, 8 mixed | single-zero at all T |

(The argmax report called the T=4-6 n=8 orbit a "6-zero orbit"; the JSON and
the audit's independent K8 give the 2-zero antipodal pair, audit F-hc-4.)
Off-diagonal pairs inside the argmax tie set reach the same value at late T
(rank-1 tail); their excess over the diagonal is never above rounding.

### Spectra [`spectrum.py`, `results/spectrum.json`]

Routes: n=4, 8 exact dense eigendecomposition of the symmetrised blocks;
n=16 labels exact orbit-chain eigendecomposition (Aut for b=0, vertex
stabiliser for single-zero); n=16 same-sign global spectrum exact (translation
group Z_2^4 momentum blocks, dense per block, full multiplicities). ARPACK
(k=40, residual <= 9e-15) is approximate and truncates 1 multiplet in same0, 2
in same1, so no ARPACK multiplicities are quoted. Mixed spectrum = the two
same-sign blocks stacked (prop:mixedparity, [DERIVED]); checked on the full
multiset at n=4, 8 (<= 2.4e-15 / 7.9e-15) and, by audit round 2, at n=16
(65535 mixed eigenvalues plus the absorbing label = even + odd, 1.1e-14).
`spectrum.json` still tags the n=16 mixed spectrum "conditional" (F-hc-5, open).

Gates: kernel from `apply_layer` vs independent 4x4 edge-kernel construction
<= 2.8e-16; detailed balance <= 2e-19, spectrum real in [0,1] (min -4.5e-17);
unit eigenvalues exactly 2 per sector (one per parity block in same-sign; one in
the mixed block plus the absorbing all-ones label); lumped vs dense masses
<= 2.6e-15 over layers 1-50; spectral reconstruction of the row vs propagation
<= 1.6e-12; n=4 spectrum equals `graphs/cycle`'s closed form (Q_2 = C_4), 5.6e-16.

Distinct non-unit levels (multiplicity), k = Hamming weight of the translation character:

| n | block | levels |
|---|---|---|
| 4 | even | 0.782843(1), 0.5(4), 0.217157(1), 0(1); i.e. 0.5 +- 0.2 sqrt2 |
| 4 | odd | 0.7(2), 0.5(2), 0.3(2), 0(1) |
| 8 | even | 0.901375(1,k0), 0.833345(3,k1), 0.803695(3,k2), 0.791493(2), 0.781054(1), 0.75(1,k3), ... |
| 8 | odd | 0.862030(1,k0), 0.861172(3,k1), 0.802642(3), 0.773553(3), 0.75(1), ... |
| 16 | even | 0.9384799196(1,k0), 0.923274(4,k1), 0.908493(6,k2), 0.908330(1,k0), 0.892364(4,k3), 0.883357(3), 0.879522(4), 0.875(1,k4), ... |
| 16 | odd | 0.9372807753(1,k0), 0.923879(4,k1), 0.908454(6,k2), 0.895091(4), 0.892361(4,k3), 0.888648(1), 0.875(1,k4), ... |

Distinct levels at n=16: 6427 / 6568 (the two parity blocks; audit's independent
momentum-block spectrum matches `spectrum.json` top 40 to 5.6e-15, with the
same C(m,k) x small-integer shell multiplicities).
Sector spectra: the two sectors have equal full multisets; mixed levels are the
union of the two parity blocks (n=16: 0.938480 from even, 0.937281 from odd).
n(1 - lambda_1) = 0.869, 0.789, 0.984 (even block and mixed); 1.200, 1.104,
1.0035 (odd block) at n = 4, 8, 16. Non-monotone because the even block dips at n=8.

- Exact eigenvalue 1 - 2/n: f(a) = sum_v (-1)^{|v|} 1[a_v = 1]; each edge gate
  annihilates the edge-antisymmetric part g(a_v) - g(a_w), so K f = (1 - d/|E|) f
  = (1 - 2/n) f for any d-regular bipartite graph under an edge-uniform layer,
  both sectors [DERIVED, audit F-hc-6]; verified ||Kf - (1-2/n)f|| = 8.9e-16
  (same), 6.7e-16 (mixed) at n=8. That it is the TOP of the `t = 1^m` momentum
  block is [VERIFIED n=4, 8, 16], not derived.
- Even/odd top splitting: 0.083, 0.039, 0.0012 at n=4, 8, 16 (relative 0.106,
  0.044, 0.0013); 7.6e-8 at n=32 in the Aut-trivial sector (audit, exact
  lumped). Signed shell-top splitting (even minus odd), n=16, k=0..4:
  +1.20e-3, -6.05e-4, +3.9e-5, +2.9e-6, 0. The odd block is on top in the k=1
  shell, so "odd slower nowhere" holds for the block tops only (F-hc-11).
- Multiplicities are C(m,k) times a small integer (momentum shell k = the S_m
  permutation module on k-subsets); full Z_2^m x| S_m irreps not decomposed.
- Not free-fermion at m=3 (tested only an even-subset-sum ansatz with 8 free
  levels: fails at n=8 by 4e-2 in both parities; the cycle fits to 7e-15).
- No linear band: shell-top differences at n=16 are 0.0152, 0.0148, 0.0161,
  0.0174 (not constant in m - 2k).

Per-label visibility [exact lumped / dense; "vis" = level has weight at the
label; amplitude floor 1e-6 * L1(0) for lambda_next, D, kappa_C]. c_E = spectral
weight, A_L1 / A_diag = coefficient of lambda^T in L1 / diag; D(r=1) =
ln(lambda_1/lambda_next) / ln(1/lambda_1) (recomputed here from the listed
levels: 5.24, 0.457, 1.38, 0.430, 0.514, 0.020 for n=4..16, 0.814 at n=32):

| n | label | lambda_1 (vis) | c_E / A_L1 / A_diag | lambda_next, D(1) |
|---|---|---|---|---|
| 4 | b0 same | 0.782843 | .386 / .771 / .648 | 0.2172, 5.24 |
| 4 | single-zero mixed | 0.782843 | .169 / 2.50 | 0.7, 0.457 |
| 8 | b0 same | 0.901375 | .711 / 1.448 / 3.56 | 0.78105, 1.38 |
| 8 | single-zero mixed | 0.901375 | .047 / 13.9 | 0.86203, 0.430 |
| 16 | b0 same | 0.9384799 | .348 / 3.147 / 17.4 | 0.90833, 0.514 |
| 16 | single-zero mixed | 0.9384799 | .024 / 2829 | 0.937281, **0.020** |

At n=16 b=0 sees only the k=0 levels (k=1..4 shells have c_E = 0 exactly by Aut
symmetry); single-zero mixed has c_E >= 3.7e-3 for each of the top 11 levels,
its 0.88336 (k=0, x3) level is invisible, and its c_E noise floor is ~1e-20.
n=4 single-zero same-sign (odd) label: top visible level 0.5, the global top 0.7
(x2) has zero weight there. n=16 single-zero same-sign (odd): lambda_1 =
0.937281 (global multiplicity 1, c = 6.7e-9), next 0.923879 (D = 0.22).
Handover depth (PATTERN 24) for the mixed n=16 pair: s = 3672 at eta = 0.01,
R = 1.095 (spectrum.py:335).

### b=0 at n=32 [exact lumped `Aut(Q_5)` chain, 616126 even orbits = Burnside; audit round 2, scratchpad code, NOT in the repo]

| quantity | value |
|---|---|
| lambda_1 | 0.966917811228085 |
| next visible level, D(1) | 0.940802861, 0.814 |
| D(1) over n=4, 8, 16, 32 | 5.24, 1.38, 0.514, 0.814 (reverses; the spectrum report's "one-mode truncation at b=0 fails near n=32" is refuted) |
| rel/L1 asymptote | 6.996669 |
| diag(T=1) | 4478.7325388265 |
| T_L1 at eps 1e-1 / 1e-2 / 1e-3 / 1e-5 / 1e-10 | 111.3605 / 180.6618 / 249.2273 / 386.1364 / 728.3579 |
| T_rel = T_diag at the same eps | 173.5772 / 239.1540 / 307.1548 / 443.9666 / 786.1858 |
| local rate flat to 1e-3 from | T = 231 (L1), 336 (rel/diag) |

Mixed n=32: even and odd Aut-trivial tops are 0.966917811228085 and
0.966917735517532 (split 7.6e-8, D = 2.3e-6), so for any accessible depth the
pair decays as one mode; the k >= 1 shells at n=32 and the mixed single-zero
next visible level were not computed. No exact reference exists for hc_p32 (the
S_5-lumped chain has ~3.6e7 orbits, ~46 GB).

### n=32 cluster jobs (campus cluster; running, not touched)

- `hc_z32` = job 11719320: same sector, row b=0, `--stop-rel` as in
  `cluster/tasks_graphs/hypercube_dense.txt` line 1 (local file reads 1e-5 at
  the time of this entry; the cluster copy was not checked; an earlier local
  edit set 1e-10, which the audit showed buys nothing for lambda_1). The JSON
  does not record the applied stop; read it from `curve.rel[-1]`. Acceptance:
  agree with the b=0 n=32 table above to <= 1e-8 relative before quoting
  (F-hc-9); quote lambda_1 from it only if flat against a reference rate not
  taken from the same curve. Audit prediction, not yet checked on the landed
  JSON: at the old stop (T~444) r_loc is within 2.8e-6 (L1) and 5.1e-5 (rel)
  of lambda_1; the exact value above is the reference (F-hc-3 withdrawn).
- `hc_p32` = job 11719321: mixed sector, row single-zero, `--stop-l1 1e-4
  --also-rel 1e-4`. Quote T_reach only; no late lambda and no late rel/L1 (the
  n=16 analogue is pre-asymptotic until T~2400; F-hc-1, F-hc-10).
- Results land in `results/exact_dense/hypercube_{zero_same,probe_mixed}_n32.json`.

### Audit status (Adam Auditor, 2026-10-21; findings in `auditor_suggestions.md`, all still OPEN there)

Round 1: the numbers above are reproduced by routes sharing only the moment-
operator definition and the label projectors (full two-replica Weingarten
oracle at n=4, own propagator and edge list, own 384-element Aut(Q_4) with
Burnside counts, own Aut and Stab lumped chains, own eigsh). Gates passed:
oracle <= 5.6e-16 (n=4; n=8 factorised, 2.8e-16); corruption rejected (0.17-1.0);
ergodic class (rank K_Haar = 2, all-ones row exactly delta); route overlap
(all six dense curves to 9.4e-14; full argmax at n=4, 8, 16, 803 orbits at n=16,
to 2.6e-14, 0 of 36 summary cells disagree); curve floor / liveness; collapse
(a regression guard); `exact_dense.py` default behaviour unchanged.
Round 2: full n=16 momentum-block spectrum (6427 / 6568 distinct levels per parity block) and the
mixed = even + odd multiset reproduced; exact n=32 b=0 chain (above); corrupted
flip target in the lumped chain raises detailed-balance asymmetry 2.8e-17 -> 9.4e-3.
Not checked: n=32 dense jobs; q != 2; non-factorised oracle beyond n=4; the
k >= 1 shells at n=32.
Applied in these notes (the code and JSON text are unchanged): F-hc-1 (late
lambda and rel/L1 relabelled), F-hc-4 (antipodal zero pair), F-hc-6 (derivation
of 1 - 2/n, eta and R for the handover), F-hc-8/9/10 (n=32 reference and job
rules), F-hc-11 (signed splittings, all four band differences). Open on the
code/JSON side: F-hc-2 (stop flags, `peak_mem_MB`), F-hc-5 (assumption labels in
`argmax_orbits.py` meta and `spectrum.py` tags), F-hc-7 (`margin_eps_to_0`).

### PATTERN.md defects reported by the implementers (facts that sent them to `theory/` or other code)

1. PATTERN 7: does not say the collapse is per closed class C with pi_C and
   u = K^T/pi_C - 1, nor that A1'' means PSD of Phi^T - Phi_Haar at depth T
   (needed `theory/convergence_reductions.tex`, lem:gramcollapse); does not say
   the mixed sector has no popcount-parity blocks.
2. PATTERN 6, 7: do not say the mixed class carries both parity blocks' spectra
   or that its unit count is 2 (block + absorbing label) (needed
   prop:mixedparity).
3. PATTERN 17: does not define c_i for an L1 or rel readout, nor that kappa_C is
   basis-dependent inside an exact multiplet (convention: f = sign of the top
   mode's row at late time).
4. PATTERN 15: no numeric floor for "has amplitude at the label" (used
   1e-6 * L1(0), from `families/graphs/tree/pattern_run.py`).
5. PATTERN 24: does not define R_r (took the A_L1 ratio from the same tree file).

### Compute record (one thread per process, laptop)

Dense curves 0.1-0.4 s (n=4, 8), ~1.1 s each (n=16 single-row, to the stops
above); argmax n=4, 8 under 1 s, n=16 as 4 parallel chunks of 98 s (same) and
136 s (mixed) wall each; `validate` 19 s, `rloc` 15 s, `collapse` 2 s; spectrum
total ~70 s (n=16 lumped ~45 s). All under the 600 s run cap.

### lumped_stab: F-hc-23 fix (2026-10-22; D fields of the spec stage and the diag-curve cross-check)

Finding: at n = 32 the D / lam_next fields were computed from whatever ARPACK returned
(including the partial set on `ArpackNoConvergence`), with an absolute visibility floor
`VISIBLE_C = 1e-20`. Applied, with two deliberate deviations from the suggested fix (below).
Nothing had run at n = 32, so no number was affected; no remote job exists to stop (GC ssh
times out, campus login needs a password; no `hypercube_stab*` task files in `cluster/`).

What changed in `lumped_stab.py` [V: tests/test_hypercube_lumped_stab.py, 24 tests, ~5 s]:
- Non-convergence (`status != converged`): `D1_PATTERN15`, `lam_next_visible`,
  `D_top_pair_as_cluster`, `lam_next_visible_below_top_pair` and the brackets are None;
  `D_status` / `D_pair_status` start with "NULL". The partial Ritz values stay in `top` /
  `residual`. Zero converged pairs now writes a record (was: raise before any JSON). The
  CLI exits 4 when the spec is not fully converged (as exit 3 for an unfinished curve).
- `VISIBLE_C` is gone. Ritz values the solver cannot separate (spacing <= max(1e-9,
  10 * residual)) form a cluster; a cluster's weight C = sum c_i is judged against its own
  floor (resid_F/gap)^2 (gap = distance to the nearest other returned eigenvalue; Davis-Kahan):
  visible iff C > 100 floor; invisible iff C <= floor AND floor <= 1e-14 * (largest cluster
  weight); the last returned cluster is `edge` (its lower gap is unknown) unless a dense solve
  returned the whole spectrum; anything else is `undetermined`. D is a number only if the top
  cluster is visible and one eigenvalue (pure ties <= 1e-9) and no undetermined/edge cluster
  lies between it and the first visible one; otherwise None plus `D1_bracket = [D_lower,
  D_upper]` (D_upper assumes every undetermined cluster is invisible; D too large is the failure
  mode). Per mode: `vis_state`, `c_floor` (of its cluster), `cluster_of`; per cluster:
  `clusters`. The pair D uses the same rules below the cluster(s) of modes 0 and 1.
  `top_pair_resolved` is now "modes 0 and 1 are in different clusters".
- The residual is now that of the deflated operator (S - top top^T), which is what is
  diagonalised (the old S-residual of the deflated unit mode was ~1 at tiny N), and the
  deflated unit mode is dropped from the dense list.
- New stage `crosscheck` (`python lumped_stab.py --n N --case C --stage crosscheck`; part of
  `--stage all`; no matvec, reads the JSON): matrix pencil (Prony) on the last W = ceil(k /
  ln(1/lam1)) gates of the diag curve, k = 9, 14, 20 e-folds. diag = sum c_i lam_i^T / Pi_b has
  positive coefficients, so the r-term pencil nodes are Gauss (Ritz) nodes of a positive
  measure and interlace: rho_j <= lam_j (j-th largest visible eigenvalue). Checks |rho_1 -
  lam_1| <= 1e-4 and rho_j <= lam_j + 1e-4 for j >= 2 against the spec eigenvalues that are
  not `invisible`. One-sided: a failure proves a missed mode; consistency does not prove
  completeness. Record: `crosscheck.status` ("consistent" / "FAILED: ..." / "INCONCLUSIVE"),
  `quotable_D`.
- Rule for the coordinator: quote an n = 32 D only if `spec.D_status` starts "determined" AND
  `crosscheck.status` starts "consistent".

Verified range [V]: n = 4, 8, 16, cases mixed / same_odd / same_even, stage `all` (JSONs
`results/lumped_stab_n{4,8,16}_{case}.json`, gates passed at n = 8, 16). D values are
bit-identical to the pre-fix module (lam1, D1, pair D, lam_next; all 15 (n, case, solver) combinations at n = 4, 8, 16): n = 16 same_odd D1 = 0.2223514 (lam_next
0.9238785807), mixed D1 = 0.0201369, pair D = 0.2469658; n = 8 mixed 0.4298327 / pair
0.4394231, same_odd 0.0067073. At n = 16 all top-11 clusters are `visible` in both Lanczos
(tol 1e-13 and 1e-7) and dense runs. Pencil on the real curves: |rho_1 - lam_1| <= 2.7e-7,
largest POSITIVE excess rho_j - lam_j over all genuine runs 4.4e-11 (negative values to -1e-2
are normal: a rank-r fit sits below the j-th eigenvalue), ranks 3-6 resolved at n = 8, 16.
Dropping the spec's 2nd or 3rd eigenvalue makes the cross-check FAIL at n = 8 and 16 (mixed,
same_odd), for both windows. Not verified: any n = 32 numerics (floors there depend on the
Ritz residuals ~1e-8..4e-8 at tol 1e-7; with weights ~1e-2 the top clusters should still
come out visible, but this is an expectation, not a measurement).

Evidence on the finding itself. Forcing a partial ARPACK run with the OLD module at n = 16
(tol 1e-13 / 1e-7 / 1e-4, maxiter 3..12, mixed and same_odd; 14 configurations: 10 partial
returns, 2 full convergences, 2 zero-pair raises): the old D1 was correct in all 12 that
returned (the extremal Ritz pairs converge first, so the returned subset was always the top
2-10). So the missed-mode failure was NOT reproduced; the old code just could not tell. The
null policy is therefore a guarantee, not a repair of an observed wrong number.

Deviations from the suggested fix:
1. The suggestion marks every mode that is not visible as `undetermined`. Taken literally, the
   gate case same_even (n = 8, 16) has symmetry-invisible modes (c ~ 1e-26..1e-33, floors
   1e-25..1e-28) sitting between lam_1 and the next visible mode, so D1 would be null there for
   a known value (n = 16: 0.5142889). I added `invisible` for C <= floor with floor <= 1e-14 *
   (largest weight), i.e. a detection limit below the double-precision resolution of every
   curve; it can only fire for dense/tight solves, never for tol = 1e-7 Lanczos (floors
   >= 1e-13), where such modes stay `undetermined` and D falls back to the bracket (n = 16
   same_even, k = 4, tol 1e-7: D1 None, bracket [0.5115, None]).
2. The floor is per CLUSTER, not per mode: the n = 32 mixed top pair (split 7.6e-8, residual up
   to 4e-8) is an unresolved 2-d subspace whose individual c_i are basis-dependent; a per-mode
   floor (resid/gap)^2 ~ 0.3 would call both modes undetermined for the wrong reason. The
   single-mode D1 is None for such a top cluster (it needs the same-sign blocks), the pair D
   is given.

PATTERN.md: not needed for this task; no `theory/` file opened. Not touched (other findings
F-hc-20, 21, 22, 24, 25, 26, 27 are untouched, outside this task).

## 2026-10-22 F-hc-19 applied: class_top_status per (n, parity)
`lumped_aut.class_top_status(n, parity, lam1)` now compares lam1 with
`CLASS_TOP_REF` (copied from spectrum.json summary.blocks, tol 1e-9) [V, exact]:
equal at n=4 even, n=8 both, n=16 both; NOT equal at n=4 odd (Aut-invariant top
0.5 vs class top 0.7). n=32 stays CONDITIONAL and now names the n=4 odd exception.
Tests: test_class_top_status_per_n_parity_from_comparison, test_class_top_ref_matches_spectrum_json.
results/lumped_aut_n{16,32}.json status text rewritten in place (n=4, 8 have no spec JSON).
pattern_walk_tight.md items 18/19 still say "Aut-symmetric at n<=16" (not mine to edit).

## 2026-10-23 n=32 exact dense landed (hc_z32, hc_p32): strong additive -> partial

Source: `results/exact_dense/hypercube_{zero_same,probe_mixed}_n32.json` (campus, float64, 32 threads; slurm 11724215 / 11742957, which differ from the 11719320/11719321 in the walk's item 9). Full record with every number below: `results/amplitude_theory.json` key `landing_n32`, built by `landing_n32.py` from the files [all values recomputed, not copied from the task text]. T = gates. eps: L1 = 2 TVD; rel = diag at the single-zero label (identical arrays).

| job | row | wall | T_final | T_L1 at eps = 1e-1, 1e-2, 1e-3, 1e-6 | T_rel = T_diag at 1e-1, 1e-2, 1e-3, 1e-6 |
|---|---|---|---|---|---|
| hc_z32 | same, b=0 | 8.09 h | 444 | 111.36, 180.66, 249.2273, - | 173.58, 239.15, 307.1548, - |
| hc_p32 | mixed, single-zero | 27.41 h | 1454 (stop L1<1e-4, rel<1e-4) | 280.8174, 366.3490, 445.2619, 668.9338 | 1247.9948, 1316.3994, 1384.8168, not reached |

**Gates.** F-hc-9 / generic-vs-lumped route overlap at n=32: hc_z32 vs the exact Aut-lumped `curve.even_b0` over T = 1..444: max relative difference 7.9e-13 (rel, diag; at T=434), 1.3e-9 (L1; at T=1) -- passed (threshold 1e-8). Rates for hc_p32 (central difference, exact dense): rel rate at T = 800, 1000, 1200, 1400, 1450 = 0.033938, 0.033738, 0.033673, 0.033652, 0.033649, against -ln lambda_1 = 0.033642 (Aut-invariant top, F-hc-13), so the rel rate is falling to it within 3e-4; L1 rate 0.03201 -> 0.03285, still rising (the (T - T0) factor). That supports the Aut-invariant top at 3e-4 on the rate; it does not resolve the 7.6e-8 pair splitting.

**Predictions against exact.** Strong relative T(1e-3): predicted 1384.762, exact 1384.817 (+0.055 gate, 3.9e-5): confirmed; 1e-6 not reached. Strong additive: K_n-transport (rank 1) 424.485 / 646.596 at 1e-3 / 1e-6, exact 445.262 / 668.934: +20.78 / +22.34 gates. Rule F-hc-37 (>= 15 gates above 424.5 -> partial): FIRED. The theorist's estimate (448.4-452.5, 669.5-673.4) was high by 3.1-7.2 and 0.5-4.4 gates; the auditor's 20-25 gates above held.

**Where the transport broke** [exact curve; lambda_1 = Aut top; extra analysis, not asked for]. Near the 1e-3 crossing L1 = lambda_1^T b (T - T0) with step slopes of L1/lambda_1^T flat to 1e-3 over T* +- 3 (the check on lambda_1): b_Q = 12.14 (1e-6: 12.26), T0_Q = 181.7. The method reproduces the n=16 b/sqrt n = 0.7459. b_Q/sqrt n = 0.005, 0.746, 2.146 (n = 8, 16, 32); K_n: 0.011, 0.58, 0.96, 1.10 (n = 8..64) saturating at 1.244. b_Q/b_K(32) = 2.235, inside the predicted 2.07-2.34. K_n's T0 at 32 is 131.5; solving the tunnel form with b_Q and T0_Q gives 445.23 (exact 445.26), with b_Q and T0_K gives 450.96 (inside the estimate): the estimate's overshoot is the shared-T0 assumption, not b. A_Q/A_K at T* = 1.88 / 2.03 (1e-3 / 1e-6; n=16: 1.18 / 1.23). Reading: no b ~ sqrt n is visible on Q_m, since b_Q/sqrt n is still rising where K_n's has saturated; the 3/2 and hence 1.25 ln n have no support. This does not say what the true coefficient is.

**Verdict.** strong_additive and strong_measurable -> partial (no coefficient). strong_relative stays starred, with the n=32 confirmation added to its provenance. hc_z32 gives exact dense agreement for the b=0 rows' n=32 T (249.2273, 307.1548), previously exact-lumped only.

**hc_stab32** launched on the group computer 2026-10-23 14:48 UTC (`cluster/tasks_graphs/hypercube_stab32.sh`, log `~/rqc_t2/logs/hc_stab32.log`); not touched in this task. It supplies D_pair and the exact mixed curve at n=32.

**Applied.** (1) `summary_table/generate_table.py`: hypercube strong_additive = `partial(...)`, strong_measurable still `same_as`; the two UNSURE entries and the `check=('poly', 3/2)` removed (existing partial cells took no UNSURE); strong_relative provenance extended; `table.tex`, `table_data.json`, pdf regenerated: run_checks passes, given-row cross-checks 17 -> 15, partial cells 0 -> 2/63, all other families' table_data.json entries unchanged against git HEAD. (2) `reference/table_entry_draft.json` mirrored (partial cell, UNSURE entries dropped, `merge_blocker` field and the MERGE BLOCKER sentence in the spectral_gap reason dropped, `exact_n32` added). Note: `amplitude_theory.py --stage draft` / `--stage tunnel` would regenerate the pre-landing content; the script was not edited. (3) `theory_working_notes.tex` sec:hcamp: prediction paragraph, tunnel-table n=32 row, accuracy-table n=32 rows, Open (iv), plus (outside the two named places) the "untested" paragraph heading and the strong-additive row/sentence of the table-entries table, all because they contradicted the landing. (4) `pattern_walk_tight.md` items 9, 25, Next actions. (5) F-hc-2 in `families/graphs/cycle/exact_dense.py`: `rec` now also holds stop_l1, stop_rel, also_rel, tmax, and `peak_mem_MB` divides by 2^20 on Darwin; n=8 hypercube both rows, default and non-default stops, before/after: only those four keys added and peak_mem_MB changed (117792 -> 115 etc.), nothing else differs.

## 2026-10-23 Round 6 / 6b findings applied: F-hc-46 (guard), F-hc-49 (labels), F-hc-53 (ladder_theory.py)

**F-hc-46 (the pencil guard was blind to a missed even/odd pair).** Reproduced on the real n = 32 mixed record with the pre-fix `crosscheck_spec_curve` (git HEAD): deleting the k = 1 pair, the k = 2 pair, or one pair member from the spec list still returned "consistent", `quotable_D` True.
- Primary check is now `residual_test` (rank-free): R(T) = diag(T) - sum_listed c_diag lam^T; fit log|R| over the last 200 gates above |R|/diag = 1e-10; FAILED iff the fitted rate exceeds the lowest listed level + 5e-4. Clean records pass with the rate BELOW the lowest listed level by 0.0027 (n = 16 odd, the smallest), 0.0034 (n = 32 mixed), 0.0046 (n = 32 odd), more at n = 8, and n = 4 (complete spectrum) reproduces the curve to 2e-14. Sensitivity is recorded per run (`rel_resid_at_window_start/end`): at n = 32 mixed a missed mode between the listed levels weighs <= 4.3e-8 of diag at T = 551 and <= 1.0e-10 at T = 750; it does not see a mode that weighs less than that.
- Secondary check, the pencil, now merges consecutive spec eigenvalues closer than its comparison tolerance (1e-4; chain-wise, top member kept) before rank matching. This alone catches the planted k = 1, 2, 3 pair deletions at n = 32 (the old rule did not); it still cannot see one deleted member or the k = 4 pair; the residual test catches both.
- Single deletions, all 6 real n = 8, 16, 32 records (mixed, same_odd; each of the 12 listed modes deleted alone, scratch script, not in the tests): the residual test fires on every deletion except the lowest listed levels (mode 11 at n = 8 and 16 mixed; modes 10, 11 at n = 32 mixed; modes 9-11 for same_odd at n = 8, 16, 32), whose weight is under the 1e-10 window or whose eigenvalue is within the tolerance of the lowest listed level. The pencil (merged) fires on the top 4-5 deleted levels at n = 8, 16 and 4 at n = 32 same_odd, and on no single deletion at n = 32 mixed.
- `crosscheck` now stamps `computed_on` and no longer rewrites the record's host/version/thread provenance (`merge_write(..., refresh_provenance=False)`); the fetched n = 32 JSONs keep `host = bkclarkcomputer`.
- Re-run on the fetched n = 32 JSONs (needs only the recorded curve and modes, not the 13 GB chain): both "consistent". Mixed: residual tail rate 0.937316 against lowest listed level 0.940750 (gates 551..750, residual/diag 4.3e-8 -> 1.0e-10); same_odd: 0.919437 against 0.924039 (gates 335..534, 2.2e-6 -> 1.0e-10). The n = 4, 8, 16 records were re-run too (all consistent; n = 4 same_even INCONCLUSIVE as before: one visible mode, fewer than 2 pencil nodes).
- Tests (`tests/test_hypercube_lumped_stab.py`): witness on a synthetic curve built from the recorded n = 32 mixed spectrum (old rule = merge 0 and no residual test: "consistent" after each planted pair deletion), planted deletions (pair / one member / single same_odd level) on the real n = 8, 16 curves and on the n = 32 JSONs when present, real records pass.

**F-hc-49.** `top_pair_note` is now written only when `top_pair_resolved` is not True (`top_pair_note(resolved)`); the `run_spec` docstring states the n = 32 observation (top pair resolved, 274 matvecs, residual 2.5e-15; the k = 4 pair stays one cluster at residual 7.7e-8) in place of the refuted prediction; `late_per_step_ratio` carries `L1_is_rate` (False on mixed rows) and a `note` ("DIAGNOSTIC, NOT A RATE": mixed L1 tail is lam1^T (a + bT), pair tunnelling; n = 32: 0.96770 vs lam1 0.96692). Existing JSON records keep their old text (not re-generated; the n = 32 spec/curve stages need the chain). Not done, not mine: the single-mode D(r = 1) = 2.3e-6 at n = 32 for `pattern_walk_tight.md` item 15.

**F-hc-53 (`ladder_theory.py`).** (a) `pair_modes` replaces the `while j < len(lam) - 1` loop, so the 12th mixed mode (0.9407495, the odd member of the shell-0 second level) is a level of its own; `stage n32` re-run: `rel_err_T300` 1.83e-5 -> 1.44e-5, T_reach unchanged. (b) `shell_bound_table`: max over parities of `deg2_nn`, keyed by (m, k) (the old comprehension was `max(x, x)` with the last parity winning; the parities differ by <= 1e-7 at m = 5, so no identification moved). (c) `aut_curve` checkpoints store a fingerprint (n, nparts, N, nnz, part-file byte sizes) and `--resume` refuses a mismatch or a checkpoint without one (existing n = 16 / n = 32 checkpoints in `results/ladder_aut/` predate it: delete them to resume; the finished n = 32 curve in `ladder_theory.json` is not affected). Tests: `tests/test_hypercube_ladder_theory.py` (resume test runs the real n = 16 chain in a temp dir). Also `stage_shells` pairs now carry `parity_distinct` (flagged, selection unchanged; appears on the next `shells` run, not re-run here: n = 16 is 26-237 s). The `shells` wall-time item stays a docstring record.

## 2026-10-31 -- F-hc-59 fixed (degree_scan provenance)  [V]
`degree_scan.py`: every record now stores `edges`, `edges_sha256`, `code_stamp` (SAMPLER_VERSION, networkx, numpy). `scan` recomputes a record whose `seed_used` or hash differs from a fresh catalogue call (prints STALE); new stages `verify` (exit 1 on mismatch) and `backfill` (stamps old records only if seed_used and d, |E|, tbar, c4/edge, adj_lam2 equal the catalogue graph; refused the 6 stale ones, stamped 137). `scan --keys K1,K2 --force` re-runs chosen keys. The six stale bip_rr records (made by the pre-`comp` direct sampler) were re-run on the current sampler [exact, ARPACK tol 1e-12]: R n12 d4 s101 0.93745 -> 0.93745 (graph changed, R same to 5 d.p.), d4 s102 0.93745 -> 0.93398, d5 s101/s102 0.99465 -> 0.99465, n16 d5 s101 1.03648 -> 1.03604, s102 1.03728 -> 1.03694. The other 137 records are bit-identical to before. `verify`: 143 records, 0 stale. `summary` re-run. `gap_lower.py` `scan_graphs` now uses the stored edges and asserts hash == fresh catalogue hash; `--stage scan`: 143 graphs, 0 violations, R_J/R in [0.7070, 1.0000] (as before). The n=20 dense group (3 graphs) was never run (no record).

## 2026-10-31 -- wording defects cleared (no number, table value or kind changed)  [V]
- `summary_table/generate_table.py`: stale "r = 6/5 (GUARD)" comment fixed (r is [D]); `render_gap_cell` docstring made generic; the anticoncentration / weak additive remarks no longer say the amplitude prefactors "do vanish": the amplitude part vanishes only if the amplitude approaches the K_n form (unproved input; c_1(0)/n is 1.18 x K_n at n = 32, no approach to 1 visible); strong relative UNSURE restores theta(32) conditional on the odd top only (F-hc-13; the even top is unconditional, prop:hclimit(a)). Mirrored in `reference/table_entry_draft.json`; `table.tex`, `table_data.json`, pdf regenerated, run_checks passes, other families byte-identical to HEAD.
- Offsets separated (README, walk item 25): formal large-n constant 0.231 p vs the observed n = 32 excess +0.99/+1.19 (eps 1e-2/1e-3). Rank-1 arithmetic from `results/amplitude_theory.json` reach.same_b0.32: rate part ln(24/eps)(1/(n ln(1/lambda_1)) - 5/6) = 0.744 / 0.964, amplitude part ln(30.656/24)/1.0765 = 0.227; sums 0.971 / 1.191 against the observed 0.99 / 1.19 (rest: higher modes at 1e-2). The 0.23 amplitude part is not the formal 0.231.
- Draft JSON `measured_n_times_gap["4"]["odd"]` 2.0 -> 1.2 (class top; 2.0 is the Aut-invariant top, F-hc-19/F-hc-42). `theory_working_notes.tex`: "cond. r" dropped from the table-entries tabular, "JSON draft still says [GUARD]" removed, "c ~ 0.71 -> 0.34p" replaced by c = 12/25, 0.231p; recompiled.
- `pattern_walk_tight.md` edited down 1461 -> 1247 words (done items compressed, history narration removed; open items and numbers kept).


# Earlier README text (archived)

# Hypercube graphs

**Status (2026-11-01):** exact dense at `n = 4, 8, 16` (all labels, certified
argmax) and `n = 32` (two labels; the same-sector argmax is certified at finite depth
only among `{0, all-ones, odd weight-1}` and at rank 1 on the even class, F-hc-72).
**The gap limit is a theorem:** `n(1 - lambda_1) = 6/5 - (12/25)/log2 n + O(log^-2 n) < 6/5`
(`theory/gap_lower_bound.tex` thm:glsharp, audited). **The `b = 0` amplitudes are
proved [D]** (`theory_working_notes.tex` sec:hcperron): `c_1(0)/n -> 3/4`,
`A_L1/sqrt(n) -> sqrt(3/(2 pi)) = 0.691`, `K_n`'s constants, with a `1/m` transient
`c_1/n = (3/4)(1 + 0.7331/m)` [D, formal]; the ratio `1.18` to `K_n` at `n = 16, 32`
is that transient. Table entry (`reference/table_entry_draft.json`, `summary_table/`):
gap `r = 6/5`, no star. **Strong relative `1.16 n`: closed two-sided [D]**
(`cor:glstrongrel`), no star; the `n = 32` `theta = 0.888` is a finite-size number
conditional on the odd top (F-hc-13), the limit `theta -> 1` is [D]. **Anticoncentration
`0.83 ln n`:** amplitude and depth lower side [D]; star = upper side, conditional on
(RL_0). **Weak relative `0.83 ln n`, weak additive and measurable `0.42 ln n`:**
amplitude and lower side [D]; star = upper side, conditional on (RL_0) + (ARG)
(`cor:glconditional`; about `b = 0` and the argmax, rank 1 at every label is false,
`prop:glrlfalse`). **Strong additive and measurable `1.282 ln n`, starred:**
[formal] `K_SA = (1 + p_b + q)/r`, `p_b = 0.5307`, `q = 0.0076` from `nu_2 = 2.0307`
(`sec:hctunnel`; upper side of `nu_2` unproved); proved `K_SA >= 0.979` [D]
(`thm:hcsandwich`) and "`K_n` with a `1/m` drift" is false [D]; the walker form on `Q_m`
is [F]; the `n = 32` local exponent `2.05` is finite-size. Conditional shell-0
predictions: `n = 64` `T(1e-3) = 956-959`, `T(1e-6) = 1392-1395`. **Two different offsets
above the slopes.** (i) Formal large-`n` constant, from `R_m = 6/5 - (12/25)/log2 n`: `T/n`
exceeds `(5p/6) ln n` by `0.231 p` gates per site, which does not vanish. (ii) Observed at
`n = 32`: the exact curve exceeds the closed form by `+0.99 / +1.19` gates per site
(`eps = 1e-2 / 1e-3`, anticoncentration); at `eps = 1e-2` about `0.74` of it is the rate
(`n ln(1/lambda_1) = 1.077` against `6/5`) and `0.23` the amplitude (`c_1(0) = 30.66`
against the `K_n` form `24`), the `1/m` transient above. Open: (RL_0), (ARG) on bulk
labels, a lower bound on `lambda_2`, the upper side of `nu_2`, the odd top's identity.
`theory.tex` cells are still `---`.
1 layer = 1 gate. `shared.registry.load(('hypercube', 'edge_averaged'))` resolves.

Measured, all **exact dense `2^n`** float64 propagation (no fit, no truncation),
`q = 2`, verified range `n = 4, 8, 16` (all labels) and `n = 32` (two labels),
`eps in {1e-1, 1e-2, 1e-3, 1e-6}`:

| `n` | same sector, argmax over all labels | mixed sector, argmax over all labels |
|---|---|---|
| 4 | 30.13 / 32.39 (checkerboard) | 31.96 / 39.18 (single-zero) |
| 8 | 70.09 / 78.77 (`b = 0`) | 91.70 / 133.48 (single-zero) |
| 16 | 126.74 / 153.88 (`b = 0`) | 205.04 / 390.14 (single-zero) |
| 32 | 249.23 / 307.15 (`b = 0`; argmax not certified) | 445.26 / 1384.82 (single-zero; argmax not certified) |

`T_reach(eps = 1e-3)`, layers, L1 (`= 2 TVD`) / rel (`= diag` at the argmax).
"Argmax over all labels" = every label via one representative per `Aut(Q_m)`
orbit (402 / 401 orbits at `n = 16`); the argmax orbit is the same at all four
`eps`.

Top eigenvalue (exact; dense eigendecomposition at `n = 4, 8`, class `eigsh`
and `Stab(b)`-lumped chain at `n = 16`, `Aut`-lumped chain at `n = 32`), same for
the even-parity class and the mixed sector: `lambda_1 = 0.782843, 0.901375,
0.9384799196, 0.966917811228` at `n = 4, 8, 16, 32` (`n(1 - lambda_1) = 0.869,
0.789, 0.984, 1.059`; the `n = 32` even value is the class top unconditionally,
prop:hclimit(a)); odd-parity class at `n = 16`: `0.9372807753`. **Caution:** the
`n = 16` mixed single-zero row's dense tail
(`T <= 643`) is still pre-asymptotic: its L1 per-step ratio is 0.94007 at
`T = 510` and 0.93959 at `T = 642`, against `lambda_1 = 0.93848`, and its local
rate is flat to `1e-3` only from `T = 2456` (exact `Stab(b)`-lumped route). Do
not fit an exponential to that tail.

## Definition

Fix `m >= 2`. The `m`-dimensional hypercube `Q_m = Cay(Z_2^m, {e_1, ...,
e_m})`: one vertex per bit string of length `m` (`n = 2^m` qubits), edges
between vertices at Hamming distance 1. `m`-regular, diameter `m`, bipartite
(by bit-parity), `|Aut(Q_m)| = 2^m * m!` (the semidirect product `Z_2^m
\rtimes S_m`: coordinate-flip translations composed with coordinate
permutations).

Per `families/README.md`, placed in the `edge-averaged` column: one edge
drawn uniformly per layer, one Haar two-site gate, same layer rule as
`complete`/`star`/`path`/`cycle`/`prism`/`lps`.

`n = 2` (`m = 1`) is excluded: `Q_1` is a single edge, already `graphs/path`
at `n=2` under a different name. Valid `n`: `4, 8, 16, 32` (`m = 2, 3, 4,
5`).

## `n` vs `m`

Project-wide, `n` is the qubit count. This family's natural parameter is the
cube dimension `m`; `n = 2^m` falls out as the vertex count, exposed as
`m_of(n)` in `ensemble.py`. `n` only takes the discrete values a power of two
produces (excluding `n=2`) -- there is no `Q_m` at an arbitrary qubit count.

## Closed-form adjacency spectrum

`Q_m`'s adjacency matrix is the `m`-fold Cartesian graph product of the
single edge `K_2` (spectrum `{+1, -1}`), and Cartesian-product eigenvalues
add over factors. So the spectrum of `Q_m` is exactly `{m - 2k : k = 0, ...,
m}`, with multiplicity `C(m, k)` (the number of length-`m` sign strings with
`k` minus signs) -- equivalently, in the Walsh-Hadamard character basis
`chi_S(v) = (-1)^{|S cap v|}` for `S subset {1..m}`, the number of subsets of
size `k`. See `ensemble.py`'s module docstring for the full derivation and
`adjacency_spectrum(n)` for the closed form as code.

## Why this family

A smooth small-world Cayley graph on an abelian group (`Z_2^m`), so its own
Fourier/Walsh coordinates diagonalize every coordinate-flip generator at
once, unlike the non-abelian LPS construction. The source paper names it as
worth studying: `theory/sources/belkin_2designs.tex`, around line 514.

## Aliases elsewhere

`hypercube graph`, `n-cube`, `Q_n` (careful: the literature's `n` is this
module's `m`), Cayley graph on `Z_2^m` with the standard basis generating
set, `Boolean hypercube` when the vertex set is read as `{0,1}^m` directly
(exactly the bit-string indexing used here).

## Files

- `ensemble.py` -- the construction (`m_of`, `edges`, `layers`, `LAYER_RULE`,
  `routes()`, `automorphism_generators()`, `adjacency_spectrum()`).
- `tests/test_hypercube_ensemble.py` (repo-level `tests/`, not under this
  folder -- see `CONVENTIONS.md`) -- structural, layer-shape, spectral and
  automorphism-group checks for `n in (4, 8, 16, 32)`.
- `exact_addstrong.py` -- exact dense `additive_strong` `T_reach(1e-3)` of the
  fixed probe row `b = (1<<n) - 2`, `n = 4, 8, 16`, both sectors (also a cycle
  cross-check). Writes `results/exact_addstrong.json`.
- `argmax_orbits.py` -- modes `rloc` (local decay rate of the deep tails),
  `argmax` / `merge` (certified argmax over all labels by `Aut(Q_m)` orbit
  representatives), `validate` (equivariance gate), `collapse` (Gram-collapse
  check, explicit `K^T`, `n = 4, 8`), `report` (markdown tables). Writes
  `results/argmax_orbits.json`, `results/collapse_check.json`.
- `spectrum.py` -- stages `small`, `lumped`, `fourier`, `arpack`, `summary`:
  per-sector, per-parity spectrum of the one-layer label kernel, with the
  spectral weight of each level at the argmax labels. Writes
  `results/spectrum.json`.
- `lumped_aut.py` -- stages `enum`, `chain`, `spec`, `curve`: exact
  `Aut(Q_m)`-lumped chain for the same-sector `b = 0` row, table-free
  canonicaliser (nothing `2^n`-sized), runs `n = 32` in ~5 min on the laptop.
  Writes `results/lumped_aut_n{16,32}.json`. Test:
  `tests/test_hypercube_lumped_aut.py`.
- `gap_theory.py` -- gap upper-bound checks (trials, class tops). `results/gap_theory.json`.
- `gap_lower.py` -- gap lower bound and the `6/5` limit: certified brackets, series,
  143-graph scan (stages: `--help`). `results/gap_lower.json`.
- `degree_scan.py` -- `n(1 - lambda_1)` on arbitrary regular graphs. `results/degree_scan.json`.
- `amplitude_perron.py` -- the `b = 0` amplitudes from the Perron vector of the dual
  biased voter: `N, Q, E`, `c_1(0)`, `A_L1`, `1/m` coefficients, Fleming-Viot to `m = 48`,
  `(RL_0)` / `(ARG)` evidence at `n <= 32`. `results/amplitude_perron.json`.
- `tunnelling.py` -- the shell-0 pair splitting as a sweep of the biased voter (exact
  `n <= 32`, Monte Carlo to `n = 2^24`), mean-field `nu_2`, walker-form checks, shell-0
  predictions, the proved bounds. `results/tunnelling.json`, `results/tunnelling_cache/`.
- `amplitude_theory.py` -- amplitudes at the label, `K_n` analogue; `--stage draft`
  rewrites `reference/table_entry_draft.json` (hand-edited since 2026-10-23: do not
  run). `results/amplitude_theory.json`.
- `ladder_theory.py` -- Walsh-momentum shell ladder at the single-zero label,
  `n = 4, 8, 16`. `results/ladder_theory.json`.
- `landing_n32.py` -- adds `landing_n32` to `amplitude_theory.json` from the `n = 32` dense runs.
- `lumped_stab.py` -- `Stab(v)`-lumped chain (mixed single-zero, same-odd weight-1)
  to `n = 32`, group computer. `results/lumped_stab_n*.json`.
- Single-row dense curves come from `families/graphs/cycle/exact_dense.py
  --family hypercube` (shared with cycle / path / prism; `--also-rel R` makes a
  non-`zero` row also wait for `rel < R` before stopping). Run lines for the
  `n = 32` rows: `cluster/tasks_graphs/hypercube_dense.txt`, submitted by
  `cluster/tasks_graphs/hypercube_dense_submit.sh`.
- `results/` (gitignored cache): `exact_addstrong.json`, `argmax_check.json`
  (`families/graphs/argmax_check.py`), `argmax_orbits.json`,
  `collapse_check.json`, `spectrum.json`,
  `exact_dense/hypercube_{zero_same,probe_mixed}_n{4,8,16,32}.json`.
- `theory.tex` -- statement of results; all table cells `---`.
- `theory_working_notes.tex` -- derivations, assumptions, open questions (gap
  bounds and limit, amplitudes, ladder, table entries).
- `optimizations.md` -- family-specific tricks.
- `pattern_walk_tight.md` -- the step-by-step PATTERN walk for this family (tight).
- `working_notes.md` -- the long append-only record (tables, audit status).
- `auditor_suggestions.md` -- correctness findings (F-hc-N).
- `reference/table_entry_draft.json` -- this family's `summary_table` entry
  (`R_FAMILY`, `GAP_NATIVE`, `UNSURE`, `DATA`), mirrored in
  `summary_table/generate_table.py`.
