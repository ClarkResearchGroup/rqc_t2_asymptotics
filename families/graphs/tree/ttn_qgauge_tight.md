# Native Q-gauge TTN solver: validated to n=31, blocked at n=63

Code `ttn_qsolve.py` (subclass of `SymTTN`; the psi-gauge path is unchanged). Test: `tests/test_tree_ttn_dmrg.py::test_qgauge_solver_matches_psi_readout` (n=7, 15). Data: `results/ttn_qgauge/summary.json`.

**What made n=31 work.** (1) *Balanced gauge* x(S) = q^-|S| Q(S). In this gauge the edge kernel is invariant under complementing every site, so x(V∖S) = x(S): an exact duality Q(V∖S) = q^(n−2|S|) Q(S). The eigenvalue condition number |r||l|/|l·r| drops from 1e2–3e5 (raw Q gauge, n=15–31) to 1.2–5 (q=3,4) and 28 (q=2, n=31). (2) The complement ("U") bases are forced to contain the exact all-out and all-in states, so the absorbing-state projection is exact. (3) Every local problem returns the Ritz pair nearest the known mu_n, using thick-restarted Krylov–Schur. (4) The root-swap S/A pair is degenerate to <1e-12 at n=31. Local problems split it into halves localised on one side, which made the old solver drift to 0.61. Every Ritz vector near the target is now kept for basis selection. (5) Bases are selected from both right and left eigenvectors. This brings E1 to 1e-13 at chi ≥ 24.

**Validation** (chi=24 at n=7,15; chi=32 at n=31, with the change from chi=24 in brackets). All values are TTN results compared with exact (ED or Route B) values. θ is Monte Carlo (s.e. ±0.001 at n≤15, ±0.0014 at n=31). The seed-1 θ at n=15 is +1.6σ (q=2) and +3σ (q=4) high; seeds 2–4 give 0.4714–0.4726 and 0.5965–0.5973, against exact values 0.4731 and 0.597.

| q | n | E1 − ref | Q(root∉S) | m_n | p_n | θ | ln A1(root) | exact |
|---|---|---|---|---|---|---|---|---|
| 2 | 7 / 15 | 2e-15 / 6e-12 | .16558 / .042047 | 8.6227e-2 / 2.6393e-3 | .07560 / .01366 | .5386 / .4747 | 0.8693 / 2.7390 | 0.869 / 2.736 |
| 3 | 7 / 15 | 3e-14 / 4e-14 | .071564 / .0095342 | 1.9684e-2 / 2.0597e-4 | .03277 / .00350 | .6233 / .4978 | 1.5519 / 3.8311 | 1.552 / 3.830 |
| 4 | 7 / 15 | 1e-15 / 7e-15 | .038224 / .0036507 | 6.9118e-3 / 4.5787e-5 | .01772 / .00149 | .7722 / .5996 | 2.1610 / 4.5604 | 2.161 / 4.555 |
| 2 | 31 | 7e-13 | 7.8032e-3 (5e-7) | 4.1043e-5 (8e-9) | 1.7941e-3 | .4063 | 5.0401 (2e-4) | 5.0444; Q 7.8033e-3, m 4.1045e-5, θ .4080 |
| 3 | 31 | 2e-13 | 1.1419e-3 (7e-7) | 2.4068e-6 (3.5e-9) | 3.8024e-4 | .4063 | 5.9547 (7e-4) | — (psi readout 5.953) |
| 4 | 31 | 8e-14 | 3.3530e-4 (5e-7) | 3.5875e-7 (1.1e-9) | 1.3203e-4 | .4584 | 6.7533 (1.5e-3) | — (psi readout 6.750) |

At n=7 and 15, Q(root∉S), Q(leaf∉S), p_n and m_n match the exact psi-gauge readout to 1e-4. At n=31, q=2 matches Route B to 1e-4. For q=3 and 4 the chi 24→32 spread is 0.6% / 0.15% for Q(root∉S) and 0.15% / 0.3% for m_n. **Leaf (S sector, n=31, TTN chi-stable):** Q(leaf∉S) = .12083, .09618, .08598, and ln A1(leaf) = 7.780, 10.388, 12.300 for q=2, 3, 4. The q=3 leaf is still an S+A pair (pair value 10.589). The A-sector vector is signed, so positivity does not help there.

**n=63 fails, for a reason no gauge fixes.** E1 converges to 1e-12 for every q, but the readouts are wrong: Q(root∉S) comes out negative or 1e3× too large, and m_n is 1e-11 to 1e-17 against roughly 3e-9 extrapolated. Nothing tried fixed it: chi 16–32, Krylov tolerance 1e-13, forced sum functionals, tilted basis rows, raw or hole gauge (there E1 wanders by 1e-2 and κ reaches 1e7). Diagnosis at n=31, q=4 (chi=32): the Qb L2 weight sits at |S| = 15–16, i.e. half-filled "domain-wall" sets. Q's L1 mass sits at |S| = 28–30, where the Qb L2 weight is only 1e-12 to 1e-13.

| \|S\| | 13 | 15 | 17 | 24 | 28 | 30 |
|---|---|---|---|---|---|---|
| Qb L2 share | 4e-4 | 0.48 | 0.018 | 2e-9 | 4e-12 | 4e-13 |
| Q (L1) share | 7e-7 | 2.5e-4 | 7.9e-4 | 8e-3 | 0.11 | 0.71 |

The readouts are ratios between these two regions: the normalisation and Q(root∉S) live in the near-full bulk, while m_n and p_n live in the domain-wall sets. That ratio is about q^-n, so at n=63 it falls below double precision in any single product gauge. The raw gauge resolves the bulk but has κ ≥ 1e7 and does not converge. **Not obtained: n=63 and n=127 ln A1, so s(q) is not decided by this route.** Possible ways forward: a TTN with sectors by the size of S in each subtree, each sector carrying its own scale; or a Petrov–Galerkin scheme with separate left and right TTNs.

**Gauge ladder (`ladder.py`, `stitch`, `ladder_readout`).** Gauges x_α = q^(−α|S|)Q are solved one at a time, each warm-started from its neighbour. For each, the |S|-histogram h(k) and its root-out part g(k) are read off exactly by carrying k through the contraction. Neighbouring histograms are stitched with one fitted log offset per gauge, trusting k only where that gauge's own weighted mass is within 10^-3.5 of its peak. g(k) is taken as the same-gauge ratio g/h. m_n and p_n come from α=1 rescaled by the stitched total; θ is sampled and evaluated in the smallest α.

At n=31 (α=1, .75, .5; chi=24) the ladder reproduces the single-gauge chi=32 values to ≤0.1% for q=3,4: ln A1(root) = 5.955 and 6.754. For q=2 it gives ln A1 = 5.044 (exact 5.0444) but m_n is 0.5% low; there the α=0.5 overlap residual is 0.05 and κ = 61. Values are TTN chi-stable.

At n=63 the ladder fails, for two reasons. First, the gauges needed for the bulk are ill-conditioned (κ below, at chi=16). Second, even the two converged q=4 gauges (α=.75 and .5) disagree by 4–8% in h(k) for k=42–50, inside both trust windows.

| κ (E1 error if unconverged) | α=1 | .75 | .5 | .25 | 0 |
|---|---|---|---|---|---|
| n=31 q=2/3/4 | 28 / 4.8 / 2.5 | 34 / 6.3 / 3.3 | 61 / 15 / 8.6 | 412 / 157 / 106 | – / – / 3e5 |
| n=63 q=2 | 975 | 1e3 (9e-4) | – | – | – |
| n=63 q=3 | 26 | 43 (2e-8) | 6e3 (7e-4) | – | – |
| n=63 q=4 | 6.5 | 11 | 58 | 715 (3e-4) | – |

**Charge-resolved TTN (not built).**
- *Representation:* every basis state carries c = |S ∩ subtree|, and each sector has its own log scale. Isometries are then block-sparse: c(β) = s + c(a) + c(b). The root carries the full histogram over K.
- *Gauge:* a K-dependent gauge f(K) ∝ h(K)^(-1/2) would flatten the dynamic range at the root, but its edge terms f(K±1)/f(K) depend on the global K. Environments therefore have to be stored resolved by the complement's charge, which costs a factor of up to n+1 in memory.
- *Local problem:* two-site vectors have no charge constraint, so the update must become single-site, on block-sparse tensors.
- *Bond dimension:* with d = 4–8 states per sector (the n=31 single-gauge chi of 24–32 suggests this), the top bond is 32·d ≈ 128–256 at n=63 and 64·d ≈ 256–512 at n=127.
- *Cost:* about 1e8–1e10 flops per matvec at n=63 after the factor n. A sweep would take several 600 s runs at n=63, and n=127 is about 20× more.
- *Code:* a block tensor class; charge-resolved blocks, spine environments and isometry selection; a single-site solver on graded vectors with adaptive f(K); and readouts (the histogram comes for free). Roughly 1.5–2k lines.

Word count: 928 incl. title and paths (tables excluded); the ladder section added ~400.
