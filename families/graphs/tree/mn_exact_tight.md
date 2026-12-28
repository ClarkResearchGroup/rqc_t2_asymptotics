# m_n, theta, Q-hat, A1 on the tree (q=2)

Q is the quasi-stationary distribution of the dual chain on site subsets S (`dual_qsd.py`); Q̂(v) = Q(v∉S); m_n, theta and A1 are defined in `ttn_dmrg_tight.md`. N = sqrt(E_pi f²) is the norm of the unnormalised slow mode f(b) = Q(S ⊆ I(b)) − phi0, with I(b) the identity sites of label b.

Route A: full enumeration (`dual_qsd`, `qsd_markov`), exact. Route B: Stab(v)-lumped two-pass Lanczos (`mn_exact.py --stage lanczos`); agrees with A to 1e-10 at n=7,11,15, at every vertex depth. "Leaf" = first max-depth vertex (3, 7, 7, 15, 15, 15).

| n | m_n | theta | Q̂(root) | Q̂(leaf) | A1(root) | A1(leaf) | ln A1(leaf) | status |
|---|---|---|---|---|---|---|---|---|
| 7 | 8.6227e-2 | 0.5386 | 0.16558 | 0.38285 | 2.3852 | 5.6687 | 1.7350 | exact, A |
| 11 | 1.0944e-2 | 0.5283 | 0.13139 | 0.13109 | 13.871 | 13.839 | 2.6275 | exact, A |
| 15 | 2.6393e-3 | 0.4731 | 0.042047 | 0.22710 | 15.418 | 83.325 | 4.4227 | exact, A |
| 23 | 3.5094e-5 | 0.5288 | 0.040015 | 0.0067554 | 1214.1 | 204.97 | 5.3228 | B, residual 1e-15, root/leaf N agree 3e-9 |
| 24 | 1.6264e-5 | 0.5919 | 0.021485 | 0.0062465 | 1575.3 | 458.00 | 6.1269 | B, residual 4e-14, N agree 4e-7 |
| 31 | 4.1045e-5 | 0.4080 | 0.0078033 | 0.12084 | 155.14 | 2403.0 | 7.7845 | root: B, residual 1e-15. Leaf columns approximate: residual 5e-8, N agree 1e-4 |

Incomplete trees (n=11, 23, 24) are lopsided: holes concentrate on shallow-side leaves, not the deepest leaf. n=23: Q̂(v=11)=0.438, A1=13285; n=24: Q̂(v=12)=0.277, A1=20317. Hence m_n is not monotone in n (n=24 below n=31); only complete trees n=7,15,31 form a scaling sequence.

Scaling of ln(1/m_n) = 2.4508, 5.9373, 10.1009 (complete trees). Per-doubling increments 3.487, 4.164; slopes 0.436, 0.260 per site; 4.57, 5.74 per ln n. Linear in none of h, ln n, n. The increment grows by 0.677 (ln 2 = 0.693), suggesting a term quadratic in h; three points cannot test it.

Per-doubling increments of ln Q̂(leaf): −0.522, −0.631. Of ln A1(leaf): 2.688, 3.361.

None equals ln 2 = 0.693, ln 4 = 1.386, mu v* = 2.187, or mu v* ln 2 = 1.516; numerical error (≤1e-4) is far below every mismatch. Closest: |Δ ln Q̂(leaf)| may be approaching ln 2 from below.
