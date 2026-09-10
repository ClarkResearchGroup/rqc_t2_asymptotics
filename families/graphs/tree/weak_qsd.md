# f_1^same as a QSD moment

Script: `weak_qsd.py`, reusing `dual_qsd.py`, `weight_profile.py`
(`transform_site_local`, `exact_same`), `fewwall.py` verbatim.

## Formula

`prop:sectorsim`'s `m(q)=[[1,-1],[q+1,q-1]]` maps `f_mixed = M_n f_same`,
`M_n=m^{⊗n}` (weight_profile.py Part 2). Inverting site-locally with
`minv=m(q)^{-1}`: the "identity-forced" column is q-independent per row
(`minv[a,1]=1/(2q)`, both rows), and the free-bit row sum is
`minv[a,0]+minv[a,1]=(1/2)(-1)^a`. Writing `f_mixed(b) = sum_S Q(S)x_S(b) -
phi_0` (dual_qsd.md) and contracting every site of `b` with `minv`, with
`H=V\S` (`Q^(H):=Q(S)`, fewwall's convention) and `A={v: a_v=1}`:

```
f_1^same(a) = (1/N) [ sum_H Q^(H) (1/2)^|H| (1/(2q))^(n-|H|) (-1)^|H∩A|
                       - phi_0 (1/2)^n (-1)^|A| - C ]
```

`C=(1-phi_0)(1/(2q))^n` is a **correction not in the task's sketch**: the
naive formula gives `f_mixed(all-ones)=1-phi_0`, but the true eigenvector is
0 there (the excluded absorbing identity-Pauli point, a different
eigenvector). `M_n^{-1}` mixes every coordinate into every output one, and
since the leaking column is constant this leak is the *same additive `C`*
everywhere (found via a roundtrip check: closed form vs. direct transform
of the true eigenvector was off by 16% until `C` was subtracted, 1e-13
after).

`N=sqrt(E_pi_same[bracket(a)^2])` is itself a **QSD pairwise moment**:
`pi_same`'s even-parity block is an iid product (`p=(q+1)/2`, `r=(q-1)/2`
per site; `p+r=q`, `p-r=1`), so `E_pi_same,0[(-1)^|D∩A|]=(q^(n-d)+q^d)/
(q^n+1)`, `d=|D|` — giving `N^2` as a double sum over QSD-state pairs,
`popcount(H xor H')` in place of `compute_m_n`'s `popcount(H cap H')`, same
chunked histogram trick, cost `O(m^2)`.

## Exact check (n=7,11,15, q=2)

| n | f_1(0) formula | f_1(0) truth | E\|f_1\| formula | E\|f_1\| truth |
|---|---|---|---|---|
| 7  | 1.18235 | 1.18235 | 0.88776 | 0.88776 |
| 11 | 1.55318 | 1.55318 | 0.87945 | 0.87945 |
| 15 | 1.85773 | 1.85773 | 0.88364 | 0.88364 |

Agreement to 1e-13–1e-15 relative, both the closed-form pairwise-moment
route and a direct tensor-transform-of-the-eigenvector route.

## Dominant hole sets, n=15

By wall count: walls=1 alone carries **65%** of `B0`; walls≤4 covers nearly
all of it (+30%, +10%, +2%). By `|H|`: spread, peaked near `|H|=7,8`
(~n/2), not at the extremes — `Q(S)` favors extreme `|S|`, but the
bracket's `(1/(2q))^|S|` weight pulls the dominant term back to the middle.
So it's **wall count**, not `|H|` size, that concentrates sharply — what
the ≤k-wall truncation is built to exploit.

## Truncated-QSD grid (q=2, fewwall.py's ≤k-wall chain)

| n | k=3 | k=4 | exact |
|---|---|---|---|
| 7  | 1.179 | 1.182 | 1.182 |
| 15 | 1.694 | 1.832 | 1.858 |
| 23 | 1.596 | 1.723 | — |
| 31 | 1.335 | 1.419 | — |
| 63 | N² skipped (79546² pairs, same wall fewwall2.py hit for m_n) | not attempted (eigvec step >40min, per fewwall2.py) | — |

**The truncation does not extrapolate.** k=4 tracks the exact value at
n=7,15 (0.1%, 1.4% low) but *turns over* at larger n (1.83→1.72→1.42 for
n=15→23→31): ≤4-wall support captures a shrinking QSD fraction as n grows,
so this mis-estimates growth rather than approximating it. n=63 is
unreached even at k=3. `results/weight_profile/part3.json`'s lumped route
is unusable for comparison — the stored file is 100% stale errors
(`lumped_f1() missing argument 'q'`), a `weight_profile.py` bug not fixed
here (out of scope).

## What sets the growth (n=7,11,15 exact only — the reliable range)

Two-point log-slopes of f_1(0) vs n: 0.61 (7→11), 0.58 (11→15) — between
`sqrt(n)` (0.5) and linear (1), consistent with `sqrt(n·polylog n)`
(matching the project's independent `T~n log n`, "log in the slow-mode
amplitude" finding). Given walls=1 dominance, and the mixed-sector finding
that walls=1 mass is carried by deep-leaf subtree/complement splits, growth
is plausibly driven by the *count* of near-optimal single-wall splits
(order the leaf count, ~n/2) together with how the per-depth
subtree/complement QSD ratio shifts weight toward deeper roots as n grows —
not confirmed past n=15, since the truncated route breaks down first.
