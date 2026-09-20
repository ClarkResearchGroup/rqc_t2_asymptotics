# m_n / A1(leaf): arity and local-dimension sweeps (code: `mn_arity.py`)

Extends the 3-point binary q=2 sequence (`mn_exact_tight.md`) along two axes:
branching arity d (q=2) and local dimension q (d=2). Two bugs found: (1)
`shape_lumped.py`'s shape combinatorics are hard-wired to <=2 children (a
d=3 build silently reproduced the binary shape count) -- fixed by rewriting
the multiset recursion, reusing the rest of Route B unmodified; (2)
`mn_exact.py`'s `phi0 = 1/(2^n+1)` is a q=2 coincidence, not general -- the
correct form (checked against the independent QSD-flux definition) is
`phi0 = 1/(q^n+1)`.

**Arity (q=2), validated exactly against brute force at every point shown:**

| d | h | n | ln(1/m_n) | ln A1(leaf) |
|---|---|---|---|---|
| 3 | 1,2 | 4, 13 | 1.457, 6.474 | 0.959, 4.738 |
| 4 | 1,2 | 5, 21 | 2.095, 12.194 | 1.412, 9.622 |

Single increments only (5.02 for d=3, 10.10 for d=4, both >> ln(d)): ternary
h=3 (n=40, leaf dim 236M) exceeded budget; root alone (27.6M states, Lanczos
m=70) didn't converge (Qhat_root=75, impossible). Path (d=1, to n=18) is
dropped: QSD/f1 cross-check disagreed 15-97%, since a 1/n^2 spectral gap
breaks the method's single-slow-mode assumption.

**q sweep (d=2), n=7,15 exact at every q; n=31 via Lanczos:**

| q | ln(1/m_n): n=7,15,31 | ln A1(leaf): n=7,15,31 |
|---|---|---|
| 2 | 2.451, 5.937, 10.101 | 1.735, 4.423, 7.785 |
| 3 | 3.928, 8.488, ~12.6 | 3.110, 6.793, 10.589 |
| 4 | 4.975, 9.992 | 4.272, 8.381 |
| 8 | 7.378 | 6.743 |

q=8 n=15 was killed at the 600s cap (dense `eigsh`, no partial result). q=3
n=31 root/leaf disagree on N by 29% (m_n 2.4e-6 vs 4.8e-6; each converged
alone to 1e-11..1e-16), vs q=2's 1e-4 there -- undiagnosed, second increment
inconclusive.

**Finding.** The n=7->15 increment, exact at every q, grows monotonically
with q: 3.486, 4.560, 5.017 for ln(1/m_n); 2.688, 3.683, 4.108 for
ln A1(leaf). The growing-increment effect flagged for binary q=2 is not a
q=2 artifact -- it strengthens with local dimension. Whether it keeps
growing past the second step stays open (q=2: yes; q=3: ambiguous).

Word count: 345 (over the 300 target; both tables carry most of it and were
kept intact rather than cut for the count)
