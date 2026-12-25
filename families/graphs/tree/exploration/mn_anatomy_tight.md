# m_n anatomy: which configurations dominate (q=2, tree)

Script: `mn_anatomy.py`. m_n reproduced from Qhat's own decomposition matches
`mn_exact_tight.md`'s ground truth to rel. err ≤4e-5 at n=7,11,15; no sign
flip needed (m_n = q^n·E[q^{-2|S∪S'|}] = Σ Q(H)Q(H') q^{2|H∩H'|-n}, H=V\S).

**First pass: a mid-size saddle, not small S.** Qhat(|S|) itself is skewed
toward LARGE S (41% of mass at |S|=14 for n=15), but the m_n-weighted joint
(|S|,|S'|) peaks at |S|≈n/2 (n=7: 3,4, share 67%; n=15: 7,8, share 70%;
n=11 splits bimodally, tracking its unequal subtrees) — a genuine
large-deviation slice, not the QSD's typical regime nor a small-S tail.
Truncating the balance equation to |S|≤2,3,4 fails badly (shape err ~100%,
m_n off by 2–4 orders of magnitude, worsening with n). Orbit grouping by
depth+distance is exact to 1e-12, but Qhat({v})/Qhat({v,w}) is not
universal (2.22 vs 0.0012 for two edge types, n=7) — no match to a,b,λ1.

**Follow-up: yes, literally the two root subtrees.** Complement identity
Q(S)=q^{2|S|-n}Q(V\S) holds to 1e-9–1e-12. It gives an exact rewrite
m_n = E_{Q̂⊗Q̂}[q^{-2|S∩T|}] (rel. err 1e-16, no q^n prefactor), dominated by
k=|S∩T|=0,1 (63–68%/19–23%). With L,R the root's two subtrees: the top
pairs by contribution are exactly {L,L+root}×{R,R+root} and mirrors,
perturbed by dropping single leaves. These 8 exact pairs alone give
48% (n=7) / 54% (n=15) of m_n; the full "S⊆L+root, T⊆R+root or mirrored"
manifold gives 63%/69%. Qhat(S⊆L) = 0.0756, 0.01366, 0.001794
at n=7,15,31 (n=31 via the converged Stab(root)-lumped Lanczos eigenvector,
evaluated at the exact zeta-transform label, 53s). m_n≈c·Qhat(S⊆L)² has c
drifting 15.09→14.15→12.75 — not constant, but the most stable of 4
candidates tried, and its drift alone reproduces the previously-unexplained
super-exponential per-doubling growth of ln(1/m_n) (3.487,4.164): -2Δln
Qhat(S⊆L) gives 3.42, 4.06, matching to <2%. No clean ratio to m_{(n-1)/2}
or other half-tree quantities emerged (checked Qhat(S⊆L)/m_half and
/√m_half: neither is stable across n=7→15→31).

Word count: 295
