# Holographic tree: exact small-p series of the gap

Every internal vertex, including the centre, has degree 3; h layers, n = 3·2^h − 2. μ_holo = lim_n (n−1)(1−λ1), p = q/(q²+1). Code: `holo_series.py` (series), `holo_ed.py` (exact diagonalisation), `holo_compare.py` (tables → `results/holo/coeffs.json`, `compare.txt`).

**Result [EXACT in Q(√3), through p^18; saturated in h].** Odd orders vanish.

| k | c_k (gap = leaf mode) | float | bulk c_k (rational) |
|---|---|---|---|
| 2 | −3 − √3 | −4.732 | −4 |
| 4 | 33/4 + (59/12)√3 | 16.77 | 6 |
| 6 | −889/12 − (6017/144)√3 | −146.5 | −110/3 |
| 8 | 26267/36 + (730409/1728)√3 | 1461.8 | 7691/36 |
| 10 | −7451405/864 − (206296249/41472)√3 | −1.724e4 | −139019/90 |
| 12–18 | in coeffs.json | 2.121e5, −2.764e6, 3.714e7, −5.119e8 | 11517.3, −9.14e4, 7.46e5, −6.26e6 |

Bulk is known through p^22.

**What sets the gap: the leaves, not the bulk.**
- **Bulk.** A single wall in the infinite 3-regular tree cannot reach any other single wall, because both sides of every edge are infinite. So plain nondegenerate perturbation theory applies: 1 − 4p² + 6p⁴ − ….
- **Leaves.** A leaf-edge wall is not 1 − 2p². It mixes at order p² with the wall on the edge above it, via {top} → {two leaf edges} → {one leaf edge}. On (top edge, symmetric leaf pair) the order-p² matrix is [[−4, −√2], [−√2, −2]], with eigenvalues −3 ∓ √3. The lower one, −4.73, is below the bulk value −4.
- **How it is computed.** The ground state is the Perron vector, so it is Aut-invariant. The finite tree then reduces to an h×h Bloch problem with one single-wall orbit per layer. Its lowest eigenvalue is the bottom of the band of n/4 cherry modes. The series expands around the simple lowest eigenvalue of H[2].
- **Numbers.** The leaves stay lowest at all tested q. Bulk vs the n = 22 gap: 0.427 vs 0.405 at q = 2, 0.670 vs 0.650 at q = 3.

**Finite n.** The first order where c_k(h) differs from the h → ∞ value is k = 4, 10, 14, 18 for h = 2…5, with Δc = −1.6, −7e−4, −7e−7, −2.5e−10. h = 6 and 7 agree through p^18. So μ_n converges very fast, with no visible 1/n terms. Exact diagonalisation at n = 10 and 22 (q = 8…64) matches the finite-h series to within truncation error or machine precision (≤1.5e−13). Truncating deep-layer Bloch columns in order changes nothing: there are no recursion violations, and varying the cut gives the same results.

**Versus binary.**
- **Larger gap.** μ_holo > μ_binary: q = 3, 0.6495 vs 0.552; q = 8, 0.9317 vs 0.850; q = 2, about 0.40 vs 0.338.
- **Same as the binary leaf mode.** The two trees look the same near the leaves, so μ_holo equals the binary tree's leaf-mode energy (`leafmode.md`: 0.7728 and 0.6498 at q = 4 and 3; the series gives 0.77289 and 0.6495).
- **Not simpler.** The coefficients involve √3 and alternate in sign, with ratio about −14 in s = p², so the radius is p ≈ 0.27. Padé is stable to 1e−4 at q = 3 but scatters between 0.34 and 0.39 at q = 2. Structure checks were skipped: nothing looked suspiciously simple.

Word count: 367 words (prose; table, numbers and symbols excluded)
