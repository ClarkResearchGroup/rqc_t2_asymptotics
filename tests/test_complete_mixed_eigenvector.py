"""
`graphs/complete`'s MIXED-sector dominant eigenspace (`PATTERN.md` 2.5b), tied
down where each claim can fail.

Five claims, each here because it has a specific way of being wrong that
nothing else in the repo would catch:

1. **Both members are class functions of the Hamming weight.**  The whole file
   works on an `n`-state weight chain; if the mixed cluster had any weight in a
   non-trivial `S_n`-isotypic, every number in it would be about the wrong
   operator and every internal check would still pass.  Gated on the DENSE
   `2^n` kernel -- the only object that can catch it.

2. **The form is pointwise right down to the extremal live shell**, `|a| = n-2`
   -- which is `PATTERN.md` 2.5b's done-when and the criterion an `L2` or
   bulk-only check cannot supply.

3. **The continuum tilt `1/(1-y)` is NOT good enough** -- a negative test.  It
   is the form anyone would write down from the drift ODE, it is right in the
   bulk, and it is wrong by a factor `m/(m-1)` at the boundary that does not
   shrink with `n`.  The available error is to keep the continuum tilt because
   the bulk agrees.

4. **The degeneracy is an identity, not a coincidence of one `q`.**  The trap
   shell's escape rate is `theta_1/n` exactly at `q = 2,3,4,5`.  If this were
   approximate the cluster would not be a cluster.

5. **Nothing may be read off the individual eigenvectors** -- a negative test
   with teeth.  A `1e-13` perturbation moves each mode's mass at the trap by
   `O(1)` while the projector's diagonal there does not move.  The available
   error is exactly the one `PATTERN.md` 0.3 warns about: quoting a per-mode
   number from a degenerate space.

`CONVENTIONS.md` section 6: tier 1 (exact oracle at small `n`) and tier 3
(negative tests).  `n <= 8` for the dense gate, `n <= 128` on the `O(n)` chain;
the file runs in about a second.
"""

import numpy as np
import scipy.linalg as sla
import pytest

from families.graphs.complete import mixed_eigenvector as MX
from families.graphs.complete import phase0 as P0
from families.graphs.complete import spectral as SP


# ------------------------------------------------------------------ (1)
@pytest.mark.parametrize('n,q', [(6, 2), (6, 3), (8, 2)])
def test_cluster_is_in_the_trivial_isotypic(n, q):
    """The top pair of the DENSE `2^n` mixed kernel, restricted to the
    non-absorbing class, is carried by the `n`-state weight chain -- and is
    simple, so the whole cluster is a pair of class functions of `|a|`."""
    Kd = P0.production_kernel(n, q, 'mixed')
    w = np.array([bin(a).count('1') for a in range(1 << n)])
    keep = w < n
    ev = np.sort(sla.eigvals(Kd[np.ix_(keep, keep)]).real)[::-1]
    W = MX.chain_matrix(n, q)[0]
    evw = np.sort(sla.eigh(SP.symmetrised(W), eigvals_only=True))[::-1]
    assert abs(ev[1] - evw[1]) < 1e-9 and abs(ev[2] - evw[2]) < 1e-9
    # simple, so there is no room for a non-trivial isotypic in the cluster
    assert ev[2] - ev[3] > 1e-3

    # and the bulk member, read as a function on the 2^n labels, is a genuine
    # eigenvector there.  This is the step a lumped route cannot self-check.
    lam, phi, lp = MX.dirichlet_bulk(n, q)
    v = phi*np.exp(-0.5*lp)
    u = np.zeros(1 << n)
    live = w < n - 1
    u[live] = v[w[live]]
    r = Kd @ u - lam*u
    assert np.abs(r[live]).max()/np.abs(u[live]).max() < 1e-9


# ------------------------------------------------------------------ (2)
@pytest.mark.parametrize('q,ns', [(2, (32, 64, 128)), (3, (32, 64, 128)),
                                  (5, (32, 64))])
def test_form_is_pointwise_uniform_to_the_extremal_live_shell(q, ns):
    """`n x` relative deviation flat in `n`, INCLUDING at `|a| = n-2`.  A
    growing `n x` is 2.5b's 'condemns the profile'; a flat one passes.

    `q = 5` stops at `n = 64` because the RECURRENCE route's self-mismatch --
    not the form -- degrades with `q`: `1.4e-7` at `q=5, n=64`, `5.7e-6` at
    `n=128`, `3.6e-1` at `n=512`.  That is the route's wall and it is asserted
    below rather than absorbed."""
    prev = None
    for n in ns:
        lam, v, lp, mm = MX.exact_bulk(n, q)
        h = np.arange(n - 1).astype(float)
        far = np.abs(h/n - 1.0/(q*q)) >= 0.1
        with np.errstate(divide='ignore', invalid='ignore'):
            d = np.abs(v/MX.G_bulk(n, h, q) - 1.0)   # inf at the node; `far`
            d[~np.isfinite(d)] = 0.0                 # excludes it anyway
        assert mm < 1e-6, 'the recurrence route did not converge'
        nx = float(d[far].max()*n)
        assert nx < 8.0
        if prev is not None:
            assert nx < 1.35*prev, 'n x deviation is growing -- form condemned'
        prev = nx
        # the extremal live shell specifically, not just the max over the bulk
        assert d[-1] < 5.5/n


# ------------------------------------------------------------------ (3)
@pytest.mark.parametrize('q', [2, 3])
def test_continuum_tilt_is_refuted_at_the_boundary(q):
    """NEGATIVE.  Coarsening `n/(n-|a|-1)` to `1/(1-y)` is right in the bulk
    and wrong by `m/(m-1) -> 2` at the last live shell, flat in `n`."""
    errs = []
    for n in (32, 64, 128):
        lam, v, lp, mm = MX.exact_bulk(n, q)
        h = np.arange(n - 1).astype(float)
        # right in the bulk: at |a| = n/2 the two forms differ by O(1/n)
        mid = int(0.5*n)
        assert abs(MX.G_continuum(n, float(mid), q)
                   / MX.G_bulk(n, float(mid), q) - 1.0) < 4.0/n
        errs.append(float(abs(v[-1]/MX.G_continuum(n, h[-1], q) - 1.0)))
    assert min(errs) > 0.5, 'the ablation is not being exercised'
    assert errs[-1] > errs[0], 'the ablation error must NOT shrink with n'
    assert errs[-1] < 1.0                      # it converges up to m/(m-1) = 2


# ------------------------------------------------------------------ (4)
@pytest.mark.parametrize('q', [2, 3, 4, 5])
def test_trap_escape_rate_is_theta_1_exactly(q):
    """The identity that makes the cluster: `n dn[n-1] = 2 w0 = theta_1`."""
    w0, w1 = MX.mixed_weights(q)
    assert abs(2.0*w0 - MX.theta_1(q)) < 1e-15
    for n in (16, 64, 256):
        h, up, dn, lp = MX.rates(n, q)
        assert abs(n*dn[-1]/MX.theta_1(q) - 1.0) < 1e-14
        assert up[-1] == 0.0, 'the all-ones label must be unreachable'


# ------------------------------------------------------------------ (4b)
@pytest.mark.parametrize('q', [2, 3, 4, 5])
def test_kappa_q_is_the_trap_leak_out_of_the_cluster(q):
    """`n(1 - ||P e||^2) -> kappa_q = 2/(q^2-1)`, which is the constant
    `relative_strong.stage_amplitude` compares its measurement against.  Two
    files, one number: if either moves, this fails."""
    r = []
    for n in (64, 128):
        lam1, lam2, P, e = MX.cluster_projector(n, q)
        t = P @ e
        r.append(float(n*(1.0 - t @ t)/MX.kappa(q)))
    assert 1.0 < r[0] and r[1] < r[0]          # approached from above
    assert abs(r[1] - 1.0) < 0.10
    assert abs(MX.kappa(q) - 2.0/(q*q - 1.0)) < 1e-15


# ------------------------------------------------------------------ (5)
def test_per_mode_numbers_are_basis_dependent_but_the_projector_is_not():
    """NEGATIVE, with teeth.  Perturb the symmetrised chain by `1e-13` and
    re-solve: each mode's `L2(pi)` mass at the trap shell moves by `O(1)`,
    while the projector's diagonal there does not move at all.  Anything quoted
    per mode out of this cluster is a property of the solver's arbitrary
    choice (`PATTERN.md` 0.3)."""
    # n = 64 (q = 2), where the pair's splitting is at the float64 floor
    # (3e-16) and a 1e-13 perturbation rotates the plane freely.  At n = 24 the
    # splitting is 5.4e-6 and the SAME test passes trivially -- the masses move
    # by 1.4e-8 -- which is the point: the hazard is a property of (n, q), not
    # of the cluster in the abstract.
    n, q = 64, 2
    W = MX.chain_matrix(n, q)[0]
    S = SP.symmetrised(W)
    rng = np.random.default_rng(20260901)
    E = rng.standard_normal((n, n))
    E = 1e-13*(E + E.T)/2.0

    def solve(M):
        val, vec = sla.eigh(M)
        o = np.argsort(val)[::-1]
        U = vec[:, o[1:3]]
        return (float(U[-1, 0]**2), float(U[-1, 1]**2),
                float((U @ U.T)[-1, -1]))

    a0, b0, p0 = solve(S)
    a1, b1, p1 = solve(S + E)
    assert abs(p1 - p0) < 1e-10, 'the projector diagonal must be stable'
    assert max(abs(a1 - a0), abs(b1 - b0)) > 1e-3, \
        ('the per-mode masses did not move -- this test is only meaningful '
         'where the pair is close enough for the basis to be arbitrary')


# ------------------------------------------------------------------ (6)
# `additive_strong`'s slope `b(n)`, derived.  Four claims, each with its own
# way of being wrong.  `b` is tagged `[D]` (derived), not `[F]` (fitted).
@pytest.mark.parametrize('q,ns', [(2, (32, 44, 48)), (3, (24, 32)),
                                  (4, (20, 24)), (5, (16, 20))])
def test_tunnelling_splitting_matches_eigh_where_eigh_can_see_it(q, ns):
    """The splitting `lambda_1 - lambda_2 = 2 sqrt(pi(shell)) dn[n-1]
    u_bulk(n-2)` against the direct eigensolve.

    This is the half of `b`'s derivation that does NOT pass through the `l1`
    readout, so it can fail on its own -- and it is checkable only on the short
    list of `n` where the splitting is still above the float64 floor, which is
    why the `ns` differ per `q` (`stage_basis_wall`)."""
    for n in ns:
        lam1, lam2, P, e = MX.cluster_projector(n, q)
        meas = (lam1 - lam2)/(2.0*lam1)
        assert meas > 1e-13, \
            f'n={n} q={q} is past the splitting floor; this test is vacuous'
        pred = MX.splitting_tunnelling(n, q, closed=False)/(2.0*lam1)
        assert abs(pred/meas - 1.0) < 0.07, \
            (f'n={n} q={q}: two-level tunnelling gives {pred:.4e} against a '
             f'measured {meas:.4e}')


@pytest.mark.parametrize('q', [2, 3, 4, 5])
def test_b_is_derived_not_fitted(q):
    """`b = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1` against the slope
    fitted off the exact depth curve, at `n = 96` and `n = 192`.

    The available error this catches is dropping the `E_pi u^2 = 1`
    normalisation of `u_bulk`: `b` is QUADRATIC in it (the boundary value and
    the `l1` integral each carry one power), and the closed form's own norm is
    `1 + O(1/n)`, so the mistake is a few percent and looks like a fit
    residual.

    Asserted scale-free, as `n |ratio - 1|`: the claim is that the miss is
    `O(1/n)`, and a fixed tolerance would either pass a growing error at large
    `n` or fail a shrinking one at small `n`."""
    from families.graphs.complete import additive as AD
    for n in (96, 192):
        fit = AD.mixed_slope(n, q)[0]
        for closed in (True, False):
            r = MX.b_tunnelling(n, q, closed=closed)/fit
            assert n*abs(r - 1.0) < 1.5, \
                (f'q={q} n={n} closed={closed}: n(ratio-1) = '
                 f'{n*(r - 1.0):.3f}, and the claim is that it is O(1)')


def test_c_2_is_not_sqrt_pi_over_2():
    """NEGATIVE.  `c_2 = 1.24378` and `sqrt(pi/2) = 1.25331` differ by `0.8%`,
    which is inside the residual of a `sqrt(n)(c + d/n)` fit on `n <= 64` --
    so the discrimination has to be a flatness test on the subleading term and
    not a comparison of decimals.

    With the derived `c_2`, `n(1 - b/(c sqrt n))` sits still; with `sqrt(pi/2)`
    it drifts monotonically upward over the same `n`.  If someone reinstates
    `sqrt(pi/2)` this fails."""
    from families.graphs.complete import additive as AD
    ns = (64, 128, 256)
    b = [AD.mixed_slope(n, 2)[0] for n in ns]
    good = [n*(1 - x/(MX.c_additive(2)*np.sqrt(n))) for n, x in zip(ns, b)]
    bad = [n*(1 - x/(np.sqrt(np.pi/2)*np.sqrt(n))) for n, x in zip(ns, b)]
    assert max(good) - min(good) < 0.1, f'the derived c_2 should be flat: {good}'
    assert bad[-1] - bad[0] > 1.0, f'sqrt(pi/2) should drift: {bad}'


def test_b_survives_a_perturbation_that_destroys_the_splitting():
    """`b` is a product of a `Theta(q^-n)` splitting and a `Theta(q^n)`
    amplitude, so the obvious objection is that it is rounding noise at
    `n = 64`.  It is not: a `1e-13` relative kernel perturbation leaves `b`
    alone to `1e-9` while `eigh`'s splitting on the same matrix is free noise.

    The available error is the opposite one -- reading `eigh`'s splitting at
    these sizes as a splitting."""
    from families.graphs.complete import additive as AD
    rec = AD.stage_mixed_conditioning(cases=((64, 2),), eps=(1e-13,),
                                      verbose=False)[0]
    p = rec['perturbations'][0]
    assert p['b_max_rel_move'] < 1e-9
    assert max(p['eigh_splittings']) > 1e-10, \
        ('the perturbation did not scramble the splitting, so this test is '
         'not testing what it says')
