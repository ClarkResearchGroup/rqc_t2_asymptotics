"""The block route (`families/perfect_matching/block_chain.py`).

Pins the two structural facts it rests on, both readouts, the theorem the
`h`-certificate uses, and the two gates that were seen to fail during
development -- an unreorthogonalised Hahn basis, and a coverage check that
passed on `h = 1` alone.
"""
import numpy as np
import pytest

from families.perfect_matching import block_chain as BC
from families.perfect_matching import stab_chain as SC


@pytest.mark.parametrize('n,q', [(8, 2), (8, 3), (10, 2), (12, 2)])
def test_rho_matches_an_independent_closed_form(n, q):
    """(B1) by two derivations: vertex conditioning vs edge enumeration."""
    assert BC.gate_rho(n, q) < 1e-14


@pytest.mark.parametrize('n,q', [(8, 2), (8, 3), (10, 2), (12, 2), (12, 3)])
def test_layer_matches_stab_chain_at_every_h(n, q):
    """The rho-built layer against the census recursion it replaces."""
    assert BC.gate_layer(n, q) < 1e-12


@pytest.mark.parametrize('n,q', [(10, 2), (12, 2), (12, 3)])
def test_blocks_are_h_independent_and_the_layer_is_psd(n, q):
    """(B2): blocks taken at h = n/2 rebuild EVERY other h's chain and its
    spectrum.  If they depended on h the reconstruction would not close."""
    rec, eig, mineig = BC.gate_blocks(n, q)
    assert rec < 1e-12 and eig < 1e-12
    assert mineig > -1e-12          # prop:haarlayerpsd, measured


@pytest.mark.parametrize('n,q', [(10, 2), (12, 2), (12, 3)])
def test_both_readouts_match_stab_chain(n, q):
    """In the units the repo's own dense gate uses: absolute on the
    probability K^T(b,b), absolute on the TVD."""
    ed, et = BC.gate_readouts(n, q)
    assert ed < 1e3*np.finfo(float).eps
    assert et < 1e3*float(2**n)*np.finfo(float).eps


@pytest.mark.parametrize('n,q', [(10, 2), (12, 2)])
def test_the_chi_squared_certificate_is_not_violated(n, q):
    """TVD(h,T) <= (1/2) sqrt(d(h,2T)) at EVERY h and depth.

    A theorem (Cauchy-Schwarz + reversibility), tested because the
    implementation reads `d` at depth `2T` off a stride and an off-by-one there
    would silently loosen or -- worse -- tighten the exclusion.
    """
    W = BC.level_pair_kernel(n, BC.rho_levels(n, q))
    Kd = BC.blocks(n, q)
    D2, _g = BC.diagonal_all_h(n, q, Kd, 2*12)
    for h in range(1, n + 1):
        _d, tvd = SC.curves(n, h, q, 12, M=BC.layer_matrix(n, h, q, W))
        bound = 0.5*np.sqrt(10.0**D2[h, 1::2])
        assert np.all(tvd <= bound*(1 + 1e-9)), f'certificate violated at h={h}'


def test_hahn_basis_is_reorthogonalised():
    """Stieltjes alone loses orthogonality with the degree; the repair is what
    keeps the completeness gate flat in n.  Measured without it: 2.5e-8 at
    n = 128, against 1.1e-15 with it."""
    for n in (32, 64):
        for k in (n//4, n//2, 3*n//4):
            Phi = BC.hahn(n, n//2, k)[2]
            m = Phi.shape[0]
            assert np.abs(Phi @ Phi.T - np.eye(m)).max() < 1e-14


def test_completeness_gate_is_the_quantity_the_readout_reads():
    """sum_m psi_m[b]^2 = 1 at the endpoint j = h."""
    for n in (12, 16):
        Kd = BC.blocks(n, 2)
        _D, gate = BC.diagonal_all_h(n, 2, Kd, 8)
        assert gate < 1e-12


def test_assemble_refuses_when_a_non_excluded_h_was_not_computed(tmp_path,
                                                                 monkeypatch):
    """The coverage half of the certificate.

    Checking only that the EXCLUDED h stay under the reported max passes on
    `h = 1` alone -- and the reported max is still right, because h = 1 is the
    argmax, which is what makes the hole invisible.  This is the check that
    fires instead.
    """
    import json
    out = tmp_path/'block_chain.json'
    monkeypatch.setattr(BC, 'OUT', out)
    BC.stage_blocks(12, q=2, smax=8)
    blob = json.loads(out.read_text())
    resid = eval(next(r for r in blob['blocks12']
                      if r['unit'].startswith('count of h needing'))['tolerance'])
    if not resid:
        pytest.skip('nothing survives the certificates at n=12, nothing to omit')
    with pytest.raises(AssertionError, match='missing for h'):
        BC.stage_assemble(12, q=2, smax=8)
