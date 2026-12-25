"""
Tier-3 (`CONVENTIONS.md` section 6): a withdrawn claim must not silently
reappear.

The failure this pins is measured, not hypothetical.  "Dropping the class
multiplicity always under-reports" was withdrawn in one notes file on
and was then found in thirteen further files -- in a theory
document, in two family modules' docstrings, and in a place where it was the
stated reason for making a gate optional -- one at a time, always by someone
tripping over it while doing something else.

READ `tests/withdrawn_registry.py` AND `notes/withdrawn_claims.md` BEFORE
TRUSTING A GREEN RUN.  This checks for NEW copies.  It cannot distinguish an
occurrence that asserts a withdrawn claim from one that records the withdrawal,
because they are the same bytes, and it must not be made strict enough to stop
people writing history.  The test name says which of the two it is.
"""

import pytest

import withdrawn_registry as W


REGISTRY = W.parse_registry()
ENFORCED = [c for c in REGISTRY.values() if c['status'] == 'enforced']


def test_the_registry_is_well_formed_and_not_empty():
    """ THE ANTI-VACUOUS GATE.  Every check below is driven by the registry, so
    an empty or unparseable registry would make all of them pass while checking
    nothing -- the exact shape this whole file exists to catch. """
    assert REGISTRY, 'no claims parsed'
    assert ENFORCED, ('no claim is enforced, so the scan below is vacuous. '
                      'If every claim has legitimately become `manual`, delete '
                      'this assertion deliberately and say why.')
    for cid, c in REGISTRY.items():
        assert c['kind'] in ('claim', 'unqualified', 'dependent'), cid
        assert c['status'] in ('enforced', 'manual'), cid
        assert c['dependents'] in ('re-grounded', 'deleted', 'open'), cid
        if c['status'] == 'manual':
            assert c['pattern'] == 'n/a', (
                f'{cid} is manual but carries a pattern; either enforce it or '
                f'set pattern: n/a so nobody thinks it is being checked')


def test_every_live_copy_names_a_task():
    """ A known-defective occurrence may be recorded, but not parked.  Filing
    does not notify anyone, so an `allow: ... live` with no task is a defect
    with no owner. """
    for cid, c in REGISTRY.items():
        for path, count, kind, task in c['allow']:
            assert kind in ('history', 'retraction', 'live'), (cid, path, kind)
            if kind == 'live':
                assert task, (f'{cid}: {path} is recorded as a LIVE copy of a '
                              f'withdrawn claim with no task naming an owner')


@pytest.mark.parametrize('claim', ENFORCED, ids=lambda c: c['id'])
def test_no_new_copies_of_a_withdrawn_claim(claim):
    """ Per-file counts may FALL freely -- that is someone fixing one -- and
    may not rise, and a file not in the registry may not acquire one.

    Per-file counts rather than per-occurrence hashes on purpose: a hash goes
    red on every reword of a paragraph that legitimately quotes the claim,
    which would train people to ignore this test.  The cost is a known hole,
    recorded in `withdrawn_registry`'s docstring: swapping a history mention
    for a live assertion inside one file keeps the count equal and passes.
    """
    allowed = {path: count for path, count, _, _ in claim['allow']}
    found = W.occurrences(claim['pattern'])
    problems = []
    for path, (count, snippet) in sorted(found.items()):
        cap = allowed.get(path)
        if cap is None:
            problems.append(f'  NEW FILE  {path}  ({count}x)\n      ...'
                            f'{snippet.strip()[:140]}...')
        elif count > cap:
            problems.append(f'  MORE      {path}  {count} > {cap} allowed')
    if problems:
        raise AssertionError(
            f'{claim["id"]} is a withdrawn claim and has reappeared.\n'
            + '\n'.join(problems)
            + f'\n\n  withdrawn: {claim["withdrawn"]}'
            + f'\n  replaced by: {claim["replaced_by"]}'
            + '\n\n  If you have re-introduced the claim, fix the text -- and '
              'check\n  whether the conclusion resting on it survives on '
              'another clause\n  (`dependents: '
            + claim['dependents'] + '`) rather than deleting it with the '
              'reason.\n  If you deliberately wrote a NEW note recording the '
              'history, add an\n  `allow:` line to `notes/withdrawn_claims.md`'
              ' -- one line, and the\n  friction is the point.')


def test_the_scanner_sees_through_wrapping_and_emphasis():
    """ THE CONTROL, and it is not decorative: a plain `grep` for two of the
    live copies of such a claim finds NOTHING, because one wraps mid-phrase and one is
    written `always **under**-reports`.  A scanner that missed those would go
    green on this whole file while the copies sat in the tree.
    """
    wrapped = 'dropping `m(C) >= 1` always\n**under**-reports the TVD'
    assert 'always under-reports' not in wrapped.lower()          # grep fails
    assert 'always under-reports' in W.normalise(wrapped)         # this does

    tex = r'so it \textbf{always under-reports the TVD}'
    assert 'always under-reports' in W.normalise(tex)


def test_the_scanner_is_not_matching_everything():
    """ The other control.  A pattern that matched all files would make every
    baseline pass trivially; check the enforced patterns are selective. """
    total = len(list(W.scan_files()))
    assert total > 50, total
    for claim in ENFORCED:
        hits = W.occurrences(claim['pattern'])
        assert len(hits) < total/3, (claim['id'], len(hits), total)
        if claim['allow']:      # a recorded copy must still be found
            assert hits, claim['id']


def test_the_tripwire_actually_fires_on_a_planted_copy(tmp_path):
    """ DEMONSTRATED FIRING, on a synthetic tree (`PATTERN.md` 0.8 rule 4).

    A baseline that happens to match is not evidence the scan works -- it is
    equally consistent with the scan finding nothing anywhere.  So plant the
    claim in a file that is not in the allow list and check the comparison
    rejects it, with a clean tree as the control.
    """
    claim = REGISTRY['WC1']
    (tmp_path/'clean.md').write_text('a note that says nothing of the kind\n')
    assert W.occurrences(claim['pattern'], root=tmp_path) == {}   # control

    (tmp_path/'newnote.md').write_text(
        'the reduced route always\n**under**-reports, so we are safe.\n')
    found = W.occurrences(claim['pattern'], root=tmp_path)
    assert set(found) == {'newnote.md'}
    assert found['newnote.md'][0] == 1

    allowed = {p: c for p, c, _, _ in claim['allow']}
    assert 'newnote.md' not in allowed        # what the real test would reject
