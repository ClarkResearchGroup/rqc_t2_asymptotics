"""
Parser and scanner for `_agents/withdrawn-claims.md` -- the registry of claims
this project has withdrawn.

WHY A REGISTRY EXISTS AT ALL.  `PATTERN.md`'s rule 20 says: when you withdraw a
fact, withdraw what rests on it.  That is an obligation with no mechanism, and
the cost of having no mechanism is measured -- "dropping the class multiplicity
always under-reports" was withdrawn in one notes file on 2026-08-30 and was
then found, one at a time and always by someone tripping over it while doing
something else, in six further places.  **A retraction is not an edit, it is a
search**, and this file is what makes the search runnable.

WHAT THIS CAN AND CANNOT DO -- read this before trusting a green run.

It CAN tell you that a registered phrase has appeared in a file that did not
have it, or has appeared more often in a file that did.  That is a tripwire on
*reappearance*, and it is the failure that actually happened six times.

It CANNOT tell you whether an occurrence ASSERTS the claim or RECORDS that the
claim was withdrawn.  Those are the same bytes.  Every history note, every
retraction paragraph and this registry itself contain the phrase on purpose,
and several agents have deliberately kept "this was believed, and here is why
it was wrong" because the record carries weight.  So the test is named for what
it checks -- no NEW copies -- and not for the stronger property a reader might
assume.  Naming a check for a property it does not have is this project's C5
failure shape and it would be poor taste to commit it in the tool built to
catch the others.

Consequences of that limit, stated rather than hidden:

  * a legitimate new history note goes RED and must be added to the registry.
    That is friction on purpose: a new mention of a withdrawn claim should be a
    deliberate act, and the fix is one line.
  * replacing a history mention with a live assertion IN THE SAME FILE keeps
    the count equal and passes.  Known hole; the per-file count is what makes
    the test robust to reflow, and per-occurrence hashing would go red on every
    reword.  Recorded, not fixed.
  * a phrase that is TRUE in one context and withdrawn in another cannot be
    registered as a bare phrase -- see `status: manual` in the registry, which
    two of the five seeded claims needed.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REGISTRY = ROOT/'_agents'/'withdrawn-claims.md'

#: Text we scan.  JSON is excluded: it is data, and a phrase inside a stored
#: record is a historical artifact of a run rather than a live claim.
SUFFIXES = ('.md', '.py', '.tex', '.txt')

#: Never scanned.
#: `.claude` holds agent worktrees -- FULL COPIES of this repository. Every
#: withdrawn claim in the real tree is therefore duplicated inside one, and
#: the registry flags all of them: 38 paths, 6 parametrisations, failing for
#: everyone until the worktree is removed.  A scanner that walks the repo
#: must skip copies of the repo, or it audits the same text twice and
#: reports the second copy as a reappearance.
SKIP_PARTS = ('.git', '.claude', '__pycache__', '.pytest_cache',
              'node_modules')

#: The mechanism itself, which quotes every registered phrase by construction:
#: the registry, this scanner and the test that drives it.  Excluded rather
#: than allow-listed, because their counts change whenever the *prose* changes
#: and a baseline that churns with its own documentation trains people to
#: re-baseline without reading -- which is how an allow list stops meaning
#: anything.  Everything else in the tree is scanned, including `_agents/`.
MECHANISM = ('_agents/withdrawn-claims.md',
             'tests/withdrawn_registry.py',
             'tests/test_withdrawn_claims.py')

_STRIP = re.compile(r'\\(?:textbf|emph|texttt|textit)\{|[*`}]')
_WS = re.compile(r'\s+')


def normalise(text):
    """ Lowercase, drop markdown/TeX emphasis, collapse ALL whitespace.

    Collapsing newlines is the load-bearing part: every file here is hard
    wrapped, so a phrase splits across lines about as often as not, and a
    line-oriented grep misses those.  `_agents/correctness-auditor/notes.md`
    carried `always\\n**under**-reports` -- wrapped AND emphasised mid-phrase --
    which is exactly the copy a naive scan would have left in place.
    """
    return _WS.sub(' ', _STRIP.sub('', text.lower()))


def scan_files(root=None):
    root = Path(root) if root is not None else ROOT
    for p in sorted(root.rglob('*')):
        if p.suffix not in SUFFIXES or not p.is_file():
            continue
        if any(part in SKIP_PARTS for part in p.parts):
            continue
        if str(p.relative_to(root)) in MECHANISM:
            continue
        yield p


def parse_registry(path=REGISTRY):
    """ `{id: claim}` from the fenced ```withdrawn blocks.

    Prose around the blocks is free-form and for humans; only the blocks are
    parsed, so the record can be as long as it needs to be without the parser
    caring.
    """
    text = path.read_text()
    claims = {}
    for block in re.findall(r'```withdrawn\n(.*?)```', text, re.S):
        c = {'allow': [], 'id': None}
        for line in block.splitlines():
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            key, _, val = line.partition(':')
            key, val = key.strip(), val.strip()
            if key == 'allow':
                bits = val.split()
                if len(bits) < 3:
                    raise ValueError(f'bad allow line: {line!r}')
                c['allow'].append((bits[0], int(bits[1]), bits[2],
                                   ' '.join(bits[3:]) or None))
            else:
                c[key] = val
        for req in ('id', 'withdrawn', 'kind', 'status', 'replaced_by',
                    'dependents'):
            if not c.get(req):
                raise ValueError(f'claim {c.get("id")!r} is missing {req!r}')
        if c['id'] in claims:
            raise ValueError(f'duplicate claim id {c["id"]!r}')
        claims[c['id']] = c
    if not claims:
        raise ValueError('the registry parsed to zero claims -- either the '
                         'fence marker changed or the file was emptied, and '
                         'both make every test below vacuously green')
    return claims


def occurrences(pattern, root=None):
    """ `{relative path: (count, first snippet)}` over the scanned tree.

    `root` exists so the tripwire can be demonstrated firing on a synthetic
    tree rather than only asserted to work on the real one -- `PATTERN.md` 0.8
    rule 4, applied to this tool itself.
    """
    base = Path(root) if root is not None else ROOT
    rx = re.compile(pattern)
    out = {}
    for p in scan_files(base):
        try:
            body = normalise(p.read_text(errors='replace'))
        except OSError:
            continue
        hits = list(rx.finditer(body))
        if hits:
            a = max(0, hits[0].start() - 60)
            out[str(p.relative_to(base))] = (len(hits),
                                             body[a:hits[0].end() + 60])
    return out


def baseline(path=REGISTRY):
    """ Print `allow:` lines for every enforced claim -- how the registry is
    seeded and re-seeded after a legitimate change. """
    for cid, c in parse_registry(path).items():
        print(f'# {cid}  ({c["status"]})')
        if c['status'] != 'enforced':
            print('#   not enforced; no allow lines\n')
            continue
        for f, (k, snip) in sorted(occurrences(c['pattern']).items()):
            print(f'allow: {f} {k} ?  # {snip[:90]}')
        print()


if __name__ == '__main__':
    baseline()
