"""
Shared test harness.

GREENFIELD, NOT A PORT.  Upstream has 420 tests but no harness: its
`conftest.py` is four lines of `sys.path` munging, every test file re-derives
its own `q`, tolerances and label generators, and slow paths are gated by ad-hoc
environment variables.  `SOURCE_INVENTORY.md` Section 6.10 records that as an
anti-pattern; this file exists so we do not reproduce it.

Per `CONVENTIONS.md` Section 6 this carries, from the first test:
  - `q` and tolerance fixtures in ONE place;
  - a seeded RNG, so a failure is reproducible;
  - cache isolation, so a test never reads a value another test wrote;
  - a `slow` marker, so slow paths are gated by markers and never by env vars;
  - family fixtures off the registry (added when `shared/registry.py` lands).

The 120s cap is a test-suite constraint too: the default suite must stay well
inside it.  Anything that cannot is marked `slow` and excluded by default.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


# ------------------------------------------------------------------ markers
def pytest_configure(config):
    config.addinivalue_line(
        'markers',
        'slow: exceeds the default suite budget; run with `-m slow`. '
        'Never gate a slow path on an environment variable instead.')


def pytest_addoption(parser):
    parser.addoption('--runslow', action='store_true',
                     help='run tests marked slow')


def pytest_collection_modifyitems(config, items):
    if config.getoption('--runslow'):
        return
    skip = pytest.mark.skip(reason='slow; pass --runslow or -m slow')
    for item in items:
        if 'slow' in item.keywords:
            item.add_marker(skip)


# --------------------------------------------------------------- parameters
#: Local dimensions the suite exercises.  q=2 is the working case; q=3 is the
#: cross-check that nothing has hard-coded a qubit.  Both are inside the
#: moment-tensor cap (`shared.kernels.MOMENT_MAX_Q`).
Q_VALUES = (2, 3)

#: One place for tolerances, so a loosened bound is visible in a diff rather
#: than buried in whichever test needed it.
TOL = {
    'exact': 1e-12,        # closed form vs derivation; structural identities
    'linalg': 1e-10,       # anything through an eigensolve
    'converged': 1e-6,     # a chain run to its fixed point
}


@pytest.fixture(params=Q_VALUES)
def q(request):
    """ Local dimension, parameterised. Use this rather than hard-coding 2. """
    return request.param


@pytest.fixture
def tol():
    """ The shared tolerance table. Do not invent a tolerance in a test. """
    return dict(TOL)


@pytest.fixture
def rng():
    """ Seeded RNG. A failure here is reproducible; an unseeded one is not. """
    return np.random.default_rng(20260829)


@pytest.fixture(autouse=True)
def isolate_cache(tmp_path, monkeypatch):
    """ Point any cache at a per-test temporary directory.

    Autouse and unconditional: a test that reads a value another test wrote is
    not a test.  Upstream had no such isolation and one of its tests gates
    against a stored pickle that predates its current solvers, which is how an
    unreproducible binary silently became an oracle
    (`SOURCE_INVENTORY.md` Section 3.5).
    """
    monkeypatch.setenv('RQC_CACHE_DIR', str(tmp_path / 'cache'))
    monkeypatch.setenv('RQC_REFERENCE_DIR', str(tmp_path / 'reference'))
