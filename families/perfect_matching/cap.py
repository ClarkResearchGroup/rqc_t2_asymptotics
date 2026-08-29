#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The 120 s cap, enforced by the machine rather than by arithmetic.

**FAMILY-INDEPENDENT; MARKED FOR PROMOTION** to `shared/budget.py`, which
`CONVENTIONS.md` section 4 already names for exactly this ("a job that will not
fit is known before it starts rather than after 120 s").  It lives here only
because `shared/` is not the Implementer's to write.

WHY THIS EXISTS RATHER THAN `timeout 120 ...`.  **There is no `timeout` binary
on this machine** -- neither GNU coreutils' `timeout` nor `gtimeout` is on
PATH, checked 2026-08-29.  So the shell wrapper the obvious answer reaches for
is simply unavailable here, and an agent that believes it is running under one
is unguarded while believing the opposite.  The cap therefore has to be
installed *inside* the process, which has the side benefit of surviving however
the script is invoked -- `python -m`, an import from a notebook, a test.

WHAT IT GUARDS AGAINST, precisely.  Not the job you know is too big; the reach
tables catch those, and refusing to start one is arithmetic you can do.  It
guards the job you expect to take 90 s that instead **diverges** -- a loop that
does not terminate, a sweep bound off by one, a size step that turns out to be
145x rather than 2x because the cost is `(n-1)!!` or `q^(4n)`.  That failure
does not announce itself and no estimate detects it, because the estimate is
the thing that was wrong.

TWO HALVES, AND BOTH ARE REQUIRED.

  `hard_cap()`   a real-time interval timer.  At the cap the process raises
                 `TimeoutError` from wherever it happens to be and exits
                 non-zero.  SIGALRM interrupts the interpreter between
                 bytecodes, so it fires inside a pure-Python loop; it does NOT
                 interrupt a single long BLAS call, which is a real limitation
                 and is stated rather than hidden (see below).

  `predict()`    the estimate, recorded BEFORE the run, and compared against
                 the outcome afterwards.  `PATTERN.md` Phase 0 asks for the
                 estimate; the comparison is the half that turns a slow run
                 into a finding.  **A prediction that is wrong by more than
                 `TOLERANCE_FACTOR` is reported as a defect in the cost model**,
                 because on this family's growth rates being wrong by 4x about
                 one size means being wrong by 600x about three.

THE LIMITATION, STATED.  A single `numpy` call that runs long holds the GIL and
the alarm is delivered only when it returns.  So the cap bounds Python-level
divergence exactly and BLAS-level divergence only to the granularity of one
call.  Everything in this family is a loop over many small operations -- the
largest single array op in `lumped.py` is a `441 x 441` matvec -- so the
granularity is milliseconds here.  That is a property of THIS code, not a
general guarantee, and a route that builds one huge dense matrix would need a
size check before the call instead.
"""

import signal
import sys
import time

#: `README.md`: no script runs longer than 120 s, project-wide.
CAP_SECONDS = 120.0

#: Fire the in-process alarm slightly early, so the harness reports the
#: overrun itself rather than being killed by something outside it with no
#: message.  A cap that produces no diagnosis has told you only that it fired.
MARGIN_SECONDS = 5.0

#: How far a cost prediction may be off before the MISS is itself the finding.
TOLERANCE_FACTOR = 4.0

#: Below this, a run is fixed overhead and the prediction ratio is not judged.
NOISE_SECONDS = 1.0


class CapExceeded(TimeoutError):
    """ Raised in-process when a run passes the cap.  A distinct type so a
    caller can tell "this job is too big" from "this job is broken". """


def _handler(signum, frame):
    raise CapExceeded(
        f'exceeded the {CAP_SECONDS:.0f}s project cap. This is the cap firing, '
        f'not a crash: make the instance cheaper (fewer samples, smaller n, '
        f'coarser sweep) rather than raising the cap. If the run was PREDICTED '
        f'to fit, the prediction is the bug and that is the finding to report.')


def hard_cap(seconds=None):
    """ Install the real-time cap.  Call once, at the top of an entry point.

    Returns the deadline, so a checkpointed loop can also poll `remaining()`
    and stop cleanly at a row boundary instead of being interrupted mid-write
    -- polling is the good path, the signal is the backstop.
    """
    budget = (CAP_SECONDS if seconds is None else seconds) - MARGIN_SECONDS
    if hasattr(signal, 'SIGALRM'):
        signal.signal(signal.SIGALRM, _handler)
        signal.setitimer(signal.ITIMER_REAL, budget)
    else:                                   # pragma: no cover -- not on Windows
        print('WARNING: no SIGALRM on this platform; the cap is NOT enforced',
              file=sys.stderr)
    return time.time() + budget


def remaining(deadline):
    return deadline - time.time()


def predict(what, seconds, ns=None):
    """ Record a cost prediction before running.  Returns a token for `check`.

    `PATTERN.md` Phase 0: "state the size of the object, the number of depths,
    and the sectors, and predict the wall time. ... If the prediction exceeds
    the cap, that is a result -- report it rather than starting the job."
    """
    if seconds > CAP_SECONDS:
        raise CapExceeded(
            f'{what}: predicted {seconds:.0f}s against a {CAP_SECONDS:.0f}s '
            f'cap{"" if ns is None else f" (n={ns})"}. Refusing to start. '
            f'The prediction IS the result -- report it.')
    print(f'[budget] {what}: predicted {seconds:.1f}s')
    return (what, seconds, time.time())


def check(token):
    """ Compare outcome against prediction; a large miss is itself a finding. """
    what, pred, t0 = token
    actual = time.time() - t0
    ratio = actual/max(pred, 1e-9)
    # Below a second, both sides are fixed interpreter overhead and the ratio
    # is meaningless.  A guard that cries wolf on 20 ms gets ignored on 20
    # minutes, which is the only case it exists for.
    if max(pred, actual) < NOISE_SECONDS:
        verdict = 'ok (below the noise floor; ratio not judged)'
    else:
        verdict = 'ok' if 1/TOLERANCE_FACTOR <= ratio <= TOLERANCE_FACTOR \
            else 'COST MODEL MISS'
    print(f'[budget] {what}: predicted {pred:.1f}s, actual {actual:.1f}s '
          f'({ratio:.2f}x) -- {verdict}')
    return dict(what=what, predicted_seconds=pred,
                actual_seconds=round(actual, 3), ratio=round(ratio, 3),
                verdict=verdict)
