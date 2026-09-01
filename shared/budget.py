#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The 120 s cap, enforced by the machine rather than by arithmetic.

`CONVENTIONS.md` section 4 names this module: "a job that will not fit is known
before it starts rather than after 120 s".  `README.md`'s standing constraint is
the rule; this is the only thing in the repo that *enforces* it.

WHY THIS EXISTS RATHER THAN `timeout 120 ...`.  **There is no `timeout` binary
on this machine** -- neither GNU coreutils' `timeout` nor `gtimeout` is on
PATH, checked 2026-08-29.  The shell wrapper the obvious answer reaches for is
simply unavailable here, and an agent that believes it is running under one is
unguarded while believing the opposite.  The cap therefore has to be installed
*inside* the process, which has the side benefit of surviving however the
script is invoked -- `python -m`, an import from a notebook, a test.

WHAT IT GUARDS AGAINST, precisely.  Not the job you know is too big; the reach
tables catch those, and refusing to start one is arithmetic you can do.  It
guards the job you expect to take 90 s that instead **diverges** -- a loop that
does not terminate, a sweep bound off by one, a size step that turns out to be
145x rather than 2x because the cost is `(n-1)!!` or `q^(4n)`.  That failure
does not announce itself and no estimate detects it, because the estimate is
the thing that was wrong.

THREE PARTS, AND THE FIRST TWO ARE BOTH REQUIRED.

  `hard_cap()`     a real-time interval timer.  At the cap the process raises
                   `CapExceeded` from wherever it happens to be and exits
                   non-zero.  SIGALRM interrupts the interpreter between
                   bytecodes, so it fires inside a pure-Python loop; it does
                   NOT interrupt a single long BLAS call.  That is a real
                   limitation, it is stated rather than hidden below, and
                   `tests/test_budget.py` measures it rather than asserting it.

  `predict()`      the estimate, recorded BEFORE the run, and compared against
  `check()`        the outcome afterwards.  `PATTERN.md` Phase 0 asks for the
                   estimate; the comparison is the half that turns a slow run
                   into a finding.  **A prediction wrong by more than
                   `TOLERANCE_FACTOR` is reported as a defect in the cost
                   model**, because on these growth rates being wrong by 4x
                   about one size means being wrong by 600x about three.

  `predict_bytes()` the same discipline for the *other* resource.  See below;
                   this is the part the time cap structurally cannot cover.

THE LIMITATION, STATED, AND WHY IT MATTERS MORE HERE THAN IT DID UPSTREAM.
A single `numpy` call that runs long holds the GIL, and the alarm is delivered
only when it returns.  So the cap bounds **Python-level divergence exactly and
BLAS-level divergence only to the granularity of one call**.

That granularity is a property of the route, not of this module:

  - A route that loops over many small operations is bounded to milliseconds.
    This is where the module came from: the largest single array op in the
    perfect-matching family's `lumped.py` is a `441 x 441` matvec.
  - **A route that builds and factors one huge dense matrix is not guarded at
    all.**  One `eigh` on a `2^n x 2^n` kernel is a single call; the alarm
    waits for it.  Measured, not asserted: a `6000 x 6000` GEMM under a
    `0.20 s` cap overshoots to **3.34 s**, a factor of 17
    (`tests/test_budget.py`, marked slow).  Such a route needs a **size check
    before the call**, which is what `predict_bytes` is for, and the honest
    reading of a cap that never fired on it is "the cap was never in a
    position to fire".

The second bullet is not hypothetical and is the reason the promotion changed
the module rather than moving it: the graph/path routes and the dense exact
kernel route are that shape.

WHY A BYTE BUDGET SITS IN A MODULE ABOUT TIME.  Because on this project the
binding resource has twice been memory while the report said time.  A reach
recorded as `n=40` was actually `n=72`; an independent-verification ceiling
blamed on `q^(4n)` was 8.6 GB of materialised projectors.  A wall-clock cap
cannot distinguish "too slow" from "swapping", and once a machine swaps, every
timing measured on it is a measurement of the swap.  So a route states both
budgets or it has stated neither.

PROVENANCE.  Promoted from `families/perfect_matching/cap.py`, whose own
docstring marked it for exactly this move.  Demonstrated firing twice there
before promotion -- on a deliberate infinite loop, and in production, where a
sweep hit the cap at `n=72` and checkpointing kept all 35 rows.  Changed on the
way in: `predict_bytes`/`dense_bytes` (new, above); `clear_cap` and `capped`
(an installed timer that outlives its caller kills an unrelated later run --
harmless in a one-shot script, not harmless in a test suite); `hard_cap`
refuses a `seconds` above the project cap (shared code must not be the place a
family quietly raises it); and the margin is not subtracted from a cap already
far below the project cap, where there is no external killer to beat.
"""

import contextlib
import math
import os
import signal
import sys
import time

import numpy

#: `README.md`: no script runs longer than 120 s, project-wide.
#: OVERNIGHT LIFT, 2026-08-30: 120 -> 600 by explicit user decision, to get
#: exact numerics across the whole grid in one shift.  This is a temporary
#: budget, not a change of policy: the 120s design constraint is what forced
#: the (n-1)!! recursion, the lumped chains and the ARPACK gauge, and every one
#: of those is a result the cap produced.
#:
#: 2026-08-31, EXPLICIT USER DECISION: **it stays at 600.**  This supersedes the
#: "restore 120.0 when the shift ends" instruction above -- do not restore it,
#: and do not file it as an outstanding item again.  Two audits have flagged it
#: as un-restored; it is not un-restored, it is decided.  Note the consequence
#: the flaggers were right about: a stage measured against 600 can overrun 120
#: silently, so anything quoting the 120s design constraint must MEASURE against
#: 120 explicitly rather than relying on hard_cap to enforce it.
CAP_SECONDS = 600.0

#: Fire the in-process alarm slightly early, so the harness reports the
#: overrun itself rather than being killed by something outside it with no
#: message.  A cap that produces no diagnosis has told you only that it fired.
MARGIN_SECONDS = 5.0

#: How far a cost prediction may be off before the MISS is itself the finding.
TOLERANCE_FACTOR = 4.0

#: Below this, a run is fixed overhead and the prediction ratio is not judged.
NOISE_SECONDS = 1.0

#: Fraction of physical RAM a single job may plan to hold.  Not tuned: chosen
#: so that (a) several agent sessions run concurrently on this machine and a
#: job that fits only when alone does not fit, and (b) a dense factorization
#: needs the matrix plus LAPACK workspace plus at least one copy, so the array
#: you sized is not the memory you use.  Above this a job is not slow, it
#: swaps -- and then every timing taken from it measures the swap.
MEMORY_FRACTION = 1.0 / 3.0


class CapExceeded(TimeoutError):
    """ Raised in-process when a run passes the cap.  A distinct type so a
    caller can tell "this job is too big" from "this job is broken". """


class MemoryCeilingExceeded(MemoryError):
    """ Raised BEFORE allocating, when the plan does not fit.  Distinct from
    `MemoryError` so a caller can tell a refusal from an actual OOM: the whole
    point is that this one arrives while the machine is still healthy. """


# --------------------------------------------------------------------------
# the wall-clock cap
# --------------------------------------------------------------------------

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

    `seconds` may only ever be *smaller* than the project cap.  A caller
    passing a larger number is raising the cap, which `README.md` forbids and
    which shared code must not be the place to do.
    """
    total = CAP_SECONDS if seconds is None else float(seconds)
    if total > CAP_SECONDS:
        raise ValueError(
            f'asked for a {total:.0f}s cap against the {CAP_SECONDS:.0f}s '
            f'project cap. The cap is not raised; the instance is made '
            f'cheaper. Anything structurally heavier waits for cluster time.')
    # The margin exists to beat an external killer at the project cap.  A
    # caller asking for 2 s has nothing external to beat, and subtracting 5
    # would leave it uncapped -- worse than the thing the margin prevents.
    budget = total - MARGIN_SECONDS if total > 2 * MARGIN_SECONDS else total
    if hasattr(signal, 'SIGALRM'):
        try:
            signal.signal(signal.SIGALRM, _handler)
        except ValueError:               # not the main thread
            print('WARNING: not on the main thread; the cap is NOT enforced',
                  file=sys.stderr)
            return time.time() + budget
        signal.setitimer(signal.ITIMER_REAL, budget)
    else:                                # pragma: no cover -- not on Windows
        print('WARNING: no SIGALRM on this platform; the cap is NOT enforced',
              file=sys.stderr)
    return time.time() + budget


def clear_cap():
    """ Disarm.  A timer that outlives the code it was guarding fires inside
    something unrelated, where `CapExceeded` is a false report about the wrong
    job.  Harmless to omit in a one-shot script; not harmless in a suite. """
    if hasattr(signal, 'SIGALRM'):
        with contextlib.suppress(ValueError):
            signal.setitimer(signal.ITIMER_REAL, 0.0)


@contextlib.contextmanager
def capped(seconds=None):
    """ Scope a cap to a block, disarming on the way out however it exits. """
    deadline = hard_cap(seconds)
    try:
        yield deadline
    finally:
        clear_cap()


def remaining(deadline):
    return deadline - time.time()


# --------------------------------------------------------------------------
# the two predictions
# --------------------------------------------------------------------------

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


def physical_memory_bytes():
    """ Total RAM, measured, not assumed.  Returns `None` where it cannot be
    read -- a ceiling invented on an unknown machine is worse than none. """
    try:
        return os.sysconf('SC_PHYS_PAGES') * os.sysconf('SC_PAGE_SIZE')
    except (ValueError, AttributeError, OSError):   # pragma: no cover
        return None


def memory_ceiling():
    """ Bytes one job may plan to hold, or `None` if RAM could not be read. """
    total = physical_memory_bytes()
    return None if total is None else int(MEMORY_FRACTION * total)


def dense_bytes(shape, dtype=complex):
    """ Bytes for one dense array of `shape`.  A helper because this is the
    arithmetic people get wrong by a factor of two: `complex128` is 16 bytes
    per entry, not 8, and `2^n x 2^n` is `4^n` entries, not `2^n`.

    It is one array.  `eigh`/`svd` additionally want LAPACK workspace and at
    least one copy, so the caller multiplies -- deliberately not folded in
    here, because the multiplier is a measured property of the routine and
    nobody here has measured it.
    """
    if isinstance(shape, int):
        shape = (shape,)
    return math.prod(shape) * numpy.dtype(dtype).itemsize


def predict_bytes(what, nbytes, ns=None, ceiling=None):
    """ Refuse a job by SIZE, before it allocates.  The check the wall-clock
    cap structurally cannot do: one huge dense call is one bytecode, so the
    alarm arrives after it, and on a machine that started swapping it arrives
    after everything.

    Returns the ceiling used, so a caller can log the margin it had.
    """
    limit = memory_ceiling() if ceiling is None else ceiling
    gb = nbytes / 2**30
    if limit is None:                    # pragma: no cover -- unknown machine
        print(f'[budget] {what}: {gb:.2f} GB planned; RAM unknown, NOT checked',
              file=sys.stderr)
        return None
    print(f'[budget] {what}: {gb:.2f} GB planned '
          f'({100*nbytes/limit:.0f}% of a {limit/2**30:.1f} GB ceiling)')
    if nbytes > limit:
        raise MemoryCeilingExceeded(
            f'{what}: needs {gb:.2f} GB against a {limit/2**30:.1f} GB '
            f'ceiling{"" if ns is None else f" (n={ns})"}. Refusing to start. '
            f'**This is a memory limit, not a time limit** -- do not report it '
            f'as one, and do not report a wall time measured past it, because '
            f'past it the machine is swapping and the timing is the swap.')
    return limit
