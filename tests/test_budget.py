#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
`shared/budget.py`: does the cap actually fire, and where does it not?

THE HOUSE RULE THIS FILE EXISTS FOR.  A gate never shown to fail is worth what
no gate is worth (`CONVENTIONS.md`).  For a cap that is *itself* the project's
central constraint, an unfired one is worse than that: every "ran inside the
cap" report downstream of it is then an unchecked assertion.  So the cap is
demonstrated firing here, on a deliberate divergence, in the shared location.

THE SECOND HALF IS THE POINT, THOUGH.  `test_a_single_blas_call_is_not
_interrupted` **pins the limitation, not the feature**: it asserts the cap
overshoots by roughly the length of one big `matmul`, because SIGALRM is
delivered between bytecodes and one BLAS call is one bytecode.  Written as a
passing test so the limitation cannot be quietly forgotten by a route whose
whole cost is one dense call -- for those, the guard is `predict_bytes`, and a
cap that never fired on them was never in a position to.
"""

import time

import numpy as np
import pytest

from shared import budget


# --------------------------------------------------------- the cap firing
def test_the_cap_fires_on_a_pure_python_divergence():
    """ The demonstration. An infinite loop, stopped by the machine. """
    t0 = time.time()
    with pytest.raises(budget.CapExceeded, match='cap firing'):
        with budget.capped(0.30):
            x = 0
            while True:                     # deliberate; this is the point
                x += 1
    elapsed = time.time() - t0
    # Fires at the budget, not merely eventually. The upper bound is loose
    # because this suite runs under contention with other agent sessions --
    # see the note in `_agents/archivist/notes.md` about load average.
    assert 0.25 <= elapsed <= 5.0, elapsed


def test_the_cap_is_disarmed_on_the_way_out():
    """ A timer outliving its block fires inside unrelated code, where
    `CapExceeded` is a true signal about the wrong job. """
    with budget.capped(0.20):
        pass
    time.sleep(0.40)                        # would raise if still armed


def test_the_cap_is_disarmed_even_when_it_fired():
    with pytest.raises(budget.CapExceeded):
        with budget.capped(0.20):
            while True:
                pass
    time.sleep(0.35)


def test_hard_cap_refuses_to_raise_the_project_cap():
    """ Shared code is not where a family quietly buys itself more time. """
    # Derived from the constant, not a literal: this test previously pinned
    # 600, which stopped being above the cap the moment the cap was raised.
    # Same failure the auditor fixed in test_registry.py -- a fixture that is
    # the thing most likely to change.
    with pytest.raises(ValueError, match='not raised'):
        budget.hard_cap(budget.CAP_SECONDS * 2)
    budget.clear_cap()


def test_a_short_cap_keeps_its_whole_budget():
    """ The margin exists to beat an external killer at 120 s. Subtracting it
    from a 2 s cap would leave the block uncapped -- worse than no margin. """
    t0 = time.time()
    deadline = budget.hard_cap(2.0)
    budget.clear_cap()
    assert 1.5 <= deadline - t0 <= 2.5

    t0 = time.time()
    deadline = budget.hard_cap()
    budget.clear_cap()
    assert abs((deadline - t0) - (budget.CAP_SECONDS
                                  - budget.MARGIN_SECONDS)) < 0.5


# ------------------------------------------------- the prediction, both ways
def test_predict_refuses_a_job_it_already_knows_will_not_fit():
    with pytest.raises(budget.CapExceeded, match='prediction IS the result'):
        budget.predict('a sweep nobody should start',
                       budget.CAP_SECONDS * 4, ns=20)


def test_check_calls_a_large_miss_a_cost_model_defect():
    """ Predicted 100 s, took ~0. Constructed rather than slept, so the branch
    is exercised without the test itself costing what it is measuring. """
    miss = budget.check(('n=12 exact route', 100.0, time.time()))
    assert miss['verdict'] == 'COST MODEL MISS'

    ok = budget.check(('n=8 exact route', 2.0, time.time() - 2.0))
    assert ok['verdict'] == 'ok'

    quiet = budget.check(('a 20 ms helper', 0.01, time.time()))
    assert 'noise floor' in quiet['verdict']


# ------------------------------------------------------- the byte budget
def test_dense_bytes_counts_a_complex_kernel_correctly():
    """ The two factor-of-two errors this helper exists to stop: `2^n x 2^n`
    is `4^n` entries, and `complex128` is 16 bytes. """
    assert budget.dense_bytes((2**14, 2**14), complex) == 4 * 2**30
    assert budget.dense_bytes((2**14, 2**14), float) == 2 * 2**30
    assert budget.dense_bytes(2**14, complex) == 2**18


def test_predict_bytes_refuses_by_size_and_says_it_is_memory():
    """ The refusal must NAME the resource. Twice on this project a memory
    ceiling was reported as a time limit; that is the failure being guarded. """
    ceiling = 8 * 2**30
    budget.predict_bytes('n=14 dense kernel', budget.dense_bytes(
        (2**14, 2**14), complex), ns=14, ceiling=ceiling)          # fits
    with pytest.raises(budget.MemoryCeilingExceeded,
                       match='memory limit, not a time limit'):
        budget.predict_bytes('n=15 dense kernel', budget.dense_bytes(
            (2**15, 2**15), complex), ns=15, ceiling=ceiling)


def test_the_measured_ceiling_is_a_real_fraction_of_real_ram():
    total = budget.physical_memory_bytes()
    if total is None:                       # pragma: no cover
        pytest.skip('physical memory not readable on this platform')
    assert total > 2**31                    # sanity: more than 2 GB
    assert budget.memory_ceiling() == int(budget.MEMORY_FRACTION * total)


# --------------------------------------------- the limitation, pinned as fact
@pytest.mark.slow
def test_a_single_blas_call_is_not_interrupted():
    """ SIGALRM is delivered between bytecodes. One `matmul` is one bytecode,
    so a 0.2 s cap on a ~3 s GEMM overshoots by the length of the GEMM.
    Measured 3.34 s against a 0.20 s cap on 2026-08-29 -- a factor of 17.

    This is the limitation stated in `shared/budget.py`, measured. It is why a
    route whose cost is one huge dense call needs `predict_bytes` and a size
    check, not a wall-clock cap. Marked slow: it costs the seconds it measures,
    and it is a property of the platform that changes only with the platform.
    """
    m = 6000                                # ~2 s here; 288 MB per operand
    a = np.random.default_rng(20260829).random((m, m))
    t0 = time.time()
    with pytest.raises(budget.CapExceeded):
        with budget.capped(0.20):
            a @ a                           # one call, uninterruptible
            time.sleep(0.01)                # where the alarm is finally taken
    overshoot = time.time() - t0
    assert overshoot > 0.5, (
        f'the GEMM finished in {overshoot:.2f}s, so this instance is too '
        f'small to demonstrate anything; raise m')
