"""Gradientes contrastados con diferencias centrales de la exponencial matricial."""

import numpy as np
import pytest

from rally_control.methods import FIXED_T, GRAPE, METHODS, RALLY_A, RALLY_T, make_problem
from rally_control.optimize import optimize
from rally_control.physics import HADAMARD, central_difference, fidelity, propagate, pulse_expm


def _gradient_check(method, seed, layers, size, grape_pulses=None):
    problem = make_problem(method, layers, size, seed, grape_pulses=grape_pulses)

    def independent_cost(parameters):
        amplitudes, durations = problem.sequence(parameters)
        return 1 - fidelity(HADAMARD, propagate(amplitudes, durations, pulse_expm))

    value, gradient = problem.objective_gradient(problem.initial)
    assert value == pytest.approx(independent_cost(problem.initial), abs=2e-12)
    np.testing.assert_allclose(gradient, central_difference(independent_cost, problem.initial),
                               atol=5e-8, rtol=3e-6)
    return problem, independent_cost, gradient


@pytest.mark.parametrize("seed,size", [(42, 5), (17, 1)])
def test_rally_t_gradient(seed, size):
    _gradient_check(RALLY_T, seed, 4, size)


@pytest.mark.parametrize("seed,size", [(42, 5), (17, 1)])
def test_rally_a_gradient(seed, size):
    _gradient_check(RALLY_A, seed, 4, size)


@pytest.mark.parametrize("seed,pulses", [(42, 20), (17, 3)])
def test_grape_gradient(seed, pulses):
    _gradient_check(GRAPE, seed, 4, 5, grape_pulses=pulses)


def test_fixed_t_gradient_on_equality_tangent():
    problem, cost, gradient = _gradient_check(FIXED_T, 92, 3, 5)
    direction = np.array([1., -2., 1.])
    plus = problem.initial + 1e-6 * direction
    minus = problem.initial - 1e-6 * direction
    np.testing.assert_allclose([plus.sum(), minus.sum()], 30, atol=1e-13, rtol=0)
    assert gradient @ direction == pytest.approx((cost(plus) - cost(minus)) / 2e-6, abs=5e-8)


def test_initialization_order_and_shared_base():
    for method in METHODS:
        problem = make_problem(method, 6, 5, seed=42)
        random = np.random.default_rng(42)
        np.testing.assert_array_equal(problem.base, random.uniform(-2, 2, (6, 5)))
        if method in (RALLY_T, FIXED_T):
            drawn = random.uniform(0.5, 1.5, 6)
            expected = drawn / drawn.sum() * 30
        elif method == RALLY_A:
            expected = random.uniform(0, 1, 6)
        else:
            expected = random.uniform(-2, 2, 30)
        np.testing.assert_allclose(problem.initial, expected)
        amplitudes, durations = problem.sequence(problem.initial)
        assert np.max(np.abs(amplitudes)) <= 2
        assert durations.sum() == pytest.approx(30)


@pytest.mark.parametrize("method", METHODS)
def test_real_synthesis(method):
    problem = make_problem(method, 6, 5, 42)
    fit = optimize(problem)
    assert fit.result.fun <= 1e-3
    assert fit.result.nfev == len(fit.history)
    amplitudes, durations = problem.sequence(fit.result.x)
    assert np.all(abs(amplitudes) <= 2 + 1e-12)
    assert np.all(durations > 0)
    if method != RALLY_T:
        assert durations.sum() == pytest.approx(30, abs=1e-8)


def test_single_layer_fixed_time_has_zero_dof():
    problem = make_problem(FIXED_T, 1, 5, 42)
    fit = optimize(problem)
    assert problem.dof == 0
    assert fit.result.nit == 0
    assert len(fit.history) == 1
    np.testing.assert_array_equal(fit.result.x, [30])
