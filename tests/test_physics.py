"""Comprobaciones matemáticas independientes para propagación y fidelidad."""

import numpy as np
import pytest
from scipy.linalg import expm, expm_frechet

from rally_control.physics import (
    HADAMARD, I2, X, Y, Z, align_global_phase, bloch, fidelity, hamiltonian,
    one_pulse_fidelity, propagate, pulse_analytic, pulse_expm,
)


def test_hamiltonian_and_dynamics():
    amplitudes = np.linspace(-2, 2, 25)
    duration = np.linspace(0, 100, len(amplitudes))
    h = hamiltonian(amplitudes)
    assert np.array_equal(h, h.conj().transpose(0, 2, 1))
    calculated = pulse_analytic(amplitudes, duration)
    np.testing.assert_allclose(calculated, pulse_expm(amplitudes, duration), atol=1e-12, rtol=0)
    np.testing.assert_allclose(calculated.conj().transpose(0, 2, 1) @ calculated,
                               np.broadcast_to(I2, calculated.shape), atol=1e-14)
    state = np.array([1, 1j]) / np.sqrt(2)
    assert np.linalg.norm(propagate(amplitudes, duration) @ state) == pytest.approx(1, abs=1e-14)


def test_expm_reference_after_pulses_with_different_scalings():
    amplitudes = [[1.2, 1.4, -1.9], [0.7, 1.8, 0.1]]
    durations = [[1.7, 0.009, 0.03], [0.01, 2., 0.003]]
    np.testing.assert_allclose(pulse_expm(amplitudes, durations),
                               pulse_analytic(amplitudes, durations), atol=1e-14, rtol=0)


def test_chronological_order_with_noncommuting_pulses():
    a = expm(-0.24j * (5 * Z + 1.1 * X))
    b = expm(-0.41j * (5 * Z - 1.8 * X))
    assert not np.allclose(a @ b, b @ a)
    np.testing.assert_allclose(propagate([1.1, -1.8], [0.24, 0.41]), b @ a, atol=1e-14)


@pytest.mark.parametrize("pulse", [pulse_analytic, pulse_expm])
def test_zero_duration(pulse):
    np.testing.assert_array_equal(pulse(-2, 0), I2)
    np.testing.assert_array_equal(propagate([0, 1], [0, 0], pulse=pulse), I2)
    np.testing.assert_array_equal(propagate([], [], pulse=pulse), I2)


def test_phase_and_bloch_sign():
    gate = np.exp(2.1j) * HADAMARD
    assert fidelity(HADAMARD, gate) == pytest.approx(1)
    np.testing.assert_allclose(align_global_phase(HADAMARD, gate), HADAMARD, atol=1e-15)
    np.testing.assert_allclose(bloch(np.array([1, 1j]) / np.sqrt(2)), [0, 1, 0], atol=1e-14)
    assert np.linalg.det(-1j * HADAMARD) == pytest.approx(1)
    np.testing.assert_allclose(X @ Z - Z @ X, -2j * Y)


@pytest.mark.parametrize("u,dt", [(-2., 30.), (-0.3, 0.7), (0., 0.4), (1.2, 0.)])
def test_amplitude_derivative_frechet(u, dt):
    _, analytic = pulse_analytic(u, dt, "amplitude")
    exact = expm_frechet(-1j * dt * hamiltonian(u), -1j * dt * X, compute_expm=False)
    np.testing.assert_allclose(analytic, exact, rtol=1e-12, atol=1e-12)


def test_one_pulse_bound():
    amplitudes = np.linspace(-2, 2, 501)
    durations = np.pi / (2 * np.hypot(5, amplitudes))
    best_for_u = one_pulse_fidelity(amplitudes, durations)
    assert np.all(np.diff(best_for_u) > 0)
    assert best_for_u.max() == pytest.approx(49 / 58)
    assert fidelity(HADAMARD, pulse_expm(2, durations[-1])) == pytest.approx(49 / 58)
