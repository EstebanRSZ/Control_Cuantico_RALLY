"""Diagnósticos reproducibles con una referencia matricial independiente."""

import numpy as np
from scipy.linalg import expm_frechet

from .methods import METHODS, make_problem
from .physics import (
    HADAMARD, I2, X, ZERO, central_difference, fidelity, hamiltonian, one_pulse_fidelity,
    propagate, pulse_analytic, pulse_expm,
)


def validation_records():
    """Entrega magnitudes, tolerancias y estados para el experimento A."""
    report = []

    def check(name, error, tolerance=1e-12):
        report.append(dict(check=name, error=float(error), tolerance=tolerance,
                           passed=bool(error <= tolerance)))

    def compare(name, actual, desired, tolerance=1e-12):
        check(name, np.max(np.abs(actual - desired)), tolerance)

    rng = np.random.default_rng(2026)
    amplitudes = rng.uniform(-2, 2, 20)
    durations = rng.uniform(0, 100, 20)
    matrices = hamiltonian(amplitudes)
    compare("Hermiticidad", matrices, matrices.conj().swapaxes(-1, -2))
    pulses = pulse_analytic(amplitudes, durations)
    compare("Propagador analítico y expm", pulses, pulse_expm(amplitudes, durations))
    compare("Propagadores con escalados muy distintos",
            pulse_analytic([1.2, 1.4, -1.9], [1.7, 0.009, 0.03]),
            pulse_expm([1.2, 1.4, -1.9], [1.7, 0.009, 0.03]))
    compare("Unitariedad por pulso", pulses.conj().swapaxes(-1, -2) @ pulses, I2)
    total = propagate(amplitudes, durations)
    compare("Unitariedad total", total.conj().T @ total, I2)
    compare("Conservación de norma", np.linalg.norm(total @ ZERO), 1)
    expected = pulse_expm(-1.7, 0.3) @ pulse_expm(1.2, 0.2)
    compare("Orden cronológico", propagate([1.2, -1.7], [0.2, 0.3]), expected)
    compare("Invariancia de fase", fidelity(HADAMARD, total),
            fidelity(HADAMARD, np.exp(1.234j) * total))
    compare("Duración cero analítica", pulse_analytic(amplitudes, 0), I2)
    compare("Duración cero expm", pulse_expm(amplitudes, 0), I2)
    compare("Derivada local de amplitud y Fréchet", pulse_analytic(1.3, 0.7, "amplitude")[1],
            expm_frechet(-0.7j * hamiltonian(1.3), -0.7j * X, compute_expm=False))
    compare("Óptimo de un pulso", one_pulse_fidelity(2., np.pi / (2 * np.sqrt(29))), 49 / 58)
    compare("Óptimo de un pulso mediante expm",
            fidelity(HADAMARD, pulse_expm(2., np.pi / (2 * np.sqrt(29)))), 49 / 58)

    for method in METHODS:
        problem = make_problem(method, 4, 3, seed=71)

        def reference(parameters):
            unitary = propagate(*problem.sequence(parameters), pulse=pulse_expm)
            return 1 - fidelity(HADAMARD, unitary)

        parameters = problem.initial
        _, exact = problem.objective_gradient(parameters)
        compare(f"Gradiente de {method}", exact, central_difference(reference, parameters), 5e-8)

    return report
