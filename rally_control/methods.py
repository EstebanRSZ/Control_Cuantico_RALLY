"""Parametrizaciones RALLY y GRAPE con una regla de la cadena común."""

from dataclasses import dataclass

import numpy as np

from .physics import AMPLITUDE_LIMIT, HADAMARD, overlap, products, propagate, pulse_analytic

RALLY_T = "RALLY-T"
FIXED_T = "RALLY-T fijo"
RALLY_A = "RALLY-A"
GRAPE = "GRAPE"
METHODS = (RALLY_T, RALLY_A, GRAPE, FIXED_T)
TAU_BOUNDS = (0.001, 30.0)
XI_BOUNDS = (0.0, 1.0)
U_BOUNDS = (-AMPLITUDE_LIMIT, AMPLITUDE_LIMIT)


@dataclass(frozen=True)
class ControlProblem:
    """Almacena la base aleatoria y el punto de partida de una corrida."""

    method: str
    base: np.ndarray
    initial: np.ndarray
    bounds: tuple[float, float]
    reference_time: float
    target: np.ndarray

    @property
    def pulse_count(self):
        return len(self.initial) if self.method == GRAPE else self.base.size

    @property
    def dof(self):
        return len(self.initial) - int(self.method == FIXED_T)

    def sequence(self, parameters):
        """Devuelve amplitudes y duraciones en orden cronológico."""
        parameters = np.asarray(parameters)
        if parameters.shape != self.initial.shape:
            raise ValueError("El vector tiene un número incorrecto de parámetros.")
        if self.method in (RALLY_T, FIXED_T):
            layer_size = self.base.shape[1]
            return self.base.ravel(), np.repeat(parameters / layer_size, layer_size)
        durations = np.full(self.pulse_count, self.reference_time / self.pulse_count)
        if self.method == RALLY_A:
            return (self.base * parameters[:, None]).ravel(), durations
        return parameters, durations

    def unitary(self, parameters):
        return propagate(*self.sequence(parameters))

    def objective_gradient(self, parameters):
        """Calcula J y su gradiente exacto en una pasada por cada dirección."""
        amplitudes, durations = self.sequence(parameters)
        by_time = self.method in (RALLY_T, FIXED_T)
        derivative = "duration" if by_time else "amplitude"
        pulses, local = pulse_analytic(amplitudes, durations, derivative)
        prefix, suffix = products(pulses)
        value = overlap(self.target, prefix[-1])
        local_overlap = overlap(self.target, suffix[1:] @ local @ prefix[:-1])
        gradient = -2 * np.real(value.conjugate() * local_overlap)

        if by_time:
            gradient = gradient.reshape(self.base.shape).mean(axis=1)
        elif self.method == RALLY_A:
            gradient = (gradient.reshape(self.base.shape) * self.base).sum(axis=1)
        return float(1 - np.abs(value) ** 2), gradient


def make_problem(method, layers, pulses_per_layer, seed, reference_time=30.0,
                 grape_pulses=None, target=HADAMARD):
    """Sortea primero la matriz base para todos los métodos de cada configuración."""
    if method not in METHODS:
        raise ValueError(f"Método desconocido: {method}")
    if min(layers, pulses_per_layer) < 1 or reference_time <= 0:
        raise ValueError("Se requieren capas, pulsos y tiempo positivos.")
    rng = np.random.default_rng(seed)
    base = rng.uniform(*U_BOUNDS, size=(layers, pulses_per_layer))

    if method in (RALLY_T, FIXED_T):
        weights = rng.uniform(0.5, 1.5, size=layers)
        initial = weights * (reference_time / weights.sum())
        if layers == 1:
            initial[0] = reference_time
        bounds = TAU_BOUNDS
        if np.any((initial < bounds[0]) | (initial > bounds[1])):
            raise ValueError("Las duraciones iniciales normalizadas exceden los límites.")
    elif method == RALLY_A:
        initial = rng.uniform(*XI_BOUNDS, size=layers)
        bounds = XI_BOUNDS
    else:
        count = base.size if grape_pulses is None else grape_pulses
        if count < 1:
            raise ValueError("GRAPE requiere al menos un pulso.")
        initial = rng.uniform(*U_BOUNDS, size=count)
        bounds = U_BOUNDS

    base.setflags(write=False)
    return ControlProblem(method, base, initial, bounds, reference_time, np.asarray(target))
