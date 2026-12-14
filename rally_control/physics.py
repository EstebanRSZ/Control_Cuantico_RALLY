"""Propagación, fidelidad unitaria y observables de un qubit."""

import numpy as np
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
HADAMARD = (X + Z) / np.sqrt(2)
ZERO = I2[:, 0]
DRIFT = 5.0
AMPLITUDE_LIMIT = 2.0


def hamiltonian(amplitude):
    """Admite una amplitud escalar o un arreglo de amplitudes."""
    return DRIFT * Z + np.asarray(amplitude)[..., None, None] * X


def pulse_expm(amplitude, duration):
    """Exponencial matricial de referencia, aplicada a cada pulso por separado."""
    generators = -1j * np.asarray(duration)[..., None, None] * hamiltonian(amplitude)
    result = np.empty(generators.shape, dtype=complex)
    # Las llamadas individuales aíslan la exponencial de cada pulso, también
    # cuando se alternan matrices con diferentes requisitos de escalado.
    for index in np.ndindex(generators.shape[:-2]):
        result[index] = expm(generators[index])
    return result


def pulse_analytic(amplitude, duration, derivative=None):
    """Propagador cerrado y, opcionalmente, derivada exacta local."""
    amplitude, duration = np.broadcast_arrays(amplitude, duration)
    omega = np.hypot(DRIFT, amplitude)
    h = hamiltonian(amplitude)
    axis = h / omega[..., None, None]
    angle = omega * duration
    cosine = np.cos(angle)[..., None, None]
    sine = np.sin(angle)[..., None, None]
    unitary = cosine * I2 - 1j * sine * axis

    if derivative is None:
        return unitary
    if derivative == "duration":
        return unitary, -1j * (h @ unitary)
    if derivative == "amplitude":
        domega = (amplitude / omega)[..., None, None]
        dangle = duration[..., None, None] * domega
        daxis = (X - axis * domega) / omega[..., None, None]
        return unitary, -sine * dangle * I2 - 1j * (cosine * dangle * axis + sine * daxis)
    raise ValueError(f"Derivada desconocida: {derivative}")


def propagate(amplitudes, durations, pulse=pulse_analytic):
    """Contrae el eje de pulsos, el último antes de los dos ejes matriciales."""
    pulses = pulse(amplitudes, durations)
    if pulses.ndim < 3:
        raise ValueError("La secuencia requiere un eje de pulsos.")
    total = np.broadcast_to(I2, pulses.shape[:-3] + I2.shape)
    for unitary in np.moveaxis(pulses, -3, 0):
        total = unitary @ total
    return total


def products(pulses):
    """P[j] contiene los j primeros pulsos y S[j] los pulsos desde j."""
    count = len(pulses)
    prefix = np.empty((count + 1, 2, 2), dtype=complex)
    suffix = np.empty_like(prefix)
    prefix[0] = suffix[count] = I2
    for index, unitary in enumerate(pulses):
        prefix[index + 1] = unitary @ prefix[index]
    for index in range(count - 1, -1, -1):
        suffix[index] = suffix[index + 1] @ pulses[index]
    return prefix, suffix


def overlap(target, unitary):
    """Traza normalizada, con soporte para un lote de matrices."""
    return np.sum(target.conj() * unitary, axis=(-2, -1)) / target.shape[-1]


def fidelity(target, unitary):
    """Fidelidad de la ecuación (6), sin recorte numérico."""
    return np.abs(overlap(target, unitary)) ** 2


def align_global_phase(target, unitary):
    """Alinea la fase para minimizar la distancia de Frobenius."""
    return unitary * np.exp(-1j * np.angle(overlap(target, unitary)))[..., None, None]


def bloch(states):
    """Coordenadas reales <X>, <Y>, <Z> para estados normalizados."""
    return np.einsum("...i,kij,...j->...k", states.conj(), [X, Y, Z], states).real


def central_difference(function, point, step=1e-6):
    """Derivada central de referencia para validaciones."""
    perturbations = step * np.eye(len(point))
    return np.array([(function(point + delta) - function(point - delta)) / (2 * step)
                     for delta in perturbations])


def one_pulse_fidelity(amplitude, duration):
    """Expresión cerrada de F para un pulso y objetivo Hadamard."""
    omega = np.hypot(DRIFT, amplitude)
    return 0.5 * (DRIFT + amplitude) ** 2 * (np.sin(omega * duration) / omega) ** 2
