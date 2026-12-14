"""Optimización acotada y registro de cada evaluación del objetivo."""

from dataclasses import dataclass
from time import perf_counter

import numpy as np
from scipy.optimize import LinearConstraint, OptimizeResult, minimize

from .methods import FIXED_T, RALLY_T

SUCCESS_THRESHOLD = 1e-3
FEASIBILITY_TOLERANCE = 1e-8


@dataclass(frozen=True)
class Settings:
    maxiter: int = 500
    ftol: float = 1e-13
    gtol: float = 1e-9


@dataclass(frozen=True)
class Fit:
    result: OptimizeResult
    optimizer: str
    history: list[tuple[float, float, bool]]
    seconds: float


def optimize(problem, settings=Settings()):
    """Registra J, duración y factibilidad de cada evaluación conjunta."""
    history = []
    fixed = problem.method == FIXED_T

    def evaluate(parameters):
        value, gradient = problem.objective_gradient(parameters)
        time = float(parameters.sum()) if problem.method in (RALLY_T, FIXED_T) else problem.reference_time
        lower, upper = problem.bounds
        in_bounds = np.all((parameters >= lower - FEASIBILITY_TOLERANCE)
                           & (parameters <= upper + FEASIBILITY_TOLERANCE))
        feasible = in_bounds and (not fixed or abs(time - problem.reference_time) <= FEASIBILITY_TOLERANCE)
        history.append((value, time, bool(feasible)))
        return value, gradient

    bounds = [problem.bounds] * len(problem.initial)
    options = dict(maxiter=settings.maxiter, ftol=settings.ftol)
    start = perf_counter()
    if fixed and problem.dof == 0:
        optimizer = "Evaluación directa"
        value, gradient = evaluate(problem.initial)
        result = OptimizeResult(x=problem.initial.copy(), fun=value, jac=gradient,
                                nfev=1, njev=1, nit=0, status=0, success=True,
                                message="Único punto factible; no hay grados de libertad.")
    elif fixed:
        optimizer = "SLSQP"
        equality = LinearConstraint(np.ones((1, len(bounds))), problem.reference_time,
                                    problem.reference_time)
        result = minimize(evaluate, problem.initial, jac=True, bounds=bounds, method=optimizer,
                          constraints=[equality], options=options)
    else:
        optimizer = "L-BFGS-B"
        result = minimize(evaluate, problem.initial, jac=True, bounds=bounds, method=optimizer,
                          options=dict(options, gtol=settings.gtol))
    return Fit(result, optimizer, history, perf_counter() - start)
