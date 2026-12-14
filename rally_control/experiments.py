"""Experimentos A–E y sus tablas auditables."""

from functools import partial
from pathlib import Path
import tomllib

import numpy as np
import pandas as pd

from .methods import FIXED_T, GRAPE, METHODS, RALLY_A, RALLY_T, make_problem
from .optimize import FEASIBILITY_TOLERANCE, SUCCESS_THRESHOLD, Settings, optimize
from .physics import HADAMARD, ZERO, align_global_phase, bloch, fidelity, overlap, propagate
from .validation import validation_records

ROOT = Path(__file__).resolve().parents[1]
RALLY_METHODS = (RALLY_T, RALLY_A, FIXED_T)


def load_config(profile):
    with (ROOT / "configs" / f"{profile}.toml").open("rb") as file:
        config = tomllib.load(file)
    return config["experiment"], Settings(**config["optimizer"])


def save_tables(folder, tables):
    folder.mkdir(parents=True, exist_ok=True)
    for name, frame in tables.items():
        frame.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8")


def validation():
    frame = pd.DataFrame(validation_records())
    if not frame.passed.all():
        raise AssertionError(frame.loc[~frame.passed].to_string(index=False))
    return frame


def bloch_scan(config):
    """Para cada tau se prepara otra vez |0> y se aplica la capa completa."""
    seed = config["bloch_seed"]
    base = np.random.default_rng(seed).uniform(-2, 2, 3)
    tau = np.linspace(0, 100, config["bloch_samples"])
    coordinates, amplitudes = [], []

    for size in (1, 2, 3):
        evolution = propagate(base[None, :size], tau[:, None] / size)
        x, y, z = bloch(evolution @ ZERO).T
        coordinates.append(pd.DataFrame(dict(seed=seed, pulses_per_layer=size, tau=tau, x=x, y=y, z=z)))
        amplitudes.extend(dict(seed=seed, pulses_per_layer=size, pulse=index, amplitude=amplitude)
                          for index, amplitude in enumerate(base[:size], start=1))
    return pd.concat(coordinates, ignore_index=True), pd.DataFrame(amplitudes)


def summary(frame, groups):
    """Calcula estadísticos sobre todas las corridas, incluidas las fallidas."""
    metrics = ["infidelity", "fidelity", "physical_time", "seconds",
               "objective_evaluations", "gradient_evaluations"]
    aggregations = dict(runs=("run_id", "size"), successes=("target_success", "sum"),
                        success_rate=("target_success", "mean"),
                        optimizer_stops=("optimizer_success", "sum"), feasible_runs=("feasible", "sum"))
    for metric in metrics:
        aggregations[f"{metric}_median"] = (metric, "median")
        for label, quantile in (("q1", 0.25), ("q3", 0.75)):
            aggregations[f"{metric}_{label}"] = (metric, partial(pd.Series.quantile, q=quantile))

    stats = frame.groupby(groups, sort=False, as_index=False).agg(**aggregations)
    for metric in metrics:
        stats[f"{metric}_iqr"] = stats[f"{metric}_q3"] - stats[f"{metric}_q1"]
    stats["optimizer_failures"] = stats.runs - stats.optimizer_stops
    return stats


def compare_roles(layers, size):
    """Cantidad de pulsos de cada control GRAPE de referencia."""
    roles = {"parámetros": layers, "pulsos": layers * size}
    if layers > 1:
        roles["parámetros fijos"] = layers - 1
    return roles


def _run(study, layers, size, seed, method, grape_pulses, config, settings, records):
    problem = make_problem(method, layers, size, seed, config["reference_time"], grape_pulses)
    fit = optimize(problem, settings)
    result = fit.result
    final = problem.unitary(result.x)
    initial_u, initial_dt = problem.sequence(problem.initial)
    final_u, final_dt = problem.sequence(result.x)
    run_id = f"{study}:{layers}:{size}:{seed}:{method}:{problem.pulse_count}"
    physical_time = float(final_dt.sum())
    time_error = physical_time - config["reference_time"]
    in_bounds = np.all((result.x >= problem.bounds[0] - FEASIBILITY_TOLERANCE)
                       & (result.x <= problem.bounds[1] + FEASIBILITY_TOLERANCE))
    feasible = bool(in_bounds and (method != FIXED_T or abs(time_error) <= FEASIBILITY_TOLERANCE))
    value = float(fidelity(problem.target, final))
    cost = 1 - value
    records["runs"].append(dict(
        run_id=run_id, study=study, method=method, optimizer=fit.optimizer, seed=seed,
        layers=layers, pulses_per_layer=size, pulses=problem.pulse_count,
        variables=len(problem.initial), parameters=problem.dof, physical_time=physical_time,
        time_error=time_error, fidelity=value, infidelity=cost, initial_infidelity=fit.history[0][0],
        target_success=bool(feasible and cost <= SUCCESS_THRESHOLD), feasible=feasible,
        optimizer_success=bool(result.success), status=int(result.status), message=str(result.message),
        iterations=int(result.nit), objective_evaluations=int(result.nfev),
        gradient_evaluations=int(result.njev), joint_evaluations=len(fit.history), seconds=fit.seconds,
    ))
    best = np.inf
    for number, (cost_eval, time_eval, feasible_eval) in enumerate(fit.history, start=1):
        if feasible_eval:
            best = min(best, cost_eval)
        records["history"].append(dict(run_id=run_id, evaluation=number, infidelity=cost_eval,
                                       physical_time=time_eval, feasible=feasible_eval,
                                       best_feasible_infidelity=best))
    for index, (start, end) in enumerate(zip(problem.initial, result.x), start=1):
        records["parameters"].append(dict(run_id=run_id, index=index, initial=start, optimized=end))
    for index, (u0, u1, dt0, dt1) in enumerate(zip(initial_u, final_u, initial_dt, final_dt), start=1):
        records["pulses"].append(dict(run_id=run_id, pulse=index, initial_amplitude=u0,
                                      optimized_amplitude=u1, initial_duration=dt0, optimized_duration=dt1))
    aligned = align_global_phase(problem.target, final)
    phase = float(np.angle(overlap(problem.target, final)))
    for (row, column), target_value in np.ndenumerate(problem.target):
        value, corrected = final[row, column], aligned[row, column]
        records["matrices"].append(dict(
            run_id=run_id, row=row, column=column, phase_removed=phase,
            target_real=target_value.real, target_imag=target_value.imag,
            obtained_real=value.real, obtained_imag=value.imag,
            aligned_real=corrected.real, aligned_imag=corrected.imag,
            frobenius_error=np.linalg.norm(aligned - problem.target),
        ))
    return run_id


def _collect(config, settings, study_configs):
    records = {name: [] for name in ("runs", "history", "pulses", "parameters", "matrices")}
    references = []
    for study, layers, size, seeds in study_configs:
        for seed in seeds:
            if study == "síntesis":
                for method in METHODS:
                    _run(study, layers, size, seed, method, None, config, settings, records)
                continue
            for method in RALLY_METHODS:
                _run(study, layers, size, seed, method, None, config, settings, records)
            roles = compare_roles(layers, size)
            for count in sorted(set(roles.values())):
                run_id = _run(study, layers, size, seed, GRAPE, count, config, settings, records)
                references.extend(dict(run_id=run_id, comparison=role)
                                  for role, pulses in roles.items() if pulses == count)
    tables = {name: pd.DataFrame(rows) for name, rows in records.items()}
    runs = tables["runs"]
    tables["optimizer_failures"] = runs.loc[~runs.optimizer_success].copy()
    tables["summary"] = summary(runs, ["study", "method", "layers", "pulses_per_layer",
                                       "parameters", "pulses"])
    if references:
        tables["comparisons"] = pd.DataFrame(references)
    return tables


def synthesis(config, settings):
    return _collect(config, settings, [("síntesis", config["synthesis_layers"],
                                       config["synthesis_pulses_per_layer"], config["synthesis_seeds"])])


def sweeps(config, settings):
    seeds = config["sweep_seeds"]
    studies = [("capas", n, config["layer_sweep_pulses"], seeds) for n in config["layer_counts"]]
    studies += [("pulsos por capa", config["pulse_sweep_layers"], n, seeds) for n in config["pulse_counts"]]
    return _collect(config, settings, studies)


def robustness(config, synthesis_tables):
    """Error común de calibración sobre soluciones ya optimizadas."""
    epsilon = np.linspace(-0.1, 0.1, config["robustness_samples"])
    rows = []
    for run_id, sequence in synthesis_tables["pulses"].groupby("run_id", sort=False):
        amplitudes = (1 + epsilon[:, None]) * sequence.optimized_amplitude.to_numpy()
        total = propagate(amplitudes, sequence.optimized_duration.to_numpy())
        values = fidelity(HADAMARD, total)
        rows.append(pd.DataFrame(dict(run_id=run_id, epsilon=epsilon, fidelity=values,
                                      infidelity=1 - values,
                                      max_abs_amplitude=np.max(abs(amplitudes), axis=1))))
    runs = synthesis_tables["runs"][["run_id", "method", "seed", "target_success"]]
    return pd.concat(rows, ignore_index=True).merge(runs, on="run_id", validate="many_to_one")
