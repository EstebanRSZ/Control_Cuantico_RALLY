"""Gráficas reproducibles de los experimentos, con salida PNG y PDF."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .experiments import summary
from .methods import FIXED_T, GRAPE, RALLY_A, RALLY_T
from .optimize import SUCCESS_THRESHOLD

LOG_FLOOR = 1e-15
COLORS = {RALLY_T: "#005e8a", RALLY_A: "#b64b19", GRAPE: "#534689", FIXED_T: "#167259"}
MARKERS = {RALLY_T: "o", RALLY_A: "s", GRAPE: "^", FIXED_T: "D"}
ORDER = (RALLY_T, RALLY_A, GRAPE, FIXED_T)

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.right": False,
    "axes.spines.top": False, "axes.grid": True, "grid.color": "#d6dce2",
    "grid.alpha": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42,
    "axes.labelcolor": "#233345", "text.color": "#233345", "axes.titleweight": "normal",
})


def _save(figure, folder, name):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        figure.savefig(folder / f"{name}.{extension}", dpi=320, facecolor="white")
    plt.close(figure)


def _log(axis):
    axis.set_yscale("log")
    axis.axhline(SUCCESS_THRESHOLD, color="#7e8893", linewidth=0.9, linestyle=":")
    axis.set_ylim(bottom=LOG_FLOOR / 2)


def _precision_note(figure):
    figure.supxlabel("En escala logarítmica se muestran J ≤ 10⁻¹⁵ en el piso visual de 10⁻¹⁵.",
                     fontsize=8, color="#4c5763")


def plot_bloch(coordinates, folder):
    figure, axes = plt.subplots(1, 3, figsize=(11.1, 4.0),
                                subplot_kw={"projection": "3d"})
    figure.subplots_adjust(left=0.025, right=0.975, bottom=0.15, top=0.875, wspace=0.10)
    theta = np.linspace(0, 2 * np.pi, 90)
    polar = np.linspace(0, np.pi, 40)
    for axis, (size, frame) in zip(axes, coordinates.groupby("pulses_per_layer")):
        axis.plot_wireframe(np.outer(np.cos(theta), np.sin(polar)),
                            np.outer(np.sin(theta), np.sin(polar)),
                            np.outer(np.ones_like(theta), np.cos(polar)),
                            rstride=8, cstride=6, color="#929daa", alpha=0.37, linewidth=0.55)
        axis.plot(frame.x, frame.y, frame.z, color="#584394", alpha=0.8, linewidth=0.65)
        axis.scatter([0], [0], [1], color="#b64b19", s=14, depthshade=False)
        axis.set(xlim=(-1.05, 1.05), ylim=(-1.05, 1.05), zlim=(-1.05, 1.05),
                 xlabel=r"$\langle X\rangle$", ylabel=r"$\langle Y\rangle$",
                 zlabel=r"$\langle Z\rangle$", title=rf"$N_P = {size}$")
        axis.set_xticks([-1, 0, 1])
        axis.set_yticks([-1, 0, 1])
        axis.set_zticks([-1, 0, 1])
        axis.tick_params(pad=-2)
        axis.set_box_aspect((1, 1, 1))
        axis.view_init(elev=22, azim=37)
        axis.grid(False)
    seed = coordinates.seed.iloc[0]
    figure.suptitle(f"Estados finales de una capa  ·  semilla {seed}  ·  0 ≤ τ ≤ 100")
    _save(figure, folder, "bloch")


def _example(runs):
    return runs[runs.seed == runs.seed.iloc[0]].set_index("method")


def _plot_pulses(tables, folder):
    runs = _example(tables["runs"])
    figure, axes = plt.subplots(4, 1, figsize=(9, 8.3), sharex=True, sharey=True, layout="constrained")
    for axis, method in zip(axes, ORDER):
        run = runs.loc[method]
        sequence = tables["pulses"].loc[tables["pulses"].run_id == run.run_id]
        for stage, label, color in (("initial", "Inicial", "#7e8893"),
                                     ("optimized", "Optimizado", COLORS[method])):
            edges = np.r_[0., np.cumsum(sequence[f"{stage}_duration"])]
            axis.stairs(sequence[f"{stage}_amplitude"], edges, baseline=None,
                        color=color, label=label, linewidth=1.35, linestyle="--" if stage == "initial" else "-")
        axis.set_title(f"{method}   |   T final = {run.physical_time:.3f}", loc="left", fontsize=10)
        axis.set_ylim(-2.2, 2.2)
        axis.axhline(0, color="#aab0bb", linewidth=0.5)
    axes[0].legend(loc="upper right", ncols=2)
    axes[-1].set_xlabel("Tiempo normalizado")
    figure.supylabel("Amplitud de control u (normalizada)")
    figure.suptitle(f"Pulsos de síntesis de Hadamard  ·  semilla {runs.seed.iloc[0]}")
    _save(figure, folder, "pulsos")


def _plot_convergence(tables, folder):
    runs, history = tables["runs"], tables["history"]
    figure, axis = plt.subplots(figsize=(8.2, 4.9), layout="constrained")
    for method in ORDER:
        joined = history.merge(runs.loc[runs.method == method, ["run_id", "seed"]], on="run_id")
        curves = joined.pivot(index="evaluation", columns="seed", values="best_feasible_infidelity").ffill()
        median = np.maximum(curves.median(axis=1), LOG_FLOOR)
        q1 = np.maximum(curves.quantile(0.25, axis=1), LOG_FLOOR)
        q3 = np.maximum(curves.quantile(0.75, axis=1), LOG_FLOOR)
        axis.plot(curves.index, median, label=method, color=COLORS[method])
        axis.fill_between(curves.index, q1, q3, color=COLORS[method], alpha=0.13)
    axis.set(xlabel="Evaluaciones del objetivo", ylabel="Mejor infidelidad factible J",
             title="Convergencia en la síntesis de Hadamard")
    axis.legend(loc="upper right")
    _log(axis)
    _precision_note(figure)
    _save(figure, folder, "convergencia")


def _plot_times(tables, folder):
    stats = tables["summary"].set_index("method").loc[list(ORDER)]
    fixed_run = tables["runs"].loc[tables["runs"].method == FIXED_T].iloc[0]
    reference_time = fixed_run.physical_time - fixed_run.time_error
    figure, axes = plt.subplots(1, 2, figsize=(9.2, 4.2), layout="constrained")
    for axis, metric, label in zip(axes, ("seconds", "physical_time"),
                                   ("Tiempo de cómputo (ms)", "Duración física (normalizada)")):
        scale = 1000 if metric == "seconds" else 1
        med = scale * stats[f"{metric}_median"]
        q1, q3 = scale * stats[f"{metric}_q1"], scale * stats[f"{metric}_q3"]
        axis.barh(list(ORDER), med, color=[COLORS[method] for method in ORDER],
                  xerr=np.array([med - q1, q3 - med]).clip(min=0), capsize=3, alpha=0.9)
        axis.invert_yaxis()
        axis.set_xlabel(label)
        axis.grid(axis="y", visible=False)
        if metric == "physical_time":
            axis.axvline(reference_time, color="#293849", linewidth=1, linestyle=":", label="$T_{ref}$")
            axis.legend(loc="lower right")
    figure.suptitle("Coste computacional y duración de los pulsos  ·  mediana e IQR")
    _save(figure, folder, "tiempos")


def _plot_table(tables, folder):
    stats = tables["summary"].set_index("method").loc[list(ORDER)]
    rows = [
        [method, f"{row.parameters}/{row.pulses}", f"{row.infidelity_median:.2e}",
         f"{row.physical_time_median:.3f}", str(int(row.objective_evaluations_median)),
         f"{int(row.successes)}/{int(row.runs)}", f"{int(row.optimizer_failures)}"]
        for method, row in stats.iterrows()
    ]
    fig, axis = plt.subplots(figsize=(9.6, 2.55), layout="constrained")
    axis.axis("off")
    table = axis.table(cellText=rows, cellLoc="center", bbox=(0, 0.04, 1, 0.9),
                       colLabels=["Método", "Parám./pulsos", "J mediana", "T mediana",
                                  "Eval. mediana", "Éxitos", "Paradas\nsin éxito"],
                       colWidths=[0.17, 0.16, 0.15, 0.14, 0.15, 0.1, 0.13])
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor("white")
        if row == 0:
            cell.set_facecolor("#24384b")
            cell.set_text_props(color="white", weight="bold")
        else:
            cell.set_facecolor("#ebf1f6" if row % 2 else "#f6f8fa")
            if column == 0:
                cell.set_text_props(color=COLORS[ORDER[row - 1]], weight="bold")
    fig.suptitle("Síntesis de Hadamard  ·  resumen de todas las semillas")
    _save(fig, folder, "tabla_sintesis")


def _plot_matrices(tables, folder):
    runs = _example(tables["runs"])
    fig, axes = plt.subplots(1, 5, figsize=(12.2, 3.15), layout="constrained",
                            sharex=True, sharey=True)
    entries = tables["matrices"].loc[tables["matrices"].run_id == runs.run_id.iloc[0]]
    target = (entries.target_real + 1j * entries.target_imag).to_numpy().reshape(2, 2)
    labels = [("Hadamard", target)]
    for method in ORDER:
        run_id = runs.loc[method].run_id
        entries = tables["matrices"].query("run_id == @run_id")
        matrix = (entries.aligned_real + 1j * entries.aligned_imag).to_numpy().reshape(2, 2)
        error = entries.frobenius_error.iloc[0]
        labels.append((f"{method}\nεF = {error:.1e}", matrix))
    for axis, (label, matrix) in zip(axes, labels):
        axis.imshow(matrix.real, cmap="RdBu", vmin=-1, vmax=1)
        axis.grid(False)
        axis.set(xticks=range(2), yticks=range(2), title=label)
        for (row, column), value in np.ndenumerate(matrix):
            axis.text(column, row, f"{value.real:.5f}\n{value.imag:+.5f}i",
                      color="white" if abs(value.real) > 0.55 else "#233345",
                      ha="center", va="center", fontsize=8)
    fig.suptitle(f"Matrices alineadas en fase  ·  semilla {runs.seed.iloc[0]}  ·  εF = error de Frobenius")
    _save(fig, folder, "matrices")


def plot_synthesis(tables, folder):
    _plot_pulses(tables, folder)
    _plot_convergence(tables, folder)
    _plot_times(tables, folder)
    _plot_table(tables, folder)
    _plot_matrices(tables, folder)


def _grape_reference(tables, study, comparison):
    ids = tables["comparisons"].loc[tables["comparisons"].comparison == comparison, ["run_id"]]
    runs = tables["runs"].query("study == @study").merge(ids, on="run_id", validate="one_to_one")
    return summary(runs, ["layers", "pulses_per_layer", "parameters", "pulses"])


def _draw_series(axis, frame, x, metric, method, label=None):
    frame = frame.sort_values(x)
    if metric == "success_rate":
        median = frame.success_rate
    else:
        median, q1, q3 = (frame[f"{metric}_{stat}"] for stat in ("median", "q1", "q3"))
        if metric == "infidelity":
            median, q1, q3 = [np.maximum(values, LOG_FLOOR) for values in (median, q1, q3)]
        axis.fill_between(frame[x], q1, q3, color=COLORS[method], alpha=0.13)
    axis.plot(frame[x], median, marker=MARKERS[method], markersize=4, color=COLORS[method],
              label=label or method, linewidth=1.5)


def plot_sweeps(tables, folder):
    stats = tables["summary"]
    layer_stats = stats[stats.study == "capas"]
    grape_param = _grape_reference(tables, "capas", "parámetros")
    grape_fixed = _grape_reference(tables, "capas", "parámetros fijos")
    for metric, label, name in (
        ("infidelity", "Infidelidad mediana J", "infidelidad_parametros"),
        ("fidelity", "Fidelidad mediana F", "fidelidad_parametros"),
        ("success_rate", "Fracción con J ≤ 10⁻³", "exito_parametros"),
    ):
        figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), sharey=True, layout="constrained")
        for axis, methods, grape, title in zip(
            axes, ((RALLY_T, RALLY_A), (FIXED_T,)), (grape_param, grape_fixed),
            ("RALLY original y GRAPE", "Tiempo físico fijo (T = 30)"),
        ):
            for method in methods:
                _draw_series(axis, layer_stats[layer_stats.method == method], "parameters", metric, method)
            _draw_series(axis, grape, "parameters", metric, GRAPE)
            axis.axvline(3, color="#52616d", linewidth=1.0, linestyle="--", label="$d^2-1=3$")
            axis.set(xlabel="Parámetros independientes", title=title)
            axis.legend(fontsize=8, loc="best")
            if metric == "infidelity":
                _log(axis)
            if metric == "success_rate":
                axis.set_ylim(-0.04, 1.04)
        axes[0].set_ylabel(label)
        figure.suptitle(f"{label} frente a parámetros  ·  barrido de capas con $N_P=5$")
        if metric == "infidelity":
            _precision_note(figure)
        _save(figure, folder, name)

    pulse_stats = stats[stats.study == "pulsos por capa"]
    figure, axes = plt.subplots(1, 2, figsize=(10.6, 4.3), sharey=True, layout="constrained")
    for axis, roles, title in zip(axes, (("parámetros", "parámetros fijos"), ("pulsos",)),
                                  ("GRAPE con los mismos grados de libertad", "GRAPE con los mismos pulsos")):
        for method in (RALLY_T, RALLY_A, FIXED_T):
            _draw_series(axis, pulse_stats[pulse_stats.method == method],
                         "pulses_per_layer", "success_rate", method)
        for role in roles:
            grape = _grape_reference(tables, "pulsos por capa", role)
            if role == "parámetros fijos":
                axis.plot(grape.pulses_per_layer, grape.success_rate, "--^", color=COLORS[GRAPE],
                          markersize=4, label="GRAPE (5 parám.)")
            else:
                _draw_series(axis, grape, "pulses_per_layer", "success_rate", GRAPE,
                             "GRAPE (6 parám.)" if role == "parámetros" else "GRAPE")
        axis.set(xlabel="Pulsos por capa de RALLY", ylim=(-0.04, 1.04), title=title)
        axis.set_xticks(sorted(pulse_stats.pulses_per_layer.unique()))
        axis.legend(fontsize=8, loc="best")
    axes[0].set_ylabel("Fracción con J ≤ 10⁻³")
    figure.suptitle("Éxito en el barrido de pulsos por capa  ·  $N_L=6$")
    _save(figure, folder, "exito_pulsos_por_capa")

    figure, axes = plt.subplots(1, 2, figsize=(10.6, 4.4), sharey=True, layout="constrained")
    for axis, study, title in zip(axes, ("capas", "pulsos por capa"),
                                   ("Se varía el número de capas", "Se varían los pulsos por capa")):
        selected = stats[stats.study == study]
        for method in (RALLY_T, RALLY_A, FIXED_T):
            _draw_series(axis, selected[selected.method == method], "pulses", "infidelity", method)
        _draw_series(axis, _grape_reference(tables, study, "pulsos"), "pulses", "infidelity", GRAPE)
        _log(axis)
        axis.set(xlabel="Número total de pulsos", title=title)
        axis.legend(fontsize=8)
    axes[0].set_ylabel("Infidelidad mediana J")
    figure.suptitle("Comparación a igualdad de pulsos")
    _precision_note(figure)
    _save(figure, folder, "infidelidad_pulsos")


def plot_robustness(frame, folder):
    figure, axis = plt.subplots(figsize=(8.2, 4.7), layout="constrained")
    for method in ORDER:
        grouped = frame[frame.method == method].groupby("epsilon").fidelity
        levels = pd.DataFrame({f"fidelity_{label}": grouped.quantile(q)
                               for label, q in (("median", 0.5), ("q1", 0.25), ("q3", 0.75))})
        _draw_series(axis, levels.reset_index(), "epsilon", "fidelity", method)
    axis.axvline(0, color="#6b7781", linewidth=0.9, linestyle=":")
    axis.set(xlabel="Error sistemático relativo ε", ylabel="Fidelidad mediana F",
             title="Sensibilidad a la calibración de amplitud")
    axis.legend()
    _save(figure, folder, "robustez")
