"""Ejecuta y guarda los experimentos seleccionados."""

import argparse
from importlib.metadata import PackageNotFoundError, version
import json
import platform

import pandas as pd

from .experiments import (
    ROOT, bloch_scan, load_config, robustness, save_tables, sweeps, synthesis, validation,
)
from .plots import plot_bloch, plot_robustness, plot_sweeps, plot_synthesis


def run(profile="quick", stage="all", output=None):
    config, settings = load_config(profile)
    folder = output or ROOT / "results" / profile
    folder.mkdir(parents=True, exist_ok=True)
    versions = {}
    for package in ("numpy", "scipy", "matplotlib", "pandas"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    metadata = dict(profile=profile, python=platform.python_version(), platform=platform.platform(),
                    versions=versions, experiment=config, optimizer=vars(settings))
    (folder / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    figures = folder / "figures"

    if stage in ("all", "validation"):
        checks = validation()
        save_tables(folder / "validation", {"checks": checks})
        print(f"A · {len(checks)} validaciones superadas", flush=True)

    c_tables = None
    if stage in ("all", "synthesis"):
        c_tables = synthesis(config, settings)
        save_tables(folder / "synthesis", c_tables)
        plot_synthesis(c_tables, figures)
        print(f"C · {len(c_tables['runs'])} corridas de síntesis", flush=True)

    if stage in ("all", "sweeps"):
        d_tables = sweeps(config, settings)
        save_tables(folder / "sweeps", d_tables)
        plot_sweeps(d_tables, figures)
        print(f"D · {len(d_tables['runs'])} corridas en los barridos", flush=True)

    if stage in ("all", "bloch"):
        coordinates, amplitudes = bloch_scan(config)
        save_tables(folder / "bloch", {"coordinates": coordinates, "amplitudes": amplitudes})
        plot_bloch(coordinates, figures)
        print(f"B · {len(coordinates)} estados finales calculados", flush=True)

    if stage in ("all", "robustness"):
        if c_tables is None:
            files = ("runs", "pulses")
            try:
                c_tables = {name: pd.read_csv(folder / "synthesis" / f"{name}.csv", float_precision="round_trip")
                            for name in files}
            except FileNotFoundError as error:
                raise SystemExit("Ejecuta la etapa synthesis antes de robustness.") from error
        sensitivity = robustness(config, c_tables)
        save_tables(folder / "robustness", {"sensitivity": sensitivity})
        plot_robustness(sensitivity, figures)
        print(f"E · {len(sensitivity)} evaluaciones con amplitudes perturbadas", flush=True)


def main():
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=("quick", "full"), default="quick")
    parser.add_argument("--stage", choices=("all", "validation", "bloch", "synthesis", "sweeps", "robustness"),
                        default="all")
    parser.add_argument("--output", type=Path, help="Directorio de salida. Por defecto, results/<perfil>.")
    args = parser.parse_args()
    run(args.profile, args.stage, args.output)


if __name__ == "__main__":
    main()
