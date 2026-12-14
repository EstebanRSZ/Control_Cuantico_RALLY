"""Pruebas de los presupuestos y de la extensión de calibración."""

import numpy as np

from rally_control.experiments import compare_roles, load_config, robustness, sweeps, synthesis
from rally_control.methods import FIXED_T, GRAPE


def test_sweeps_compare_parameters_and_pulses_without_duplicate_fits():
    config, settings = load_config("quick")
    config.update(layer_counts=[1], pulse_counts=[1], sweep_seeds=[42])
    tables = sweeps(config, settings)
    runs, roles = tables["runs"], tables["comparisons"]
    assert runs.run_id.is_unique
    joined = roles.merge(runs, on="run_id", validate="many_to_one")
    assert set(joined.method) == {GRAPE}
    for row in joined.itertuples():
        expected = compare_roles(row.layers, row.pulses_per_layer)
        assert row.parameters == row.pulses == expected[row.comparison]
    fixed = runs[runs.method == FIXED_T]
    np.testing.assert_array_equal(fixed.parameters, fixed.layers - 1)
    np.testing.assert_allclose(fixed.physical_time, config["reference_time"], atol=1e-8)


def test_robustness_reproduces_unperturbed_fidelities():
    config, settings = load_config("quick")
    config["synthesis_seeds"] = [42]
    tables = synthesis(config, settings)
    frame = robustness(config, tables)
    nominal = frame.loc[frame.epsilon == 0].merge(tables["runs"], on="run_id")
    np.testing.assert_allclose(nominal.fidelity_x, nominal.fidelity_y, atol=5e-15, rtol=0)
    np.testing.assert_allclose(nominal.max_abs_amplitude, frame.groupby("run_id", sort=False)
                               .max_abs_amplitude.max() / 1.1)
