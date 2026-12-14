"""
Validation of numerical error and physical diagnostics.
"""

import numpy as np
import pytest

from src.diagnostics import (
    rms_error,
    relative_rms_error,
    convergence_order,
    wall_resolution,
    formation_time,
    energy_balance_residual,
    maximum_energy_balance_error,
    equation_of_state
)


def test_zero_rms_error():

    values = np.arange(10)

    assert rms_error(
        values, values
    ) == 0


def test_known_rms_error():

    first = np.ones(10)

    second = np.zeros(10)

    assert rms_error(
        first, second
    ) == pytest.approx(1)


def test_relative_rms_error():

    reference = np.ones(10)

    numerical = 1.1*reference

    assert relative_rms_error(
        numerical,
        reference
    ) == pytest.approx(0.1)


def test_second_order_convergence():

    steps = np.array([
        0.1,
        0.05,
        0.025,
        0.0125
    ])

    errors = steps**2

    result = convergence_order(
        steps, errors
    )

    assert result["order"] == pytest.approx(2)

    assert result["r_squared"] == pytest.approx(1)


def test_wall_resolution():

    assert wall_resolution(
        0.25, 2
    ) == pytest.approx(
        np.sqrt(2)/0.5
    )


def test_formation_time():

    times = np.array([0, 1, 2, 3])

    fields = np.array([
        np.full((8, 8), amplitude)
        for amplitude in [0.1, 0.3, 0.6, 1]
    ])

    assert formation_time(
        times,
        fields
    ) == 2


def test_missing_formation_time():

    times = np.array([0, 1, 2])

    fields = np.zeros((3, 8, 8))

    assert np.isnan(
        formation_time(times, fields)
    )


def test_exact_energy_balance():

    diagnostics = np.zeros((3, 8))

    diagnostics[:, 5] = [
        1.0,
        0.8,
        0.6
    ]

    diagnostics[:, 6] = [
        0.0,
        0.2,
        0.4
    ]

    np.testing.assert_allclose(
        energy_balance_residual(diagnostics),
        0,
        atol=1e-12
    )


def test_maximum_energy_residual():

    diagnostics = np.zeros((3, 8))

    diagnostics[:, 5] = 1

    diagnostics[:, 7] = [
        0,
        0.001,
        0.002
    ]

    assert maximum_energy_balance_error(
        diagnostics
    ) == pytest.approx(0.002)


def test_potential_dominated_equation_of_state():

    diagnostics = np.zeros((3, 8))

    diagnostics[:, 4] = 1

    diagnostics[:, 5] = 1

    np.testing.assert_allclose(
        equation_of_state(diagnostics),
        -1
    )


def test_kinetic_dominated_equation_of_state():

    diagnostics = np.zeros((3, 8))

    diagnostics[:, 2] = 1

    diagnostics[:, 5] = 1

    np.testing.assert_allclose(
        equation_of_state(diagnostics),
        1
    )