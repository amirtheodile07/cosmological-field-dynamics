"""
Analytical validation of scalar field potentials.
"""

import numpy as np
import pytest

from src.potentials import (
    quartic_potential,
    quartic_gradient,
    quartic_hessian,
    vacuum_mass,
    potential_barrier,
    quench_mass_squared
)


def test_degenerate_vacua():

    assert quartic_potential(-1) == pytest.approx(0)

    assert quartic_potential(1) == pytest.approx(0)


def test_potential_symmetry():

    phi = np.linspace(-3, 3, 100)

    np.testing.assert_allclose(
        quartic_potential(phi),
        quartic_potential(-phi)
    )


def test_nonnegative_potential():

    phi = np.linspace(-5, 5, 100)

    assert np.all(quartic_potential(phi) >= 0)


def test_potential_barrier():

    assert potential_barrier() == pytest.approx(0.25)


def test_stationary_points():

    phi = np.array([-1.0, 0.0, 1.0])

    np.testing.assert_allclose(
        quartic_gradient(phi),
        np.zeros(3)
    )


def test_vacuum_mass():

    assert vacuum_mass() == pytest.approx(np.sqrt(2))


def test_negative_curvature_at_origin():

    assert quartic_hessian(0) < 0


def test_positive_curvature_at_vacuum():

    assert quartic_hessian(1) > 0


def test_analytical_gradient():

    phi = np.linspace(-2, 2, 100)

    h = 1e-5

    numerical = (
        quartic_potential(phi+h)
        - quartic_potential(phi-h)
    )/(2*h)

    np.testing.assert_allclose(
        numerical,
        quartic_gradient(phi),
        atol=1e-7
    )


def test_analytical_hessian():

    phi = np.linspace(-2, 2, 100)

    h = 1e-5

    numerical = (
        quartic_gradient(phi+h)
        - quartic_gradient(phi-h)
    )/(2*h)

    np.testing.assert_allclose(
        numerical,
        quartic_hessian(phi),
        atol=1e-7
    )


def test_quench_initial_mass():

    assert quench_mass_squared(
        -10, 5
    ) == pytest.approx(1)


def test_quench_critical_point():

    assert quench_mass_squared(
        0, 5
    ) == pytest.approx(0)


def test_quench_final_mass():

    assert quench_mass_squared(
        10, 5
    ) == pytest.approx(-1)


def test_invalid_quench_time():

    with pytest.raises(ValueError):

        quench_mass_squared(1, 0)