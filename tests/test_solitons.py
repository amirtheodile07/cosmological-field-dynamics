"""
Analytical validation of kink and domain wall solutions.
"""

import numpy as np
import pytest

from scipy.integrate import simpson

from src.solitons import (
    kink,
    antikink,
    kink_gradient,
    kink_energy_density,
    wall_width,
    wall_tension,
    topological_charge,
    boosted_kink
)

from src.potentials import quartic_gradient


def test_kink_boundary_conditions():

    x = np.array([-50.0, 50.0])

    np.testing.assert_allclose(
        kink(x),
        [-1, 1],
        atol=1e-8
    )


def test_kink_center():

    assert kink(0) == pytest.approx(0)


def test_antikink_relation():

    x = np.linspace(-10, 10, 100)

    np.testing.assert_allclose(
        antikink(x),
        -kink(x)
    )


def test_wall_width():

    assert wall_width() == pytest.approx(np.sqrt(2))


def test_wall_tension():

    assert wall_tension() == pytest.approx(
        2*np.sqrt(2)/3
    )


def test_kink_topological_charge():

    x = np.linspace(-30, 30, 1000)

    assert topological_charge(
        kink(x)
    ) == pytest.approx(1)


def test_antikink_topological_charge():

    x = np.linspace(-30, 30, 1000)

    assert topological_charge(
        antikink(x)
    ) == pytest.approx(-1)


def test_kink_derivative():

    x = np.linspace(-5, 5, 100)

    h = 1e-5

    numerical = (
        kink(x+h)-kink(x-h)
    )/(2*h)

    np.testing.assert_allclose(
        numerical,
        kink_gradient(x),
        atol=1e-8
    )


def test_static_field_equation():

    x = np.linspace(-10, 10, 10001)

    dx = x[1]-x[0]

    phi = kink(x)

    second_derivative = (
        phi[2:]
        + phi[:-2]
        - 2*phi[1:-1]
    )/dx**2

    residual = (
        second_derivative
        - quartic_gradient(phi[1:-1])
    )

    assert np.max(np.abs(residual)) < 1e-5


def test_integrated_wall_energy():

    x = np.linspace(-30, 30, 10001)

    numerical = simpson(
        kink_energy_density(x),
        x=x
    )

    assert numerical == pytest.approx(
        wall_tension(),
        rel=1e-6
    )


def test_boosted_kink_center():

    velocity = 0.3

    t = 5.0

    assert boosted_kink(
        velocity*t,
        t,
        velocity
    ) == pytest.approx(0)


def test_invalid_boost_velocity():

    with pytest.raises(ValueError):

        boosted_kink(0, 0, 1)