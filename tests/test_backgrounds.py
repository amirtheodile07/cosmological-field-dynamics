"""
Validation of prescribed cosmological backgrounds.
"""

import numpy as np
import pytest

from src.backgrounds import (
    background,
    physical_length,
    physical_wall_density,
    physical_grid_spacing
)


def test_minkowski_background():

    assert background(
        10.0, 0, 0.02
    ) == (1.0, 0.0)


@pytest.mark.parametrize("model", [1, 2, 3])
def test_initial_scale_factor(model):

    a, H = background(0.0, model, 0.02)

    assert a == pytest.approx(1)


@pytest.mark.parametrize("model", [1, 2, 3])
def test_initial_hubble_parameter(model):

    a, H = background(0.0, model, 0.02)

    assert H == pytest.approx(0.02)


def test_radiation_scale_factor():

    t = 10.0
    H0 = 0.02

    a, H = background(t, 1, H0)

    assert a == pytest.approx(
        np.sqrt(1+2*H0*t)
    )


def test_matter_scale_factor():

    t = 10.0
    H0 = 0.02

    a, H = background(t, 2, H0)

    assert a == pytest.approx(
        (1+1.5*H0*t)**(2/3)
    )


def test_de_sitter_scale_factor():

    t = 10.0
    H0 = 0.02

    a, H = background(t, 3, H0)

    assert a == pytest.approx(
        np.exp(H0*t)
    )


@pytest.mark.parametrize("model", [1, 2, 3])
def test_hubble_definition(model):

    t = 10.0
    h = 1e-4

    a, H = background(t, model, 0.02)

    a_plus, _ = background(t+h, model, 0.02)

    a_minus, _ = background(t-h, model, 0.02)

    derivative = (
        a_plus-a_minus
    )/(2*h)

    assert derivative/a == pytest.approx(
        H,
        rel=1e-6
    )


def test_physical_length_conversion():

    assert physical_length(
        3, 2
    ) == pytest.approx(6)


def test_wall_density_conversion():

    assert physical_wall_density(
        0.5, 2
    ) == pytest.approx(0.25)


def test_grid_spacing_conversion():

    assert physical_grid_spacing(
        0.25, 2
    ) == pytest.approx(0.5)