"""
Tests for reproducible scalar field initialization.
"""

import numpy as np
import pytest

from src.initial_conditions import (
    gaussian_random_field,
    smooth_periodic_field,
    homogeneous_field,
    periodic_wall_pair,
    zero_velocity
)


def test_random_seed_reproducibility():

    first = gaussian_random_field(
        32, 0.25, seed=42
    )

    second = gaussian_random_field(
        32, 0.25, seed=42
    )

    np.testing.assert_array_equal(
        first,
        second
    )


def test_different_random_seeds():

    first = gaussian_random_field(
        32, 0.25, seed=42
    )

    second = gaussian_random_field(
        32, 0.25, seed=43
    )

    assert not np.array_equal(
        first,
        second
    )


def test_initial_field_mean():

    phi = gaussian_random_field(
        64, 0.25
    )

    assert phi.mean() == pytest.approx(
        0,
        abs=1e-12
    )


def test_initial_field_amplitude():

    phi = gaussian_random_field(
        64, 0.25, amplitude=0.02
    )

    assert phi.std() == pytest.approx(0.02)


def test_smooth_field_dimensions():

    phi = smooth_periodic_field(64, 16)

    assert phi.shape == (64, 64)


def test_homogeneous_field():

    phi = homogeneous_field(32, 0.2)

    np.testing.assert_allclose(phi, 0.2)


def test_zero_velocity():

    phi = homogeneous_field(32)

    assert np.all(zero_velocity(phi) == 0)


def test_periodic_wall_pair():

    phi = periodic_wall_pair(64, 32)

    assert phi.min() < 0

    assert phi.max() > 0


def test_invalid_grid_spacing():

    with pytest.raises(ValueError):

        gaussian_random_field(32, 0)