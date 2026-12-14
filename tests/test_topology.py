"""
Validation of periodic topology and wall geometry.
"""

import numpy as np
import pytest

from src.topology import (
    periodic_betti_numbers,
    periodic_euler_characteristic,
    geometric_wall_length,
    geometric_wall_density,
    lattice_wall_length,
    domain_areas
)


def test_empty_complex():

    mask = np.zeros((64, 64), dtype=bool)

    assert periodic_betti_numbers(
        mask
    ) == (0, 0, 0)


def test_full_torus():

    mask = np.ones((64, 64), dtype=bool)

    assert periodic_betti_numbers(
        mask
    ) == (1, 2, 1)


def test_disk():

    mask = np.zeros((64, 64), dtype=bool)

    mask[20:40, 20:40] = True

    assert periodic_betti_numbers(
        mask
    ) == (1, 0, 0)


def test_annulus():

    mask = np.zeros((64, 64), dtype=bool)

    mask[10:50, 10:50] = True

    mask[20:40, 20:40] = False

    assert periodic_betti_numbers(
        mask
    ) == (1, 1, 0)


def test_two_disconnected_domains():

    mask = np.zeros((64, 64), dtype=bool)

    mask[5:15, 5:15] = True

    mask[35:45, 35:45] = True

    assert periodic_betti_numbers(
        mask
    ) == (2, 0, 0)


def test_periodic_stripe():

    mask = np.zeros((64, 64), dtype=bool)

    mask[:, 20:40] = True

    assert periodic_betti_numbers(
        mask
    ) == (1, 1, 0)


def test_periodic_translation_invariance():

    mask = np.zeros((64, 64), dtype=bool)

    mask[10:30, 10:30] = True

    translated = np.roll(
        mask, 45, axis=0
    )

    assert periodic_betti_numbers(
        mask
    ) == periodic_betti_numbers(
        translated
    )


def test_uniform_field_has_no_walls():

    phi = np.ones((32, 32))

    assert geometric_wall_density(
        phi, 0.25
    ) == 0


def test_straight_periodic_wall_pair():

    N = 64

    dx = 0.25

    phi = np.ones((N, N))

    phi[:, :N//2] = -1

    expected = 2*N*dx

    assert geometric_wall_length(
        phi, dx
    ) == pytest.approx(expected)


def test_lattice_straight_wall_pair():

    N = 64

    dx = 0.25

    phi = np.ones((N, N))

    phi[:, :N//2] = -1

    assert lattice_wall_length(
        phi, dx
    ) == pytest.approx(2*N*dx)


def test_circular_wall_length():

    N = 256

    L = 40

    dx = L/N

    radius = 8

    x = np.arange(N)*dx-L/2

    X, Y = np.meshgrid(x, x)

    phi = radius-np.hypot(X, Y)

    measured = geometric_wall_length(
        phi, dx
    )

    expected = 2*np.pi*radius

    assert measured == pytest.approx(
        expected,
        rel=0.01
    )


def test_domain_area():

    mask = np.zeros((32, 32), dtype=bool)

    mask[5:15, 5:15] = True

    areas = domain_areas(mask, 0.5)

    np.testing.assert_allclose(
        areas,
        [25]
    )