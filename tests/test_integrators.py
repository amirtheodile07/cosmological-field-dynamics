"""
Numerical verification of the FLRW scalar field solver.
"""

import numpy as np
import pytest

from scipy.integrate import solve_ivp

from src.integrators import (
    laplacian_2d,
    evolve_flrw
)

from src.initial_conditions import (
    gaussian_random_field,
    smooth_periodic_field
)

from src.backgrounds import background

from src.diagnostics import (
    maximum_energy_balance_error
)


def test_uniform_field_laplacian():

    phi = np.ones((32, 32))

    np.testing.assert_allclose(
        laplacian_2d(phi, 0.25),
        0
    )


def test_periodic_fourier_laplacian():

    N = 64

    h = 0.25

    x = np.arange(N)*h

    k = 2*np.pi/(N*h)

    phi = np.tile(
        np.cos(k*x),
        (N, 1)
    )

    eigenvalue = (
        -4*np.sin(k*h/2)**2/h**2
    )

    np.testing.assert_allclose(
        laplacian_2d(phi, h),
        eigenvalue*phi,
        atol=1e-10
    )


def test_stationary_vacuum():

    phi0 = np.ones((16, 16))

    times, fields, diag = evolve_flrw(
        phi0,
        total_time=2
    )

    np.testing.assert_allclose(
        fields,
        1
    )


def test_homogeneous_ode_reference():

    phi0 = np.full((8, 8), 0.2)

    times, fields, diag = evolve_flrw(
        phi0,
        dx=0.25,
        dt=0.015625,
        total_time=10,
        model=1,
        H0=0.02,
        save_every=16
    )

    def rhs(t, state):

        phi, velocity = state

        a, H = background(t, 1, 0.02)

        return [
            velocity,
            -3*H*velocity
            - phi*(phi**2-1)
        ]

    reference = solve_ivp(
        rhs,
        (0, 10),
        [0.2, 0.0],
        t_eval=times,
        rtol=1e-11,
        atol=1e-12,
        method="DOP853"
    )

    assert reference.success

    error = np.sqrt(
        np.mean(
            (fields[:, 0, 0]-reference.y[0])**2
        )
    )

    assert error < 1e-3


@pytest.mark.parametrize("model", [0, 1, 2, 3])
def test_cosmological_energy_balance(model):

    phi0 = gaussian_random_field(
        32, 0.25, seed=42
    )

    times, fields, diag = evolve_flrw(
        phi0,
        dx=0.25,
        dt=0.03125,
        total_time=10,
        model=model,
        H0=0.02
    )

    error = maximum_energy_balance_error(
        diag
    )

    assert error < 0.01


def test_massless_hubble_damping():

    H0 = 0.1

    phi0 = np.zeros((8, 8))

    velocity = np.ones_like(phi0)

    times, fields, diag = evolve_flrw(
        phi0,
        velocity_initial=velocity,
        dx=0.25,
        dt=0.015625,
        total_time=5,
        model=3,
        H0=H0,
        coupling=0,
        save_every=16
    )

    analytical = (
        1-np.exp(-3*H0*times)
    )/(3*H0)

    np.testing.assert_allclose(
        fields[:, 0, 0],
        analytical,
        atol=1e-4
    )


def test_temporal_convergence():

    phi0 = smooth_periodic_field(
        32, 8
    )

    solutions = []

    for dt in [
        0.0625,
        0.03125,
        0.015625
    ]:

        times, fields, diag = evolve_flrw(
            phi0,
            dx=0.25,
            dt=dt,
            total_time=4,
            save_every=100
        )

        solutions.append(
            fields[-1]
        )

    coarse_difference = np.linalg.norm(
        solutions[0]-solutions[1]
    )

    fine_difference = np.linalg.norm(
        solutions[1]-solutions[2]
    )

    order = np.log2(
        coarse_difference/fine_difference
    )

    assert 1.7 < order < 2.3


def test_invalid_time_step():

    phi0 = np.ones((16, 16))

    with pytest.raises(ValueError):

        evolve_flrw(
            phi0,
            dx=0.25,
            dt=1
        )


def test_invalid_velocity_shape():

    phi0 = np.ones((16, 16))

    velocity = np.zeros((8, 8))

    with pytest.raises(ValueError):

        evolve_flrw(
            phi0,
            velocity_initial=velocity
        )