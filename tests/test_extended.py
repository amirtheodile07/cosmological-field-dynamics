"""
Extended scientific verification and edge-case tests.

Author: Amir Isaac Theodile
"""

import numpy as np
import pytest

from src.potentials import (
    vacuum_mass,
    vacuum_states,
    quench_potential,
    quench_gradient
)

from src.solitons import wall_width

from src.backgrounds import (
    background,
    scale_factor,
    hubble_parameter
)

from src.correlations import (
    radial_correlation,
    correlation_length,
    structure_factor,
    fit_spectral_slope
)

from src.initial_conditions import (
    gaussian_random_field,
    circular_domain
)

from src.topology import (
    lattice_wall_length,
    characteristic_domain_length
)

from src.diagnostics import (
    rms_error,
    relative_rms_error,
    convergence_order,
    maximum_energy_balance_error,
    energy_balance_residual
)

from src.integrators import evolve_flrw


# ======================================================
# SCALAR FIELD POTENTIALS
# ======================================================

def test_invalid_vacuum_mass():

    with pytest.raises(ValueError):
        vacuum_mass(coupling=-1)


def test_vacuum_states():

    np.testing.assert_allclose(
        vacuum_states(2),
        [-2, 2]
    )


def test_quench_potential_at_critical_point():

    phi = 2.0

    assert quench_potential(
        phi, 0, 5
    ) == pytest.approx(4.0)


def test_quench_analytical_gradient():

    phi = np.linspace(-2, 2, 100)

    h = 1e-5

    numerical = (
        quench_potential(phi+h, 2, 5)
        - quench_potential(phi-h, 2, 5)
    )/(2*h)

    np.testing.assert_allclose(
        numerical,
        quench_gradient(phi, 2, 5),
        atol=1e-7
    )


def test_invalid_wall_width():

    with pytest.raises(ValueError):
        wall_width(coupling=0)


# ======================================================
# COSMOLOGICAL BACKGROUNDS
# ======================================================

def test_invalid_background():

    with pytest.raises(ValueError):
        background(1.0, 10, 0.02)


def test_negative_hubble_parameter():

    with pytest.raises(ValueError):
        background(1.0, 1, -0.02)


def test_zero_expansion_limit():

    assert background(
        10.0, 1, 0
    ) == (1.0, 0.0)


def test_named_scale_factor():

    assert scale_factor(
        10, "radiation", 0.02
    ) == pytest.approx(np.sqrt(1.4))


def test_named_hubble_parameter():

    assert hubble_parameter(
        10, "de_sitter", 0.02
    ) == pytest.approx(0.02)


# ======================================================
# SPATIAL CORRELATION FUNCTIONS
# ======================================================

def test_uniform_normalized_correlation():

    r, C = radial_correlation(
        np.ones((32, 32)),
        0.25
    )

    assert np.isnan(C).all()


def test_uniform_correlation_length():

    xi = correlation_length(
        np.ones((32, 32)),
        0.25
    )

    assert np.isnan(xi)


def test_single_mode_correlation_length():

    N = 64
    dx = 0.5

    x = np.arange(N)*dx

    phi = np.tile(
        np.cos(2*np.pi*x/(N*dx)),
        (N, 1)
    )

    xi = correlation_length(phi, dx)

    assert np.isfinite(xi)
    assert 0 < xi < N*dx/2


def test_structure_factor():

    rng = np.random.default_rng(42)

    phi = rng.normal(size=(32, 32))

    k, S, count = structure_factor(
        phi, 0.25
    )

    assert len(k) == len(S) == len(count)

    assert np.all(
        S[np.isfinite(S)] >= 0
    )


def test_porod_reference_slope():

    k = np.geomspace(1, 100, 50)

    S = k**(-3)

    result = fit_spectral_slope(
        k, S, 1, 100
    )

    assert result["slope"] == pytest.approx(-3)

    assert result["r_squared"] == pytest.approx(1)


def test_insufficient_spectral_bins():

    k = np.array([1.0, 2.0, 3.0])

    S = k**(-3)

    result = fit_spectral_slope(
        k, S, 1, 3
    )

    assert np.isnan(result["slope"])


# ======================================================
# INITIAL CONDITIONS
# ======================================================

def test_negative_initial_amplitude():

    with pytest.raises(ValueError):
        gaussian_random_field(
            32, 0.25, amplitude=-1
        )


def test_circular_domain():

    phi = circular_domain(
        N=128,
        L=32,
        radius=8
    )

    assert phi.shape == (128, 128)

    assert phi[64, 64] > 0

    assert phi[0, 0] < 0


def test_invalid_circular_radius():

    with pytest.raises(ValueError):
        circular_domain(32, 16, 20)


# ======================================================
# COMPUTATIONAL TOPOLOGY
# ======================================================

def test_nonperiodic_wall_length():

    phi = np.ones((32, 32))

    phi[:, :16] = -1

    length = lattice_wall_length(
        phi,
        0.5,
        periodic=False
    )

    assert length == pytest.approx(16)


def test_empty_domain_length():

    mask = np.zeros((32, 32), dtype=bool)

    assert np.isnan(
        characteristic_domain_length(
            mask, 0.25
        )
    )


def test_single_domain_characteristic_length():

    mask = np.zeros((32, 32), dtype=bool)

    mask[5:15, 5:15] = True

    length = characteristic_domain_length(
        mask, 0.5
    )

    assert length == pytest.approx(5)


# ======================================================
# NUMERICAL DIAGNOSTICS
# ======================================================

def test_rms_shape_mismatch():

    with pytest.raises(ValueError):
        rms_error(
            np.ones(5),
            np.ones(10)
        )


def test_zero_reference_rms():

    assert np.isnan(
        relative_rms_error(
            np.ones(5),
            np.zeros(5)
        )
    )


def test_insufficient_convergence_data():

    with pytest.raises(ValueError):
        convergence_order(
            [0.1, 0.05],
            [0.01, 0.0025]
        )


def test_zero_initial_energy():

    diagnostics = np.zeros((3, 8))

    assert np.isnan(
        maximum_energy_balance_error(
            diagnostics
        )
    )


def test_legacy_energy_diagnostics():

    diagnostics = np.zeros((3, 7))

    diagnostics[:, 5] = [1, 0.9, 0.8]

    diagnostics[:, 6] = [0, 0.1, 0.2]

    assert maximum_energy_balance_error(
        diagnostics
    ) == pytest.approx(0)


# ======================================================
# SOLVER INPUT VALIDATION
# ======================================================

def test_invalid_field_dimensions():

    with pytest.raises(ValueError):
        evolve_flrw(np.ones(32))


def test_invalid_small_grid():

    with pytest.raises(ValueError):
        evolve_flrw(np.ones((2, 2)))


def test_nonfinite_initial_field():

    phi = np.ones((16, 16))

    phi[0, 0] = np.nan

    with pytest.raises(ValueError):
        evolve_flrw(phi)


def test_nonfinite_initial_velocity():

    phi = np.ones((16, 16))

    velocity = np.zeros_like(phi)

    velocity[0, 0] = np.inf

    with pytest.raises(ValueError):
        evolve_flrw(
            phi,
            velocity_initial=velocity
        )


def test_negative_grid_spacing():

    with pytest.raises(ValueError):
        evolve_flrw(
            np.ones((16, 16)),
            dx=-1
        )


def test_invalid_solver_background():

    with pytest.raises(ValueError):
        evolve_flrw(
            np.ones((16, 16)),
            model=10
        )


def test_invalid_physical_parameters():

    with pytest.raises(ValueError):
        evolve_flrw(
            np.ones((16, 16)),
            coupling=-1
        )


def test_invalid_sampling_interval():

    with pytest.raises(ValueError):
        evolve_flrw(
            np.ones((16, 16)),
            save_every=0
        )


def test_noninteger_sampling_interval():

    with pytest.raises(ValueError):
        evolve_flrw(
            np.ones((16, 16)),
            save_every=1.5
        )