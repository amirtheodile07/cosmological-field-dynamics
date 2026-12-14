"""
Validation of Fourier-space and real-space observables.
"""

import numpy as np
import pytest

from src.correlations import (
    power_spectrum,
    spectral_length,
    autocorrelation,
    radial_correlation
)


def test_parseval_identity():

    rng = np.random.default_rng(42)

    phi = rng.normal(size=(64, 64))

    k, power = power_spectrum(phi, 0.5)

    assert power.sum() == pytest.approx(
        np.var(phi)
    )


def test_zero_lag_correlation():

    rng = np.random.default_rng(42)

    phi = rng.normal(size=(32, 32))

    C = autocorrelation(phi)

    assert C[0, 0] == pytest.approx(
        np.var(phi)
    )


def test_single_mode_spectral_length():

    N = 64

    dx = 0.5

    L = N*dx

    x = np.arange(N)*dx

    phi = np.tile(
        np.cos(2*np.pi*x/L),
        (N, 1)
    )

    expected = L/(2*np.pi)

    assert spectral_length(
        phi, dx
    ) == pytest.approx(expected)


def test_uniform_field_spectral_length():

    phi = np.ones((32, 32))

    assert np.isnan(
        spectral_length(phi, 0.5)
    )


def test_normalized_correlation_origin():

    rng = np.random.default_rng(42)

    phi = rng.normal(size=(32, 32))

    r, C = radial_correlation(
        phi, 0.5
    )

    assert C[0] == pytest.approx(1)

    assert r[0] == pytest.approx(0)


def test_translation_invariance():

    rng = np.random.default_rng(42)

    phi = rng.normal(size=(32, 32))

    translated = np.roll(
        phi, 10, axis=0
    )

    np.testing.assert_allclose(
        autocorrelation(phi),
        autocorrelation(translated),
        atol=1e-12
    )