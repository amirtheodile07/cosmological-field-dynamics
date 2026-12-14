"""
Reproducible scalar field initial configurations.

Author: Amir Isaac Theodile
"""

import numpy as np

from scipy.ndimage import gaussian_filter

from .solitons import wall_width


def gaussian_random_field(
    N,
    dx,
    seed=42,
    amplitude=0.02,
    correlation_scale=1.0
):
    """Periodic Gaussian-smoothed random field."""

    if N < 3 or dx <= 0:
        raise ValueError("Invalid grid parameters.")

    if amplitude < 0 or correlation_scale < 0:
        raise ValueError("Invalid fluctuation parameters.")

    rng = np.random.default_rng(seed)

    noise = rng.normal(size=(N, N))

    phi = gaussian_filter(
        noise,
        sigma=correlation_scale/dx,
        mode="wrap"
    )

    phi -= phi.mean()

    sigma = phi.std()

    if sigma <= 1e-15:
        raise ValueError("Initial field variance is too small.")

    return amplitude*phi/sigma


def smooth_periodic_field(
    N,
    L,
    amplitude=0.03
):
    """Analytical periodic field for convergence tests."""

    x = np.arange(N)*L/N

    X, Y = np.meshgrid(x, x)

    return amplitude*(
        np.cos(2*np.pi*X/L)
        + 0.6*np.sin(4*np.pi*Y/L)
        + 0.4*np.cos(2*np.pi*(X+Y)/L)
    )


def homogeneous_field(N, value=0.2):
    """Spatially uniform scalar field."""

    return np.full(
        (N, N),
        value,
        dtype=float
    )


def periodic_wall_pair(
    N,
    L,
    coupling=1.0,
    vev=1.0
):
    """Smooth periodic configuration containing two walls."""

    x = np.arange(N)*L/N

    delta = wall_width(coupling, vev)

    profile = vev*np.tanh(
        L/(2*np.pi*delta)
        * np.sin(2*np.pi*x/L)
    )

    return np.tile(
        profile,
        (N, 1)
    )


def zero_velocity(phi):
    """Vanishing initial scalar field velocity."""

    return np.zeros_like(
        phi,
        dtype=float
    )


def circular_domain(
    N,
    L,
    radius,
    coupling=1.0,
    vev=1.0
):
    """Circular positive-vacuum domain in negative vacuum."""

    if not 0 < radius < L/2:
        raise ValueError("Radius must lie inside the box.")

    x = np.arange(N)*L/N-L/2

    X, Y = np.meshgrid(x, x)

    r = np.hypot(X, Y)

    delta = wall_width(coupling, vev)

    return vev*np.tanh(
        (radius-r)/delta
    )