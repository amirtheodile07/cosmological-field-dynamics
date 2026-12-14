"""
Spatial correlations and Fourier-space observables.

Author: Amir Isaac Theodile
"""

import numpy as np

from scipy.stats import linregress


def power_spectrum(phi, dx):
    """Return Fourier wavenumbers and normalized power."""

    field = np.asarray(phi, dtype=float)

    field = field-field.mean()

    power = (
        np.abs(np.fft.fft2(field))**2
        / field.size**2
    )

    ny, nx = field.shape

    ky = 2*np.pi*np.fft.fftfreq(
        ny, d=dx
    )

    kx = 2*np.pi*np.fft.fftfreq(
        nx, d=dx
    )

    k = np.hypot(
        ky[:, None],
        kx[None, :]
    )

    power[0, 0] = 0.0

    return k, power


def spectral_length(phi, dx):
    """Inverse first spectral moment."""

    k, power = power_spectrum(phi, dx)

    denominator = np.sum(k*power)

    if denominator <= 1e-20:
        return np.nan

    return power.sum()/denominator


def autocorrelation(phi):
    """Connected periodic two-point autocorrelation."""

    field = np.asarray(phi, dtype=float)

    field = field-field.mean()

    transform = np.fft.fft2(field)

    return (
        np.fft.ifft2(
            np.abs(transform)**2
        ).real/field.size
    )


def radial_average(values, radii, edges):
    """Average lattice quantities within radial bins."""

    counts = np.histogram(
        radii.ravel(),
        bins=edges
    )[0]

    sums = np.histogram(
        radii.ravel(),
        bins=edges,
        weights=values.ravel()
    )[0]

    radius_sum = np.histogram(
        radii.ravel(),
        bins=edges,
        weights=radii.ravel()
    )[0]

    centers = np.divide(
        radius_sum,
        counts,
        out=(edges[:-1]+edges[1:])/2,
        where=counts > 0
    )

    averages = np.divide(
        sums,
        counts,
        out=np.full(len(counts), np.nan),
        where=counts > 0
    )

    return centers, averages, counts


def radial_correlation(phi, dx, normalize=True):
    """Radially averaged periodic correlation function."""

    C = autocorrelation(phi)

    ny, nx = C.shape

    yy = np.minimum(
        np.arange(ny),
        ny-np.arange(ny)
    )*dx

    xx = np.minimum(
        np.arange(nx),
        nx-np.arange(nx)
    )*dx

    radii = np.hypot(
        yy[:, None],
        xx[None, :]
    )

    edges = np.arange(
        0,
        min(nx, ny)*dx/2+dx/2,
        dx
    )

    r, values, count = radial_average(
        C,
        radii,
        edges
    )

    if normalize:

        if C[0, 0] <= 1e-20:

            values[:] = np.nan

        else:

            values /= C[0, 0]

    return r, values


def correlation_length(phi, dx, target=np.exp(-1)):
    """First crossing of a normalized correlation threshold."""

    r, C = radial_correlation(phi, dx)

    valid = np.isfinite(C)

    r = r[valid]
    C = C[valid]

    for i in range(1, len(C)):

        if C[i] <= target < C[i-1]:

            return (
                r[i-1]
                + (r[i]-r[i-1])
                * (target-C[i-1])
                / (C[i]-C[i-1])
            )

    return np.nan


def structure_factor(phi, dx):
    """Radially averaged two-dimensional structure factor."""

    k, power = power_spectrum(phi, dx)

    ny, nx = phi.shape

    area = nx*ny*dx**2

    dk = 2*np.pi/(max(nx, ny)*dx)

    edges = np.arange(
        0,
        np.pi/dx+dk,
        dk
    )

    return radial_average(
        area*power,
        k,
        edges
    )


def fit_spectral_slope(
    k,
    S,
    k_min,
    k_max,
    minimum_bins=4
):
    """Fit an exploratory power-law spectral slope."""

    k = np.asarray(k)
    S = np.asarray(S)

    valid = (
        (k >= k_min)
        & (k <= k_max)
        & (k > 0)
        & (S > 0)
        & np.isfinite(S)
    )

    if valid.sum() < minimum_bins:

        return {
            "slope": np.nan,
            "standard_error": np.nan,
            "r_squared": np.nan,
            "samples": int(valid.sum())
        }

    fit = linregress(
        np.log(k[valid]),
        np.log(S[valid])
    )

    return {
        "slope": fit.slope,
        "standard_error": fit.stderr,
        "r_squared": fit.rvalue**2,
        "samples": int(valid.sum())
    }