"""
Numerical verification and cosmological diagnostics.

Author: Amir Isaac Theodile
"""

import numpy as np

from scipy.stats import linregress


def rms_error(numerical, reference):
    """Root-mean-square difference between numerical arrays."""

    numerical = np.asarray(numerical, dtype=float)

    reference = np.asarray(reference, dtype=float)

    if numerical.shape != reference.shape:
        raise ValueError("Array shapes must agree.")

    return np.sqrt(
        np.mean((numerical-reference)**2)
    )


def relative_rms_error(numerical, reference):
    """RMS error normalized by reference RMS."""

    denominator = np.sqrt(
        np.mean(np.asarray(reference)**2)
    )

    if denominator <= 1e-20:
        return np.nan

    return rms_error(
        numerical,
        reference
    )/denominator


def energy_balance_residual(diagnostics):
    """Return FLRW physical energy-balance residual."""

    diagnostics = np.asarray(diagnostics)

    rho = diagnostics[:, 5]

    integrated_loss = diagnostics[:, 6]

    return rho-rho[0]+integrated_loss


def maximum_energy_balance_error(diagnostics):
    """Maximum normalized FLRW energy-balance residual."""

    diagnostics = np.asarray(diagnostics)

    if diagnostics.shape[1] >= 8:

        residual = np.max(
            diagnostics[:, 7]
        )

    else:

        residual = np.max(
            np.abs(
                energy_balance_residual(diagnostics)
            )
        )

    rho_initial = abs(diagnostics[0, 5])

    if rho_initial <= 1e-20:
        return np.nan

    return residual/rho_initial


def convergence_order(step_sizes, errors):
    """Estimate effective log-log convergence order."""

    step_sizes = np.asarray(
        step_sizes, dtype=float
    )

    errors = np.asarray(
        errors, dtype=float
    )

    valid = (
        (step_sizes > 0)
        & (errors > 0)
        & np.isfinite(step_sizes)
        & np.isfinite(errors)
    )

    if valid.sum() < 3:
        raise ValueError("At least three valid points required.")

    fit = linregress(
        np.log(step_sizes[valid]),
        np.log(errors[valid])
    )

    return {
        "order": fit.slope,
        "standard_error": fit.stderr,
        "r_squared": fit.rvalue**2
    }


def wall_resolution(
    dx,
    a,
    coupling=1.0,
    vev=1.0
):
    """Physical grid spacings per static kink width."""

    delta = np.sqrt(2)/(vev*np.sqrt(coupling))

    return delta/(a*dx)


def formation_time(
    times,
    fields,
    threshold=0.5
):
    """First sampled time above a field RMS threshold."""

    times = np.asarray(times)

    rms = np.sqrt(
        np.mean(
            np.asarray(fields, dtype=float)**2,
            axis=(1, 2)
        )
    )

    indices = np.flatnonzero(
        rms >= threshold
    )

    if indices.size == 0:
        return np.nan

    return times[indices[0]]


def average_pressure(diagnostics):
    """Mean spatial pressure of the planar FLRW field."""

    diagnostics = np.asarray(diagnostics)

    K = diagnostics[:, 2]
    G = diagnostics[:, 3]
    U = diagnostics[:, 4]

    return K-G/3-U


def equation_of_state(diagnostics):
    """Return the averaged pressure-to-density ratio."""

    pressure = average_pressure(diagnostics)

    rho = np.asarray(diagnostics)[:, 5]

    return np.divide(
        pressure,
        rho,
        out=np.full_like(rho, np.nan, dtype=float),
        where=np.abs(rho) > 1e-20
    )