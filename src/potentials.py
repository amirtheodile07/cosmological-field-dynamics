"""
Scalar field potentials and their analytical derivatives.

This module implements symmetry-breaking and
time-dependent scalar field potentials.

Author: Amir Isaac Theodile
"""

import numpy as np


def quartic_potential(phi, coupling=1.0, vev=1.0):
    """Symmetry-breaking quartic scalar potential."""

    phi = np.asarray(phi)

    return coupling / 4 * (phi**2 - vev**2)**2


def quartic_gradient(phi, coupling=1.0, vev=1.0):
    """First derivative of the quartic potential."""

    phi = np.asarray(phi)

    return coupling * phi * (phi**2 - vev**2)


def quartic_hessian(phi, coupling=1.0, vev=1.0):
    """Second derivative of the quartic potential."""

    phi = np.asarray(phi)

    return coupling * (3*phi**2 - vev**2)


def vacuum_mass(coupling=1.0, vev=1.0):
    """Scalar excitation mass near either vacuum."""

    if coupling <= 0 or vev <= 0:
        raise ValueError("Coupling and VEV must be positive.")

    return np.sqrt(2*coupling*vev**2)


def potential_barrier(coupling=1.0, vev=1.0):
    """Potential difference between origin and vacuum."""

    return coupling * vev**4 / 4


def vacuum_states(vev=1.0):
    """Return the two degenerate symmetry-breaking vacua."""

    return np.array([-vev, vev])


def quench_mass_squared(t, tau_q, m0=1.0):
    """Finite-duration linear mass-squared quench."""

    if tau_q <= 0:
        raise ValueError("Quench time must be positive.")

    return -m0**2 * np.clip(t/tau_q, -1, 1)


def quench_potential(phi, t, tau_q, coupling=1.0, m0=1.0):
    """Time-dependent quartic potential."""

    m2 = quench_mass_squared(t, tau_q, m0)

    return 0.5*m2*phi**2 + coupling/4*phi**4


def quench_gradient(phi, t, tau_q, coupling=1.0, m0=1.0):
    """Field derivative of the time-dependent potential."""

    m2 = quench_mass_squared(t, tau_q, m0)

    return m2*phi + coupling*phi**3
