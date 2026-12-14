"""
Analytical scalar field solitons and domain walls.

Author: Amir Isaac Theodile
"""

import numpy as np

from .potentials import quartic_potential


def wall_width(coupling=1.0, vev=1.0):
    """Characteristic static kink width."""

    if coupling <= 0 or vev <= 0:
        raise ValueError("Coupling and VEV must be positive.")

    return np.sqrt(2)/(vev*np.sqrt(coupling))


def kink(x, center=0.0, coupling=1.0, vev=1.0):
    """Static analytical kink solution."""

    delta = wall_width(coupling, vev)

    return vev*np.tanh((np.asarray(x)-center)/delta)


def antikink(x, center=0.0, coupling=1.0, vev=1.0):
    """Static analytical antikink solution."""

    return -kink(x, center, coupling, vev)


def kink_gradient(x, center=0.0, coupling=1.0, vev=1.0):
    """Analytical spatial derivative of a kink."""

    delta = wall_width(coupling, vev)

    z = (np.asarray(x)-center)/delta

    return vev/delta * (1-np.tanh(z)**2)


def wall_tension(coupling=1.0, vev=1.0):
    """Analytical energy per unit wall area."""

    return 2*np.sqrt(2*coupling)*vev**3/3


def kink_energy_density(
    x,
    center=0.0,
    coupling=1.0,
    vev=1.0
):
    """Local energy density of a static kink."""

    phi = kink(x, center, coupling, vev)

    gradient = kink_gradient(
        x, center, coupling, vev
    )

    return (
        0.5*gradient**2
        + quartic_potential(phi, coupling, vev)
    )


def boosted_kink(
    x,
    t,
    velocity,
    center=0.0,
    coupling=1.0,
    vev=1.0
):
    """Lorentz-boosted kink in Minkowski spacetime."""

    if abs(velocity) >= 1:
        raise ValueError("Velocity must satisfy |u| < 1.")

    gamma = 1/np.sqrt(1-velocity**2)

    coordinate = gamma*(
        np.asarray(x)-center-velocity*t
    )

    return kink(coordinate, 0.0, coupling, vev)


def topological_charge(phi, vev=1.0):
    """Boundary-based topological charge in one dimension."""

    phi = np.asarray(phi)

    return (phi[-1]-phi[0])/(2*vev)