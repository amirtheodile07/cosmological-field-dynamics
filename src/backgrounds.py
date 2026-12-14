"""
Prescribed spatially flat FLRW cosmological backgrounds.

Author: Amir Isaac Theodile
"""

import numpy as np

from numba import njit


BACKGROUND_MODELS = {
    "minkowski": 0,
    "radiation": 1,
    "matter": 2,
    "de_sitter": 3
}


@njit
def background(t, model, H0=0.02):
    """Return the scale factor and Hubble parameter."""

    if model < 0 or model > 3:
        raise ValueError("Invalid cosmological model.")

    if H0 < 0:
        raise ValueError("H0 must be nonnegative.")

    if model == 0 or H0 == 0:
        return 1.0, 0.0

    if model == 3:
        return np.exp(H0*t), H0

    p = 0.5 if model == 1 else 2.0/3.0

    t0 = p/H0

    a = (1+t/t0)**p

    H = p/(t+t0)

    return a, H


def scale_factor(t, model="radiation", H0=0.02):
    """Return the normalized cosmological scale factor."""

    return background(
        t,
        BACKGROUND_MODELS[model],
        H0
    )[0]


def hubble_parameter(t, model="radiation", H0=0.02):
    """Return the instantaneous expansion rate."""

    return background(
        t,
        BACKGROUND_MODELS[model],
        H0
    )[1]


def physical_length(comoving_length, a):
    """Convert a comoving length into a physical length."""

    return a*np.asarray(comoving_length)


def physical_wall_density(comoving_density, a):
    """Convert comoving wall density into physical density."""

    return np.asarray(comoving_density)/a


def physical_grid_spacing(dx, a):
    """Return the physical lattice spacing."""

    return a*dx