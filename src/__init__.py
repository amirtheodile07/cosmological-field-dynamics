"""
Cosmological Field Dynamics.

Independent computational investigation of scalar
field evolution, topological defects, and
non-equilibrium dynamics in expanding backgrounds.

Author: Amir Isaac Theodile
"""

__version__ = "0.1.0"

__author__ = "Amir Isaac Theodile"

from .potentials import (
    quartic_potential,
    quartic_gradient,
    quartic_hessian,
    vacuum_mass,
    potential_barrier
)

from .solitons import (
    kink,
    antikink,
    wall_width,
    wall_tension
)

from .backgrounds import (
    background,
    scale_factor,
    hubble_parameter
)
from .integrators import (
    laplacian_2d,
    canonical_force,
    energy_densities,
    evolve_flrw
)

from .topology import (
    lattice_wall_length,
    geometric_contours,
    geometric_wall_length,
    geometric_wall_density,
    periodic_components,
    periodic_euler_characteristic,
    periodic_betti_numbers,
    domain_areas,
    characteristic_domain_length
)

from .correlations import (
    power_spectrum,
    spectral_length,
    autocorrelation,
    radial_correlation,
    correlation_length,
    structure_factor,
    fit_spectral_slope
)

from .diagnostics import (
    rms_error,
    relative_rms_error,
    energy_balance_residual,
    maximum_energy_balance_error,
    convergence_order,
    wall_resolution,
    formation_time,
    average_pressure,
    equation_of_state
)

from .initial_conditions import (
    gaussian_random_field,
    smooth_periodic_field,
    homogeneous_field,
    periodic_wall_pair,
    zero_velocity,
    circular_domain
)
