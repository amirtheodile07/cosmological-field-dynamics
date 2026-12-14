"""
Numerical integrators for nonlinear scalar field dynamics.

Implements canonical kick-drift-kick evolution in
prescribed FLRW backgrounds with periodic boundaries.

Author: Amir Isaac Theodile
"""

import numpy as np

from numba import njit

from .backgrounds import background


@njit
def laplacian_2d(phi, dx):
    """Periodic five-point spatial Laplacian."""

    ny, nx = phi.shape

    result = np.empty_like(phi)

    for i in range(ny):
        for j in range(nx):

            result[i, j] = (
                phi[(i+1) % ny, j]
                + phi[(i-1) % ny, j]
                + phi[i, (j+1) % nx]
                + phi[i, (j-1) % nx]
                - 4*phi[i, j]
            ) / dx**2

    return result


@njit
def canonical_force(
    phi,
    dx,
    a,
    coupling=1.0,
    vev=1.0
):
    """Time derivative of canonical field momentum."""

    return (
        a*laplacian_2d(phi, dx)
        - a**3*coupling*phi*(phi**2-vev**2)
    )


@njit
def energy_densities(
    phi,
    momentum,
    dx,
    a,
    coupling=1.0,
    vev=1.0
):
    """Mean physical kinetic, gradient and potential energy."""

    ny, nx = phi.shape

    kinetic = 0.0
    gradient = 0.0
    potential = 0.0

    for i in range(ny):
        for j in range(nx):

            p = phi[i, j]

            velocity = momentum[i, j]/a**3

            kinetic += 0.5*velocity**2

            gradient += 0.5*(
                (phi[(i+1) % ny, j]-p)**2
                + (phi[i, (j+1) % nx]-p)**2
            ) / (a*dx)**2

            potential += (
                coupling/4*(p*p-vev*vev)**2
            )

    return (
        kinetic/phi.size,
        gradient/phi.size,
        potential/phi.size
    )


@njit
def _evolve_flrw(
    phi_initial,
    velocity_initial,
    dx,
    dt_requested,
    total_time,
    model,
    H0,
    coupling,
    vev,
    save_every
):

    phi = phi_initial.copy()

    a, H = background(0.0, model, H0)

    momentum = a**3*velocity_initial.copy()

    steps = int(
        np.ceil(total_time/dt_requested)
    )

    dt = total_time/steps

    count_max = steps//save_every + 2

    times = np.zeros(count_max)

    fields = np.zeros(
        (
            count_max,
            phi.shape[0],
            phi.shape[1]
        ),
        dtype=np.float64
    )

    diagnostics = np.zeros((count_max, 8))

    K, G, U = energy_densities(
        phi, momentum, dx, a,
        coupling, vev
    )

    rho_initial = K+G+U

    integrated_loss = 0.0

    maximum_residual = 0.0

    loss_rate = 6*H*K + 2*H*G

    fields[0] = phi

    diagnostics[0] = np.array([
        a, H, K, G, U,
        K+G+U,
        integrated_loss,
        maximum_residual
    ])

    count = 1

    for step in range(1, steps+1):

        t_old = (step-1)*dt

        t_new = step*dt

        t_mid = t_old + dt/2

        a_old, _ = background(
            t_old, model, H0
        )

        a_mid, _ = background(
            t_mid, model, H0
        )

        a_new, H_new = background(
            t_new, model, H0
        )

        # First momentum kick

        momentum += (
            dt/2 * canonical_force(
                phi,
                dx,
                a_old,
                coupling,
                vev
            )
        )

        # Field drift

        phi += dt*momentum/a_mid**3

        # Second momentum kick

        momentum += (
            dt/2 * canonical_force(
                phi,
                dx,
                a_new,
                coupling,
                vev
            )
        )

        # Energy diagnostics at every step

        K, G, U = energy_densities(
            phi,
            momentum,
            dx,
            a_new,
            coupling,
            vev
        )

        new_loss_rate = (
            6*H_new*K + 2*H_new*G
        )

        integrated_loss += (
            dt/2*(loss_rate+new_loss_rate)
        )

        loss_rate = new_loss_rate

        residual = abs(
            K+G+U-rho_initial+integrated_loss
        )

        maximum_residual = max(
            maximum_residual,
            residual
        )

        if step % save_every == 0 or step == steps:

            times[count] = t_new

            fields[count] = phi

            diagnostics[count] = np.array([
                a_new,
                H_new,
                K,
                G,
                U,
                K+G+U,
                integrated_loss,
                maximum_residual
            ])

            count += 1

    return (
        times[:count],
        fields[:count],
        diagnostics[:count]
    )


def evolve_flrw(
    phi_initial,
    velocity_initial=None,
    dx=0.25,
    dt=0.03125,
    total_time=20.0,
    model=1,
    H0=0.02,
    coupling=1.0,
    vev=1.0,
    save_every=32
):
    """
    Evolve a classical scalar field in prescribed FLRW.

    Models:
        0 = Minkowski
        1 = Radiation
        2 = Matter
        3 = de Sitter

    Returns
    -------
    times : ndarray
    fields : ndarray
    diagnostics : ndarray

    Diagnostic columns:
        a, H, K, G, U, rho, integrated_loss,
        maximum_absolute_balance_residual
    """

    phi = np.ascontiguousarray(
        phi_initial,
        dtype=np.float64
    )

    if phi.ndim != 2:
        raise ValueError("Expected a two-dimensional field.")

    if min(phi.shape) < 3:
        raise ValueError("Grid dimensions must exceed two.")

    if not np.isfinite(phi).all():
        raise ValueError("Initial field must be finite.")

    if velocity_initial is None:
        velocity = np.zeros_like(phi)
    else:
        velocity = np.ascontiguousarray(
            velocity_initial,
            dtype=np.float64
        )

    if velocity.shape != phi.shape:
        raise ValueError("Field and velocity shapes differ.")

    if not np.isfinite(velocity).all():
        raise ValueError("Initial velocity must be finite.")

    if dx <= 0 or dt <= 0 or total_time <= 0:
        raise ValueError("Invalid numerical parameters.")

    if dt/dx > 0.4:
        raise ValueError("Time step exceeds conservative grid limit.")

    if model not in (0, 1, 2, 3):
        raise ValueError("Unknown background model.")

    if H0 < 0 or coupling < 0 or vev <= 0:
        raise ValueError("Invalid physical parameters.")

    if not isinstance(save_every, (int, np.integer)):
        raise ValueError("save_every must be an integer.")

    if save_every < 1:
        raise ValueError("save_every must be positive.")

    result = _evolve_flrw(
        phi,
        velocity,
        dx,
        dt,
        total_time,
        model,
        H0,
        coupling,
        vev,
        save_every
    )

    if not all(np.isfinite(x).all() for x in result):
        raise FloatingPointError(
            "Nonfinite values encountered during evolution."
        )

    return result