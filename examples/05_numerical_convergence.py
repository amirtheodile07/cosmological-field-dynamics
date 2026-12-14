"""
Example 05: Temporal and spatial numerical convergence.

Author: Amir Isaac Theodile
"""

import numpy as np
import matplotlib.pyplot as plt

from src import (
    smooth_periodic_field,
    evolve_flrw,
    rms_error,
    convergence_order,
    maximum_energy_balance_error
)

L = 16.0
T = 8.0
H0 = 0.02

# ======================================================
# TEMPORAL CONVERGENCE
# ======================================================

N = 64
dx = L/N

phi0 = smooth_periodic_field(N, L)

print("Computing temporal reference solution...")

_, reference_fields, _ = evolve_flrw(
    phi0,
    dx=dx,
    dt=0.00390625,
    total_time=T,
    model=1,
    H0=H0,
    save_every=2048
)

reference = reference_fields[-1]

time_steps = np.array([
    0.0625,
    0.03125,
    0.015625
])

time_errors = []

for dt in time_steps:

    _, fields, diagnostics = evolve_flrw(
        phi0,
        dx=dx,
        dt=dt,
        total_time=T,
        model=1,
        H0=H0,
        save_every=1024
    )

    error = rms_error(
        fields[-1],
        reference
    )

    time_errors.append(error)

    print(
        f"dt={dt:.8f} | "
        f"RMS error={error:.6e} | "
        f"Energy error="
        f"{maximum_energy_balance_error(diagnostics):.6e}"
    )

time_errors = np.array(time_errors)

time_fit = convergence_order(
    time_steps,
    time_errors
)

# ======================================================
# SPATIAL CONVERGENCE
# ======================================================

N_reference = 256
dt_fixed = 0.0078125

print("\nComputing spatial reference solution...")

_, reference_fields, _ = evolve_flrw(
    smooth_periodic_field(N_reference, L),
    dx=L/N_reference,
    dt=dt_fixed,
    total_time=T,
    model=1,
    H0=H0,
    save_every=1024
)

reference = reference_fields[-1]

grid_sizes = [32, 64, 128]

spatial_steps = []
spatial_errors = []

for N in grid_sizes:

    dx = L/N

    _, fields, diagnostics = evolve_flrw(
        smooth_periodic_field(N, L),
        dx=dx,
        dt=dt_fixed,
        total_time=T,
        model=1,
        H0=H0,
        save_every=1024
    )

    stride = N_reference//N

    sampled_reference = reference[
        ::stride,
        ::stride
    ]

    error = rms_error(
        fields[-1],
        sampled_reference
    )

    spatial_steps.append(dx)
    spatial_errors.append(error)

    print(
        f"N={N} | "
        f"dx={dx:.6f} | "
        f"RMS error={error:.6e} | "
        f"Energy error="
        f"{maximum_energy_balance_error(diagnostics):.6e}"
    )

spatial_steps = np.array(spatial_steps)
spatial_errors = np.array(spatial_errors)

space_fit = convergence_order(
    spatial_steps,
    spatial_errors
)

# ======================================================
# CONVERGENCE FIGURE
# ======================================================

fig, axes = plt.subplots(
    1, 2,
    figsize=(13, 5)
)

experiments = [
    (
        axes[0],
        time_steps,
        time_errors,
        time_fit,
        "Temporal Convergence",
        "Time step"
    ),
    (
        axes[1],
        spatial_steps,
        spatial_errors,
        space_fit,
        "Spatial Convergence",
        "Spatial spacing"
    )
]

for ax, steps, errors, fit, title, xlabel in experiments:

    ax.loglog(
        steps,
        errors,
        "o-",
        linewidth=2,
        label=f"Measured order = {fit['order']:.3f}"
    )

    reference_curve = (
        errors[0]*(steps/steps[0])**2
    )

    ax.loglog(
        steps,
        reference_curve,
        "--",
        color="gray",
        label="Second-order reference"
    )

    ax.set(
        xlabel=xlabel,
        ylabel="RMS numerical error",
        title=title
    )

    ax.legend()
    ax.grid(alpha=0.2)

fig.tight_layout()

print("\n" + "="*60)
print("NUMERICAL CONVERGENCE REPORT")
print("="*60)

print("Temporal convergence order:", time_fit["order"])
print("Spatial convergence order:", space_fit["order"])

print("Temporal R squared:", time_fit["r_squared"])
print("Spatial R squared:", space_fit["r_squared"])

print("Theoretical convergence order: 2")
print("="*60)

plt.show()
