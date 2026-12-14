"""
Example 03: Comparative scalar field dynamics
in prescribed cosmological backgrounds.

Author: Amir Isaac Theodile
"""

import numpy as np
import matplotlib.pyplot as plt

from src import (
    gaussian_random_field,
    evolve_flrw,
    geometric_wall_density,
    spectral_length,
    maximum_energy_balance_error
)

N = 128
dx = 0.25
L = N * dx
H0 = 0.02

phi0 = gaussian_random_field(
    N=N,
    dx=dx,
    seed=42
)

backgrounds = {
    "Minkowski": 0,
    "Radiation": 1,
    "Matter": 2,
    "de Sitter": 3
}

results = {}

for name, model in backgrounds.items():

    print(f"Simulating {name}...")

    times, fields, diagnostics = evolve_flrw(
        phi0,
        dx=dx,
        dt=0.03125,
        total_time=30,
        model=model,
        H0=H0,
        save_every=32
    )

    results[name] = (
        times,
        fields,
        diagnostics
    )

    print(
        "Energy balance error:",
        maximum_energy_balance_error(diagnostics)
    )


# ======================================================
# COMPARATIVE DOMAIN CONFIGURATIONS
# ======================================================

fig, axes = plt.subplots(
    2, 2,
    figsize=(12, 10),
    constrained_layout=True
)

for ax, (name, result) in zip(
    axes.flat,
    results.items()
):

    times, fields, diagnostics = result

    image = ax.imshow(
        fields[-1],
        origin="lower",
        extent=[0, L, 0, L],
        cmap="RdBu_r",
        vmin=-1.5,
        vmax=1.5
    )

    ax.set_title(
        f"{name}\n"
        f"a = {diagnostics[-1,0]:.3f}"
    )

    ax.set_xlabel("Comoving x")
    ax.set_ylabel("Comoving y")

fig.colorbar(
    image,
    ax=axes.ravel().tolist(),
    label="Scalar field"
)

fig.suptitle(
    "Nonlinear Scalar Fields Across Cosmological Backgrounds",
    fontsize=16
)


# ======================================================
# COMPARATIVE NETWORK OBSERVABLES
# ======================================================

fig2, axes2 = plt.subplots(
    1, 3,
    figsize=(16, 5)
)

for name, result in results.items():

    times, fields, diagnostics = result

    a = diagnostics[:, 0]

    density = np.array([
        geometric_wall_density(phi, dx)
        for phi in fields
    ])

    xi = np.array([
        spectral_length(phi, dx)
        for phi in fields
    ])

    axes2[0].plot(
        times,
        density,
        label=name
    )

    axes2[1].plot(
        times,
        density/a,
        label=name
    )

    axes2[2].plot(
        times,
        a*xi,
        label=name
    )

axes2[0].set_title(
    "Comoving Wall Density"
)

axes2[1].set_title(
    "Physical Wall Density"
)

axes2[2].set_title(
    "Physical Spectral Length"
)

for ax in axes2:

    ax.set_xlabel("Cosmic time")
    ax.legend()
    ax.grid(alpha=0.2)

fig2.tight_layout()

print("\nAll four simulations completed.")

plt.show()