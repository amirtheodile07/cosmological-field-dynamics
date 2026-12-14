"""
Example 02: Nonlinear scalar field evolution in FLRW.

Author: Amir Isaac Theodile
"""

import numpy as np
import matplotlib.pyplot as plt

from src import (
    gaussian_random_field,
    evolve_flrw,
    maximum_energy_balance_error,
    geometric_wall_density,
    spectral_length
)

N = 128
dx = 0.25
L = N*dx

phi0 = gaussian_random_field(
    N=N,
    dx=dx,
    seed=42
)

times, fields, diagnostics = evolve_flrw(
    phi0,
    dx=dx,
    dt=0.03125,
    total_time=30,
    model=1,
    H0=0.02,
    save_every=32
)

fig, axes = plt.subplots(
    2, 3,
    figsize=(14, 9),
    constrained_layout=True
)

for ax, target in zip(
    axes.flat,
    [0, 5, 10, 15, 20, 30]
):

    i = np.argmin(
        np.abs(times-target)
    )

    image = ax.imshow(
        fields[i],
        origin="lower",
        extent=[0, L, 0, L],
        cmap="RdBu_r",
        vmin=-1.5,
        vmax=1.5
    )

    ax.set_title(
        f"t={times[i]:.1f}, "
        f"a={diagnostics[i,0]:.3f}"
    )

    ax.set_xlabel("Comoving x")
    ax.set_ylabel("Comoving y")

fig.colorbar(
    image,
    ax=axes.ravel().tolist(),
    label="Scalar field"
)

print("Simulation completed.")

print(
    "Final wall density:",
    geometric_wall_density(fields[-1], dx)
)

print(
    "Final spectral length:",
    spectral_length(fields[-1], dx)
)

print(
    "Maximum normalized energy error:",
    maximum_energy_balance_error(diagnostics)
)

plt.show()