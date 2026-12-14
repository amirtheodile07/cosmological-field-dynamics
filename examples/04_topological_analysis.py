"""
Example 04: Computational topology of scalar field domains.

Author: Amir Isaac Theodile
"""

import numpy as np
import matplotlib.pyplot as plt

from src import (
    gaussian_random_field,
    evolve_flrw,
    geometric_contours,
    geometric_wall_length,
    lattice_wall_length,
    periodic_betti_numbers,
    periodic_euler_characteristic,
    domain_areas,
    characteristic_domain_length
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
    total_time=20,
    model=1,
    H0=0.02,
    save_every=32
)

phi = fields[-1]

positive = phi >= 0
negative = phi < 0

contours = geometric_contours(phi, dx)

positive_betti = periodic_betti_numbers(positive)
negative_betti = periodic_betti_numbers(negative)

positive_chi = periodic_euler_characteristic(positive)
negative_chi = periodic_euler_characteristic(negative)

positive_areas = domain_areas(positive, dx)
negative_areas = domain_areas(negative, dx)

geometric_length = geometric_wall_length(phi, dx)
lattice_length = lattice_wall_length(phi, dx)

# ======================================================
# TOPOLOGICAL VISUALIZATION
# ======================================================

fig, axes = plt.subplots(
    2, 2,
    figsize=(12, 11),
    constrained_layout=True
)

image = axes[0, 0].imshow(
    phi,
    origin="lower",
    extent=[0, L, 0, L],
    cmap="RdBu_r",
    vmin=-1.5,
    vmax=1.5
)

axes[0, 0].set_title(
    "Continuous Scalar Field"
)

fig.colorbar(
    image,
    ax=axes[0, 0],
    label="Scalar field"
)

# Binary vacuum domains

axes[0, 1].imshow(
    positive,
    origin="lower",
    extent=[0, L, 0, L],
    cmap="RdBu_r"
)

axes[0, 1].set_title(
    "Binary Vacuum Domains"
)

# Extracted domain wall contours

for contour in contours:

    axes[1, 0].plot(
        contour[:, 1],
        contour[:, 0],
        color="black",
        linewidth=1.5
    )

axes[1, 0].set(
    xlim=(0, L),
    ylim=(0, L),
    aspect="equal",
    title="Geometric Domain Wall Detection"
)

# Connected domain areas

all_areas = np.concatenate([
    positive_areas,
    negative_areas
])

if all_areas.size:

    bins = np.linspace(
        0,
        all_areas.max()*1.05,
        15
    )

    axes[1, 1].hist(
        positive_areas,
        bins=bins,
        alpha=0.6,
        label="Positive domains"
    )

    axes[1, 1].hist(
        negative_areas,
        bins=bins,
        alpha=0.6,
        label="Negative domains"
    )

    axes[1, 1].legend()

axes[1, 1].set(
    title="Connected Domain Area Distribution",
    xlabel="Comoving domain area",
    ylabel="Number of domains"
)

for ax in axes.flat[:3]:

    ax.set_xlabel("Comoving x")
    ax.set_ylabel("Comoving y")

fig.suptitle(
    "Computational Topology of Cosmological Scalar Fields",
    fontsize=16
)

# ======================================================
# NUMERICAL REPORT
# ======================================================

print("="*60)

print("COMPUTATIONAL TOPOLOGY REPORT")

print("="*60)

print("Positive Betti numbers:", positive_betti)

print("Negative Betti numbers:", negative_betti)

print("Positive Euler characteristic:", positive_chi)

print("Negative Euler characteristic:", negative_chi)

print("Geometric wall length:", geometric_length)

print("Lattice wall length:", lattice_length)

if geometric_length > 0:

    print(
        "Lattice-to-geometric ratio:",
        lattice_length/geometric_length
    )

print(
    "Positive characteristic domain length:",
    characteristic_domain_length(positive, dx)
)

print(
    "Negative characteristic domain length:",
    characteristic_domain_length(negative, dx)
)

print("="*60)

plt.show()