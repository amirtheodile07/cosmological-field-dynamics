"""
Example 01: Analytical scalar field domain wall.

Author: Amir Isaac Theodile
"""

import numpy as np
import matplotlib.pyplot as plt

from scipy.integrate import simpson

from src import (
    kink,
    antikink,
    wall_tension,
    wall_width
)

from src.solitons import kink_energy_density

x = np.linspace(-15, 15, 4001)

phi = kink(x)

anti = antikink(x)

rho = kink_energy_density(x)

numerical_tension = simpson(rho, x=x)

analytical_tension = wall_tension()

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

axes[0].plot(x, phi, label="Kink")
axes[0].plot(x, anti, "--", label="Antikink")

axes[0].set(
    xlabel="Spatial coordinate",
    ylabel="Scalar field",
    title="Analytical Topological Solitons"
)

axes[0].legend()

axes[1].plot(x, rho)

axes[1].set(
    xlabel="Spatial coordinate",
    ylabel="Energy density",
    title="Localized Domain Wall Energy"
)

fig.tight_layout()

print("Wall width:", wall_width())

print("Analytical tension:", analytical_tension)

print("Numerical tension:", numerical_tension)

print(
    "Relative error:",
    abs(numerical_tension - analytical_tension)
    / analytical_tension
)

plt.show()