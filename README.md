# Cosmological Field Dynamics

### Non-Equilibrium Scalar Field Dynamics and Topological Defect Formation in Expanding Cosmological Backgrounds

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Scientific Tests](https://github.com/amirtheodile07/cosmological-field-dynamics/actions/workflows/tests.yml/badge.svg)](https://github.com/amirtheodile07/cosmological-field-dynamics/actions/workflows/tests.yml)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Amir Isaac Theodile**

Applied Physics | Binghamton University, SUNY

---

## Overview

An independent computational physics investigation of nonlinear
classical scalar fields, spontaneous symmetry breaking, topological
solitons, non-equilibrium phase transitions, and defect formation
in prescribed cosmological backgrounds.

The computational framework integrates:

- Classical and relativistic field theory
- Nonlinear partial differential equations
- Finite-difference numerical methods
- Canonical time integration
- Computational topology
- Fourier-space statistical analysis
- Stochastic ensemble simulations
- Scientific software verification

![Cosmological Field Dynamics](figures/44_cosmological_domain_networks.png)

---

## Scientific Manuscript

**Non-Equilibrium Scalar Field Dynamics and Topological Defect
Formation in Expanding Cosmological Backgrounds**

[Read the full scientific manuscript](manuscript/cosmological_field_dynamics_manuscript.pdf)

[View the LaTeX source](manuscript/)

The manuscript contains theoretical derivations, analytical
benchmarks, computational methods, numerical experiments,
statistical results, mathematical appendices, and references.

This independent technical manuscript has not undergone
journal peer review.

---

## Theoretical Framework

The scalar field is governed by a quartic double-well potential.

$$
V(\phi)=\frac{\lambda}{4}(\phi^2-v^2)^2
$$

The governing equation in a spatially flat FLRW spacetime is

$$
\ddot{\phi}+3H\dot{\phi}
-\frac{\nabla^2\phi}{a^2}
+\lambda\phi(\phi^2-v^2)=0.
$$

The numerical implementation introduces canonical momentum

$$
P=a^3\dot{\phi},
$$

giving the first-order evolution equations

$$
\dot{\phi}=\frac{P}{a^3},
$$

$$
\dot{P}=a\nabla^2\phi-a^3V'(\phi).
$$

![Scalar Potential](figures/01_double_well_potential.png)

---

## Analytical Topological Solitons

The quartic scalar field theory supports analytical kink and
antikink configurations interpolating between disconnected vacua.

$$
\phi_K(x)=v\tanh\left(\frac{x-x_0}{\delta_w}\right)
$$

$$
\delta_w=\frac{\sqrt{2}}{\sqrt{\lambda}v}
$$

$$
\sigma_w=\frac{2\sqrt{2\lambda}}{3}v^3
$$

| Analytical benchmark | Normalized value |
|---|---:|
| Vacuum magnitude | 1 |
| Potential barrier | 0.250000 |
| Vacuum mass | 1.414214 |
| Wall width | 1.414214 |
| Static wall tension | 0.942809 |
| Shape-mode frequency | 1.224745 |

![Kink and Antikink](figures/03_kink_antikink_profiles.png)

![Kink Stability Spectrum](figures/15_kink_stability_spectrum.png)

---

## Nonlinear Soliton Dynamics

Numerical experiments investigate kink-antikink interactions,
relativistic motion, internal field oscillations, and candidate
scattering regimes.

![Nonlinear Field Evolution](figures/12_kink_antikink_spacetime.png)

The experiments investigate established nonlinear soliton physics
without claiming a fully resolved resonance hierarchy.

---

## Non-Equilibrium Phase Transitions

Finite-rate symmetry-breaking quenches are compared against
relativistic mean-field Kibble-Zurek reference behavior.

| Observable | Measured exponent |
|---|---:|
| Refined spectral length | 0.2931 ± 0.0379 |
| Refined lattice wall density | -0.3220 ± 0.0306 |
| Geometric wall density | -0.3197 ± 0.0299 |

![Quench Scaling](figures/33_scaling_resolution_comparison.png)

The results are broadly compatible with mean-field reference
scaling within the investigated parameter range but do not
establish universal critical exponents.

---

## Computational Topology

The numerical framework implements:

- Periodic connected-component analysis
- Marching-squares contour reconstruction
- Lattice-based domain wall detection
- Euler characteristics
- Betti numbers
- Connected-domain area distributions
- Geometric defect-density measurements

The computational domain possesses periodic toroidal topology.

$$
\chi=\beta_0-\beta_1+\beta_2
$$

![Geometric Scaling](figures/39_geometric_scaling_comparison.png)

---

## Cosmological Expansion

Four prescribed background histories are investigated.

| Background | Scale factor |
|---|---|
| Minkowski | Constant |
| Radiation domination | Square-root expansion |
| Matter domination | Two-thirds power-law expansion |
| de Sitter | Exponential expansion |

Physical and comoving observables are related by

$$
D_{\mathrm{phys}}=\frac{D_{\mathrm{com}}}{a}
$$

$$
\xi_{\mathrm{phys}}=a\xi_{\mathrm{com}}
$$

![Cosmological Domain Networks](figures/44_cosmological_domain_networks.png)

---

## Statistical Ensembles

The cosmological parameter investigation contains 50 simulations
across ten parameter configurations.

The ensemble examines sensitivity to background expansion,
initial Hubble parameter, initial fluctuation amplitude,
initial correlation scale, and stochastic realizations.

| Background | Physical wall density | Physical spectral length |
|---|---:|---:|
| Minkowski | 0.04763 ± 0.01120 | 1.56515 ± 0.20935 |
| Radiation | 0.04671 ± 0.00347 | 4.17437 ± 0.22778 |
| Matter | 0.04504 ± 0.00271 | 4.38014 ± 0.22712 |
| de Sitter | 0.03521 ± 0.00204 | 5.52914 ± 0.19630 |

Uncertainties represent standard errors of the mean over five
realizations per baseline configuration.

![Ensemble Parameter Sensitivity](figures/53_ensemble_parameter_sensitivity.png)

---

## Numerical Verification

| Verification metric | Result |
|---|---:|
| Temporal convergence order | 2.045114 |
| Spatial convergence order | 2.239838 |
| Temporal regression R-squared | 0.999947 |
| Spatial regression R-squared | 0.999325 |
| Cosmological ensemble simulations | 50 |
| Finite-volume pilot simulations | 9 |
| Final notebook validation checks | 7/7 passed |

![Numerical Convergence](figures/54_full_solver_convergence.png)

The measured effective convergence orders are consistent with
the expected second-order discretization for the selected
smooth-field benchmark.

They do not establish complete nonlinear defect-network convergence.

---

## Computational Notebooks

| Notebook | Investigation |
|---|---|
| 01 | Scalar field potential |
| 02 | Analytical topological solitons |
| 03 | Nonlinear field evolution |
| 04 | Soliton scattering and resonances |
| 05 | Two-dimensional field dynamics |
| 06 | Kibble-Zurek phase transitions |
| 07 | Computational defect topology |
| 08 | Cosmological expansion |
| 09 | Spatial correlation functions |
| 10 | Defect network scaling |
| 11 | Statistical ensembles |
| 12 | Comprehensive numerical verification |

[Explore all notebooks](notebooks/)

---

## Repository Structure

```
cosmological-field-dynamics/
├── .github/
├── animations/
├── examples/
├── figures/
├── manuscript/
├── notebooks/
├── results/
├── src/
├── tests/
├── pyproject.toml
├── README.md
├── LICENSE
└── CITATION.cff
```

## Scientific Python Package

| Module | Purpose |
|---|---|
| potentials.py | Scalar potentials and derivatives |
| solitons.py | Analytical soliton solutions |
| backgrounds.py | Cosmological expansion histories |
| integrators.py | Numerical scalar field evolution |
| topology.py | Computational topology |
| correlations.py | Spatial and Fourier statistics |
| diagnostics.py | Numerical verification |
| initial_conditions.py | Stochastic initial conditions |

---

## Installation

Python 3.10 or later is required.

```bash
git clone https://github.com/amirtheodile07/cosmological-field-dynamics.git
cd cosmological-field-dynamics
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
```

## Quick Start

```python
from src.initial_conditions import gaussian_random_field
from src.integrators import evolve_flrw
from src.diagnostics import maximum_energy_balance_error

phi0 = gaussian_random_field(
    N=64,
    dx=0.25,
    seed=42
)

times, fields, diagnostics = evolve_flrw(
    phi0,
    dx=0.25,
    dt=0.03125,
    total_time=20,
    model=1,
    H0=0.02,
    save_every=32
)

print(maximum_energy_balance_error(diagnostics))
```

---

## Reproducible Examples

```bash
python -m examples.01_static_domain_wall
python -m examples.02_cosmological_field_evolution
python -m examples.03_background_comparison
python -m examples.04_topological_analysis
python -m examples.05_numerical_convergence
```

[Example documentation](examples/README.md)

## Automated Testing

```bash
python -m pytest tests/ -v
```

Pure-Python statement coverage:

```bash
NUMBA_DISABLE_JIT=1 python -m pytest tests/ \
    --cov=src \
    --cov-report=term-missing
```

Continuous integration is configured for Python 3.11 and 3.12.

---

## Data and Reproducibility

- [Numerical datasets](results/)
- [Scientific figures](figures/)
- [Computational notebooks](notebooks/)
- [Standalone examples](examples/)
- [Numerical verification summary](results/61_numerical_verification_summary.txt)
- [Scientific manuscript](manuscript/)

## Scientific Limitations

The investigation employs classical scalar fields, prescribed
cosmological backgrounds, planar spatial reduction, periodic
boundaries, finite resolution, and limited statistical ensembles.

Gravitational backreaction is neglected.

The results do not establish novel physical discoveries,
universal critical exponents, or fully converged realistic
cosmological domain wall predictions.

## Computational Assistance

AI-assisted tools contributed to scientific code development,
mathematical exposition, documentation, and manuscript preparation.

## Citation

Please use the scientific citation metadata provided in
[CITATION.cff](CITATION.cff).

## Author

**Amir Isaac Theodile**

Applied Physics | Binghamton University

Research interests: theoretical cosmology, early-universe physics,
dark matter phenomenology, gravitational physics, nonlinear field
theory, and computational physics.

[GitHub Profile](https://github.com/amirtheodile07)

## License

See [LICENSE](LICENSE).
