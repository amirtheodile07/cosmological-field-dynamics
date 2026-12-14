# Cosmological Field Dynamics

### Non-Equilibrium Scalar Field Dynamics and Topological Defect Formation in Expanding Cosmological Backgrounds

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Scientific Python Tests](https://github.com/amirtheodile07/cosmological-field-dynamics/actions/workflows/tests.yml/badge.svg)](https://github.com/amirtheodile07/cosmological-field-dynamics/actions/workflows/tests.yml)
[![Version](https://img.shields.io/badge/version-0.1.0-blue)](https://github.com/amirtheodile07/cosmological-field-dynamics/releases)
[![Research](https://img.shields.io/badge/Research-Computational_Cosmology-darkgreen)](#overview)

**Amir Isaac Theodile**

Applied Physics | Binghamton University, SUNY

---

## Overview

An independent computational physics investigation of nonlinear
classical scalar fields, spontaneous symmetry breaking, topological
solitons, non-equilibrium phase transitions, and defect formation
in prescribed cosmological backgrounds.

The framework integrates:

- Classical and relativistic field theory
- Nonlinear partial differential equations
- Finite-difference numerical methods
- Canonical Hamiltonian integration
- Computational topology
- Fourier-space statistical analysis
- Stochastic ensemble simulations
- Scientific software verification

![Cosmological Field Dynamics](figures/44_cosmological_domain_networks.png)

---

## Scientific Manuscript

**Non-Equilibrium Scalar Field Dynamics and Topological Defect
Formation in Expanding Cosmological Backgrounds**

[Read the full scientific manuscript (PDF)](manuscript/cosmological_field_dynamics_manuscript.pdf)

[View the complete LaTeX source](manuscript/)

The manuscript contains theoretical derivations, analytical
benchmarks, computational methods, numerical experiments,
statistical results, mathematical appendices, and references.

This is an independent technical manuscript and has not
undergone journal peer review.

---

## 1. Theoretical Framework

The model considers a real scalar field with a spontaneously
broken discrete symmetry.

The quartic scalar potential is

$$
V(\phi)=\frac{\lambda}{4}(\phi^2-v^2)^2.
$$

The corresponding covariant equation of motion is

$$
\Box_g\phi-V'(\phi)=0.
$$

In a spatially flat FLRW spacetime,

$$
\ddot{\phi}+3H\dot{\phi}
-\frac{\nabla^2\phi}{a^2}
+\lambda\phi(\phi^2-v^2)=0.
$$

Introducing canonical momentum,

$$
P=a^3\dot{\phi},
$$

gives the coupled evolution equations

$$
\dot{\phi}=\frac{P}{a^3},
$$

$$
\dot{P}=a\nabla^2\phi-a^3V'(\phi).
$$

These equations form the basis of the canonical numerical solver.

![Scalar Potential](figures/01_double_well_potential.png)

---

## 2. Analytical Topological Solitons

The quartic scalar field theory admits exact kink and antikink
solutions interpolating between disconnected vacuum states.

$$
\phi_K(x)=v\tanh\left(\frac{x-x_0}{\delta_w}\right)
$$

The characteristic wall width is

$$
\delta_w=\frac{\sqrt{2}}{\sqrt{\lambda}v}.
$$

The analytical wall tension is

$$
\sigma_w=\frac{2\sqrt{2\lambda}}{3}v^3.
$$

For normalized parameters, the analytical reference quantities
include:

| Quantity | Analytical value |
|---|---:|
| Vacuum magnitude | 1 |
| Potential barrier | 0.25 |
| Vacuum mass | 1.414214 |
| Characteristic wall width | 1.414214 |
| Static wall tension | 0.942809 |
| Internal shape-mode frequency | 1.224745 |

![Kink and Antikink Solutions](figures/03_kink_antikink_profiles.png)

![Kink Stability Spectrum](figures/15_kink_stability_spectrum.png)

---

## 3. Nonlinear Soliton Dynamics

Numerical experiments examine nonlinear kink-antikink interactions,
localized field oscillations, relativistic motion, and candidate
scattering regimes.

![Kink-Antikink Evolution](figures/12_kink_antikink_spacetime.png)

The scattering experiments investigate established soliton physics
without claiming a fully resolved resonance hierarchy.

---

## 4. Non-Equilibrium Phase Transitions

Finite-rate symmetry-breaking quenches are used to investigate
the relationship between quench duration, characteristic
correlation lengths, and defect densities.

| Observable | Measured exponent |
|---|---:|
| Refined spectral length | 0.2931 ± 0.0379 |
| Refined lattice wall density | -0.3220 ± 0.0306 |
| Geometric wall density | -0.3197 ± 0.0299 |

These results are compared against relativistic mean-field
reference exponents of positive and negative one-third.

![Quench Scaling](figures/33_scaling_resolution_comparison.png)

The measured exponents are broadly compatible with the reference
behavior within the tested numerical regime. They do not
establish universal critical exponents.

---

## 5. Computational Topology

The computational domain has periodic toroidal topology.

The topology and geometry modules implement:

- Periodic connected-component analysis
- Geometric marching-squares contour reconstruction
- Lattice-based defect detection
- Euler characteristic
- Betti numbers
- Connected-domain area distributions
- Geometric wall-density measurements

The Euler-Poincare relation provides a reference consistency check.

$$
\chi=\beta_0-\beta_1+\beta_2.
$$

![Geometric Wall Detection](figures/37_geometric_domain_wall_detection.png)

---

## 6. Cosmological Expansion

The numerical framework supports four prescribed backgrounds.

| Background | Scale factor |
|---|---|
| Minkowski | Constant |
| Radiation domination | Square-root expansion |
| Matter domination | Two-thirds power-law expansion |
| de Sitter | Exponential expansion |

Physical and comoving observables are related by

$$
D_{\mathrm{phys}}=\frac{D_{\mathrm{com}}}{a},
$$

$$
\xi_{\mathrm{phys}}=a\xi_{\mathrm{com}}.
$$

![Cosmological Backgrounds](figures/41_cosmological_backgrounds.png)

![Cosmological Domain Networks](figures/44_cosmological_domain_networks.png)

---

## 7. Statistical Ensembles

The cosmological parameter study contains 50 simulations
across ten parameter configurations.

The ensemble investigates sensitivity to:

- Cosmological background evolution
- Initial Hubble parameter
- Initial fluctuation amplitude
- Initial correlation scale
- Stochastic field realizations

### Baseline ensemble measurements

| Background | Physical wall density | Physical spectral length |
|---|---:|---:|
| Minkowski | 0.04763 ± 0.01120 | 1.56515 ± 0.20935 |
| Radiation | 0.04671 ± 0.00347 | 4.17437 ± 0.22778 |
| Matter | 0.04504 ± 0.00271 | 4.38014 ± 0.22712 |
| de Sitter | 0.03521 ± 0.00204 | 5.52914 ± 0.19630 |

Uncertainties represent standard errors of the mean over
five realizations per background.

![Statistical Ensemble Analysis](figures/53_ensemble_parameter_sensitivity.png)

---

## 8. Numerical Verification

The framework is evaluated through analytical benchmarks,
spectral refinement, energy-balance diagnostics, temporal
convergence, spatial convergence, and finite-volume studies.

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
the intended second-order discretization for the selected
smooth-field benchmark.

These results do not establish complete nonlinear defect-network
convergence.

---

## Computational Notebook Roadmap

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

[Explore the scientific notebooks](notebooks/)

---

## Repository Structure

```
cosmological-field-dynamics/
|
|-- .github/
|-- animations/
|-- examples/
|-- figures/
|-- manuscript/
|-- notebooks/
|-- results/
|-- src/
|-- tests/
|-- pyproject.toml
|-- README.md
|-- LICENSE
`-- CITATION.cff
```

### Scientific Python modules

| Module | Function |
|---|---|
| potentials.py | Scalar potentials and derivatives |
| solitons.py | Analytical topological solitons |
| backgrounds.py | Prescribed cosmological expansion |
| integrators.py | Canonical numerical field evolution |
| topology.py | Geometric and topological diagnostics |
| correlations.py | Fourier-space and real-space statistics |
| diagnostics.py | Numerical verification |
| initial_conditions.py | Deterministic stochastic initial fields |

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

---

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

print(
    maximum_energy_balance_error(diagnostics)
)
```

---

## Reproducible Examples

Run the following commands from the repository root.

```bash
python -m examples.01_static_domain_wall

python -m examples.02_cosmological_field_evolution

python -m examples.03_background_comparison

python -m examples.04_topological_analysis

python -m examples.05_numerical_convergence
```

See the [examples documentation](examples/README.md)
for additional information.

---

## Automated Testing

Execute the scientific test suite:

```bash
python -m pytest tests/ -v
```

Measure pure-Python statement coverage:

```bash
NUMBA_DISABLE_JIT=1 python -m pytest tests/ \
    --cov=src \
    --cov-report=term-missing
```

Continuous integration is configured for Python 3.11
and Python 3.12.

---

## Data and Reproducibility

The repository contains:

- Scientific computational notebooks
- Exported numerical datasets
- PDF and PNG scientific visualizations
- Animated field histories
- Reusable scientific software
- Standalone numerical experiments
- Automated scientific tests
- Compiled manuscript and LaTeX source

[View numerical results](results/)

[View scientific figures](figures/)

[View verification summary](results/61_numerical_verification_summary.txt)

---

## Scientific Limitations

The investigation is restricted to:

- Classical scalar field dynamics
- Prescribed cosmological backgrounds
- Planar spatial reduction
- Periodic computational boundaries
- Finite spatial and temporal resolution
- Limited stochastic ensembles
- Neglected gravitational backreaction

The framework does not establish novel physical discoveries,
universal critical exponents, or fully converged realistic
cosmological domain wall predictions.

---

## Computational Assistance

AI-assisted tools contributed to code development,
mathematical exposition, documentation, and manuscript
preparation.

---

## Citation

If referencing this scientific software, please use the
citation metadata in [CITATION.cff](CITATION.cff).

---

## Author

**Amir Isaac Theodile**

Applied Physics, Binghamton University

Research interests include:

- Theoretical cosmology
- Early-universe physics
- Dark matter phenomenology
- Gravitational physics
- Nonlinear field theory
- Computational and mathematical physics

[GitHub Profile](https://github.com/amirtheodile07)

---

## License

See [LICENSE](LICENSE) for licensing information.
