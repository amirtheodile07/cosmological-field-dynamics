# Reproducible Scientific Examples

Standalone computational experiments using the
Cosmological Field Dynamics Python package.

**Author:** Amir Isaac Theodile

## Installation

From the repository root:

```bash
python -m pip install -e ".[dev]"
```

## Example 01 — Analytical Domain Walls

Analytical kink and antikink solutions,
localized energy density, and wall tension.

```bash
python -m examples.01_static_domain_wall
```

## Example 02 — Cosmological Field Evolution

Nonlinear scalar field evolution in a
radiation-dominated FLRW spacetime.

```bash
python -m examples.02_cosmological_field_evolution
```

## Example 03 — Cosmological Background Comparison

Comparative scalar field evolution across
Minkowski, radiation-dominated, matter-dominated,
and de Sitter backgrounds.

```bash
python -m examples.03_background_comparison
```

## Example 04 — Computational Topology

Geometric domain wall detection, periodic Betti
numbers, Euler characteristics, and connected
domain area distributions.

```bash
python -m examples.04_topological_analysis
```

## Example 05 — Numerical Convergence

Temporal and spatial convergence of the
canonical FLRW scalar field integrator.

```bash
python -m examples.05_numerical_convergence
```

### Verified Numerical Results

| Metric | Measured value |
|---|---:|
| Temporal convergence order | 2.045114 |
| Spatial convergence order | 2.239838 |
| Temporal R-squared | 0.999947 |
| Spatial R-squared | 0.999325 |
| Theoretical convergence order | 2 |

The results demonstrate approximately second-order
convergence for the selected smooth-field benchmark.

## Automated Verification

```bash
python -m pytest tests/
```

Pure-Python statement coverage:

```bash
NUMBA_DISABLE_JIT=1 python -m pytest --cov=src
```

## Reproducibility

Stochastic simulations use fixed random seeds.
Physical and numerical parameters are explicitly
defined within each example.

## Scientific Limitations

- Classical scalar field approximation.
- Prescribed cosmological expansion.
- Planar spatial reduction.
- Periodic computational boundaries.
- Finite spatial and temporal resolution.
- Gravitational backreaction is neglected.

Numerical verification does not establish novel
physical discoveries or complete nonlinear
defect-network convergence.
