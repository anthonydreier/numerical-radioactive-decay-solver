# Numerical Study of Radioactive Decay Chains Using Backward Euler and RKF45

## Overview

This repository presents a numerical study of linear radioactive decay chains modeled as coupled ordinary differential equations. Three representative chains are analyzed across distinct timescales: Cs-137 -> Ba-137m -> Ba-137, Po-218 -> Pb-214 -> Bi-214 -> Po-214, and Th-230 -> Ra-226 -> Rn-222 -> Po-218 -> Pb-214. Two numerical integration strategies are implemented and compared: Backward Euler (implicit, first-order) and adaptive Runge-Kutta-Fehlberg 4(5). An analytic reference based on matrix-exponential evaluation is used for checkpoint-level error assessment.

## Model

For a chain with decay constants `lambda_i`, the state vector `y(t)` evolves under a linear autonomous system:

`y'(t) = A y(t)`

where `A` is lower-bidiagonal with negative diagonal decay terms and upstream coupling on the subdiagonal. The terminal species in each included chain is treated as stable. This structure permits both direct numerical integration and reference-solution construction using the matrix exponential.

## Numerical Methods

- **Backward Euler (BE)**
  - Implicit one-step scheme applied with configurable step caps.
  - Optional startup refinement is used to resolve fast early transients.
  - Included to examine robust behavior on stiff and mixed-timescale systems.

- **Runge-Kutta-Fehlberg 4(5) (RKF45)**
  - Explicit adaptive integrator using embedded 4th/5th order error estimates.
  - Step acceptance/rejection is controlled by `(rtol, atol)` scaling.
  - Included to evaluate adaptive explicit performance across stiffness regimes.

- **Analytic reference**
  - Evaluated from matrix-exponential propagation.
  - Used for absolute error measurement at prescribed checkpoints.

## Included Scenarios

- `cs137_chain`: long-horizon, mixed-timescale behavior (minutes to decades).
- `po218_chain`: short-horizon, non-stiff behavior (minutes to hours).
- `th230_chain`: strongly separated rates over extended horizon (minutes to years).

The checkpoint design in each notebook emphasizes method behavior under practical reporting times rather than uniform-grid postprocessing.

## Repository Structure

- `notebooks/`: computational narratives and result tables for each case study.
- `src/chaincalcs/`: reusable implementation of chain presets and solvers.
- `docs/methodology.md`: concise methodological notes.
- `tests/`: solver smoke tests and shape/nonnegativity checks.

## Setup and Reproducibility

### Environment

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### Validation

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -q
```

### Notebook Execution

```bash
jupyter notebook
```

## Implementation Notes

The `src/chaincalcs` package mirrors the notebook solver logic in importable form:

- `be_simulate(...)`
- `rkf45_simulate(...)`
- `analytic_chain(...)`
- `compute_abs_errors(...)`

This enables consistent numerical behavior between interactive notebooks and script-based checks.
