# Methodology

## Model

Each chain is modeled as a linear autonomous ODE system:

- Parent isotope decays at rate `lambda_1`.
- Intermediate isotopes receive inflow from the previous species and decay at their own rates.
- Final species is treated as stable in the presented cases.

This yields a banded system `y' = A y` with nonnegative concentrations/counts.

## Methods

- **Backward Euler (BE)**
  - Implicit, first-order, unconditionally stable for linear stiff systems.
  - Used with step caps and optional small-step startup windows for early fast transients.

- **RKF45 (Fehlberg)**
  - Adaptive explicit method with embedded 4th/5th order estimates.
  - Step acceptance based on scaled infinity-norm error vs `(rtol, atol)`.

- **Analytic reference**
  - Computed from the matrix exponential representation of the linear system.
  - Used to report absolute checkpoint errors for each species.

## Why this is useful

This setup demonstrates method selection tradeoffs:

- Stiff or long-horizon chains can drive explicit adaptive methods to many steps.
- BE can remain robust and predictable with tuned step policy.
- Non-stiff short-horizon chains can be efficient under RKF45.
