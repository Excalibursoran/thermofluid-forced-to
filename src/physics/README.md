# 1. Coupled Thermofluid Finite-Element & Exact Adjoint Kernel

This pillar contains the MATLAB finite-element solvers, exact discrete adjoint sensitivities, and MMA optimiser used across the project:

| Directory | Contents | Key entry points |
|---|---|---|
| [`src/physics/`](.) | 2D steady constant-property Stokes–Brinkman flow (`physStokes.m`), conserved-form convection–diffusion + exact discrete adjoint (`physThermofluidSens.m`), state/diagnostic evaluation (`physThermofluid.m`), crisp re-analysis (`crispSolve.m`), and problem setup (`abSetupStokes.m`, `abSetupThermofluid.m`) | `physThermofluidSens`, `crispSolve` |
| [`src/ns/`](../ns) | Navier–Stokes–Brinkman nonlinear solver (Newton / chord iterations with operation counts and timings), thermal coupling (`nsThermo.m`), cell Péclet / Reynolds diagnostics (`nsCellRe.m`) | `nsSolve`, `nsThermo` |
| [`src/opt/`](../opt) | Single canonical evaluation chain (`evalDesign.m`), surrogate-assisted evaluation (`evalPredicted.m`), own implementation of Svanberg (1987) MMA (`mmaStep.m`), and feasible polishing (`polishToFeasible.m`) | `evalDesign`, `mmaStep` |
| [`src/core/`](../core) | Density filter & sensitivities (`abFilter.m`, `abFilterGrad.m`), passive solid/fluid clamping (`setPassive.m`), predictors, and PyTorch bridge helper | `abFilter`, `predictors` |

## Verification

- **Port regression (`testPortRegression`)**: Matches the frozen reference snapshot to machine precision in MATLAB R2024b (`<= 1e-14` relative in objective $J$, bit-identical gradients, pressure drop, and state fields).
- **Full-chain Taylor checks (`testFullChain`, `testStokes`, `testNS`)**: Second-order finite-difference slopes (`~2.00`) across objective, pressure-drop, and volume sensitivities, dropping to `~1.00` when stabilisation or convective Jacobian terms are removed.
- **Thermal operator consistency (`testThermalConsistency`, added in `v1.8.1`)**: Verifies bit-identical $J$ and $T$ between `physThermofluid` and `physThermofluidSens` on identical flow fields.
