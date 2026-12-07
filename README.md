# Robust Terminal MPC

A MATLAB research toolchain for designing robust terminal controllers and selecting between terminal pairs in nonlinear model predictive control. A continuous stirred-tank reactor provides the numerical case study.

## Getting started

MATLAB with Robust Control, Control System and Optimization toolboxes. Install YALMIP, SeDuMi and CasADi separately; configure their paths in setup_paths.m. Third-party dependency source and binaries are not bundled.

Run from the repository root:

```sh
matlab -batch "setup_paths; design_bank(true)"
```

## Project structure

`model/` defines the benchmark. `synthesis/`, `mpc/` and `supervisor/` implement the control workflow. `baselines/`, `experiments/` and `tests/` support comparisons. `doc/` contains design and interpretation notes.

## Configuration

Set the CasADi, YALMIP and solver locations in `setup_paths.m`. Model and uncertainty settings are defined in `model/`; experiment settings are in `experiments/`.
