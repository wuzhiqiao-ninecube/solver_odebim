# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project overview

This is a MATLAB implementation of `odebim`, a variable-order Blended Implicit Method solver for stiff ODEs and differential-algebraic equations (DAEs) of index up to 3. The repository also includes MATLAB ODE Suite-style helper functions, example problems, and reference material/figures from stiff solver test sets.

## Common commands

Run commands from the repository root in MATLAB unless noted otherwise.

```matlab
% Make the solver and examples visible for the current MATLAB session
addpath('odebim')
addpath('example')

% Run a simple smoke test without opening an example script UI
[t,y] = odebim(@(t,y) [y(2); 1000*(1-y(1)^2)*y(2)-y(1)], [0 2000], [2;0]);

% Run one named example
vdpode

% Browse example groups interactively: 'ode', 'dae1', 'dae2', or 'dae3'
odebimexamples('ode')
odebimexamples('dae1')
odebimexamples('dae2')
odebimexamples('dae3')

% Enable solver statistics in a run
opts = odeset('Stats','on','Jacobian',@J);
[t,y] = odebim(@f, tspan, y0, opts);

% Check MATLAB syntax for a file
checkcode('odebim/odebim.m')
```

There is no build system and no formal automated test suite in this repository. Use example runs as regression/smoke tests. To run from a shell with MATLAB installed:

```sh
matlab -batch "addpath('odebim'); addpath('example'); vdpode"
```

## Repository structure

- `odebim/` contains the solver public API and ODE Suite-compatible utility entry points:
  - `odebim.m` is the main solver.
  - `odeset.m`, `odeget.m`, `odeplot.m`, and `odeprint.m` are local MATLAB ODE Suite-style helpers used by examples and the solver.
  - `private/` contains implementation helpers only visible to functions in `odebim/`.
- `example/` contains ODE/DAE benchmark examples. `odebimexamples.m` provides a GUI browser and groups examples into ODE, index-1 DAE, index-2 DAE, and index-3 DAE categories.
- `funfun/` contains a broader MATLAB ODE/function suite reference implementation. Treat it as reference/support code rather than the core `odebim` implementation.
- `figures/`, `Paper/`, and `testset.pdf` hold reference material for solver/test-set documentation.

## Core solver architecture

`odebim/odebim.m` follows MATLAB ODE Suite conventions while implementing the BIM algorithm:

1. Argument and option processing is delegated to private ODE Suite-style helpers such as `odearguments`, `odeevents`, `odemass`, and `odejacobian`.
2. The solver supports function-handle syntax and legacy string ODE-file syntax. Function handles are the preferred form.
3. Constant mass matrices are supported via the `Mass` option. Non-constant mass matrices are rejected by `odebim.m`.
4. DAE structure is supplied through the custom `DaeIndex` option. It must be a 3-element vector whose sum equals the number of equations; it partitions variables into index-1, index-2, and index-3 groups.
5. The method family uses orders 4, 6, 8, 10, and 12. `odebim.m` stores the coefficients and order-selection logic, while order-specific blended step corrections are in `private/blendstep4.m`, `blendstep6.m`, `blendstep8.m`, `blendstep10.m`, and `blendstep12.m`.
6. Linear algebra is organized around repeated solves with the iteration matrix `M - h*gamma*J`; LU solve support is in `private/sollu.m`.
7. Local error estimation and order/step adaptation use helpers such as `localerr.m`, `localerr4.m`, `errup.m`, `errdown.m`, `truncam.m`, `extrapola.m`, and `norm1.m`.
8. Dense output/event finalization uses ODE Suite-style helpers including `ntrpbim.m`, `odezero.m`, and `odefinalize.m`.

When changing the numerical method, inspect both `odebim.m` and the matching order-specific helper files. Coefficients appear in more than one place, so keep the main method tables and `blendstep*` implementations consistent.

## Options and examples

Important options used by this solver/examples include:

- Standard tolerances and controls: `RelTol`, `AbsTol`, `NormControl`, `InitialStep`, `MaxStep`, `Refine`, `OutputFcn`, `OutputSel`, `Stats`.
- Jacobian handling: `Jacobian`, `JPattern`, `Vectorized`.
- Mass/DAE handling: `Mass`, `MassSingular`, `MStateDependence`, `MvPattern`, `InitialSlope`, and the custom `DaeIndex`.
- Events: `Events` follows MATLAB ODE Suite convention and returns `[value, isterminal, direction]`.

Examples often define nested functions for `f`, analytic Jacobians, mass matrices, events, and reference end-state checks. Use these examples to understand expected solver behavior before modifying internals.
