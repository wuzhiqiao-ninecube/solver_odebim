# solver_odebim

MATLAB implementation of `odebim`, a variable-order Blended Implicit Method solver for stiff ordinary differential equations (ODEs) and differential-algebraic equations (DAEs) of index up to 3.

## Repository layout

- `odebim/` — core solver and ODE Suite-style helper functions.
  - `odebim.m` — main solver entry point.
  - `private/` — internal numerical helpers for blended steps, Jacobians, mass matrices, events, error estimation, and dense output.
- `example/` — ODE/DAE benchmark examples and `odebimexamples.m` example browser.
- `funfun/` — MATLAB ODE/function-suite reference/support code.
- `figures/`, `Paper/`, `testset.pdf` — reference figures and documentation material.

## Getting started

From the repository root in MATLAB:

```matlab
addpath('odebim')
addpath('example')
```

Run a simple smoke test:

```matlab
[t,y] = odebim(@(t,y) [y(2); 1000*(1-y(1)^2)*y(2)-y(1)], [0 2000], [2;0]);
plot(t, y(:,1))
```

Run a named example:

```matlab
vdpode
```

Browse examples interactively:

```matlab
odebimexamples('ode')
odebimexamples('dae1')
odebimexamples('dae2')
odebimexamples('dae3')
```

## Notes

There is currently no build system or formal automated test suite. Use the example problems as smoke/regression tests when changing solver internals.

Important solver options include standard ODE Suite options such as `RelTol`, `AbsTol`, `Jacobian`, `JPattern`, `Mass`, `Events`, and `Stats`, plus the custom `DaeIndex` option for partitioning index-1, index-2, and index-3 DAE variables.
