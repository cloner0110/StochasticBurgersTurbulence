# Stochastic Burgers Turbulence Modelling

Direct numerical simulation and large-eddy simulation of the one-dimensional
Burgers equation driven by a random force with a power-law spectrum, and a
study of subgrid-scale closures and of their discretisation in this flow.

The repository contains

* [`burgulence/`](burgulence/): the Python package `burgulence` (solver,
  subgrid-scale closures, diagnostics), its test suite, and the scripts that
  run the simulations and generate every figure, table and quoted number of
  the manuscript. Installation and usage are described in
  [`burgulence/README.md`](burgulence/README.md).
* [`burgulence/paper/`](burgulence/paper/): the LaTeX source of the manuscript
  and the compiled [PDF](burgulence/paper/main.pdf).
* [`burgulence/results/processed/`](burgulence/results/processed/): the
  processed results from which the figures and tables are generated.
