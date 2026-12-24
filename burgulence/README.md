# burgulence

Direct and large-eddy simulation of the stochastically forced Burgers equation

    du/dt + u du/dx = nu d2u/dx2 + eta(x, t),      0 <= x < 2 pi  (periodic),

with fully conservative finite-difference schemes, a set of subgrid-scale (SGS)
closures, and the tools for *a priori* and *a posteriori* assessments. The
package is the code base of the manuscript in [`paper/`](paper/) and is a
complete rewrite, in Python, of the MATLAB prototype kept at the root of this
repository (see [`docs/legacy_matlab_notes.md`](docs/legacy_matlab_notes.md)).

The name follows the term "Burgulence" used by U. Frisch and J. Bec for
Burgers turbulence.

## Main findings of the study

The manuscript ([`paper/main.pdf`](paper/main.pdf)) compares 160 coarse simulations on
64 to 2048 points with a DNS on 8192 points that is driven by the same
realisation of the force, and explains the results by an analysis of a single
shock.

* The transfer of energy to the subgrid scales is concentrated in the shocks, and
  an LES of this flow is a shock-capturing computation. The Smagorinsky
  constant that dissipates the energy of a shock is 0.29 for a resolved
  filtered shock and 0.5 to 0.7 on a grid of the filter width; the customary
  0.16 gives an eddy viscosity that is several times too small.
* The dynamic procedure acts as a self-calibrating artificial viscosity. Its
  coefficient is the fixed point at which a shock is spread over one grid
  spacing: a number set by the difference stencil and the test filter
  (C_s^2 = 0.169, 0.149, 0.145 for orders two, four and six), not by an
  inertial range. The simulations return these values to within 14 % on
  512 points and to within 21 % over all resolutions and forcing exponents.
* The numerical method matters more than the choice among the dynamic
  closures: on 512 points the order of the scheme changes the pointwise error
  by 18 to 34 %, the stencil of the SGS term by 22 % and the test filter by
  24 %, against 8 % between dynamic closures. Non-conservative forms of the
  convective term fail with or without a closure.
* A static Smagorinsky model with a constant of 0.4 to 0.5 performs like the
  dynamic model, so that the model with the standard constant is a weak
  baseline for new closures.
* On coarse grids a fifth-order WENO scheme without a closure has a smaller
  pointwise error than any closure discretised with the wide stencil, but it
  removes most of the small-scale energy. With the compact stencil the dynamic
  Smagorinsky model is more accurate on every grid (by 13 to 58 %), with the
  wide stencil from 512 points, and its spectrum is closer to that of the DNS
  at every resolution.

## What is in the package

| | |
|---|---|
| Convective term | fully conservative (momentum and energy) split form of order 2, 4 and 6; divergence and advective forms; fifth-order WENO; dealiased Fourier method |
| Time integration | forward Euler, Adams–Bashforth 2, Heun (RK2), SSP-RK3, classical RK4 |
| Forcing | white in time, variance proportional to `abs(k)**beta` in space; the realisation is identical on every grid, so an LES can be compared pointwise with the filtered DNS |
| SGS closures | none, Smagorinsky, dynamic Smagorinsky, dynamic Wong–Lilly, Deardorff prognostic SGS kinetic energy, gradient (Clark), dynamic mixed (gradient + Smagorinsky) |
| SGS discretisation | wide (collocated) or compact (staggered) stencil; trapezoid, Simpson or spectral cut-off test filter |
| Diagnostics | resolved kinetic-energy budget, spectra, spectral flux, structure functions, third-order (Kármán–Howarth–Monin) relation, PDFs, a priori stresses, correlations and coefficients, pointwise and spectral error measures |

The kernels are plain NumPy code that is compiled by Numba when it is
installed (about five times faster for a 512-point LES); without Numba
everything still runs, from the same source.

## Installation

Python 3.10 or newer.

```bash
cd burgulence
pip install -e ".[dev]"      # numpy, scipy + numba, matplotlib, pytest
```

`pip install -e .` installs the minimal set (NumPy and SciPy only).

## Quick start

```python
import burgulence as bg

cfg = bg.Config(n=512, model="dsmag", order=4, scheme="rk4", t_end=20.0)
res = bg.run(cfg)

res.t, res.ke          # time and resolved kinetic energy <u^2>/2
res.coef_mean          # dynamic coefficient C_s^2, averaged between samples
res.x, res.u           # final velocity field
res.snap_t, res.snap_u # stored snapshots
res.save("les.npz")    # bg.Result.load("les.npz") reads it back
```

The same from the command line, with a JSON namelist that lists only the
parameters that differ from the defaults:

```bash
burgulence run configs/les_dsmag_fd4.json -o les.npz
burgulence run configs/les_dsmag_fd4.json --set model=dwl --set n=256 -o les_dwl.npz
burgulence info les.npz
burgulence defaults            # prints all parameters with their default values
```

Namelists for the reference DNS, the two baseline LES set-ups, the compact
SGS stencil and the deterministic verification case (Moin's Example 6.8) are in
[`configs/`](configs/).

### Main parameters

| Parameter | Default | Meaning |
|---|---|---|
| `n` | 512 | number of grid points |
| `nu`, `D`, `beta` | 1e-5, 1e-6, -0.75 | viscosity, noise amplitude, noise exponent |
| `dt`, `t_end` | 1e-4, 200 | time step and final time |
| `method` | `fd` | `fd` (finite differences) or `spectral` |
| `order` | 4 | order of the first-derivative stencils: 2, 4 or 6 |
| `convection` | `skew` | `skew` (fully conservative), `div`, `adv`, `weno5` |
| `scheme` | `rk4` | `euler`, `ab2`, `rk2`, `rk3`, `rk4` |
| `model` | `none` | `none`, `smag`, `dsmag`, `dwl`, `tke`, `grad`, `dgrad` |
| `sgs_stencil` | `collocated` | `collocated` (wide) or `staggered` (compact) |
| `test_filter`, `alpha` | `trapezoid`, 2 | test filter and assumed test-to-grid width ratio |
| `filter_ratio` | 1 | filter width in grid spacings |
| `cs`, `ck`, `ceps`, `cgrad` | 0.16, 0.1, 0.7, 1/12 | model constants |
| `tke_advection` | `central` | transport of the subgrid energy in the Deardorff model: `central` or `upwind` (first order, keeps it positive) |
| `seed` | 1 | seed of the forcing realisation |
| `sample_every`, `snapshot_every` | 1000, 1 | output control |

## Reproducing the results of the paper

All scripts are in [`experiments/`](experiments/). The complete campaign
(172 simulations, among them eleven on 8192 points and one on 16384) took
about 15 core hours with Numba.

```bash
python experiments/campaign.py list '*'             # all runs and their state
python experiments/campaign.py run '*' --jobs 4     # raw results in results/raw (not under version control)
python experiments/postprocess.py                   # statistics -> results/processed
python experiments/single_shock.py                  # deterministic single-shock study
python experiments/make_figures.py                  # figures  -> paper/figures
python experiments/make_tables.py                   # numbers and tables -> paper/generated
cd paper && latexmk -pdf main.tex
```

Every number quoted in the manuscript is generated by `make_tables.py` from
the files in `results/processed`, which are kept in the repository so that
figures and tables can be rebuilt without repeating the simulations; the raw
results (about 2.5 GB) are not stored.

`make_tables.py` also writes the abstract as plain text, with the numbers
filled in, to `paper/generated/abstract.txt` (it is kept below the 1920
characters that arXiv allows).

A subset of the campaign is selected with shell patterns, for example
`run 'les512_*'`. Several runner processes can work on the same campaign when
each is started with `--share`, which skips the runs that another runner has
already started; `--reverse` starts with the cheapest runs.

### Figures

The plotting conventions are defined once, in `experiments/common.py`: 8 pt
sans-serif lettering, boxed axes with inward ticks, a dotted grid, one colour
and marker per closure in all figures (where one panel shows both stencils of
the SGS term, filled symbols mark the wide and open symbols the compact one),
keys outside the plot where there is room, and a roman sub-caption under every
panel. Every figure is drawn at its final size, the text width of the
manuscript (`WIDTH = 6.85` inches in `experiments/make_figures.py`), and is
included without scaling, so that the lettering has the same size in all
figures; line art is vector, and raster parts and the PNG copies are written
at 300 dpi. If the page layout is changed, change `WIDTH` with it.

### Submitting the manuscript

The manuscript compiles with pdfLaTeX and BibTeX (`latexmk -pdf main.tex`). It
is set compactly (A4, 10 pt, 18 mm margins, reference list in two columns) and
has 29 pages with 26 figures and 14 tables; the layout is set in the preamble
of `paper/main.tex`, the text is in `paper/sections`. The reference list is
numbered in the order of citation, with author initials
(`paper/unsrtnat-initials.bst`, a copy of natbib's `unsrtnat.bst` with that
one change) and abbreviated journal names; `paper/refs.bib` holds more entries
than the text cites. A source upload to arXiv needs `paper/main.tex`,
`paper/main.bbl` (kept in the repository for this purpose), and the
directories `paper/sections`, `paper/generated` and `paper/figures` (the PDF
files).

## Tests

```bash
pytest
```

The suite checks, among other things, the formal orders of accuracy in space
and time, discrete conservation of momentum and energy, the energy consistency
of the SGS terms and of the Deardorff model, the dynamic procedure against an
independent implementation, the statistics and the resolution independence of
the forcing, the post-processing routines, and the solver against the
Cole–Hopf solution.

## Layout

```
burgulence/
  src/burgulence/     the package (kernels, forcing, solver, spectral solver, filters, diagnostics, a priori tools, CLI)
  tests/              test suite
  configs/            example namelists
  experiments/        campaign definition, post-processing, figures, tables
  results/processed/  statistics behind the figures and tables
  paper/              manuscript (LaTeX), figures, generated numbers, bibliography
  docs/               notes on the differences with respect to the MATLAB prototype
```

## Background and acknowledgements

The problem set-up is the one introduced for LES studies by S. Basu
(J. Turbul. 10, N12, 2009) and used in the open-source PyBurgers code of
J. A. Gibbs. The work started as a project of the large-eddy simulation course
taught by E. Amani, whose assignment defined the baseline cases.

## Citing

If you use this code, please cite the manuscript in `paper/` (reference to be
completed once it is available on arXiv).

## Licence

No licence file has been added yet; choose one before publishing the
repository for reuse.
