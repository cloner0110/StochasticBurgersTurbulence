# From the MATLAB prototype to `burgulence`

The Python package grew out of a MATLAB course project (`../src/*.m`, kept
unchanged in this repository).  This note records how the prototype works,
where it departs from the problem statement, and what the rewrite does
instead.  It is meant as a map for anyone comparing the two codes, not as a
criticism of the prototype: most of the items below are the usual casualties
of a deadline, and several of them are instructive in their own right (two of
them motivated studies in the manuscript).

## 1. What the prototype does

| File | Role |
|---|---|
| `SBE.m` | driver: parameters, dialogs for model and scheme, time loop |
| `SBE_FBM.m` | spatially correlated noise with variance spectrum `k^beta` |
| `ConvR2.m`, `ConvR4.m` | convective term, 2nd/4th order |
| `DiffR2.m`, `DiffR4.m` | viscous term, 2nd/4th order |
| `RSSMAG.m`, `RSWONG.m` | Smagorinsky and Wong-Lilly stresses |
| `CSCW.m` | dynamic procedure for `Cs` and `Cw` |
| `FilterFunction.m` | three-point filter (1/4, 1/2, 1/4) |
| `AveragingFunc.m` | spatial average |

## 2. Differences that change the results

| # | Prototype | Consequence | `burgulence` |
|---|---|---|---|
| 1 | Grid `x = 0:dx:2*pi` with `dx = 2*pi/(Nx-1)`; the loops run over `i = 3:Nx-2` and the end points are never updated. | The domain is not periodic: the first and last two points stay at zero and act as walls. | Periodic grid `x_i = 2 pi i / N`, `i = 0..N-1`; all stencils wrap around (`kernels.pad`). |
| 2 | `ConvR2` evaluates `[(u_i+u_{i+1})^2 - (u_{i-1}+u_i)^2] / (4 dx)`, the divergence form "Div.-R2" of Morinishi et al. (1998) for `d(u u)/dx`. | In one dimension this approximates `d(u^2)/dx = 2 u du/dx`, twice the convective term of the Burgers equation. The form conserves momentum but not energy, because the conservation proof for the divergence form relies on a discrete continuity equation that the Burgers equation does not have. | `kernels.conv_skew`: `(u_{i+1}+u_i+u_{i-1})(u_{i+1}-u_{i-1})/(6h)`, i.e. 2/3 divergence + 1/3 advective form of `d(u^2/2)/dx`, which conserves momentum and energy to round-off (Sect. 5.3 of the manuscript). Fourth and sixth order follow by Richardson extrapolation over the stencil widths `h`, `2h`, `3h`. The divergence and advective forms are kept as options to show what goes wrong. |
| 3 | The Runge-Kutta stages are applied point by point and in place (`u_temp(i) = u_temp(i) + 0.5*RK1*dt`, ...), and the final update adds the weighted stages to the already advanced `u_temp(i)`. | (a) Neighbouring points are at different time levels within a step (the sweep is of Gauss-Seidel type); (b) the increments accumulate, so a step advances the solution by about `1.5 dt` with the two-stage scheme and `3 dt` with the four-stage scheme. | True stage vectors over the whole field (`kernels.advance`), verified to converge at orders 1, 2, 2, 3 and 4 for Euler, AB2, RK2, SSP-RK3 and RK4 (`tests/test_verification.py`). |
| 4 | `CSCW.m` stores the resolved stress in `L11` but averages `L.*M` and `L.*N`, where `L` is the zero array allocated in `SBE.m`. | The dynamic procedure returns `Cs = Cw = 0` from the second step on, so the "dynamic" runs are runs without a model. | `kernels.dynamic_smagorinsky`, `kernels.dynamic_wong_lilly`; the coefficient is recomputed at every Runge-Kutta stage and checked against hand-computed values and against the analytic single-shock values in the tests. |
| 5 | `RSWONG` is called with `Cs` instead of `Cw`. | The Wong-Lilly runs use the Smagorinsky coefficient. | Each closure has its own coefficient. |
| 6 | The time loop reads `for s = 1:200 %NSteps`. | Only 200 steps (t = 0.02) are computed instead of 2 x 10^6. | Vectorised/compiled kernels: the 512-point LES takes one to two minutes and the 8192-point DNS about twenty minutes on one core. |
| 7 | The statistics block sits inside `case 'Wong'` and uses the undefined variables `t`, `nx` and `p`. | Kinetic-energy histories and spectra are not produced. | `solver.Result` stores time series and snapshots; `diagnostics.py` computes spectra, fluxes, structure functions and PDFs. |
| 8 | The noise is generated on the solution grid and passed through the three-point filter, also for the DNS. | The forcing spectrum is damped by `cos^4(k h / 2)` and differs between resolutions, so LES and DNS are not driven by the same force. | `forcing.Forcing` draws each Fourier coefficient from a random stream that depends only on the seed and the wavenumber octave; a coarse grid sees exactly the low-wavenumber part of the fine-grid force. This is what makes point-wise comparisons of LES with filtered DNS possible. |

## 3. Smaller points

* The SGS force is `-(1/2) (tau_{i+1} - tau_{i-1}) / (2 dx)` with `tau` built
  from a central difference, a five-point stencil that does not see the
  shortest (`2h`) wave.  `burgulence` reproduces this choice
  (`sgs_stencil="collocated"`) and adds a compact alternative
  (`"staggered"`); the difference turned out to matter (see the sensitivity
  studies in the manuscript).
* The stresses are evaluated from the solution at the beginning of the step
  in all stages.
* A message box is opened in every time step.
* `SBE_FBM.m` follows the fractional-Brownian-motion routine distributed
  with the course material (after Basu, 2009); the Python forcing has the same
  variance spectrum, `<|f_k|^2> = (2 D / dt) |k|^beta` in the normalisation of
  the manuscript.

## 4. What was kept

The problem definition (viscosity, noise amplitude and exponent, resolutions,
time step, final time), the structure "driver + operators + closures +
dynamic procedure", the trapezoidal test filter with a width ratio of two, the
initial coefficients, and the statistics requested by the project (velocity at
the final time, block-averaged resolved kinetic energy, time-averaged
spectrum, coefficient histories) all carry over.
