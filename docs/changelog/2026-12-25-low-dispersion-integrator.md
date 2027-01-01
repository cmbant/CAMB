# Low-dispersion Runge-Kutta integrator for the scalar perturbations

## Summary

The scalar perturbations are now integrated with a nine-stage 7(5) Runge-Kutta pair, `RungeKutta75`, designed for oscillating
solutions, in place of Dormand-Prince 5(4) (`RungeKuttaDP45`, now removed, see
[below](#other-uses)). Together with changes to the error control and step limits this more than halves the number of steps, and
makes integration errors in the CMB spectra at least 5 times smaller for standard models. Most of the reduction in time is from the
error control and step limits, and most of the reduction in error from the new method. Some of the time saved is used to end tight coupling
slightly earlier, as this was then the largest error at high `L`.

Total time for a call in ms, after the first (median of interleaved runs of the two versions on a 4-core virtual machine):

| Calculation | Threads | Before | Now |
|---|---|---|---|
| Lensed CMB, `lmax = 4000` | 1 | 218 | 178 |
| same, with matter power at 4 redshifts, `kmax = 10` | 1 | 267 | 199 |
| same, massless neutrinos, no matter power | 1 | 165 | 144 |
| Lensed CMB, `lmax = 2500` | 1 | 191 | 152 |
| Matter transfer functions only, `kmax = 10` | 1 | 65 | 50 |
| Matter transfer functions only, `kmax = 100` | 1 | 89 | 70 |
| Lensed CMB, `lmax = 2500`, PPF `w0`, `wa` | 1 | 243 | 180 |
| Matter transfer functions only, `kmax = 10`, PPF `w0`, `wa` | 1 | 102 | 74 |
| Lensed CMB, `lmax = 2500`, tabulated `w(a)` | 1 | 356 | 184 |
| Matter transfer functions only, `kmax = 10`, tabulated `w(a)` | 1 | 167 | 77 |
| Lensed CMB, `lmax = 2500`, `AxionEffectiveFluid` | 1 | 262 | 157 |
| Lensed CMB, `lmax = 4000` | 4 | 63 | 53 |
| same, with matter power at 4 redshifts, `kmax = 10` | 4 | 76 | 59 |
| Matter transfer functions only, `kmax = 10` | 4 | 19 | 15 |

The tabulated `w(a)` has a feature of width 0.05 in `a`. With `w(a)` oscillating so fast that the shortest steps are needed
(`sin(200 log(a))`), transfer functions take 170 ms rather than 163.
For CMB runs around half of the time before was the perturbation evolution, which is the only part that is faster.

## Method

`RungeKutta75` is the pair of Calvo, Franco, Montijano and Randez (J. Comput. Appl. Math. 76, 195 (1996)). Its free
coefficients were chosen to reduce the dispersion and dissipation errors for `y' = i*w*y`, to orders 10 and 9 rather than
the 8 and 7 of a general seventh-order method. This matters because the evolution before recombination, and
of the radiation multipoles after it, follows many oscillations with period `~2*pi/k`.

Methods were compared by integrating the actual CAMB equations for single modes, between approximation switches, to equal
error against a very accurate solution:

- where the tolerance limits the step (tight coupling, and streaming multipoles) the new pair needs 1.7-2.6 times fewer
  derivative evaluations than Dormand-Prince
- where the step is limited by stability (before recombination, by the Thomson scattering rate, for which the damping rate
  times step size is about 3 for Dormand-Prince) the cost is about the same. The new method is stable for up to 4.7, with nine rather than
  six evaluations a step
- the Tsitouras 5(4), Bogacki-Shampine 5(4), a phase-fitted seventh-order method, and DOP853 were all less efficient overall, though
  Tsitouras 5(4) is close (see below).

Other useful properties are:

- the error estimate does not need the last stage, so a rejected step costs seven evaluations rather than nine (the first derivative is
  kept)
- there is a fifth-order interpolant. This also uses the derivative at the end of the step, but that is the first one of the next step, so
  outputs inside a step need no more evaluations. The interpolation error is small enough that steps need no extra restriction, unlike the fourth-order one of Dormand-Prince.

The coefficients, and the interpolant (which is not in the original method), are those of `CFMR7osc` in the Python package
[extensisq](https://github.com/WRKampi/extensisq). In exact arithmetic they satisfy all the order conditions for order 7, 5 (error
estimate) and 5 (interpolant), and the dispersion and dissipation orders and stability limit were checked numerically.

### Comparison of methods in full calculations

As a separate check, other Runge-Kutta pairs were used in place of this one in complete CAMB calculations, with the same error norm, step limits,
step size control and approximation switches. The table has the number of derivative evaluations (weighted by the number of variables) relative to
`RungeKutta75`, for the same maximum error in the unlensed TT, TE and EE for `L <= 2500`. It is an average over a flat model, `omk = -0.05` and PPF
dark energy, from varying the tolerance (blank if errors are smaller for all the tolerances used, in at least one model). Interpolation of outputs was replaced by separate steps that are not counted, so this is the best case for
methods without an accurate interpolant.

| Method | Evaluations per step | Error 1e-4 | 3e-5 | 1e-5 |
|---|---|---|---|---|
| Calvo et al. 7(5), `RungeKutta75` | 9 | 1 | 1 | 1 |
| Tsitouras 5(4) | 6 | 0.87 | 0.90 | 0.93 |
| Calvo et al. 6(5) | 8 | 0.92 | 0.98 | 0.99 |
| Dormand-Prince 5(4) | 6 | 0.96 | 1.04 | 1.16 |
| Verner 6(5) | 8 | 0.95 | 1.03 | 1.17 |
| Higham-Hall 5(4) | 6 | 0.97 | 1.07 | 1.20 |
| Verner 7(6) | 10 | | | 1.05 |
| Prince 7(5) | 10 | 1.22 | 1.18 | 1.19 |
| Dormand-Prince 8(7) | 13 | 1.26 | 1.23 | 1.19 |
| Verner 8(7) | 13 | 1.45 | 1.39 | 1.35 |

The differences are small because more than half of the work is before the end of recombination, where the steps are mostly limited by stability. The
stability limit for real eigenvalues divided by the number of evaluations is 0.37 to 0.72 for these methods, and 0.52 here. Changing the tolerance by a
factor of 100 only changes the number of evaluations by 25-30%. No other explicit Runge-Kutta method is therefore likely to be much faster.

Tsitouras 5(4) needs slightly fewer evaluations, but its free interpolant is only fourth order, and there is some additional time for
each step. With an optimized implementation, in the time for a lensed CMB calculation with matter power (`lmax = 4000`, `kmax = 10`) and the
maximum integration errors of the lensed spectra for `L > 1000`, it is not better:

| Method | Tolerance | Time (ms) | TT | EE |
|---|---|---|---|---|
| `RungeKutta75` | 1 | 153 | 9e-6 | 1e-6 |
| Tsitouras 5(4) | 1 | 150 | 7e-5 | 1e-4 |
| Tsitouras 5(4) | 0.3 | 154 | 2e-5 | 3e-5 |
| Tsitouras 5(4) | 0.1 | 159 | 7e-6 | 1e-5 |

The advantage of the new method is therefore smaller errors for the same time, by a factor of 2 in TT and 30 in EE, rather than speed.

## Error control and step limits

- **Large scales.** Perturbations are of order `(k*tau)**2` outside the horizon, but the previous error norm was relative to
  `max(1, abs(y))`, so there was almost no error control there. Steps were instead limited to 2 Mpc for `q < 0.02` until the end of
  recombination. Now the floor of the norm is `min(1, max(1e-4, 0.3*(k*tau)**2))`, and the 2 Mpc limit is not needed. (It is
  kept for isocurvature initial conditions, where the perturbations of interest can be tiny compared to the initial ones, and
  for dark energy models without smooth evolution, where steps are also limited to 20 Mpc at all times as before. A
  limit of 30 Mpc gives errors of 2.6e-4 in the matter power at some `k` with `EarlyQuintessence`. That now has steps limited relative
  to the conformal time instead, using its largest oscillation rate, as for PPF below.)
- **Tabulated `w(a)`.** The short steps for models without smooth evolution were also used for any table, so a table of the same
  `w0`, `wa` took twice as long. Now the longest step is calculated from the table, as the shortest step in `log(a)` with
  `abs(Omega_de(a)*d^2w/dlog(a)^2)*dlog(a)**2 = 0.02` (but not less than 20 Mpc), and similarly for `dw/dlog(a)` at the start of the
  table, where the slope is discontinuous. For bumps with widths of 0.005 to 0.3 in `log(a)`, smooth steps,
  oscillations and random splines, integration errors of the matter and Weyl potential transfer functions are then less than 1e-6 at
  `k < 2`, compared to 1e-4 with no limit. The late-time CMB sources also use the longer time steps of other smooth models if the limit is
  more than 100 Mpc.
- **`AxionEffectiveFluid`** is also now treated as smooth, since its `w(a)` and sound speed only vary on the expansion time scale. For 28 random models with
  transition redshifts from 2 to 30000, integration errors are below 1e-6 in the transfer functions and 3e-5 in the lensed spectra and lensing potential. The
  longer time steps for the late-time CMB sources change the spectra by up to 2e-4. The previous limits would have made this model slower than before, as a method with
  more stages is less efficient if the limit sets the step size.
- **PPF.** The equations are the same, but written to need fewer divisions and to vectorize over modes. The variable `Gamma` relaxes at
  a rate of up to `31*a*H`, and at high redshift is too small for the error estimate to notice if long steps make this unstable. Without a
  limit this gave errors of up to 5% in the Weyl potential transfer function at some `k` for redshifts above 5 with massless neutrinos (the matter power
  was accurate to 6e-5). After recombination steps are therefore also limited to `4/(2*31)` of the conformal time, so that `step*rate < 4.7`, giving errors below 1e-6.
- **High-precision transfer functions.** With the better norm, `high_precision` reduces the tolerance by 10 for `q < 0.02` and does
  not change it at higher `q` (previously 100 and 10), with integration errors in the matter power around 1e-5 or less.
- **After recombination** steps can be up to 300 Mpc (previously 100), and are no longer limited to two output intervals
  past the output time. During reionization, where the generated polarization is small compared to the tolerance, that limit
  is kept.
- **Early transfer functions.** The evolution now starts before the first transfer function output. Previously the equations were
  integrated backwards from the usual starting time for outputs at redshifts above about `5e6`, with `delta_cdm` 4 times too
  large at `z = 3e7` for low `k`.
- **Repeated or unsorted redshifts** for the matter power spectrum now give a clear error (previously an integration error, or ending the process).
- **Restarts.** The step size is kept over approximation switches, rather than starting again from the default.

## Tight coupling

Comparing to a solution without tight coupling (from the stiff integrator below), ending tight coupling at `k/opacity = 0.1` gives
errors of 2e-4 in TT and EE at `L > 1000`, consistent with the [tight coupling note](2026-12-22-tight-coupling.md). The previous
integration errors happened to have the opposite sign, so the total error was only 1e-4. Reducing the integration error alone would
therefore have made default results slightly less accurate. Tight coupling now ends at
`k/opacity = 0.08/max(AccuracyBoost, 1)`, which makes the total error 1.2e-4 and takes about 1% longer.

## Batches

Between the first and last mode of a batch making an approximation switch, derivatives are evaluated mode by mode, which
was 10-20% of the work. The modes of a batch now stop evolving damped radiation together, and at `k > 0.2/Mpc`
change to the massive neutrino fluid together, at the latest of their times. This removes most of that work at high `k`. Other
switches stay mode by mode: making the late radiation switches together changes the matter power by 2-3e-4 with a sawtooth in `k`, and
the neutrino fluid switch at lower `k` adds changes in the neutrino perturbations of up to 1e-3 that vary from batch to batch. The two shared
switches change the matter transfer functions by about 2e-5 compared to evolving modes singly, mostly at `k/h` of 3-8 (up to 1e-4
for neutrino masses of several eV or neutrino isocurvature modes). This replaces the statement in the
[batching note](2026-12-18-batched-k-evolution.md) that no switch times are shared.

## Accuracy

Maximum fractional errors in the lensed spectra from the time integration, compared to the same version with
`IntTolBoost = 8`:

| Model | | TT, `L < 1000` | TT, `L > 1000` | EE, `L < 1000` | EE, `L > 1000` |
|---|---|---|---|---|---|
| flat LCDM | before | 5e-5 | 1e-4 | 3e-5 | 2e-4 |
| | now | 1e-5 | 6e-6 | 9e-7 | 1e-6 |
| `omk = -0.05` | before | 5e-5 | 1e-4 | 6e-5 | 1e-4 |
| | now | 9e-6 | 4e-6 | 9e-7 | 9e-7 |
| `mnu = 1` | before | 4e-5 | 1e-4 | 4e-5 | 1e-4 |
| | now | 6e-6 | 5e-6 | 8e-7 | 9e-7 |
| fluid dark energy | before | 5e-5 | 1e-4 | 4e-5 | 1e-4 |
| | now | 2e-5 | 4e-6 | 1e-6 | 1e-6 |
| `EarlyQuintessence` | before | 7e-4 | 1e-4 | 2e-4 | 2e-4 |
| | now | 3e-4 | 2e-5 | 4e-5 | 5e-5 |
| CDM isocurvature | before | 4e-4 | 2e-3 | 5e-4 | 3e-3 |
| | now | 4e-5 | 1e-4 | 3e-6 | 3e-4 |

Matter transfer function errors are about 1e-5 or less with `high_precision`. They were about 1e-6 before, but with other approximation
errors of about 1e-4 this makes no difference.

The baryon-CDM relative velocity transfer function had errors of order unity at `k < 0.01` in runs without CMB spectra, as it is a small difference of
velocities on large scales. The error is now about 1e-5.

Spectra change by up to about 2e-4 at high `L`. `testIntegrationAccuracy` in `camb/tests/camb_test.py` checks the integration errors.

## Is a stiff integrator useful?

It is sometimes suggested that an implicit (stiff) integrator, with no tight coupling or other approximations, can be about as
fast as CAMB. To test this, the flat LCDM equations with massless neutrinos were implemented in Fortran with ESDIRK methods
(Kennedy-Carpenter 4(3) with six stages, and 5(4) with eight). This was in a full CMB calculation, evolving the same four modes at a time,
with dense output and all the sources. It has no tight coupling, slip expansion, or late-time radiation approximation, but uses the
same damped-mode truncation of the hierarchies. Radiation is given no weight in the error norm once `k*tau > 45` after recombination.
This is not included in CAMB.

Evolution time including the sources, for `lmax = 4000` with massless neutrinos and one thread (minimum over interleaved runs), and
maximum error in the unlensed TT, TE and EE for `L < 2500` compared to the stiff integrator with a tolerance of 1e-9:

| Method | Time (ms) | Error |
|---|---|---|
| CAMB before | 49 | 2.6e-4 |
| CAMB with the new integrator (prototype) | 34 | 2.7e-4 |
| ESDIRK 5(4), tolerance 4e-6 | 31 | 3.6e-4 |
| ESDIRK 5(4), tolerance 1e-6 | 33 | 5e-5 |
| ESDIRK 5(4), tolerance 3e-7 | 38 | 1.5e-5 |
| ESDIRK 5(4), tolerance 1e-6, sparse LU | 187 | 5e-5 |
| ESDIRK 5(4), tolerance 1e-6, dense LU | 724 | 5e-5 |

- The claim is true if the linear systems are solved by hand-written elimination that uses the structure of the equations (each multipole
  hierarchy only couples to the rest through a few variables): then an implicit stage costs little more than
  evaluating the derivatives. With general linear algebra it is 5-20 times slower.
- The approximations are therefore not needed for speed. CAMB errors in the table are nearly all from them: the largest, in EE at
  `L < 1000`, is reduced by `TimeSwitchBoost`, and those at higher `L` by ending tight coupling earlier.
- For the same time as the new explicit integrator it is more accurate, but not significantly faster. It gains most where the explicit method is limited
  by stability (before recombination at `k > 0.2`) and at late times at low `k`, and loses for `k > 0.1` at late times.
- The elimination has to be derived and coded separately for massive neutrinos, curvature, each dark energy model, evolved
  recombination and 21cm, none of which are in the prototype, while the explicit integrator only needs the derivatives. So it is not
  an obvious replacement, and a general stiff option using only the derivatives would be much slower. The most
  useful application is probably as an independent check of the approximations in simple models.

## Other uses

### Tensors

Tensors also use `RungeKutta75`, with a tolerance 10 times smaller, interpolated outputs, and steps limited to 5% of the
conformal time after tight coupling (the large-scale polarization is small compared to the tolerance). Maximum fractional errors from the time
integration, and the total time for tensors only with one thread:

| | Evaluations | Time (ms) | TT | EE | BB |
|---|---|---|---|---|---|
| before, `L <= 600` | 1.10M | 100 | 3e-4 | 5e-4 | 5e-4 |
| now, `L <= 600` | 0.42M | 75 | 7e-6 | 2e-5 | 3e-7 |
| before, `L <= 1500` | 1.45M | 150 | 2e-3 | 2e-3 | 2e-3 |
| now, `L <= 1500` | 0.66M | 123 | 1e-4 | 3e-5 | 3e-5 |

The neutrino hierarchy is now evolved to `l = 10` rather than 6 by default, which takes 3% longer. This was the main remaining error at high
`L`: for `L <= 600` the errors from the length of the hierarchies in TT are now 3e-4 rather than 3e-3, and in EE and BB for `L > 150` below
8e-4 rather than 3e-3. Errors from the photon hierarchies and from the sampling in `k` are up to 5e-3 at low `L` and where the spectra are
small.

The [damped modes](2026-12-23-hierarchy-closure.md) used to close the scalar polarization hierarchy (`tail_E3`) could also be used for the
tensor intensity and neutrinos, which have the same couplings for `l >= 2` in flat models. With three modes for each this makes errors from the
hierarchy at least 10 times smaller in TT and 2 to 4 times in EE and BB for `L < 100`. This is not used, as it takes no less time (there are as
many variables), other errors are as large, and truncated hierarchies would still be needed for non-flat models.

Tight coupling is only to leading order in `1/opacity` for tensors and vectors. The polarization sources are only needed well after it ends, when
the multipoles have relaxed to the solution of the full equations, so tensor spectra change by less than 4e-5 if it ends up to three times later.
Higher orders are therefore not needed, and ending later does not save time.

### Vectors

Vectors use the same settings. Tight coupling was previously ended inside the derivative routine, so that the equations could
change within a step, and it ended too late: at `1/(opacity*tau) = 0.01` for all but the smallest `k`, rather than 0.005, and later still
for `k < 1e-4*opacity`. It now ends at a time calculated in advance, as for scalars and tensors.

For both tensors and vectors, tight coupling now also ends before the start of recombination, where the sources are first needed. The
expansion for vectors and the tensor sources assumed that the opacity varies as `1/a**2`, which stops being true then. This makes no difference for standard models, but errors in E
and B of 1e-3 to 7e-3 for `ombh2 = 0.08` or `TCMB = 1.5` are now below 4e-5 (for `TCMB = 1.5` the tensor E spectrum still changes by 1e-2 with the
tolerance of the recombination calculation). The errors also now decrease with `AccuracyBoost`.

Comparing with ending tight coupling 5 times earlier, for which the old and new code agree, EE at `L = 2` was 2% too large at default
accuracy (16% with accuracy boosts of 2, which include smaller `k`), and EE and BB had errors of up to 1% for `L` up to about 50. Errors in TT,
EE and BB are now about 5e-5.

The neutrino hierarchy is evolved to `l = 12` rather than 30, which changes the spectra by about 1e-5. Vectors-only calculations are about 15%
faster from the integrator, and 14% from this.

### Early quintessence backgrounds

These also use `RungeKutta75`, with steps that can be longer than the spacing of the background table, which is interpolated. For typical
parameters the background takes 1.7 to 2.9 ms rather than 6 to 13 ms, and `H(z)` agrees with much smaller tolerances to about 1e-7.

Errors were previously relative to one for `|phi| < 1`, which is too large when the field has decreased a lot. They are now
relative to a tenth of the oscillation amplitude. For example, `n = 1`, `zc = 1000` and `fde_zc = 0.1` gave errors in `H` of
6e-3 today, which are now 5e-6.

### Recombination

This now also uses `RungeKutta75`, see [Recombination integrator](2026-12-27-recfast-integrator.md), and `RungeKuttaDP45` is removed.
