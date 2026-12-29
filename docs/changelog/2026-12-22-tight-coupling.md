# Scalar tight coupling expansion

## Change

The scalar tight coupling equations (`equations_scalar.f90`) are rederived from the full equations, with corrections and
higher-order terms. The derivation is in the new notebook `docs/TightCoupling.ipynb`, using `camb.symbolic`, which also
checks that the expressions agree with the Fortran code and tests the convergence of the expansion numerically.

Corrections to the previous second-order expressions:

- the derivative of the photon heat flux used for `pig` and `pigdot` had `opacity*slip` where it needed
  `opacity*(vb - 3/4*qg)`, and a missing factor of 4/3 in the pressure terms. It is now obtained consistently from the
  baryon velocity derivative and the slip.
- `sigmadot` was missing `1/Kf(1)` and `addot/a` the curvature term in non-flat models (both very small effects).
- `Evolve_baryon_cs` now uses the same baryon pressure in the baryon and photon velocity equations.
- the values of the `l = 2, 3` moments set at the end of tight coupling keep consistent orders.

New terms:

- the photon anisotropic stress has the leading third-order terms;
- the slip `(vb - 3/4*qg)'` has the main second-order terms rather than being first order;
- the slip uses the expansion of `vb - 3/4*qg` rather than the difference of the evolved velocities. In the tight
  coupling equations errors in the evolved difference grow as `a^2` at early times, which gave errors in the neutrino
  velocity isocurvature mode from the initial conditions and the first integration steps (negligible for adiabatic
  modes).

Correcting `qgdot` alone would make the results slightly worse, since the error partly cancelled the missing third-order
terms.
The option `second_order_tightcoupling = .false.` is removed.

(Tight coupling now ends at `k/opacity = 0.08`, see the [integrator note](2026-12-25-low-dispersion-integrator.md), or 0.2 for
modes damped by photon diffusion. The current errors, and the effect of each order, are in
[perturbation_approximations.pdf](perturbation_approximations.pdf).)

Since the expansion is more accurate, with this change tight coupling ended later at high `k`, at
`k/opacity = 0.1/max(AccuracyBoost, 1)` rather than `0.065/AccuracyBoost` (errors grow rapidly for larger values, so it
is not increased for `AccuracyBoost < 1`). The same value is used for all `k`: the previous smaller value of `0.02` for
`k < 500/tau0` is not needed with the new expansion, where the separate limit `1/(opacity*tau) < 0.005` keeps
`k/opacity` below about `0.04` for standard parameters.

The `1/(opacity*tau)` limit is unchanged by default, but is now also divided by `max(AccuracyBoost, 1)`, so that all
scalar tight coupling errors decrease with `AccuracyBoost` (the limit also applies to tensors). It matters for unusual
models: for `TCMB = 1.5` with `AccuracyBoost = 2` the EE error is `8e-5`, but would be `1.2e-3` with the limit fixed at
`0.005`.

## Accuracy and speed

This is for the original change, ending at `k/opacity = 0.1`. Maximum fractional differences from a calculation ending tight coupling at `k/opacity = 0.0065` and
`1/(opacity*tau) = 0.0005`, for `2 <= l <= 4000` in the flat LCDM case and `l <= 3000` otherwise (`l < 1000` for CDM
and baryon isocurvature, as the spectra are very small at larger `l`). This is for unlensed spectra with
`IntTolBoost = 4`, to isolate the error from tight coupling: in CMB-only runs with default settings integration errors are about `1e-4` (TT)
and `2e-4` (EE) for adiabatic modes with lensing, and larger without lensing or for isocurvature modes.

| model | TT before | TT after | EE before | EE after |
|---|---|---|---|---|
| flat LCDM | 3.6e-4 | 1.8e-4 | 4.2e-4 | 2.0e-4 |
| `omk = 0.05` | 3.0e-4 | 1.6e-4 | 3.8e-4 | 1.8e-4 |
| `omk = -0.2` | 3.6e-4 | 1.7e-4 | 4.2e-4 | 2.0e-4 |
| `ombh2 = 0.05` | 5.3e-4 | 2.1e-4 | 9.8e-4 | 2.6e-4 |
| CDM isocurvature | 3.6e-4 | 7.1e-5 | 4.1e-4 | 8.7e-5 |
| baryon isocurvature | 1.3e-2 | 3.1e-3 | 6.3e-2 | 8.0e-3 |
| neutrino density isocurvature | 3.0e-4 | 1.7e-4 | 3.9e-4 | 1.9e-4 |
| neutrino velocity isocurvature | 4.6e-4 | 1.7e-4 | 7.2e-4 | 1.8e-4 |

The matter power spectrum error goes from `1.4e-5` to `4e-6`. The new expansion with the previous switch at
`k/opacity = 0.065` has errors of only `3e-5` in flat LCDM, and ending at `0.13` gives `6e-4`.

Ending tight coupling later reduces the number of derivative evaluations by about 10%, which is 4-5% of the time for
CMB-only runs, or 7% for the transfer functions with matter power to `kmax = 10` (single thread).
