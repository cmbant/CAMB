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
- the slip uses the expansion of `vb - 3/4*qg` rather than the difference of the evolved velocities. In the tight coupling
  equations errors in the evolved difference grow as `a^2` at early times, which gave errors in the neutrino velocity
  isocurvature mode from the initial conditions and the first integration steps (negligible for adiabatic modes).

Correcting `qgdot` alone would make the results slightly worse, since the error partly cancelled the missing third-order terms.
The times at which tight coupling ends are unchanged. The option `second_order_tightcoupling = .false.` is removed.

## Accuracy

Maximum fractional differences from a calculation ending tight coupling at ten times smaller `k/opacity` and
`1/(opacity*tau)`, for `2 <= l <= 4000` in the flat LCDM case and `l <= 3000` otherwise (EE for `l < 1000` for the CDM
isocurvature mode, as larger `l` is very small). This is for unlensed spectra with `IntTolBoost = 4`, to isolate the error
from tight coupling: in CMB-only runs with default settings, integration errors of about `1e-4` (TT) and `2e-4` (EE) are larger.

| model | TT before | TT now | EE before | EE now |
|---|---|---|---|---|
| flat LCDM | 3.6e-4 | 3.2e-5 | 4.2e-4 | 3.5e-5 |
| `omk = 0.05` | 3.0e-4 | 3.2e-5 | 3.8e-4 | 3.5e-5 |
| `omk = -0.2` | 3.6e-4 | 3.2e-5 | 4.2e-4 | 3.5e-5 |
| `ombh2 = 0.05` | 5.3e-4 | 7.2e-5 | 9.8e-4 | 1.5e-4 |
| CDM isocurvature | 6.2e-4 | 6.1e-5 | 4.1e-4 | 4.4e-5 |
| baryon isocurvature | 2.1e-2 | 1.5e-3 | 1.3e-2 | 1.3e-3 |
| neutrino density isocurvature | 3.0e-4 | 3.2e-5 | 3.9e-4 | 4.4e-5 |
| neutrino velocity isocurvature | 4.6e-4 | 3.5e-5 | 7.2e-4 | 4.0e-5 |

The matter power spectrum error goes from `1.4e-5` to `2e-6`. Timing is unchanged within measurement error.
