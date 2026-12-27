# Recombination integrator

RECFAST now uses the same integrator as the perturbations, `RungeKutta75`, and `RungeKuttaDP45` is removed. The time for recombination is about 15%
less (0.75 ms rather than 0.9, one thread), and `x_e` is smoother where hydrogen stops following Saha equilibrium.

## Changes

- Steps can be up to two rows of the table, with outputs interpolated. Before there was at least one step for each row, and one or more restarts for
  each row while hydrogen was following Saha.
- The tolerance is `1e-7/IntTolBoost`.
- The helium rates are only calculated while helium is recombining. This gives identical results, and saves 13% of the time.
- While hydrogen follows Saha, `x_H` is calculated algebraically where it is needed by the helium rate, rather than integrating its derivative.
- Hydrogen is integrated once Saha with the first-order lag gives `x_H < 0.995`, rather than 0.99.
- Helium is integrated once the Saha `x_He` is below 0.997, rather than 0.998.

## Step size and tolerance

Interpolating over longer steps needs fewer evaluations, but gives small discontinuities in the higher derivatives of `x_e`. These are used by the
sources, so with steps of four rows `C_l` at `L = 2` changed by `1e-3` for neutrino velocity isocurvature modes, although `x_e` was accurate to
about `1e-5`.

With a tolerance of `1e-6` the direct effect on `C_l` is below `1e-6` for adiabatic modes. However, small differences in `x_e` also change the steps used for the
perturbations, so at default accuracy the `C_l` changed by up to `1e-4` (within the error of the perturbation integration). With `1e-7` differences from
an exact solution of the recombination equations are much smaller than the errors from the perturbations.

The table still has 2046 rows. Half of this is enough for the CMB, but gives errors of 1% in the 21cm power spectrum at `z = 50`.

## Leaving Saha equilibrium

Just after the integration starts the equations are stiff, as the ionization fractions relax quickly to a value close to equilibrium. Starting later is
faster, but the first-order lag is less accurate. Errors just after the change, compared with integrating from much earlier, for `YHe = 0.24` and 0.45:

| Helium integrated below | Evaluations | `x_e`, `YHe = 0.24` | `x_e`, `YHe = 0.45` |
|---|---|---|---|
| 0.998 | 3757 | 3e-7 | 1e-6 |
| 0.997 | 3585 | 1e-7 | 2e-6 |
| 0.995 | 3621 | 8e-7 | 9e-6 |
| 0.99 | 3510 | 2e-5 | 1e-4 |

(with a tolerance of `1e-6`). For hydrogen, the error in `x_e` is `5e-7` rather than `7e-6` before, and the fractional error in its second derivative
`3e-3` rather than `3e-2`.
