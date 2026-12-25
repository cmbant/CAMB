# Larger kmax for the lensing potential

With default settings `C_phiphi` was too low at high `L`, because of two cutoffs in wavenumber:

- The line of sight integral stops at `k = max_eta_k / tau0`, where `max_eta_k = 18000 * lens_potential_accuracy`. The
  automatic value was `max(4, (lmax - 1500) / 500)`, giving `k = 5/Mpc` for `lmax <= 3500`.
- HMcode and Halofit integrate over the linear power spectrum, which is calculated up to the same `k`, or to `10/Mpc` if
  that is larger, and extrapolated above that.

Before the time integration was improved in 2.0.6, these were partly cancelled by an error of opposite sign.

Extra wavenumbers are now fast, so the automatic value is `max(10, lmax / 400)`, giving `k = 13/Mpc` for `lmax <= 4000`. This extends
both ranges, and explicit `lens_potential_accuracy` values give the same results as before.

Error in `C_phiphi` in percent, compared to `lens_potential_accuracy = 40` with linear power to `60/Mpc`:

| `lmax` | before: `L = 1000` | 2000 | 3000 | 4000 | now: `L = 1000` | 2000 | 3000 | 4000 |
|---|---|---|---|---|---|---|---|---|
| 2000 | -0.06 | -0.23 | | | -0.02 | -0.07 | | |
| 3000 | -0.06 | -0.23 | -0.49 | | -0.02 | -0.07 | -0.11 | |
| 4000 | -0.05 | -0.17 | -0.33 | -0.54 | -0.02 | -0.07 | -0.11 | -0.15 |
| 5000 | -0.04 | -0.12 | -0.21 | -0.30 | -0.02 | -0.05 | -0.08 | -0.11 |
| 6000 | -0.03 | -0.09 | -0.14 | -0.19 | -0.01 | -0.04 | -0.06 | -0.08 |
| 8000 | -0.02 | -0.05 | -0.08 | -0.10 | -0.01 | -0.03 | -0.04 | -0.05 |

Errors fall by similar or larger factors with `takahashi`, `mead2020_feedback` and `PTHalofit`, massive neutrinos, non-flat models,
dynamical dark energy and early dark energy. The error in lensed BB at `l = 2000` falls from about 5e-4 to 2e-4.

Default calculations take up to about 10% longer. Uncertainties in the non-linear modelling are much larger than these numerical errors.
