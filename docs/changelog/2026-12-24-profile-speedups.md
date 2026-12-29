# Further speed-ups from profiling

**Later changes:** non-linear lensing now uses `kmax = 5/Mpc` ([2026-12-26-source-sampling-small-scale-power.md](2026-12-26-source-sampling-small-scale-power.md)),
and the step limits and `high_precision` tolerances are those in [2026-12-25-low-dispersion-integrator.md](2026-12-25-low-dispersion-integrator.md).

Several independent changes, found by profiling runs with `lmax = 4000` and other common settings.

## Integration over wavenumber

- Above the wavenumbers needed for the CMB (`k*tau0 = 2 lmax`, now at most `lmax + 2200` without redshift windows or custom sources) the
  `C_l` integrals used steps of 0.04 in `k`, too long at the start of this range. They are now logarithmic (0.015), as the lensing
  potential is smooth in `log(k)`. For default settings its error from this sampling falls from 3e-3 (`lmax = 1500`), 1e-3 (2500) and
  3e-4 (4000) to less than 1e-4, and that of lensed BB similarly. There are also fewer wavenumbers for `lmax > 2200`.
  Unlensed spectra (but not lensed ones) change by up to 5e-4 near `lmax` (1e-3 for `lmax = 6000`).
- `C_l` are summed over blocks of multipoles, with the contributions to each source only calculated once.
- Second derivatives of the sources in `k` are calculated for many times together, without another copy of the array.

The new sum over sources fixes cross-spectra of custom sources with redshift windows, which did not have the factor of `l(l+1)/2` for lensing windows, or
the magnification of number counts (`counts_lensing`).

## Evolution

- Dark energy with smooth `w(a)` can use the same long time steps as a cosmological constant (100 rather than 20 Mpc). Results change by < 1e-6.
- PPF and fluid dark energy perturbations are calculated for a batch of modes together.
- Fluid dark energy (`dark_energy_model = "fluid"`, the default for `w /= -1`) followed its sound waves at all wavenumbers, which took most of the
  time. The dark energy perturbations are negligible well inside the sound horizon, so the sound speed is limited to `c_s k = 200 a H`
  (times `AccuracyBoost`; now 100). It is not limited for custom sources or time evolution outputs, which can use the dark energy perturbations directly.
  The total matter transfer function changes by about 2e-6 for `w = -0.8, wa = 0.1`, and by 2e-5 for the extreme `w = -0.7, wa = 0.65`.
- `Transfer.high_precision` reduces the integration tolerance by 100 only for `k < 0.02/Mpc`, where the baryon-CDM relative velocity needs it, and by
  10 for larger `k`. The matter transfer functions change by about 1e-6.

## Non-linear lensing

The non-linear correction for lensing now uses linear matter power calculated to at least `k = 10/Mpc` (times
the accuracy boosts) rather than 5, as the power beyond this is
extrapolated in the integrals over halo mass. The non-linear lensing potential was low because of this, by 0.16% at `L = 2000` and 0.25% at
`L = 4000` compared to `k = 40` and more redshifts. This is now 0.10% and 0.16%, for 1% more time.
The change is larger in some models: `C_phiphi` rises by 0.28% at `L = 2000` in the `nonlin_lmax2500` regression case. Matter power
outputs calculated with `NonLinear_both` also extend to this `k`.

## Tensors

In flat models scalars and tensors now use the same multipoles, so the Bessel function table is not calculated twice in each call.
Tensor EE changes by 2e-3 at `l = 16`, which was interpolated, and by < 3e-5 at `l >= 20`.

## Speed

Time in milliseconds on one thread, for `camb.get_results` with `mnu = 0.06` and default accuracy settings. Four threads are similar, but
timings are noisier.

| | before | after |
|---|---|---|
| `lmax = 2500` | 253 | 241 |
| `lmax = 4000` | 313 | 279 |
| `lmax = 6000` | 472 | 383 |
| `lmax = 4000`, non-linear matter power at 50 redshifts to `kmax = 10` | 457 | 392 |
| only the matter power | 93 | 76 |
| `lmax = 4000`, `w = -0.9, wa = 0.2`, PPF | 479 | 339 |
| `lmax = 4000`, `w = -0.9, wa = 0.05`, fluid | 1356 | 328 |
| `lmax = 4000` with tensors | 572 | 404 |
| `lmax = 4000`, `omk = 0.05` | 1594 | 1379 |
| `lmax = 4000`, `omk = -0.02` | 1226 | 1035 |
| `lmax = 2500`, three number count and two lensing windows | 1220 | 1088 |
| new initial power spectrum with the same transfer functions | 22 | 16 |
