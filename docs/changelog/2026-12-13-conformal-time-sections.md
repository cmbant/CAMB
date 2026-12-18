# Conformal time and age integration in sections of scale factor

## Summary

`CAMBdata_DeltaTime` (conformal time) and `CAMBdata_DeltaPhysicalTimeGyr` (age) used a single Romberg
integration in `a` over the whole range. For a range starting at `a=0` the number of steps is then
set by the structure at early times (matter-radiation equality, or early dark energy), so the whole
range is sampled at that resolution. They now call `Integrate_a_sections`, which for `a1 < a2/4`
integrates in up to 14 sections with `a` ratios of 4 (the last one from `a1` to about `1.5e-8 a2`).
Narrower ranges, and negative `a1`, use a single Romberg integration as before (but with the
tighter tolerance below).

The tolerance for each section is 100 times smaller than requested. Sections only need a few
steps, so this costs little, and it keeps the result at least as accurate as before: the old
integral was much more accurate than the requested tolerance at late times, and the consistency
check on transfer function output times in `CalcScalarSources` (which compares `tau0` to a sum of
time differences to 5e-5 Mpc, about 4e-9) relies on that.

Narrow ranges (`a1 >= a2/4`) use the same tighter tolerance, so that sums of integrals over
adjacent ranges agree with integrals over the whole range: with the requested tolerance,
`conformal_time_a1_a2(0.25, 1)` for an oscillating `n=1.5` early dark energy model was 2.4e-4 Mpc
off (now below 1e-7 Mpc); results for standard models are unchanged.

The tighter tolerance is not taken below `1e-12` (or the requested tolerance, if smaller):
at `AccuracyBoost = 4` with `IntTolBoost = 4` the requested tolerance is about 3e-14, and 1% of it is
below what rounding errors allow the Romberg iteration to reach, so every section ran to the
maximum number of iterations (20 s for an early dark energy background, 0.1 s now). The Romberg
integration also now stops at once if the integral is not finite (e.g. NaN input parameters),
rather than running all its iterations.

## Results

Errors are relative to direct integration in `log a` with `scipy.integrate.quad`, at default
accuracy; times are for one call of `conformal_time(0)`.

| model | before | after |
|---|---|---|
| LCDM | 0.38 ms, error 1.3e-10 | 0.019 ms, error 2e-13 |
| three massive neutrinos | 0.38 ms, error 1.3e-10 | 0.020 ms, error 2e-13 |
| `w0`, `wa` (PPF) | 0.95 ms, error 1.3e-10 | 0.034 ms, error 2e-13 |
| axion effective fluid | 1.7 ms, error 3e-11 | 0.034 ms, error 2e-13 |
| early quintessence, `zc=1e5` | 48 ms | 0.34 ms |
| early quintessence, `zc=1e6` | 440 ms | 1.3 ms |

For early quintessence the error before depends on the parameters (1e-8 to 6e-7 for `zc=1e5`), and
those runs printed hundreds of "mismatch in integrated times" warnings from `CalcScalarSources`,
which no longer appear. Over 13 models, including curvature, `N_eff = 6`, fluid and PPF dark energy
and early quintessence with `zc` up to `1e6`, the conformal time is now accurate to 5e-11 and the
age to 5e-9. `get_background` and `set_params` with `thetastar` are faster as a result (4.5 to
1.2 ms for LCDM `thetastar`); `get_results` is unchanged.

The age integral used a looser tolerance (1e-4) and was 2.0e-5 low; it is now accurate to 2e-10,
so **ages increase by a fractional 2e-5**. An age calculation takes 0.008 ms rather than 0.005 ms.

Lensed spectra change by at most 1e-7 and the matter power spectrum by at most 2e-6 (with three
massive neutrinos; less otherwise).

`testBackground` now compares the conformal time (to 5e-11) and age (to 1e-8) with direct integrals.
On the previous code the conformal time comparison fails by a factor of about three and the age by
a factor of 2000.

The sound horizon (`CAMBdata_sound_horizon`), `cosmomc_theta` and the damping scale `kD` also
integrated from `a = 1e-8` or `1e-9` in one Romberg pass with uniform steps in `a`, so any feature at
small `a` forced tiny steps over the whole range (found by an external review). They now use
`Integrate_a_sections`. `sound_horizon(z = 0)` takes 0.02 ms rather than 0.53 ms for LCDM, 0.15 ms
rather than 13.7 ms for early quintessence with `zc = 1e4`, and 0.6 ms rather than 450 ms for
`zc = 1e6`; values change by at most 8e-7, within the 1e-6 integration tolerance (derived `kd` for
`zc = 1e4`; 4e-8 or less otherwise). The sound horizons at `z_star` and `z_drag` used in every run were
already fast (below 1 ms).
