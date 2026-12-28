# Flat Source Integration Speed

**Later changes:** the integration loops and Bessel table layout were replaced ([2026-12-23-batched-flat-integration.md](2026-12-23-batched-flat-integration.md)),
the wavenumber range changed ([2026-12-25-open-model-k-range.md](2026-12-25-open-model-k-range.md)), and runs with source windows
also use the longer recombination steps ([2026-12-21-redshift-window-accuracy.md](2026-12-21-redshift-window-accuracy.md)).

## Summary

With CMB lensing on (the default), the line-of-sight integration of the sources against
the Bessel functions took most of the time of a flat run. Three changes make a default
lensed `lmax = 4000` run about 2x faster in total (single thread: 1.37s to 0.66s after
the first call; `lmax = 6000`: 2.6s to 1.0s), with results changed by up to 1e-4.

- **Loop order.** `DoFlatStandardIntegration` (all flat runs without redshift-window or
  custom sources, including tensors) loops over time steps on the outside and multipoles
  on the inside. At each time step the multipoles being integrated form one contiguous
  range, so the inner loop has unit stride in the Bessel table and no reduction, and the
  compiler vectorizes it without `-ffast-math`. Each multipole's sum over time is still
  accumulated in time order. `bessel_horner` is now indexed `(l index, coefficient, x
  interval)` to match, and stored in single precision (`bessel_kind` in `bessels.f90`;
  the cubic interpolation is only accurate to about 1e-4, and results change by about
  1e-7).
- **Recombination time step.** `dtaurec_q` was `4/qmax`, with `qmax` set by `max_eta_k`.
  For accurate lensing `max_eta_k` is 90000 (at `lmax = 4000`) rather than the 10000
  needed for the CMB, which made the time steps through recombination 0.6 Mpc. The
  lensing sources are smooth in time, so with lensing (and no window or custom sources)
  the step now uses `min(max_eta_k, max(20000, 5*max_l))`, giving 2.8 Mpc at
  `lmax <= 4000`. This also speeds up the mode evolution output and the non-flat
  integration. Runs without lensing are unchanged (they use `4/qmax` with
  `max_eta_k = 2.5*lmax`, 5.6 Mpc, which is measurably less accurate at low L).
  The output spacing had also been limiting the evolution steps of the modes with
  `0.002 < q < 0.02`, which the integration tolerance alone allows to be so long that TT
  at `L < 100` had errors of up to 2.5e-4. These modes are now also limited to steps of
  2 Mpc up to the end of recombination (`small_step_max_q` in `equations.f90`), reducing
  that to below 1e-5 for 2.5% more evolution work. (Most models no longer need this limit with the error control of the
  [new integrator](2026-12-25-low-dispersion-integrator.md).)
- **Bessel table range.** With lensing the table was built to `x = max_eta_k`, though the
  Bessel integration stops at `k*tau0 = 3.6*max(850, lmax)*AccuracyBoost` (smaller
  scales use Limber for the lensing potential). The table now stops there:
  at `lmax = 4000` the process peak memory goes from 640 MB to 190 MB and the first call
  from 2.4s to 0.8s.

`InterpolateSources` also reads transposed copies of the source arrays with unit stride.

## What was not changed

- The lensing potential still uses Limber only for `L > 400*sqrt(AccuracyBoost*LimberBoost)`.
  Switching at L = 100 or 200 leaves the lensing power as accurate but makes the
  temperature-lensing and E-lensing correlations 1e-3 of `sqrt(C^pp C^XX)` worse at
  L = 100-400, for little time now that the integral is fast.
- The CMB sources are still integrated at all late times for all `k` when lensing is on.
  Cutting them off as in unlensed runs only saves 7% and removes late-time ISW that
  modified late-time models (and the temperature-lensing correlation) need.
- Computing the lensing power from Limber integrals over time (as for redshift windows)
  was tested: at default accuracy it is 2-5 times less accurate at high L than the
  existing Limber-in-`k`, because of the coarse late time steps.

## Validation

- Against `AccuracyBoost = lAccuracyBoost = 3` references (`lmax = 4000` and `2500`), the
  rms errors of the lensed TT, EE, TE and of the lensing power and its correlations are
  unchanged to within 5% (e.g. TT 2.5e-4 to 2.7e-4 at L > 400; a step of `4/q` with
  `q = 2.5*lmax/tau0` instead doubles the low-L TT error).
- Changes from the previous code: TT up to 1e-4, TE 9e-5 of `sqrt(TT EE)`, EE and
  lensing power below 5e-6, for flat, non-flat, tensor, dark energy and matter power
  runs; redshift-window spectra 5e-8.
- `python -m unittest camb.tests.camb_test camb.tests.batched_evolution_test` and
  `python -m camb.check_accuracy inifiles/planck_2018.ini` pass.

Runs with redshift windows or custom sources (`DoFlatIntegration`) were changed to the same loop
order afterwards, with separate start times for the CMB and window sources, and are about 1.9x
faster than before with spectra unchanged to about 1e-8.
