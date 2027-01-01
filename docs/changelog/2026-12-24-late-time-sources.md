# Late-time CMB sources

Longer time steps for the line of sight integral for the CMB in flat models, at times after recombination where the sources are smooth. They are
only used for scalar modes without tensors, redshift windows or custom sources (`SmoothLateSources` in `results.f90`), and if the dark energy
is known to be smooth: a cosmological constant, or fluid or PPF with `w, wa`, but not a tabulated `w(a)` or early dark energy fields, which can
oscillate at late times. (`AxionEffectiveFluid`, `EarlyQuintessence`, and a tabulated `w(a)` without narrow features, are now also included, see the
[integrator note](2026-12-25-low-dispersion-integrator.md).)

## Time steps

The sources were sampled every `tau0/500` (28 Mpc) after recombination, as in CAMB 1. The steps are now 1.5 times longer, except

- before `tau = 1500 Mpc` (or 2.5 times the end of recombination if later, for low matter densities), for the early ISW effect,
- after reionization, for at least 1000 Mpc and up to at least `tau = 6500 Mpc`, where the visibility falls quickly,
- within 500 Mpc of today, where the lensing kernel varies quickly.

During reionization there are still at least 50 steps, so they are shorter if it is early or sharp. For the default width at low optical depth these
would be longer than the other steps, so the 1.5 times longer steps are used there. Using short steps from the start of reionization instead did
not change the errors in TT or EE for six reionization histories, and reduced those of the lensing potential for `30 < L < 400` (from at most 2.1e-4 to
1.4e-4), but took up to 4% longer.

This is a different setting from the maximum step of the integration of the perturbation equations, which is unchanged. The largest `k` at which
the lensing potential uses Bessel functions rather than the Limber approximation (`LensingResolvedq`) is reduced by the same factor, as it is
the largest resolved by the steps.

## Results

- Time for one thread, lensed CMB with default accuracy: 11% less for `lmax = 2500`, 8% for 4000 and 5% for 6000.
- Changes are up to 7e-5 in TT, 3e-5 in EE and 1.3e-4 in the lensing potential for six standard models. Over 24 random models with a wide range of
  parameters (including `w, wa`, optical depth 0.03 to 0.16, sharp and slow reionization and neutrino masses up to 1.2 eV) the largest changes are
  1e-4 in TT and EE and 2.5e-4 in the lensing potential, and the errors compared to a high accuracy calculation are not larger.
- Compared to steps 6 times shorter, the lensing potential for `L > 30` has errors up to 1.3e-4 rather than 9e-5
  (2.1e-4 rather than 4e-5 for reionization at `z = 6`).
- The temperature-lensing correlation at `L > 900` (less than 0.002) is not resolved to better than about 5% by the default time steps, before or
  after these changes. It changes by up to 4e-5 of `sqrt(PP TT)`, and the error compared to short steps is 1.3e-4 rather than 9e-5.
  `testFlatIntegrationMethods` compared this to 1% between runs with and without custom sources, which only agreed because they had the same steps,
  so for `L > 900` it now tests the difference relative to `sqrt(PP TT)`.

## Tried but not used

The Limber approximation for the late CMB sources at `L > 400`, except around reionization, where direct integration is essential (otherwise errors
in TT are 1.4e-3 for optical depth 0.15, and 5.5e-3 for sharp reionization). This was accurate, but only removes 6-7% of the integration steps for
`lmax` of 2500 to 6000 (each integral already stops at `tau0 - L/k`, and the range around reionization is wide), so at most about 2% of the run time.

Longer steps were also tried (1.75 times), and changes to the evolution of the perturbations: fewer superhorizon `k`, small steps only from just
before recombination, longer steps between outputs, and earlier switches to the baryon and neutrino approximations at high `k`. These gave another
4% each, but were not used as they made some results less accurate (e.g. EE errors of 2.6e-3 rather than 7e-4 for early quintessence with
`zc = 10000`, or the matter power 15% less accurate).
