# Late-time CMB sources

Two changes to the line of sight integral for the CMB in flat models, where most of the time was spent on times after recombination. They are
only used for scalar modes without redshift windows, custom sources or bispectra (`SmoothLateSources` in `results.f90`), and if the dark energy
is known to be smooth: a cosmological constant, or fluid or PPF with `w, wa`, but not a tabulated `w(a)` or early dark energy fields, which can
oscillate at late times.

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

## Limber approximation

For blocks of multipole samples with `L > 400`, i.e. from `L = 500` by default (where the lensing potential already uses Limber, and scaled in the
same way with `AccuracyBoost` and `LimberBoost`), the temperature and polarization sources now also use it at late times, where they are smooth. They are still integrated with Bessel functions

- up to `tau = 1200 Mpc`, with a weight that then falls smoothly to zero at 2000 Mpc (or 2 and 3.3 times the end of recombination if later),
- around reionization, with a weight that rises from 800 Mpc before it starts and falls from 400 to 1200 Mpc after it ends.

The part around reionization is essential. Using Limber there gives errors in TT of 1.4e-3 at `L = 400` for optical depth 0.15, and 5.5e-3 if
reionization is sharp (`delta_redshift = 0.1`), rather than 3e-5: the sources depend on derivatives of the visibility, which change sign.
Without the dependence on the end of recombination there were errors in TT of up to 5e-4 at `L > 450` for very low matter density (`H0 = 40`,
`omch2 = 0.012`), rather than 3e-4 as before these changes.

The temperature and polarization transfer functions from `get_cmb_transfer_data` then have the Limber approximation for late times at these `L`, which
is accurate for the integral over a smooth primordial spectrum rather than at each `k` (differences up to 6e-4 of the maximum).

## Results

- Time for one thread, lensed CMB with default accuracy: 11% less for `lmax = 2500`, 8% for 4000 and 9% for 6000. The Limber approximation is only
  significant at high `lmax` (5% for 6000, and nothing measurable for 4000).
- Changes are up to 7e-5 in TT, 3e-5 in EE and 1.3e-4 in the lensing potential for six standard models. Over 24 random models with a wide range of
  parameters (including `w, wa`, optical depth 0.03 to 0.16, sharp and slow reionization and neutrino masses up to 1.2 eV) the largest changes are
  1e-4 in TT and EE and 2.5e-4 in the lensing potential, and the errors compared to a high accuracy calculation are not larger.

- Compared to steps 6 times shorter, the lensing potential for `L > 30` has errors up to 1.3e-4 rather than 9e-5
  (2.1e-4 rather than 4e-5 for reionization at `z = 6`).
- The temperature-lensing correlation at `L > 900` (less than 0.002) is not resolved to better than about 5% by the default time steps, before or
  after these changes. It changes by up to 3e-5 of `sqrt(PP TT)`, and the error compared to short steps is the same (9e-5).
  `testFlatIntegrationMethods` compared this to 1% between runs with and without custom sources, which only agreed because they had the same steps,
  so for `L > 900` it now tests the difference relative to `sqrt(PP TT)`.

Longer steps were also tried (1.75 times), and changes to the evolution of the perturbations: fewer superhorizon `k`, small steps only from just
before recombination, longer steps between outputs, and earlier switches to the baryon and neutrino approximations at high `k`. These gave another
4% each, but were not used as they made some results less accurate (e.g. EE errors of 2.6e-3 rather than 7e-4 for early quintessence with
`zc = 10000`, or the matter power 15% less accurate).
