# Truncation of the Scalar Hierarchies

## Method

The photon, polarization and neutrino hierarchies were truncated by assuming that the last multipoles vary like spherical Bessel
functions, i.e. free streaming from a single time. Anything sourced at other times (for example by changing potentials or
reionization) is partly reflected at the last multipole, and returns to low `l` after `k*tau` of about twice its value. More multipoles
only delay this.

Now the equations are only evolved to `l = 3`, and all the multipoles above are represented by a few damped modes `u_j` driven by
the octupole. In flat space (`F_l` normalized as in the code), for the intensity

```
F_3' = 3k/7 F_2 - 4k/7 F_4 - opacity*F_3
F_4  = Re sum_j u_j
u_j' = k*(p_j u_j + r_j F_3) - opacity*u_j
```

with complex constants `p_j` and `r_j` (polarization is the same, except for the coefficients of the first equation). This is possible because the effect of the infinite hierarchy above `l = 3` is a fixed memory
kernel, `F_4(tau) = int dx K(x) F_3(tau - x/k)`, and `K` can be approximated by a sum of damped exponentials. The kernel is known
exactly: its Laplace transform is `i Q_4(is)/Q_3(is)`, or `(2i/3) Q_4^2(is)/Q_3^2(is)` for polarization, where `Q_l^m` are Legendre functions of
the second kind. It has no cosmological parameters, so the constants are a numerical approximation to a known function. Scattering damps
all multipoles above the quadrupole at the same rate, so only adds the opacity terms. Nothing depends on when perturbations were
sourced.

- The constants were fitted once by `scripts/fit_hierarchy_modes.py`, to reproduce the response of `l <= 3` to sources at `l <= 2` for
  all `k*tau` up to 500. There is one set for the intensity and neutrinos, and one for polarization, for each number of modes.
  The sets of 2 and 3 modes for intensity are mostly used for neutrinos, which by default become a fluid, or non-relativistic, after
  `k*tau = 41`, so they are fitted up to 100. This makes the default errors in TT and EE several times smaller than using 500.
- For massive neutrinos `k` is multiplied by the velocity, for each momentum. The leading mass correction to nearly relativistic
  neutrinos also uses the same modes.
- The multipoles of the 21cm line (`line_reionization`) are driven by the corresponding photon ones. The equations are linear, so this
  also applies to the modes.

| Number of variables | Truncation | largest error, `k*tau` up to 300 (100 for 2 and 3 modes, 500 for 5) |
|---|---|---|
| 15 | previous, `l <= 14` | 0.12 (0.66 if sourced `k*tau = 50` after the assumed time) |
| 25 | previous, `l <= 24` | 0.06 (0.49) |
| 8 | 2 modes | 0.0074 |
| 10 | 3 modes | 0.0008 |
| 14 | 5 modes | 0.00013 |

These are errors in the response to an instantaneous unit source. For polarization, 3 modes give 0.0001.

By default there are 5 modes for photons and 3 for polarization and neutrinos (7 for neutrinos if transfer functions or time evolution are
wanted before the end of recombination, when free-streaming neutrino perturbations are larger). Each doubling of `lAccuracyBoost` adds two, up to 7 (5 for
polarization), when the error of the fit is about `1e-5`. This replaces the hierarchy lengths that depended on `k` and on the accuracy settings.
`AccuratePolarization` and `AccurateReionization` no longer change them.

The modes neglect curvature, which changes the equations by terms of order `l^2/(k*R)^2`, where `R` is the curvature radius. This
affects EE at `l < 30`, most for nearly flat models: using the modes for `k*R > 100` gives errors of 1e-3 for `omk = 0.002`. The
previous truncation is therefore still used for `k*R < 400`. There the neutrino hierarchy is evolved to `l = 26`, so that reflections do not
return before the neutrinos become a fluid. Massive neutrinos also use it when no more than 4 multipoles
are needed, starting from `F_4` given by the modes.

(Since changed: non-flat models use the modes for all `k`, except for the photon intensity, which has a truncated hierarchy with `l <= 30`.
With `lAccuracyBoost > 1` all the hierarchies are truncated instead, at `20 + 10*lAccuracyBoost` for photons and `5 + 25*lAccuracyBoost` for neutrinos. See `perturbation_approximations.tex`.)

The massless neutrino fluid approximation is now used after `k*tau = 41` in all cases, rather than 20 without
`high_precision`. It was the main remaining error in the lensing potential. Tensor modes are not changed.

## Accuracy

Maximum fractional errors for the default settings, for flat LCDM with `mnu = 0.06`, against the previous truncation with hierarchies 2.5
times longer and `IntTolBoost = 4`:

| | before | now |
|---|---|---|
| TT, `l = 2-30`, `30-250`, `250-1000`, `1000-2000` | 1e-5, 3e-5, 1e-4, 4e-4 | 1e-5, 3e-5, 3e-5, 9e-5 |
| EE, same ranges | 8e-5, 4e-5, 4e-5, 3e-4 | 7e-5, 3e-5, 5e-5, 2e-4 |
| TE, relative to `sqrt(TT*EE)` | 4e-4 | 6e-5 |
| lensing potential, `L < 2000` | 6e-4 | 1e-4 |
| total matter transfer function, `kmax = 3` | 9e-4 | 3e-4 |
| same with `high_precision` (the default in `set_matter_power`) | 1.5e-4 | 1.2e-4 |

The integration tolerance limits TT when the smaller time steps used for lensing are not needed: with `DoLensing = False` the error is up to
4e-4 at `l` of 250-1000, as before.

Another 20 models give similar results, including non-flat, no massive or 3 eV neutrinos, extreme baryon densities, dark energy and
isocurvature. For `mnu = 0` without `high_precision` the matter transfer function error falls from 3e-3 to 3e-4.

For 21cm `line_reionization`, the EE spectrum of a window at `z = 50` with width 0.03 was 50% too large at `l = 60` compared to the
converged result, and is now within 1%.

Exponentials cannot follow free streaming indefinitely. If photons are evolved to late times on small scales (`get_time_evolution`, or
`DoLateRadTruncation = False`), their small oscillating perturbations have errors of a few percent by 500/k after they were
sourced, and are not reliable after about 800/k, whatever the accuracy settings. This does not affect the spectra. The previous truncation
gave errors of over 10% from 200/k, even with `lAccuracyBoost = 4`. In non-flat models the photon hierarchies used for `k*R < 400` are
also too short for this at late times (`l = 24`, where up to several times more were used before).

## Speed

Transfer functions, single thread:

| | before | now |
|---|---|---|
| CMB, `lmax = 2500`, `mnu = 0.06` | 0.230s | 0.222s |
| CMB, `lmax = 2500`, `mnu = 0` | 0.188s | 0.183s |
| matter power, `kmax = 5` | 0.075s | 0.052s |
| matter power, `kmax = 5`, `mnu = 0` | 0.045s | 0.036s |
| matter power, `kmax = 5`, `high_precision = False` | 0.025s | 0.027s |
