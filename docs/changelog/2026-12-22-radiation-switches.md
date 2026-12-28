# Scalar photon and neutrino approximation switches

**Later changes:** for the current maximum step sizes see [2026-12-25-low-dispersion-integrator.md](2026-12-25-low-dispersion-integrator.md),
and for the hierarchy lengths [2026-12-23-hierarchy-closure.md](2026-12-23-hierarchy-closure.md). The approximation switches are as
described here.

## Change

What is evolved for the photons and neutrinos is changed in the scalar equations, to remove steps that were limited by quantities
with no effect on the results. All of these are in `equations.f90` (switch times and hierarchy lengths) and
`equations_scalar.f90`.

- **Baryon-photon slip after tight coupling.** Tight coupling has to end when `k/opacity` is about 0.1, but the difference between
  the baryon and photon velocities relaxes at the larger rate `opacity*(1 + 1/R)`, with `R = 3*rho_b/(4*rho_g)`, which is 10-20
  times the opacity at early times and then limited the step size. The slip `(vb - 3/4*qg)'` is now still taken from the
  tight coupling expansion (`docs/TightCoupling.ipynb`), using the evolved photon anisotropic stress, while
  `k/(opacity*(1 + 1/R)) < 0.05` and `1/(opacity*tau) < 0.005`. The velocity difference is also relaxed to its value in the
  expansion at the rate `k`, as errors in the slip otherwise accumulate and give errors of several percent in the (small) baryon
  density perturbation before recombination.
- **Radiation after diffusion damping.** At high `k` the acoustic oscillations are erased by photon diffusion well before
  recombination. The photons then follow the quasi-static solution given by the metric and the baryon velocity, which is the
  radiation streaming approximation already used at late times (arXiv:1104.2933) with its opacity term. Photons and massless
  neutrinos are now no longer evolved once `(k/k_D)^2 > 10`, where `k_D(tau)` is the damping wavenumber, if this is while
  `opacity > k`, and `k*tau > 100`. This is not used with evolved gas temperature or ionization perturbations or 21cm, or
  when output is wanted before the end of recombination (custom sources, transfer function redshifts, or `get_time_evolution` and
  `get_redshift_evolution`), so the photon and baryon perturbations then are still those of the full equations.
- **Baryon velocity.** Without photon perturbations, the velocity of the baryons relative to the photons relaxes to its terminal
  value at the drag rate `opacity/R`. The relaxation rate is limited to 300 times the conformal Hubble rate, and unchanged
  if the drag is slower than that.
- **Massive neutrinos.** The fluid equations (`perturbation_approximations.tex`) are also used at `k*tau > 200` (plus the existing delay for
  heavy neutrinos) even if the neutrinos are still relativistic, as the momentum hierarchies limited the step size at high `k`. Their
  initial perturbations are then still oscillating, but do not affect later matter perturbations, so this is not used when early
  output is wanted (as above). The
  limit on the relaxation rate is reduced from 1000 to 300 times the conformal Hubble rate.
- **Step size.** With a cosmological constant the maximum step is increased from 20 to 100 Mpc after recombination, and before it
  if no photon or massless neutrino perturbations are evolved. Steps for source output do not
  cross the start of reionization, which can be narrow (this costs very little, and errors could otherwise be nearly 1e-3). Steps
  of dark energy models are not changed, as long steps can miss the oscillations of an early quintessence field.
  `get_time_evolution` and `get_redshift_evolution` now use a smaller integration tolerance, so that the tiny late-time photon
  multipoles they can return are still accurate.
- **Hierarchy lengths.** In CMB runs photons are dropped after recombination for `k > 0.03/Mpc`, so only smaller `k` use the longer
  hierarchies needed for reionization.

Some of the time saved is used to reduce the largest remaining errors (the hierarchies are now truncated in a different way, see
[2026-12-23-hierarchy-closure.md](2026-12-23-hierarchy-closure.md)):

- massless neutrinos are evolved (as a fluid) to `k*tau = 45` rather than 15, which mattered for the matter power
  spectrum at `k = 0.01-0.1/Mpc` and the temperature spectrum at `l = 200-1000`;
- the default photon hierarchy has 14 rather than 11 multipoles (15 rather than 13 for `q > 0.15/Mpc`);
- the photon and polarization hierarchies have 24 and 14 multipoles for `k < 0.03/Mpc` in CMB runs, rather than lengths depending on
  `q`, with similar accuracy for fewer equations;
- the massless neutrino hierarchy has at least 8 multipoles for `q < 0.05/Mpc` in CMB runs. It was shorter if there were no massive
  neutrinos, giving errors of 1.5e-3 in TT at `l` of about 120;
- the photon hierarchies are truncated after recombination assuming free streaming from last scattering, `cot_K(tau - tau_*)`,
  not from `tau = 0`. This makes the polarization from reionization up to 8 times more accurate for large optical depths, at no cost.
  In closed models the longest modes have no higher multipoles, so there the equation for the last multipole is exact. The previous
  truncation gave a 1e-3 error in the EE quadrupole for `omk = -0.2`.

## Accuracy

Maximum fractional error of the mode evolution in flat LCDM (`ombh2 = 0.0224`, `omch2 = 0.12`, `mnu = 0.06`, `tau = 0.055`), against
all hierarchies twice as long (three times for massless neutrinos) and no late truncation, with the same sampling in `k` and time
and `IntTolBoost = 4`:

| | before | now |
|---|---|---|
| TT, `l = 2-30`, `30-200`, `200-1000`, `1000-3000` | 1.7e-5, 4.8e-5, 3.3e-4, 6.2e-4 | 4.9e-6, 1.2e-5, 1.6e-4, 4.8e-4 |
| EE, same ranges | 1.3e-3, 1.4e-4, 2.4e-4, 6.9e-4 | 1.3e-4, 1.5e-4, 2.4e-4, 5.2e-4 |
| TE, relative to `sqrt(TT*EE)` | 4.3e-4 | 4.1e-4 |
| lensing potential, `L < 2000` | 6.2e-4 | 6.5e-4 |
| linear matter power, `k/h < 0.01`, `0.01-0.1`, `0.1-1`, `1-13` | 6e-6, 6.3e-4, 4.1e-4, 3.6e-4 | 3e-6, 2.5e-4, 2.1e-4, 3.3e-4 |

The largest TE error is at the reionization peak (`l = 16`), from the length of the photon hierarchy at low `k`. For a larger optical
depth of 0.11 the EE error at `l = 20` was 3e-3, and is now below 1e-4, as
for an optical depth of 0.15. Errors from the sampling in `k` are not included, and are larger than these for the lowest multipoles
of EE (about 1e-3) and for the lensing potential.

The approximations themselves (without the changes of hierarchy lengths and of the late neutrino truncation) change the spectra by
less than 1e-4 in standard, non-flat, dark energy and massive neutrino models, and by up to 2e-4 in the matter power spectrum of
neutrino isocurvature modes.

## Speed

Time for the transfer functions, single thread:

| | before | now |
|---|---|---|
| CMB, `lmax = 4000` | 0.47s | 0.38s |
| matter power, `kmax = 10` | 0.21s | 0.10s |
| matter power, `kmax = 100` | 1.0s | 0.13s |
| matter power, `kmax = 100`, `mnu = 0` | 0.75s | 0.08s |
