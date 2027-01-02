# CAMB v2 Change Summary

This summary covers changes that affect calculations, performance and compatibility. See the
[technical notes](docs/changelog/) for derivations and validation.

- [Changes in 2.1.1](#changes-in-211)
- [Changes in 2.1.0](#changes-in-210)
- [Changes from 1.x to 2.0.5](#changes-from-1x-to-205)

## Changes in 2.1.1

### Lensing and accuracy settings

- `get_lensed_gradient_cls` and `get_lensed_gradient_gradient_cls` now use the faster, more accurate full-sky
  calculation by default. Pass `full_sky=False` for the flat-sky approximation, which is over 50 times faster than before.
- `lensing_method` values 1 and 4 now use the default curved-sky calculation. Method 2 still selects the flat sky.
  Method 3 (harmonic) and `config.lensing_includes_tensors=True` now raise errors.
- `camb.correlations` adds `lensed_gradient_cl_derivatives` and `lensed_gradient_cl_derivative_unlensed`.
  The lensing derivative functions now support `lmax_phi`, `lmax_lensed` and `bin_weights`.
- With automatic or positive `lens_potential_accuracy`, passing `nonlinear=0` or a false NumPy boolean now disables
  non-linear lensing, just like `nonlinear=False`.
- `check_accuracy --set-for-lmax` now uses the same automatic lensing cutoff as `CAMBparams.set_for_lmax`.
  It preserves the input choice of linear or non-linear lensing. Use `--lens-potential-accuracy 0` for the old cutoff.
- For `1 < lAccuracyBoost <= 2`, CAMB adds one damped mode to scalar hierarchies that use them. Above 2 it evolves
  truncated hierarchies of length proportional to the boost, except with `line_reionization`. This independent
  accuracy check can double the run time in flat models. Set `camb.config.full_hierarchy_lmax` to choose the length
  directly for testing.
- `lSampleBoost` between 1 and 5 no longer gives larger errors than the default (they were up to 0.08% in TT at `L ~ 75`).
- `AccuracyTarget=0` now raises an error in Python and in `.ini` files.
- The `--search-grid` and `--component-search-size` options of `check_accuracy` are removed, as the boost search is now
  much faster.

### Results and performance

- Non-flat models run about 1.4–2 times faster on one thread, with the largest gains in closed models.
  Improved wavenumber sampling reduces closed-model TT and EE errors that reached 0.1%.
- Redshift window calculations are 2–5 times faster. Fixes cover narrow and multi-peaked windows, spurious power
  near the Limber transition for sharp cuts in number counts, and correlations of counts with magnification.
- Background calculations are about 1.6 times faster. Derived parameters such as `thetastar` and `rdrag` vary more
  smoothly. The solvers for `thetastar` and `cosmomc_theta` can now find solutions when a model fails at either
  end of the `H0` search range.
- Typical `EarlyQuintessence` runs are 1.5–2 times faster. With `use_zc=True`, the solver chooses its own starting
  values for `f` and `m`. CAMB resolves rapid oscillations for `1.8 <= n < 2.5` and rejects perturbation calculations
  for `n < 1.8`, where results were unstable.
- HMcode improves accuracy at `k/h < 1e-3` and `k/h > 100`. At intermediate wavenumbers the non-linear power changes
  by about 0.02–0.04%.
- Correcting the anisotropic stress of light massive neutrinos changes tensor BB by up to 0.04% for one 0.06 eV
  neutrino and 1.5% for one 1 eV neutrino.
- Tensor TT and EE at `L = 10` are corrected in very open models. They were 8% too large for `omk = 0.3`, and
  more than twice the correct value for `omk = 0.5`.

### Python and Fortran interfaces

- Custom sources can include `pi`. Matter power interpolators support pickling, and `get_matter_power_interpolator`
  preserves `Transfer.accurate_massive_neutrinos`.
- Fortran callers should use the spectra in `CAMBdata%CLdata` in place of the removed `CAMB_GetCls`.
- The Fortran function `CAMB_SetH0ForTheta(P, theta, cosmomc_approx, ErrMsg)` now requires `cosmomc_approx`
  before `ErrMsg`. It no longer accepts a search range, initial guess or iteration threshold.
- Incremental builds now recompile dependent modules after type changes and relink after changes to `forutils`.

## Changes in 2.1.0

Most calculations are 10-30 times faster than 2.0.5, and more accurate. There are also many fixes for less common options and
for repeated calculations with changed settings, and many invalid settings now give errors rather than crashes.

### Perturbation evolution and speed

For the default lensed CMB the scalar perturbations are evolved more than 30 times faster, and more accurately. New
approximations give a factor of about 5, and the rest is from the integrator, vectorization and faster code. For
derivations, tests, and a comparison with the integral equation methods of CLASSIER
([arXiv:2612.23137](https://arxiv.org/abs/2612.23137)), see
[perturbation_approximations.pdf](docs/changelog/perturbation_approximations.pdf).

- **Multipole hierarchies** for photons and neutrinos end in a few damped modes, rather than being truncated (except on
  large scales in non-flat models).
- **Massive neutrinos** become a fluid at late times on all scales, with the correct free-streaming response.
- **Tight coupling** includes higher-order terms, and the expansion for the baryon-photon slip continues after it ends.
- **Radiation** is dropped on small scales once damped by diffusion. The late-time approximations for massless neutrinos start
  later than before, for accuracy.
- **Integration** uses a new Runge-Kutta method with longer steps, for four wavenumbers at a time.
- **Line of sight integrals** are vectorized for flat models, with fewer times and wavenumbers, and non-flat Bessel functions
  are faster.
- HMcode, lensing, bispectra and pseudo-`C_l` coupling matrices are also faster (the matrices by over 100 times at
  `lmax = 2000`).

Time in seconds with one thread, after the first call, for builds from source:

| Calculation | 2.0.5 | 2.1.0 |
|---|---|---|
| Default lensed CMB, `lmax = 4000` | 2.7 | 0.11 |
| with matter power at 25 redshifts, `kmax = 10` | 3.5 | 0.14 |
| `omk = -0.05`, `lmax = 2500` | 11.7 | 0.77 |
| Three source windows, `lmax = 2000` | 5.3 | 0.45 |

### Changes in results

With default settings, for standard models compared to 2.0.5 (the new results are closer to high-accuracy ones):

| | Maximum change |
|---|---|
| Lensed TT | 9e-4, except 1.5e-3 at `L = 18` |
| Lensed EE | 1.5e-3 |
| Lensed BB | 1e-3 for `l < 3000`, 8e-3 at `l = 4000`; 1-2% near `lmax` if `lmax` is 2500 or less |
| Lensing potential | 1e-3 for `L < 2000`, 2e-3 at `L = 4000` |
| Matter power, `z <= 1` | 9e-4 |
| Non-linear matter power, `z = 3` | 3e-3 (5e-3 for `mnu = 0.3`) |

Some models and options change by more:

- **Lensed spectra:** these are more accurate near `lmax` for models unlike Planck
  ([note](docs/changelog/2026-12-16-lensing-template-tail-fit.md)), and for `lmax` above 5000, where errors were 1% at 6000
  and 20-30% at 8000 ([note](docs/changelog/2026-12-16-lensing-potential-above-template.md)). BB was too low for `lmax` below
  about 1500, by 3% for `lmax = 1000` (use at least this for accurate BB).
- **Quadrupole:** at `L = 2`, tensor TT and TE were 0.5% and 0.9% too large, and scalar EE and TE by up to 0.3%.
- **Tensors and vectors:** tensors change by up to 1% in flat models, and by more in non-flat models or with neutrino masses
  above about 0.4 eV. Vector modes had errors of 1-2% at `L < 50`.
- **Isocurvature:** pure isocurvature `C_l` calculated from Python had very large errors
  ([note](docs/changelog/2026-12-25-cl-interpolation-template.md)).
- **Source windows:** errors fall from about 1% to 0.1-0.4%, with a next-order Limber approximation for number counts
  ([note](docs/changelog/2026-12-21-redshift-window-accuracy.md), [note](docs/changelog/2026-12-22-next-order-limber.md)).
  Correlations of the lensing potential with T and E were wrong by up to about 40% in runs with windows, and 21cm window
  spectra were 1% too high at `z = 50` and 3% at `z = 100`.
- **Open models:** TT at `L = 18` was too low, by 0.3% for `omk = 0.05` and 1% for `omk = 0.15`.
- **Very closed models:** for `omk = -0.3`, tensor BB was 13% too low at `L = 3`, and EE 5% at `L = 2`. In
  runs without lensing, TT and EE were too low at high `l` (by 4% at `l = 2000`).
- **Heavy or sterile neutrinos:** species that behave as cold matter are treated as such in non-linear models, changing the
  power by 5e-3 for a total mass of 0.6 eV, and up to 2% with 5% of the dark matter in heavy sterile neutrinos
  ([note](docs/changelog/2026-12-26-heavy-neutrinos-nonlinear.md)).
- **Early quintessence:** EE changes by up to 5e-3, and `H` today could be wrong by 0.6% for `n` close to 1
  ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md#early-quintessence-backgrounds)).
- **`ExpReionization`:** TT had errors of 4% at `L = 2`, and `reion_exp_smooth_width` is now 0.1 by default
  ([note](docs/changelog/2026-12-24-exp-reionization.md)).
- **Post-Born field rotation:** this now uses the full-sky calculation, increasing B modes from rotation by 1-2%.
- **Lensing bispectra:** these use the lensed gradient spectra, rather than the lensed spectra, and the relative sign of
  terms in parity-odd bispectra is corrected ([note](docs/changelog/2026-12-25-bispectra.md)).
- **Baryon-CDM relative velocity:** `v_baryon_cdm` had errors of order unity at `k < 0.01` in runs without CMB spectra.
- **Features in the primordial power spectrum:** as fewer wavenumbers are used, oscillations faster than about `cos(6000 k)`
  (`k` in 1/Mpc) can need `IntkAccuracyBoost` of 2.

### New features and changed defaults

- `PTHalofit` non-linear model, using one-loop perturbation theory on quasi-linear scales and HMcode on smaller scales. The
  default model has not changed ([note](docs/changelog/2026-12-24-perturbation-theory.md)).
- Warm dark matter, with new `set_cosmology` parameters `omwdmh2` and `m_wdm`.
- Bispectra: equilateral and orthogonal primordial shapes, and Fisher matrices in any build. The new `docs/CMBlensing.ipynb`
  notebook has examples.
- `get_lensed_gradient_cls` has a more accurate `full_sky=True` option, and `get_lensed_gradient_gradient_cls` is new
  ([note](docs/changelog/2026-12-18-lensed-gradient-gradient-cls.md)). **Sign change:** the `PP_perp` and `TP_perp` columns
  of `get_lensed_gradient_cls` have the opposite sign to before.
- The default lensing method is Gauss-Legendre integration for all runs. The previous default is `lensing_method_curv_corr`.
- `camb.set_params(..., DoLensing=False)` only calculates what is needed for the unlensed spectra.
- Transfer functions include the Newtonian-gauge potentials, so transfer function files have two extra columns.
- `EarlyQuintessence` and `ExpReionization` can be used from `.ini` files, and `EarlyQuintessence` has `theta_i = 3.1` by
  default.
- The Intel `ifx` compiler is supported (`COMPILER=ifx`).
- The PyPI wheels for Linux and Windows on x86-64 need a CPU with AVX2 and FMA (most since about 2015). Otherwise use
  conda-forge, or compile from source.

### Changes for modified versions of CAMB

- The scalar equations are now in `fortran/equations_scalar.f90`, compiled both for one mode and for a group of modes. See
  `docs/source/modifying_code.rst` before changing them, or if you have custom dark energy or recombination classes.
- `do_bispectrum` and `hard_bispectrum` are removed from `config.f90`, `camb.postborn.cl_kappa_limber` is removed, and so is
  `PowellMinimize.f90`.

## Changes from 1.x to 2.0.5

### Accuracy defaults and diagnostics

- Targeted accuracy improvements are on by default.
- `CAMBparams.set_for_lmax(..., lens_potential_accuracy=None)` is the new default, which sets `lens_potential_accuracy` to
  `max(4, (lmax - 1500) / 500)`. Explicit values keep their old meaning, so `lens_potential_accuracy=0` gives the previous
  default. `set_params_cosmomc` still has a default of 1.
- The new `camb.check_accuracy` module and `camb check_accuracy` command compare a calculation to a higher-accuracy
  reference, and can search for the smallest accuracy boosts needed.
- `lens_output_margin` sets how far above the requested lensed output range CAMB calculates, from Python or `.ini` files.

### Non-flat models

- Non-flat scalar line-of-sight integration is about three times faster, using Olver approximations for the hyperspherical
  Bessel functions and interpolation of flat Bessel functions for nearly flat models
  ([Bessel functions](docs/changelog/hyperspherical_bessels.pdf)).

### Lensing

- The lensing method can be selected, including for individual calls such as `get_lensed_cls_with_spectrum`. Full curved-sky
  Gauss-Legendre integration is much faster, and used when `AccurateBB=True` (for all runs since 2.1.0).

### Matter power and non-linear modelling

- Matter power accuracy settings were updated for massive neutrinos, hierarchy lengths and high-precision transfer functions.
- New non-linear models: `SPkNonLinear` for the SP(k) baryon suppression on top of a Halofit or HMcode model,
  `ExternalNonLinearRatio` for externally supplied ratios, and `SecondOrderPK` for second-order perturbation theory.
- HMcode is faster. HMcode-2020's BAO wiggles are only extracted once, and scaled by the growth factor for models with a
  small neutrino fraction (below `Halofit.HMCode_wiggle_max_fnu`, default 0.01) and scale-independent low-redshift growth
  ([note](docs/changelog/2026-08-04-hmcode-wiggle-reuse-batched-nonlinear.md)).

### Recombination, reionization, and backgrounds

- The default BBN consistency relation uses the September 2024 PRIMAT table, rather than the 2021 one. For Planck-like models
  this lowers the default helium mass fraction by about 2e-4.
- The default RECFAST approximation is `recfast_cosmorec`, fitted to CosmoRec
  ([note](docs/changelog/2026-06-10-recfast-cosmorec-head-fits.md)). The previous parameters are available as
  `recfast_planck`, and used by the Planck-specific input files. The CosmoRec wrapper supports CosmoRec vX.
- Reionization models have an optional approximate heating of the baryons during reionization, which is off by default.
- `set_cosmology(mnu=...)` treats `mnu` as the physical sum of neutrino masses, and calculates `Omega_nu h^2` from the
  thermal density rather than from `mnu/94.07`. At fixed `mnu` this raises `omnuh2` by a fraction of about 5e-5 for one 0.06
  eV neutrino, and by more for lighter ones. With the default degenerate hierarchy, masses in 2.0.0 were too low by
  `(nnu/3.044)^0.75` for `nnu` below 3.044, which was fixed in 2.0.5
  ([note](docs/changelog/2026-07-29-neutrino-mass-density-mapping.md)).
- `set_cosmology(omnuh2_active=...)` (with `mnu=None`) sets `Omega_nu h^2` for the active neutrinos directly. `meffsterile`
  keeps its Planck-paper definition.
- `standard_neutrino_neff` is applied consistently to the neutrino degeneracies and mass splitting as well as the density.

### Python interface and compatibility

- The new `camb.bispectrum` module calculates CMB lensing and local primordial bispectra from Python.
- Python 3.10 or later is needed, and 32 bit builds are not supported. The LLVM flang compiler has experimental support.
- Use `camb check_accuracy` to assess differences between old and new results.
