# CAMB v2 Change Summary

This is a high-level summary of important user-facing and result-facing changes in CAMB v2. It is not a complete commit log;
see the GitHub history, and the notes under `docs/changelog/` for tuning, validation and implementation details.

- [Changes in 2.1.0](#changes-in-210)
- [Changes from 1.x to 2.0.5](#changes-from-1x-to-205)

## Changes in 2.1.0

Most calculations are 10-30 times faster than 2.0.5, and more accurate. There are also many fixes for less commonly used
options.

### Speed

Time in seconds with one thread, after the first call, for builds from source:

| Calculation | 2.0.5 | 2.1.0 |
|---|---|---|
| Default lensed CMB, `lmax = 4000` | 2.7 | 0.13 |
| with matter power at 25 redshifts, `kmax = 10` | 3.5 | 0.16 |
| Unlensed CMB, `lmax = 2500` | 1.8 | 0.05 |
| Lensed and tensor CMB, `lmax = 2500` | 2.6 | 0.18 |
| `omk = 0.05`, `lmax = 2500` | 3.5 | 0.51 |
| `omk = -0.05`, `lmax = 2500` | 11.7 | 0.77 |
| `EarlyQuintessence`, `lmax = 2500` | 4.9 | 0.30 |
| Three source windows, `lmax = 2000` | 5.3 | 0.45 |

Fluid and PPF dark energy now take about the same time as a cosmological constant.

- **Perturbations:** groups of four wavenumbers are evolved together
  ([note](docs/changelog/2026-12-18-batched-k-evolution.md)), with fewer equations and longer time steps. The new
  approximations are described, with an explanation of the speed, in
  [perturbation_approximations.pdf](docs/changelog/perturbation_approximations.pdf).
- **Line of sight integration:** this is vectorized over multipoles for flat models
  ([note](docs/changelog/2026-12-23-batched-flat-integration.md)), and non-flat Bessel functions are faster
  ([note](docs/changelog/2026-12-21-nonflat-los-speed.md)). Fewer wavenumbers are needed for the same accuracy.
- **Lensing:** the default method is 2-3 times faster ([note](docs/changelog/2026-12-18-lensing-shared-kernel-default.md)).
- **Bispectra:** lensing bispectra take less than a second for `lmax = 2000`, and local primordial bispectra about 2 seconds
  (four threads), with much less memory ([note](docs/changelog/2026-12-25-bispectra.md)).
- **OpenMP:** less time is spent on serial steps, starting threads and allocating memory, mainly with many threads on Windows.
- HMcode, background integrals, one-loop perturbation theory, and the post-Born and emission angle corrections are also
  faster.

### Changes in results

With default settings, for standard models compared to 2.0.5 (the new results are closer to high-accuracy ones):

| | Maximum change |
|---|---|
| Lensed TT | 9e-4 |
| Lensed EE | 1.5e-3 |
| Lensed BB | 1e-3 for `l < 3000`, 8e-3 at `l = 4000` (2e-3 and 8e-3 for `mnu = 0.3`); 1-2% near `lmax` if `lmax` is 2500 or less |
| Lensing potential | 1e-3 for `L < 2000`, 2e-3 at `L = 4000` (2e-3 and 3e-3 for `mnu = 0.3`) |
| Matter power, `z <= 1` | 9e-4 |
| Non-linear matter power, `z = 3` | 3e-3 (5e-3 for `mnu = 0.3`) |

The changes at high `L` and high redshift are mainly from extrapolating the small-scale linear power used by the non-linear
models more accurately ([note](docs/changelog/2026-12-26-source-sampling-small-scale-power.md)).

Some models and options change by more:

- **Lensed spectra near `lmax`:** unlensed spectra and the lensing potential above `lmax` are now extrapolated using a
  template scaled and fitted to the model. For models with a different acoustic scale to Planck, the last 500 multipoles
  change by up to several 1e-3, and BB by a few percent ([note](docs/changelog/2026-12-16-lensing-template-tail-fit.md)).
  Including deflections from smaller-scale lenses decreases TT and EE at high `l` by up to 1e-3 (about 2e-3 for more extreme
  models), and increases BB near `lmax` ([note](docs/changelog/2026-12-25-lensing-small-scale-deflections.md)).
- **`lmax` below about 1500:** lensed BB was too low at all `L`, by 3% for `lmax = 1000`, 6% for 500 and 10% for 200, as
  the E modes it is generated from were cut off. It is now within about 0.5% for `lmax = 1000`, but still depends on
  extrapolating the E modes, with errors of around 1-2% for `lmax = 500` and up to 6% for 300 for models near Planck.
- **`lmax` above 5000:** lensed spectra had errors of 1% at `lmax = 6000` and 20-30% at 8000, which are now about 1e-3
  ([note](docs/changelog/2026-12-16-lensing-potential-above-template.md)).
- **Models far from Planck:** interpolation in `l` is more accurate, changing EE by up to 3e-3 near minima for parameters
  within about 20% of Planck, and by more for extreme models. Pure isocurvature `C_l` calculated from Python had very large
  errors (up to 65% in TT for CDM isocurvature, and a factor of 20 for baryons)
  ([note](docs/changelog/2026-12-25-cl-interpolation-template.md)).
- **Source windows:** errors fall from about 1% to 0.1-0.4%, and number counts use a next-order Limber approximation
  ([note](docs/changelog/2026-12-21-redshift-window-accuracy.md), [note](docs/changelog/2026-12-22-next-order-limber.md)).
- **Closed models:** the lensing potential at `L = 2` changes by up to 1%. In runs without lensing, TT and EE could be too
  low at high `l` in very closed models (by up to 4% at `l = 2000` for `omk = -0.3`, and much more for `omk = -0.5`).
- **Open models:** TT increases by up to 1e-3 around `l = 840` for `omk = 0.15`
  ([note](docs/changelog/2026-12-25-open-model-k-range.md)).
- **Tensors and vectors:** tensors change by up to 1e-2 in flat models, mainly at `L > 600`, by several percent near
  `max_l_tensor` in closed models (more for `omk < -0.05`), and by much more at low `l` in very open models. With neutrino
  masses of about 0.4 eV or more, they were wrong by 2-10%. Vector modes had errors of 1-2% in EE and BB at `L < 50`
  ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md#vectors)).
- **Early quintessence:** EE changes by up to 5e-3. For `n` close to 1, `H` today could be wrong by 0.6%, so a `frac_lambda0`
  set to compensate for the density today needs to be recalculated
  ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md#early-quintessence-backgrounds)).
- **`ExpReionization`:** TT had errors of 4% at `L = 2` and 1% at `L = 10`. The default `reion_exp_smooth_width` is now 0.1
  rather than 0.02 ([note](docs/changelog/2026-12-24-exp-reionization.md)).
- **Post-Born field rotation:** `camb.postborn` now uses the full-sky mode coupling and non-flat distances. The flat-sky
  result (`flat=True`) was too low by 13% at `L = 10` and 2% at `L = 100`, and B modes from rotation increase by 1-2%. The
  rotation is half the curl of the deflection angle by default, or use `definition="magnification"` for the rotation in the
  magnification matrix.
- **Non-linear power with massive or sterile neutrinos:** heavy species that behave as cold matter are now treated as such.
  Before, non-linear power with 5% of the dark matter in heavy sterile neutrinos was wrong by up to 2% with the default
  `mead2020`, and 8% with `mead2016` or `takahashi`. Changes are about 5e-3 for standard neutrinos with a total mass of 0.6
  eV, and 1% for 0.9 eV ([note](docs/changelog/2026-12-26-heavy-neutrinos-nonlinear.md)).
- **Normal and inverted neutrino hierarchies:** the two close masses are now approximated by their average, rather than
  both having the mass of the lighter one with the difference added to the third. The normal hierarchy is also now used for
  `mnu = 0.06`, which was approximated as one massive neutrino, down to the minimum of 0.0583 eV. The matter power for
  `mnu = 0.06` is within 3e-4 of three separate masses, instead of 2.5e-3 (5e-4 at the minimum). The default degenerate
  hierarchy is not changed.
- **Post-Born field rotation B modes:** `get_field_rotation_BB` was too low for small `lmax` (half at `L = 85` for
  `lmax = 100`).
- **Light massive neutrinos:** the neutrino transfer functions were up to 15% low at late times, with little effect on the
  total matter power.
- **21cm:** window spectra were 1% too high at `z = 50` and 3% at `z = 100`, as redshift distortions did not include
  self-absorption.
- **Features in the primordial power spectrum:** oscillations faster than about `cos(6000 k)` (`k` in 1/Mpc) can need
  `IntkAccuracyBoost` of 2, as fewer wavenumbers are used.

### New features and changed defaults

- `PTHalofit` non-linear model (`non_linear_model="PTHalofit"`), which uses one-loop perturbation theory on quasi-linear
  scales and HMcode on smaller scales. It agrees better than HMcode with emulators at `k < 0.2 h/Mpc` and for CMB lensing
  (they were also used to fit its parameters), and includes non-linear velocity spectra. `SecondOrderPK` is also much faster,
  has velocities, and can be used from `.ini` files. The default model has not changed
  ([note](docs/changelog/2026-12-24-perturbation-theory.md)).
- Warm dark matter: `set_cosmology` has new parameters `omwdmh2` and `m_wdm` (in keV) for a thermal relic, which can be some
  or all of the dark matter ([note](docs/changelog/2026-12-26-heavy-neutrinos-nonlinear.md)).
- Bispectra: equilateral and orthogonal primordial shapes, Fisher matrices in any build (the `FISHER` make option and LAPACK
  are not needed), and slices returned as arrays ([note](docs/changelog/2026-12-25-bispectra.md)). There is a new example
  notebook, `docs/CMBlensing.ipynb`, for CMB lensing and bispectra.
- `get_lensed_gradient_cls` has a new `full_sky=True` option, which is more accurate than the default flat-sky calculation,
  and the new `get_lensed_gradient_gradient_cls` calculates the spectra needed for the second-order lensing response
  ([note](docs/changelog/2026-12-18-lensed-gradient-gradient-cls.md)).
- **Sign change:** the `PP_perp` and `TP_perp` columns (3 and 5, zero based) of `get_lensed_gradient_cls` have the opposite
  sign to before, following the definitions in appendix C of [1101.2234](https://arxiv.org/abs/1101.2234) (where the printed
  Eq. (C20) has a sign error).
- The default lensing method uses Gauss-Legendre integration for all runs. The previous default is
  `lensing_method_curv_corr`.
- `camb.set_params(..., DoLensing=False)`, and `set_for_lmax` if `DoLensing` is already false, only calculate what is needed
  for the unlensed spectra.
- Matter transfer functions include the Newtonian-gauge potentials `Psi_N` and `Phi_N`, scaled by `k^2`, so transfer function
  files have two extra columns. Transfer-only runs include some larger scales, so have a few more rows, and now include
  reionization (without it `v_baryon_cdm` was wrong at low redshift and low `k`).
- `camb.get_matter_power_interpolator` no longer calculates the CMB. It samples more finely if the initial power is not a
  power law; set `k_per_logint` for this in other transfer-only runs.
- `EarlyQuintessence` parameters can be set in `.ini` files, `theta_i` is 3.1 by default (it was zero from Python, which
  gives no early dark energy), and `zc` and `fde_zc` are no longer overwritten if `use_zc` is set. There is a warning if `n`
  is close to 2, as perturbations can then grow resonantly ([note](docs/changelog/2026-12-13-early-dark-energy-review.md)).
- `ExpReionization` can be used from `.ini` files, with `reionization_model = ExpReionization`.
- RECFAST supports `YHe = 0`. The settings `use_rosenbrock`, `rosenbrock_handoff_xH` and `rosenbrock_tol` are ignored, with a
  warning.
- The current Intel compiler `ifx` can be used (`COMPILER=ifx python setup.py make`), and is used by default if there is no
  ifort or gfortran. The last versions of `ifort` work again: they failed to build, crashed with more than one thread, and
  gave wrong correlations of the lensing potential with narrow windows. Both are now about as fast as gfortran. Building with
  only LLVM flang installed now works on Linux.
- Building with MinGW gfortran 13 on Windows no longer crashes the compiler.
- The PyPI wheels for Linux and Windows on x86-64 need a CPU with AVX2 and FMA (most since about 2015), and give an error on
  import without them. In that case install from conda-forge, or compile from source.

### Changes for modified versions of CAMB

- The scalar equations are now in `fortran/equations_scalar.f90`, which is compiled both for one mode and for a group of
  modes. See `docs/source/modifying_code.rst` before changing them. Set `camb.config.batched_k_evolution = False` to evolve
  all modes singly.
- Dark energy classes are evolved singly unless they define `SupportsBatchedEvolution`. The perturbation methods must then
  only use their own variables, and `PerturbedStressEnergyModes` and `PerturbationEvolveModes` can be defined to vectorize
  them.
- The `dDeltaxe_dtau` method of recombination classes takes arrays over modes.
- `ClTransferData.cmb_ix` gives the indices of the multipoles used for the CMB, as source windows use extra ones.
- `do_bispectrum` and `hard_bispectrum` are removed from `config.f90`, and `camb.postborn.cl_kappa_limber` is removed.
  `PowellMinimize.f90` is also removed, as it was not used.
- The tight coupling approximation is derived in the new notebook `docs/TightCoupling.ipynb`
  ([note](docs/changelog/2026-12-22-tight-coupling.md)).

### Fixes

Bispectra ([note](docs/changelog/2026-12-25-bispectra.md)):

- Lensing bispectra use the lensed gradient spectra, rather than the lensed spectra, which for equal large `l2 = l3` were 1%
  too large for temperature at `l = 1500`, 2% at 2000 and 9% at 3000.
- Parity-odd lensing bispectra (`do_parity_odd`) had the wrong relative sign of the two terms: `TBT` changes sign, and `BTT`
  can change by tens of percent.
- The optimal lensing Fisher matrix neglected noise in the variance of the lensing modes, so was a few percent too large for
  Planck-like noise with polarization.
- Local primordial bispectra were not reproducible with more than one thread. Primordial bispectra for non-flat models used
  the flat-model calculation, and now give an error.
- Bispectrum settings no longer affect later calculations, and `TCMB` is used for units and noise.

Matter power and transfer functions:

- The baryon-CDM relative velocity (`v_baryon_cdm`) had errors of order unity at `k < 0.01` in runs without CMB spectra.
- Transfer functions at redshifts above about 5e6 were wrong at low `k`.
- Non-linear corrections were wrong if `transfer_power_var` was set to a velocity or potential.
- `get_sigma8` and `get_fsigma8` returned uninitialized values for results of `get_transfer_functions`.

CMB, lensing and source window spectra:

- With source windows, CMB spectra above `L = 5000` were wrong, as were correlations of the lensing potential with T, E and
  custom sources for `L` above about 100 (by up to about 40%, or zero from `get_lens_potential_cls`), and the lensing
  potential was zero with `limber_phi_lmin = 0`.
- Custom source spectra were wrong with source windows if `Want_CMB = False`.
- `lensing_method = 1` with `min_l = 1` gave 8% errors in the low-`L` lensing corrections.
- Spectra above the last sampled multipole were zero with `Log_lvalues`.
- The time of peak visibility `tau_maxvis`, used as the source distance for CMB lensing, was rounded to a time step. The
  lensing potential now varies more smoothly with parameters, so numerical derivatives are more accurate.
- The 21cm options `line_reionization`, `line_phot_quadrupole` and `line_extra`, and the sharp-shell 21cm files, were wrong.
- Non-linear 21cm window spectra used the scaling at the highest matter power redshift, rather than at the window.
  There is now a warning that the CMB lensing potential remains linear in these runs.
- `get_unlensed_scalar_array_cls` and `get_cmb_unlensed_scalar_array_dict` were zero without lensing or source windows.
- `get_time_evolution` outputs of `v_photon` and `v_neutrino` were zero at late times, and all outputs were zero before the
  usual start time of each mode. `symbolic.Delta_nu` can be converted to other frames.
- `get_DH` and `get_Y_p` did not allow for `TCMB`.
- `MatterTransferData` has the `transfer_redshifts` of the transfer functions, which include those used for non-linear
  lensing, and the `PK_redshifts_index` of those requested.
- `set_params` sets `WantTensors` if tensors are set with nested parameters like `InitPower.r`.

Results that depended on earlier calculations:

- Time evolution outputs, spectra from saved time sources, and results after `calc_background` or
  `calc_background_no_thermo` with new parameters could mix old and new parameters.
- Matter power spectra could use the previous non-linear model or `transfer_power_var` after changing them.
- `transfer_power_var` is now saved by `write_ini`, and reset to total matter by `.ini` files that do not set it.
  `.ini` files also no longer use `transfer_interp_matterpower` from an earlier file.
- Changing `BesselBoost` by less than 0.01 could give large errors.

Dark energy: `get_dark_energy_rho_w` gave unscaled densities for `EarlyQuintessence`, and critical redshifts below a few
hundred failed. Early dark energy that remains today changes `H(z=0)`, which gives a warning above 1e-4 and an error above
1e-2.

Many invalid or unusual settings now work, or give a clear error rather than a crash or wrong values. These include
requesting results that were not calculated, `set_params` with `nonlinear` but not `lmax`, arrays for the `lsamp`
argument of `camb.emission_angle` functions, unset or failing component models, very small `lmax`, unsorted
`Transfer.PK_redshifts`, and reionization starting before the end of recombination. Python views of parameters, such as
`camb.set_params(...).InitPower`, could use freed memory, and there are several fixes to reading and writing `.ini`
files.

## Changes from 1.x to 2.0.5

### Accuracy defaults and diagnostics

- Targeted accuracy improvements are on by default, with the internal setting `AccuracyTarget = 1`. Set `AccuracyTarget = 0`
  in an `.ini` file, or `camb.config.AccuracyTarget = 0` from Python, for numerical errors closer to CAMB 1.x.
- `CAMBparams.set_for_lmax(..., lens_potential_accuracy=None)` is the new default, which sets `lens_potential_accuracy` to
  `max(4, (lmax - 1500) / 500)`. Explicit values keep their old meaning, so `lens_potential_accuracy=0` gives the previous
  default. `set_params_cosmomc` still has a default of 1.
- The new `camb.check_accuracy` module and `camb check_accuracy` command compare a calculation to a higher-accuracy
  reference, and can search for the smallest accuracy boosts needed.
- `lens_output_margin` sets how far above the requested lensed output range CAMB calculates, from Python or `.ini` files.

### Non-flat models

- Non-flat scalar line-of-sight integration is about three times faster, using Olver approximations for the hyperspherical
  Bessel functions and interpolation of flat Bessel functions for nearly flat models
  ([note](docs/changelog/nonflat_integration.md), [Bessel functions](docs/changelog/hyperspherical_bessels.pdf)).

### Lensing

- The lensing method can be selected, including for individual calls such as `get_lensed_cls_with_spectrum`. Full curved-sky
  Gauss-Legendre integration is much faster, and used when `AccurateBB=True` (for all runs since 2.1.0).

### Matter power and non-linear modelling

- Matter power accuracy settings were updated for massive neutrinos, hierarchy lengths and high-precision transfer functions
  ([note](docs/changelog/matter_power_transfer_accuracy_review.md)).
- New non-linear models: `SPkNonLinear` for the SP(k) baryon suppression on top of a Halofit or HMcode model,
  `ExternalNonLinearRatio` for externally supplied ratios, and `SecondOrderPK` for second-order perturbation theory.
- HMcode is faster. HMcode-2020's BAO wiggles are only extracted once, and scaled by the growth factor for models with a
  small neutrino fraction (below `Halofit.HMcode_wiggle_max_fnu`, default 0.01) and scale-independent low-redshift growth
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
- For results closer to CAMB 1.x, use `AccuracyTarget = 0` and `lens_potential_accuracy=0`. Use `camb check_accuracy` to
  assess differences between old and new results.
