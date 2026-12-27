# CAMB v2 Change Summary

This is a high-level summary of important user-facing and result-facing changes in CAMB v2. It is not a complete
commit log; see the GitHub history, and the notes under `docs/changelog/` for tuning, validation and
implementation details.

- [Changes in 2.0.6](#changes-in-206)
- [Changes from 1.x to 2.0.5](#changes-from-1x-to-205)

## Changes in 2.0.6

Most calculations are 10-20 times faster than 2.0.5, and more accurate. There are also many fixes for less commonly
used options.

### Speed

Time in seconds with one thread, after the first call:

| Calculation | 2.0.5 | 2.0.6 |
|---|---|---|
| Default lensed CMB, `lmax = 4000` | 3.1 | 0.16 |
| with matter power at 25 redshifts, `kmax = 10` | 4.1 | 0.19 |
| Matter transfer functions only, 25 redshifts, `kmax = 10` | 2.9 | 0.16 |
| Unlensed CMB, `lmax = 2500` | 2.1 | 0.06 |
| Lensed and tensor CMB, `lmax = 2500` | 3.0 | 0.23 |
| `omk = 0.05`, `lmax = 2500` | 4.5 | 0.62 |
| `omk = -0.05`, `lmax = 2500` | 12.4 | 1.10 |
| PPF dark energy, `lmax = 4000` | 3.1 | 0.18 |
| Fluid dark energy, `lmax = 4000` | 5.8 | 0.18 |
| `AxionEffectiveFluid`, `lmax = 2500` | 4.6 | 0.16 |
| `EarlyQuintessence`, `lmax = 2500` | 4.9 | 0.43 |
| Three source windows, `lmax = 2000` | 5.3 | 0.44 |

The main reasons are below. The new approximations for the perturbations are described, with an explanation of the speed, in
[perturbation_approximations.pdf](docs/changelog/perturbation_approximations.pdf).

- **Perturbations:** groups of four neighbouring wavenumbers are evolved together, so that the equations vectorize
  ([note](docs/changelog/2026-12-18-batched-k-evolution.md)). Multipole hierarchies are truncated using modes fitted to free
  streaming, so can be shorter ([note](docs/changelog/2026-12-23-hierarchy-closure.md)), massive neutrinos become a fluid once
  non-relativistic ([note](docs/changelog/2026-12-22-massive-nu-fluid.md)), and radiation is dropped once damped
  ([note](docs/changelog/2026-12-22-radiation-switches.md)). The integrator is a low-dispersion Runge-Kutta method, which takes much
  longer steps ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md)). Sources are interpolated between time steps
  ([note](docs/changelog/2026-12-13-dense-output-scalar-evolution.md)), and dark energy sound waves are not followed deep inside the
  sound horizon ([note](docs/changelog/2026-12-24-profile-speedups.md)). The late-time CMB sources use longer time steps where they
  are smooth ([note](docs/changelog/2026-12-24-late-time-sources.md)).
- **Line of sight integration:** this is vectorized over multipoles for flat models, over a shorter range of time and wavenumber
  ([note](docs/changelog/2026-12-18-flat-source-integration.md), [note](docs/changelog/2026-12-23-batched-flat-integration.md)).
  Non-flat Bessel functions are faster to evaluate ([note](docs/changelog/2026-12-21-nonflat-los-speed.md)). The
  wavenumber integration is more accurate for a given number of points, so uses fewer, and lensed closed models no longer sum
  over every integer wavenumber up to the lensing `kmax`.
- **Non-linear corrections:** HMcode is several times faster, from interpolating the one-halo sum in `k` and calculating
  `sigma(R)` on a fixed grid.
- **Bispectra:** lensing bispectra take less than a second for `lmax = 2000`. Local primordial bispectra with `lmax = 600`
  take 0.4 seconds rather than 15 minutes (four threads), `lmax = 2000` takes 2 seconds, and memory use is around 50 times
  smaller ([note](docs/changelog/2026-12-25-bispectra.md)).
- **Backgrounds:** conformal time and sound horizon integrals are 20 or more times faster
  ([note](docs/changelog/2026-12-13-conformal-time-sections.md)), and `EarlyQuintessence` set up more than 10 times
  ([note](docs/changelog/2026-12-13-early-dark-energy-review.md)).

### Changes in results

With default settings, for standard models compared to 2.0.5:

- CMB temperature spectra change by up to 9e-4, and E polarization by up to 1e-3 at `l < 30` and 6e-4 above. The
  lensing potential changes by up to 5e-4.
- Linear matter power changes by up to 8e-4, and is now within 2e-4 of high-accuracy results. Non-linear matter power
  also changes by up to 6e-4, and by up to 2e-3 at `k > 30 h/Mpc`.

Some models and options change by more:

- **Lensed spectra near `lmax`:** the template used for the unlensed spectra and lensing potential above `lmax` is now scaled to the
  acoustic scale of the model and fitted to its spectra. For models with a different acoustic scale to Planck, the last 500
  multipoles change by up to several 1e-3, and lensed BB by a few percent
  ([note](docs/changelog/2026-12-16-lensing-template-tail-fit.md),
  [note](docs/changelog/2026-12-16-lensing-potential-above-template.md)).
- **Lensed TT and EE at high `l`:** these decrease by up to 1e-3 for standard models, and about 2e-3 for more extreme ones,
  from including the deflection variance from lenses at higher `L` than the range of the lensed `C_l` sums. Lensed BB near
  `lmax` increases by 1-2% for `lmax` of 2500 or less
  ([note](docs/changelog/2026-12-25-lensing-small-scale-deflections.md)).
- **Isocurvature modes:** `C_l` calculated from Python for pure isocurvature `scalar_initial_condition` had large interpolation errors, up to
  65% in TT for CDM and a factor of 20 for baryon isocurvature, and more in EE. Results from `.ini` files were correct
  ([note](docs/changelog/2026-12-25-cl-interpolation-template.md)).
- **Interpolation in `l`:** rms errors are typically two or more times smaller for models that are not close to the Planck best fit. For
  parameters within about 20% of it, with `mnu < 0.8`, TT changes by up to about 6e-4 below `l = 4000`, and EE by up to 3e-3 near minima, and by
  more for extreme models ([note](docs/changelog/2026-12-25-cl-interpolation-template.md)).
- **`lmax` above 5000:** lensed spectra had errors of 1% at `lmax = 6000` and 20-30% at 8000, which are now about 1e-3.
- **Source windows:** errors fall from about 1% to 0.1-0.4%. Number counts use a next-order Limber approximation
  ([note](docs/changelog/2026-12-21-redshift-window-accuracy.md),
  [note](docs/changelog/2026-12-22-next-order-limber.md)).
- **Closed models:** the lensing potential at `L = 2` changes by up to 1%. Without lensing, TT and EE were too low at high `l` in very closed
  models, by 4% at `l = 2000` for `omk = -0.3` and 40% at `l = 500` for `omk = -0.5`, as the wavenumber integration stopped too early.
  With low `max_eta_k` the lensing potential also increases at high `L` (by 3% at `L = 2500` for `omk = -0.1`), and tensors
  above `L = 1000` (by up to 10% at `L = 1500` for `omk = -0.05`).
- **Features in the primordial power spectrum:** oscillations in `k` faster than about `cos(6000 k)` (`k` in 1/Mpc) can need
  `IntkAccuracyBoost` of 2, as fewer wavenumbers are used for the CMB (errors are up to 6e-3 for `cos(18000 k)` with 10% amplitude).
- **Open models:** lensed and unlensed TT increase by up to 1e-3 at `l = 840` for `omk = 0.15` (3e-4 for `omk = 0.05`, and 1.5e-4 for
  flat models) when including lensing, as the wavenumber range integrated was too small. The range is now smaller where not needed, so
  non-flat models are also 15-30% faster ([note](docs/changelog/2026-12-25-open-model-k-range.md)).
- **Tensors:** E and B change by a few 1e-3 in closed models, and by much more at low `l` in very open models (EE at `l = 10` was
  1000 times too large for `omk = 0.3`). With neutrino masses of about 0.4 eV or more, tensor spectra were wrong by 2-10%.
  Errors from the time integration are now below 1e-4 for `L < 1000` (previously up to 1e-3), and the calculation is faster.
  A longer neutrino hierarchy changes TT by up to 3e-3 for `L` up to 600, and 1e-2 at higher `L`.
- **Vectors:** EE at `L = 2` was 2% too large (more with accuracy boosts), with errors of up to 1% in EE and BB for `L` up to about
  50, as tight coupling ended too late. The calculation is also faster
  ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md#vectors)).
- **Early quintessence:** EE changes by up to 5e-3. For `n` close to 1, `H` today could be wrong by 0.6% as the background was not integrated
  accurately once the field was small. A `frac_lambda0` set to compensate for the density today needs to be recalculated
  ([note](docs/changelog/2026-12-25-low-dispersion-integrator.md#early-quintessence-backgrounds)).
- **`ExpReionization`:** TT had errors of 4% at `L = 2` and 1% at `L = 10`. The start and end of reionization are now smoother, with a
  default `reion_exp_smooth_width` of 0.1 rather than 0.02 ([note](docs/changelog/2026-12-24-exp-reionization.md)).
- **Post-Born field rotation:** `camb.postborn` now uses the full-sky mode coupling for the rotation spectrum. The flat-sky result was
  too low by 39% at `L = 2`, 13% at `L = 10`, 2% at `L = 100` and 0.6% at `L = 1000`, and is still available with `flat=True`. B modes from
  rotation increase by 1-2%. The rotation is half the curl of the deflection angle by default, as in lenspyx, or the rotation in the
  magnification matrix with `definition="magnification"` (3% lower at `L = 2`). Non-flat models used flat distances, giving a rotation spectrum 14% too low for `omk = -0.05` and 15% too
  high for `omk = 0.05`.
- **Non-linear power with massive or sterile neutrinos:** Halofit and HMcode now use the calculated cold matter transfer function
  rather than a fit for standard neutrinos, and only count massive species that do not follow the cold matter as neutrinos.
  Heavy sterile neutrinos were not equivalent to CDM: for 5% of the dark matter the non-linear power was up to 8% too high with
  `mead2016` and `takahashi`, and wrong by up to 2% with `mead2020`. Changes are at most 6e-4 for standard neutrinos with a total mass
  of 0.3 eV or less, 5e-3 for 0.6 eV and 1.2e-2 for 0.9 eV ([note](docs/changelog/2026-12-26-heavy-neutrinos-nonlinear.md)).
- **Light massive neutrinos:** the neutrino transfer functions were up to 15% low at late times. This has little effect on
  the total matter power.
- **21cm:** window spectra were 1% too high at `z = 50` and 3% at `z = 100`, as redshift distortions did not include self-absorption.
- **Age of the universe:** this increases by a fraction of 2e-5 to 4e-5.
- **Baryon sound speed at `z > 2800`:** this was up to 25% too high while the baryon temperature follows the photon temperature, which only
  matters at very high `k`.

### New features and changed defaults

- New `camb.get_derivatives` gives derivatives of the CMB and matter power spectra, derived parameters and other results with
  respect to input parameters, at fixed `H0` or `theta`, by finite differences with chosen default steps.
  Optional JAX interface `camb.jax_interface.get_jax_function` for likelihood gradients (JAX not required).
- New `PTHalofit` non-linear model (set `non_linear_model="PTHalofit"`), which uses one-loop perturbation theory on quasi-linear scales
  and HMcode (or another `halofit_version`) on smaller scales. Compared to EuclidEmulator1, EuclidEmulator2 and BACCO
  (also used to fit its parameters, except for massive neutrinos and `w0, wa`), rms differences at `k < 0.2 h/Mpc` are 0.25-0.45%, compared to
  0.6-0.85% with HMcode only. For CMB lensing at `L < 3000` rms differences from using EuclidEmulator2
  are up to 0.7%, compared to 1.9%, mainly from `z > 2` where HMcode is too low. It also has non-linear
  velocity and density-velocity power spectra, for `v_newtonian_cdm` and `v_newtonian_baryon`, using fits to simulations. Independent
  simulations support the velocity power to about 2-4% for `k < 0.56/Mpc` and `z < 1.6`. The default model has not changed
  ([note](docs/changelog/2026-12-24-perturbation-theory.md)).
- `SecondOrderPK` (standard one-loop perturbation theory) is about 10,000 times faster, and more accurate on large scales. It can be used
  from `.ini` files, and gives non-linear velocity and density-velocity power spectra for `v_newtonian_cdm` and `v_newtonian_baryon`.
  Models other than this and `PTHalofit` still use the density correction for velocities, which is not realistic (use `nonlinear=False`).
- `SPkNonLinear` with a base model that already includes feedback gives a `CAMBError` rather than ending the Python process.
- `get_lensed_gradient_cls` has a `full_sky` option, which is faster and more accurate than the flat-sky calculation. The new
  `get_lensed_gradient_gradient_cls` calculates the spectra needed for the second-order lensing response
  ([note](docs/changelog/2026-12-18-lensed-gradient-gradient-cls.md)).
- **Sign change:** the `PP_perp` and `TP_perp` columns (3 and 5, zero based) of `get_lensed_gradient_cls` have the opposite sign to
  before. They now follow the definitions in appendix C of [1101.2234](https://arxiv.org/abs/1101.2234), where the printed
  Eq. (C20) has a sign error.
- Warm dark matter: `set_cosmology` has new parameters `omwdmh2` and `m_wdm` (in keV) for a thermal relic, which can be some or all
  of the dark matter ([note](docs/changelog/2026-12-26-heavy-neutrinos-nonlinear.md)).
- Equilateral and orthogonal primordial bispectra, with `do_equilateral_bispectrum` and `do_orthogonal_bispectrum`, and
  marginalized errors and correlations of the amplitudes in the Python results ([note](docs/changelog/2026-12-25-bispectra.md)).
- `camb.bispectrum` can calculate Fisher matrices in any build (the `FISHER` make option and LAPACK are not needed). Slices are
  returned as arrays as well as written to files, or only returned if `output_root=None`. Full output files are sampled more
  finely, so that they can be interpolated accurately in all three multipoles, but are larger.
- The default lensing method uses Gauss-Legendre integration for all runs, and is 2-3 times faster. The previous default
  is `lensing_method_curv_corr`. Reading an `.ini` file without `lensing_method` sets the default method, rather than keeping
  that of any file read before, and `write_ini` saves the current method ([note](docs/changelog/2026-12-18-lensing-shared-kernel-default.md)).
- `camb.set_params(..., DoLensing=False)`, and `set_for_lmax` if `DoLensing` is already false, now only calculate what is needed for the
  unlensed spectra. These are accurate to about 1e-3 up to `lmax`, for `lmax` up to 5000.
- Runs calculating only matter transfer functions now include reionization. This changes the total matter power by less than 1e-4, but the
  baryon-CDM relative velocity (`v_baryon_cdm`) was wrong at low redshift and low `k` without it.
- Matter transfer functions include the Newtonian-gauge potentials `Psi_N` and `Phi_N`, scaled by `k^2`. Transfer function
  files have two extra columns.
- `camb.get_matter_power_interpolator` no longer calculates the CMB. Set `k_per_logint` when using transfer-only runs to
  interpolate a power spectrum with features (the default is increased to 30 if the initial power is not a power law).
  Transfer-only runs include some larger scales, so their output has a few more rows.
- `EarlyQuintessence` prints a warning if `n` is within 0.15 of 2, as perturbations can then grow resonantly until today
  ([note](docs/changelog/2026-12-13-early-dark-energy-review.md)).
- `EarlyQuintessence` parameters can be set in `.ini` files, and `theta_i` is 3.1 by default. `zc` and `fde_zc` are no longer
  overwritten if `use_zc` is set.
- `Evolve_baryon_cs` has an effect without the other perturbed recombination options.
- RECFAST is slightly faster and more accurate, and supports `YHe = 0`. The Rosenbrock integrator and its settings are removed (`use_rosenbrock`,
  `rosenbrock_handoff_xH` and `rosenbrock_tol` are ignored, with a warning).
- The PyPI wheels for Linux and Windows on x86-64 need a CPU with AVX2 and FMA (most since about 2015), and give an error on
  import without them. In that case install from conda-forge, or compile from source. Default flat runs with these wheels take
  about 30% less time than without AVX2 (the times above are for builds from source). Building with gfortran on Windows
  now optimizes for the machine used, as on Linux.

### Changes for modified versions of CAMB

- The scalar equations are now in `fortran/equations_scalar.f90`, which is compiled both for one mode and for a group of modes. See
  `docs/source/modifying_code.rst` before changing them. Set `camb.config.batched_k_evolution = False` to evolve
  all modes singly.
- Dark energy classes are evolved singly unless they define `SupportsBatchedEvolution`. The perturbation methods must then only use their
  own variables, and `PerturbedStressEnergyModes` and `PerturbationEvolveModes` can be defined to vectorize them.
- The `dDeltaxe_dtau` method of recombination classes takes arrays over modes.
- `ClTransferData.cmb_ix` gives the indices of the multipoles used for the CMB, as source windows use extra ones.
- `do_bispectrum` and `hard_bispectrum` are removed from `config.f90`: bispectra now use similar sampling to the power spectra.
- The tight coupling approximation is derived in the new notebook `docs/TightCoupling.ipynb`
  ([note](docs/changelog/2026-12-22-tight-coupling.md)).

### Fixes

Wrong results:

- Lensing bispectra use the lensed gradient spectra, rather than the lensed spectra, which for equal large `l2 = l3` were 1% too
  large for temperature at `l = 1500`, 2% at 2000 and 9% at 3000 ([note](docs/changelog/2026-12-25-bispectra.md)).
- Parity-odd lensing bispectra (`do_parity_odd`) had the wrong relative sign of the two terms: `TBT` changes sign, and `BTT` can
  change by tens of per cent. The optimal lensing Fisher matrix neglected noise in the variance of the lensing modes, so was a few
  per cent too large for Planck-like noise with polarization ([note](docs/changelog/2026-12-25-bispectra.md)).
- Local primordial bispectra were not reproducible with more than one thread. The Fisher matrix element for `f_NL` including
  lensing variance was inaccurate (by 0.5% for `lmax = 600`) from inverting ill-conditioned matrices.
- After a lensing-only bispectrum calculation, or one with noise, later bispectrum calculations in the same process could be
  wrong, fail or write to files with the wrong name. After running an `.ini` file with bispectra, later calls also calculated
  them and overwrote the files.
- Bispectra in `muK^3`, and the noise for their Fisher matrices, assumed the default CMB temperature if `TCMB` was changed.
- The baryon-CDM relative velocity transfer function (`v_baryon_cdm`) had errors of order unity at `k < 0.01` in runs without CMB spectra.
- Transfer functions at redshifts above about 5e6 were wrong at low `k` (`delta_cdm` was 4 times too large at `z = 3e7`).
- `get_sigma8` and `get_fsigma8` returned uninitialized values for results of `get_transfer_functions`.
- `get_dark_energy_rho_w` gave unscaled densities for `EarlyQuintessence`, and critical redshifts below a few hundred failed.
- Time evolution outputs, and spectra from saved time sources, could depend on other calculations done in between. After
  `calc_background` with new parameters, results could mix old and new parameters. `get_BAO` changed the results object.
- Non-linear matter power spectra used the previous non-linear model if its parameters were changed after a calculation.
- Non-linear corrections were wrong if `transfer_power_var` was set to a velocity or potential, as this was then used as the density.
  Matter power spectra could be for the previous variable if `transfer_power_var` was changed after a calculation.
- Spectra above the last sampled multipole were zero with `Log_lvalues`.
- `limber_phi_lmin = 0` gave zero lensing potential spectra with source windows.
- `get_lens_potential_cls` gave zero correlation of the lensing potential with T and E above `limber_phi_lmin = 100` with source
  windows, and the interpolated result was 40% low at `L = 100`. `TxP` and `ExP` from `get_cmb_unlensed_scalar_array_dict` were
  not zero, but for `L` of 100 to 400 `TxP` was up to 22% wrong, `ExP` typically 40%, and custom sources several per cent. They
  now agree with results without windows to 1% or better for `L < 400`.
- CMB spectra above `L = 5000` were wrong with source windows (unlensed spectra were nearly zero, and lensed TT 10% low at `L = 6000`).
- Custom source spectra were wrong with source windows if `Want_CMB = False`, and their cross-spectra did not include
  the lensing factors.
- Changing `BesselBoost` by less than 0.01 between calculations could give large errors (60% in EE).
- `lensing_method = 1` with `min_l = 1` gave 8% errors in the low-`L` lensing corrections.
- `get_background` results could depend slightly on earlier calculations.
- The time of peak visibility `tau_maxvis`, used as the source distance for CMB lensing, was rounded to a step of the thermal history
  table (up to about 0.1 Mpc). The lensing potential changes by about 2e-5, and now varies more smoothly with parameters, so numerical
  derivatives with small parameter steps are more accurate.
- Post-Born rotation for nearby sources is only output for `L` where it is calculated accurately, and `get_field_rotation_BB`
  supports `lmax > 10000`.
- The 21cm options `line_reionization`, `line_phot_quadrupole` and `line_extra`, the sharp-shell 21cm files, and the column labels
  of 21cm transfer function files.
- Extrapolating the matter power spectrum with fewer than two points inside the calculated range.

Clear errors rather than crashes, hangs or wrong values:

- Non-linear sharp-shell 21cm files using a model without velocities. More than one redshift now also works.
- Requesting spectra, `sigma8` or transfer functions that were not calculated, and errors in `get_lensed_cls_with_spectrum` and
  `get_lensed_gradient_cls`, including a custom `clpp` that is not one-dimensional.
- `NonLinearModel`, `Reion` or `Recomb` set to `None`.
- Primordial bispectra for non-flat models, which used the flat-model calculation.
- Repeated or unsorted `Transfer.PK_redshifts`.
- Reionization starting before the end of recombination.
- `get_time_evolution` for wavenumbers below the lowest mode of a closed model.
- Changing `min_l`, `max_l`, `max_l_tensor` or `DoLensing` of a results object before `power_spectra_from_transfer`, and very
  small `max_eta_k_tensor`.
- Non-linear models that fail or give NaN, and `get_sigmaR` or `Transfer.kmax` with too small a range of wavenumbers.
- Invalid dark energy parameters. Early dark energy that remains today changes `H(z=0)`, which gives a warning above 1e-4 and an
  error above 1e-2.
- `max_l` too small for the requested spectra, more than one 21cm window with `line_reionization`, transfer variable indices
  out of range, `use_tabulated_w` without a table, and `initial_vector` without a full `InitialConditionVector`.

Also:

- `get_BAO` and the `casarini` halofit work if `WantDerivedParameters = False`, and `set_dark_energy_w_a` accepts
  a table with `w < -1` everywhere for the fluid model.
- Crashes with very small `lmax`, low or high `lAccuracyBoost`, non-linear source windows without CMB lensing, and saved
  tensor or vector transfer functions.
- Python views of parameters, such as `camb.set_params(...).InitPower`, could use freed memory.
- The optional `error` argument of the Fortran `CAMB_GetResults` is set to zero if there is no error.
- `max_zrei` is read from `.ini` files, `write_ini` works with `Reionization = False`, and ini file validation fails if the
  process crashes.
- `write_ini` works with isocurvature initial conditions, and `get_tensor_cls` does not warn about non-zero values being zero.
- `camb.postborn.cl_kappa_limber` is removed.
- `camb.postborn` field rotation and `camb.emission_angle` are 2-3 times faster.

## Changes from 1.x to 2.0.5

### Accuracy Defaults And Diagnostics

- CAMB now enables targeted accuracy improvements by default with the internal
  `AccuracyTarget = 1`. These changes are aimed at modern high-precision CMB,
  lensing, and matter-power use cases. Set `AccuracyTarget = 0` in an `.ini`
  file, or `camb.config.AccuracyTarget = 0` from Python, for behavior closer to
  the CAMB 1.x numerical-error profile.
- The new `camb.check_accuracy` module and `camb check_accuracy` command compare
  a requested calculation to a higher-accuracy reference, report CMB, lensing
  potential, matter-power, and derived-parameter differences, optionally make
  plots, and can search for minimal accuracy boosts.
- `CAMBparams.set_for_lmax(..., lens_potential_accuracy=None)` is now the public
  default. `None` selects an automatic high-accuracy lensing-potential/kmax
  setting, `max(4, (lmax - 1500) / 500)`.
- Explicit `lens_potential_accuracy` values keep their old meaning. In
  particular, use `lens_potential_accuracy=0` to reproduce the old low-k default
  behavior. `set_params_cosmomc` keeps its historical default
  `lens_potential_accuracy=1`; pass `None` there to opt into the new automatic
  rule.
- The automatic lens-potential rule is calibrated for lensed CMB spectra and
  lensing-potential stability at the relevant accuracy target. At high
  multipoles, remaining numerical errors in lensed spectra can be much smaller
  than the uncertainty from non-linear matter modelling.
- `lens_output_margin` is now a first-class Python and `.ini` parameter. It
  consistently controls how far above the requested lensed output range CAMB
  calculates internally, including the Fortran lensing convolution support.

### Non-Flat Models And Hyperspherical Bessel Functions

- Non-flat scalar line-of-sight integration has been substantially refactored
  and sped up. The main changes are Numerov/source-grid integration, improved
  high-oscillation cutoffs, near-flat shifted-ν approximations, and direct Olver
  evaluation in high-substep ranges.
- Near-flat open and closed models can reuse flat Bessel table machinery where
  controlled local error estimates allow it. This improves speed near the flat
  limit while preserving continuity checks.
- The branch includes new hyperspherical Bessel implementations and validation
  paths: Olver-style approximations, small-chi/open-small-nu fallbacks, Airy
  utilities, and Python-accessible math utilities for testing.
- In the documented branch comparison, default non-flat/matter-power cases were
  about three times faster than the CAMB 1.x baseline in that test set. Focused
  non-flat scalar integration timings show larger speedups in some curvature
  regimes, with low-level numerical changes documented in `docs/changelog/`.

### Lensing Calculations

- CAMB has a new optimized lensing method selector (default changed in 2.0.6). It keeps the long-standing
  fast curved-sky method for ordinary runs and uses a full Gauss-Legendre
  curved-sky correlation method when `AccurateBB=True`.
- The direct curved-sky lensing implementation can also be selected explicitly,
  and Python calls such as `get_lensed_cls_with_spectrum` can temporarily
  override the lensing method for comparisons.
- The full-sky correlation code was optimized substantially, including cached
  Gauss-Legendre nodes/weights, inlined accumulation, recurrence-based factors,
  and faster Legendre tables exposed through `camb.mathutils`.
- Low-l EE tapering and high-L template extension behavior have been clarified
  and made more consistent between the Python and Fortran lensing paths.

### Matter Power And Non-Linear Modelling

- Matter-power accuracy tuning was updated for massive neutrinos, photon and
  massless-neutrino hierarchy depths, and transfer-high-precision cases. The
  goal is better default agreement with boosted references without requiring
  broad global accuracy boosts.
- HMCode/Halofit evaluation was cleaned up and optimized. Cached HMCode
  redshift-local quantities give speedups of order 10-20% in the documented
  matter-power benchmarks, with only tiny changes from removing unintended
  single-precision round trips.
- CAMB now includes an `SPkNonLinear` model for the SP(k) baryon-suppression
  prescription, wrapping a base Halofit/HMCode model. It includes documented
  validity ranges, MCMC-friendly boundary behavior, and protections against
  double-counting baryonic feedback.
- New non-linear model hooks include `ExternalNonLinearRatio` for externally
  supplied non-linear ratios and `SecondOrderPK` for second-order perturbative
  matter-power ratios.
- HMcode-2020's BAO wiggle extraction is now only performed once (at z=0) and
  scaled by the growth factor for cosmologies with low neutrino mass fraction
  (below the new `Halofit.HMcode_wiggle_max_fnu`, default 0.01) and a dark
  energy model with scale-independent low-redshift growth (a new
  `TDarkEnergyModel.assume_scale_indep_lowz_growth()` method, true by default
  for `w`/`wa` and PPF dark energy with unit sound speed, general quintessence,
  and the early dark energy/axion-effective-fluid models).
  `get_matter_power_spectrum` also now computes non-linear ratios for all
  requested redshifts in a single call instead of one call per redshift.
  Together these give up to about 15% faster non-linear matter-power
  evaluation, at accuracy costs many orders of magnitude below HMcode's own
  uncertainty. See
  `docs/changelog/2026-08-04-hmcode-wiggle-reuse-batched-nonlinear.md`.

### Recombination, Reionization, And Backgrounds

- The default BBN consistency relation now uses the September 2024 PRIMAT
  helium and deuterium table, replacing the 2021 PRIMAT table. For typical
  Planck-like models this lowers the default helium mass fraction by about
  2e-4, with sub-per-mille effects on fixed-parameter CMB spectra.
- RECFAST now uses a Rosenbrock integrator while stiff (replaced in 2.0.6). The new path is tuned
  against high-accuracy internal references and scales with CAMB accuracy boosts.
  It is intended to improve the speed/accuracy tradeoff of the recombination
  background calculation.
- The default RECFAST approximation is now the `recfast_cosmorec` fit, including
  the helium-rate correction calibrated against direct CosmoRec histories.
  Planck-era RECFAST parameters remain available as `recfast_planck` and are
  explicitly used by Planck-specific compatibility inputs.
- The CosmoRec wrapper was updated for the newer CosmoRec vX interface and
  exposes the relevant CosmoRec controls through CAMB's recombination model.
- Reionization models now have an optional approximate heating switch that
  raises the baryon temperature and sound speed during reionization. It is off
  by default and is intended for order-of-magnitude low-redshift matter-power
  effects rather than precision thermal-history modelling.
- Thermal massive-neutrino background density and pressure now use direct smooth
  fits over the intermediate mass range, reducing setup/global state and modestly
  speeding repeated background evaluations.
- `set_cosmology(mnu=...)` now treats `mnu` as the physical sum of neutrino
  masses and calculates `Omega_nu h^2` from the actual thermal density, rather
  than from the non-relativistic proxy `mnu/94.07`. At fixed `mnu` this raises
  `omnuh2` fractionally by about 5e-5 for one 0.06eV neutrino, and by more for
  lighter eigenstates (about 5e-4 for three degenerate 0.02eV masses). Very
  light neutrinos, which previously inverted to zero mass and zero `Omega_nu`,
  now get real masses and the correct relativistic density.
  With the default degenerate hierarchy, masses in 2.0.0 were also lower by
  `(nnu/3.044)^0.75` for `nnu` below 3.044 (0.47 rather than 0.6 eV for
  `nnu = 2.2`); this was fixed in 2.0.5.
- `set_cosmology(omnuh2_active=...)` (with `mnu=None`) sets `Omega_nu h^2` for
  the active neutrinos directly. `meffsterile` keeps its Planck-paper definition.
- `standard_neutrino_neff` is now applied consistently to the eigenstate
  degeneracies and mass splitting as well as the density conversion; previously
  the Fortran side always used 3.044 for the former.
- The neutrino mass inversion used to set the eigenstate masses from
  `Omega_nu h^2` is more accurate, and no longer fails just above the minimum
  mass sum for the inverted hierarchy. See
  `docs/changelog/2026-07-29-neutrino-mass-density-mapping.md`.

### Python Interface And New Capabilities

- A Python bispectrum wrapper is now available as `camb.bispectrum`. It runs the
  existing Fortran CMB-lensing or local-primordial bispectrum calculation using
  normal `CAMBparams` objects, writes large tables directly to files, and
  returns small Fisher summaries when the library is built with Fisher support.
- Documentation now includes pages for the bispectrum wrapper, SP(k), nonlinear
  models, check-accuracy workflow, and math utilities.
- CAMB now targets Python 3.10+ and uses the ruff/pre-commit toolchain for
  Python formatting and linting.
- The development tree includes updated devcontainer and CI configuration, but
  those changes are primarily for contributors rather than result-facing users.

### Compatibility Notes

- Numerical outputs can change relative to CAMB 1.x because the v2 branch has a
  higher default accuracy target, different non-flat algorithms, updated
  lensing support, tuned matter-power accuracy settings, and RECFAST changes.
- For closer 1.x-style numerical behavior, start with `AccuracyTarget = 0`,
  explicit `lens_potential_accuracy=0` in `set_for_lmax`, and fixed legacy
  matter-power settings where comparing against older runs.
- Users comparing old and new results should use `camb check_accuracy` and
  compare at fixed physical output ranges and k ranges. Avoid judging changes
  only from sparse grid-index differences, especially for matter power and
  high-l lensing.
- 32 bit builds no longer supported
- Added experimental support for LLVM flang compiler (all platforms)
