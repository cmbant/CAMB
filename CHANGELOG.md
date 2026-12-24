# CAMB v2 Change Summary

This is a high-level summary of important user-facing and result-facing changes
in CAMB v2. It is not a complete commit log; see the GitHub history and the
detailed notes under `docs/changelog/` for
tuning, validation, and implementation details.

Flat runs for the CMB and lensing are about 10% faster, from 1.5x longer time steps where the late-time sources are smooth.
Results change by up to 1e-4 (2.5e-4 for the lensing potential). This is not used with redshift windows,
custom sources, or dark energy models that could oscillate. See `docs/changelog/2026-12-24-late-time-sources.md`.

A non-linear model giving NaN (e.g. `SPkNonLinear` outside its calibrated range) where it is needed for CMB lensing or source
windows now gives a clear error, rather than one about the lensing potential amplitude. Validating an ini file no longer
passes if the process crashes without any output.

Post-Born field rotation spectra (`camb.postborn`) and custom sources with time-dependent `Piecewise` conditions (as used by
`camb.emission_angle`) are about 2-3x faster to calculate, with results unchanged to better than 1e-6.

HMcode (the default non-linear model) is 2.4x faster, 3x with feedback, and 5-7x with dense `k` sampling. The sum over halo
masses for the one-halo term is interpolated in `k`, rather than being done at every `k` needed to resolve the BAO, and look-up
tables are filled more efficiently. Non-linear matter power changes by up to 6e-5 at `k < 30 h/Mpc` (2e-4 for extreme parameters),
and up to 2e-3 at higher `k`, where the sum over 256 masses is only that accurate. CMB lensing spectra change by less than 1e-6.

Flat runs with CMB lensing are about 2x faster again (default `lmax = 4000`: 1.4s to
0.7s single thread, with 3x less memory and a faster first call): the Bessel integration
loop is vectorized over multipoles, the recombination time step no longer follows the
lensing `max_eta_k`, and the Bessel table only covers the range integrated. Results change
by up to 1e-4. `camb.set_params(..., DoLensing=False)`, and `set_for_lmax` when `DoLensing`
is already false, now set the accuracy for an unlensed run by default (no lensing margin,
lensing `kmax` or non-linear lensing), so such runs are about 5x faster.
See `docs/changelog/2026-12-18-flat-source-integration.md`.

The flat line-of-sight integration is faster, from a Bessel table and loops that use the cache better.
Default lensed runs take 20% (`lmax = 2500`) to 25% (`lmax = 4500`) less time. TT at `l < 30`
changes by up to 6e-4 (also in non-flat models), and tensor E and B by 1e-3, from integrating over a longer time range.
Runs with redshift windows or custom sources use the same method, taking about 15-30% less time.
The lensing potential no longer has errors of several percent if `BessIntBoost` or `LimberBoost` is increased (or `TimeStepBoost` reduced) on its own,
and is more accurate in non-flat models, especially very closed ones.
Custom source spectra are corrected when used with redshift windows and `Want_CMB = False`.
See `docs/changelog/2026-12-23-batched-flat-integration.md`.

Models with `w /= -1` are faster: about 30% less time with PPF dark energy, and 4x faster with the default fluid model at `lmax = 4000`,
which no longer follows dark energy sound waves deep inside the sound horizon. Default runs with `lmax = 4000` and runs with redshift windows
take about 10% less time, with matter power spectra 15% less, and with tensors 30% less. The lensing potential is more accurate (errors
up to 3e-3 for low `lmax` are now below 1e-4), and cross-spectra of custom sources with redshift windows now include the lensing factors.
See `docs/changelog/2026-12-24-profile-speedups.md`.

Non-flat CMB runs are about 1.7x faster in the line-of-sight integration (single
thread, `lmax = 2500`: `omk = +0.05` 1.4s to 0.8s, `omk = -0.05` 9.1s to 5.5s), from a
cheaper Numerov recurrence, cached terms in the uniform-approximation evaluations, and
faster near-flat Bessel lookups. Results change only at rounding level (< 1e-10 at
`lmax = 2500`); flat models are unchanged.
See `docs/changelog/2026-12-21-nonflat-los-speed.md`.

The scalar tight coupling approximation has a corrected derivation, with second-order slip and third-order
photon anisotropic stress. This halves the error from tight coupling in the CMB spectra to 2e-4, even though the
approximation is now used until later, which makes runs 4-7% faster. For standard baryon densities the spectra change by
up to 6e-4 at high l. The derivation is in the new `docs/TightCoupling.ipynb` notebook.
See `docs/changelog/2026-12-22-tight-coupling.md`.

The scalar approximations for photons and neutrinos are improved: the baryon-photon slip is taken from the tight coupling
expansion for longer, radiation is no longer evolved once photon diffusion has erased the acoustic oscillations, and massive
neutrinos become a fluid earlier at high `k`. Transfer functions are 2x faster for matter power to `kmax = 10`, 8x for `kmax = 100`, and
15% for CMB runs. Linear matter power changes by up to 6e-4, CMB
spectra by up to 5e-4 at high `l`, EE by 1e-3 at `l < 30` (4e-3 for a large optical depth), and TT by 1.5e-3 at `l` of
about 120 if all neutrinos are massless.
See `docs/changelog/2026-12-22-radiation-switches.md`.

The scalar photon, polarization and neutrino hierarchies are truncated in a new way: multipoles above `l = 3` are represented by a few
damped modes fitted to exact free streaming, rather than evolving longer hierarchies that partly reflect the signal at
the last multipole. Matter power with the default `high_precision` is 1.3-1.4x faster. The
lensing potential error is reduced from 6e-4 to 1e-4, and the 21cm polarization with `line_reionization` is corrected by up to 50%
at high `l`. See `docs/changelog/2026-12-23-hierarchy-closure.md`.

`Evolve_baryon_cs` now has an effect on its own. Previously the gas temperature perturbations were only evolved with
`Evolve_delta_xe`, `Evolve_delta_Ts` or `Do21cm`. It changes the baryon transfer function by 0.5% at `k/h = 100` and `z = 50`.

Together, the December 2026 changes (#227-#237) make a default lensed CMB run
to `lmax = 4000` about 8% faster for flat models and 3-5% faster for non-flat
models (`omk = ±0.01`), with or without a 25-redshift matter power grid to
`kmax = 10` (single-thread timings).

## Accuracy Defaults And Diagnostics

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
  setting, `max(4, (lmax - 1500) / 500)` (0 if `DoLensing` is false).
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
- The scalar perturbation evolution now uses dense output from the
  Dormand-Prince integrator: where the tolerance allows steps much longer than
  the spacing of the source output times, a step runs on for up to two more
  intervals and the outputs inside it are interpolated rather than each ending
  a step. This is only done where the step's error estimate is well inside the
  tolerance. A default run needs 16% fewer derivative evaluations (a few
  percent of run time); spectra change by about 1e-6. See
  `docs/changelog/2026-12-13-dense-output-scalar-evolution.md`.
- Massive-neutrino perturbations are now evolved as a fluid with four variables
  per mass state once non-relativistic and well inside the horizon, instead of
  their momentum hierarchies. The closure reproduces the
  exact free-streaming response to 0.3% on all scales, so one scheme replaces the
  earlier low-`k` velocity expansion and the hierarchy at higher `k`, for any dark
  energy model and curvature. Neutrino transfer functions are accurate to about
  0.2% at `z <= 1`, where the full hierarchy with default settings is up to about
  15% low for light neutrinos. CMB, lensing and total matter spectra change by a
  few 1e-4 or less for `mnu <= 1` (and for a single 6 eV state; up to 6e-4 in the
  total matter for three 3.3 eV states). For `mnu = 0.06` lensed runs are about
  14% faster than with the full hierarchy, and transfer-only runs to high `k` up to
  1.8 times faster. See
  `docs/changelog/2026-12-22-massive-nu-fluid.md`.
- The scalar perturbations of groups of four adjacent `k` modes are now
  evolved together so that the equations vectorize over modes, for flat and
  non-flat models with CAMB's dark energy models, including evolved
  recombination (`Evolve_delta_xe`), 21cm perturbations and custom sources. The perturbation evolution is
  about twice as fast for CMB runs (1.7 times with matter power to
  `kmax = 10`, 1.2 times for transfer functions only). At the default CMB-only
  accuracy CMB spectra change by up to 1e-4; with matter power, which tightens
  the integration tolerance, by about 1e-6 (1e-5 for early quintessence).
  The `dDeltaxe_dtau` method of recombination classes now takes arrays over
  modes. Dark energy classes have new `SupportsBatchedEvolution` (false by
  default, so other classes are evolved singly unless they opt in) and
  `PerturbedStressEnergyModes`/`PerturbationEvolveModes` methods for several
  modes, by default calling the single-mode methods for each mode (which must
  then only use their own variables, `ay(w_ix:)`, of the arrays passed to
  `PerturbedStressEnergy`). The scalar equations are now in
  `fortran/equations_scalar.f90`, a single source compiled for one mode and for
  a batch of modes; anyone modifying the scalar equations should read the note
  in `docs/source/modifying_code.rst`. Set `camb.config.batched_k_evolution =
  False` to turn batching off. See
  `docs/changelog/2026-12-18-batched-k-evolution.md`.
- Redshift-window spectra are more accurate at default settings (with
  `AccuracyTarget > 0`): largest errors at `L >= 30` for test number count,
  magnification and lensing windows (`sigma_z` 0.005-0.5, `z` 0.3-8) go from
  0.8-1.2% to 0.1-0.4% of `sqrt(C_ii C_jj)`. Multipoles are sampled finely
  enough to follow the projected BAO wiggles of number count and 21cm windows,
  number counts no longer switch to first-order Limber at `6 chi/sigma_chi`
  (see the next item), lensing windows are integrated to twice the `k` below
  their Limber switch, and the magnification source of number counts to the
  `k` its lensing kernel needs, while counts windows are no longer integrated
  to the higher `k` of other windows. The extra multipoles are only used for
  window and lensing-potential x window spectra: CMB spectra (and their crosses
  with windows) and lensed CMB arrays use the same multipoles as without
  windows, and the CMB is not integrated at the others.
  `ClTransferData.cmb_ix` gives the CMB samples (`get_transfer` returns only
  these for CMB and custom sources; the CMB transfer functions are zero at the
  others). Window runs also integrate less: window sources only up to the
  multipoles where some window is not yet Limber, recombination time steps as
  for the CMB alone, and coarser high-`k` steps (up to twice the CMB step for
  number count and 21cm windows, depending on their distance, and four times
  more where only lensing windows and magnification remain). Window runs are
  about as fast as before these changes, or up to 1.5 times faster with lensing
  windows.
  Number count and 21cm windows are integrated only to the `k` their own time
  steps resolve (a broad window next to a much narrower one was up to 4% off),
  magnification uses the same Limber approximation as CMB lensing, and windows
  with separate peaks no longer lose the later ones in the Limber
  approximation. See
  `docs/changelog/2026-12-21-redshift-window-accuracy.md`.
- Number count windows use the next-order (`O(1/nu^2)`, LoVerde & Afshordi 2008)
  Limber approximation, applied to the density term, and switch to Limber at
  `7 chi/sigma_chi` instead of `12 chi/sigma_chi` (windows with kinks keep first-order
  Limber at `12 chi/sigma_chi`, and low-bias windows the higher switch). Window spectra are 2-4 times more accurate at the
  switch (max error in the tests 1e-3 instead of 2.8-3.5e-3 of `sqrt(C_ii C_jj)`),
  and runs with narrow number count windows are about 20-30% faster.
  See `docs/changelog/2026-12-22-next-order-limber.md`.

## Non-Flat Models And Hyperspherical Bessel Functions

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
- Hyperspherical Bessel evaluation targets roughly `1e-4` of the peak: closed
  modes near the spectral endpoint use a short normalized recurrence, and open
  modes outside the leading Olver map use an analytic Airy approximation, a
  short outgoing-wave series, a simple small-frequency (Macdonald-function)
  form, or recurrence. Both Numerov seeds of each source range are now evaluated
  directly, which lets curved scalar integration use a single larger Numerov
  step and fixes errors in tensor spectra: up to a few 1e-3 in EE/BB of closed
  models, and much larger at low L in very open models (`omk` above about 0.1;
  EE at L=10 was 1000 times too large for `omk = 0.3`). Open modes with
  `l <= 12` always use the recurrence, which fixes 0.5-2% errors in the L=3-4
  tensor TT of open models. See `docs/changelog/hyperspherical_bessels.tex`.
- In the documented branch comparison, default non-flat/matter-power cases were
  about three times faster than the CAMB 1.x baseline in that test set. Focused
  non-flat scalar integration timings show larger speedups in some curvature
  regimes, with low-level numerical changes documented in `docs/changelog/`.

## Lensing Calculations

- CAMB has a new optimized lensing method selector (the default,
  `lensing_method_optimized`). It now uses the Gauss-Legendre curved-sky
  correlation method (`lensing_method_curv_corr_full`) for all runs: over the
  full angular range when `AccurateBB=True`, and otherwise over small angles
  only, with a taper. That method was rewritten around a shared vectorized
  kernel and is 2-3 times faster than before; without `AccurateBB` it is
  also about 3 times faster than the long-standing curved-sky method
  (`lensing_method_curv_corr`, still available), with equal or smaller errors
  in TT, EE and TE and much smaller errors in BB at L > 500. Compared to that
  method, default lensed spectra without `AccurateBB` change by up to ~1e-4
  for `lmax = 2500` and 5e-4 (TT) for `lmax = 4500`, and BB by up to a few
  1e-3. See `docs/changelog/2026-12-18-lensing-shared-kernel-default.md`.
- The direct curved-sky lensing implementation can also be selected explicitly,
  and Python calls such as `get_lensed_cls_with_spectrum` can temporarily
  override the lensing method for comparisons.
- The full-sky correlation code was optimized substantially, including cached
  Gauss-Legendre nodes/weights, inlined accumulation, recurrence-based factors,
  and faster Legendre tables exposed through `camb.mathutils`.
- Low-l EE tapering and high-L template extension behavior have been clarified
  and made more consistent between the Python and Fortran lensing paths.
- The high-L template used to extend TT, EE and TE above `max_l` for lensing is
  now scaled in L by the ratio of the model's acoustic scale theta_* to the
  template's (`CAMBdata.lensing_template_l_scale()`), and fitted to the model over
  the last ~600 multipoles below `max_l` (EE phase shift, log-linear amplitude and
  damping slope, and TE through the TT-EE correlation coefficient) rather than
  matched at the single point `max_l`. Over the top ~500 output multipoles this
  reduces lensed-spectrum errors for models with acoustic scales a few percent from
  Planck from up to ~4e-3 to below ~7e-4. `correlations.lensed_cls` has a matching
  `template_l_scale` argument.
- The lensing potential above `max_l` is likewise fitted (amplitude and power-law
  index relative to the template over the last ~600 multipoles) instead of matched
  to the template at `max_l`. The template's high-L slope differs from linear-lensing models by
  ~10-35% within 1500 multipoles, which biased lensed BB near the top output L by
  ~1e-2 (fiducial, `max_l = 3000`); this is now ~1e-3.
- Lensed spectra at high `lmax` depend on the lensing potential up to several
  thousand L above `lmax`, but the lensing range was capped at the end of the
  high-L template (`L = 8000`), giving lensed errors of ~1% at `lmax = 6000` and
  ~20-30% at `lmax = 7500-8000`. The template is now continued to `L = 20000`
  (lensing potential as a power law; unlensed spectra, negligible there, decaying)
  and the cap raised accordingly: lensed errors for `lmax` 6000-10000 are now
  ~1e-3 (essentially unchanged for `lmax` below ~5000). `correlations.lensed_cls` with
  `use_lensing_template=True` can likewise extrapolate to `lmax` up to 20000.
  The template's unlensed spectra are inaccurate above `L ~ 6000`, but have little
  effect on lensed spectra there. Requests near the template's negative-EE region
  no longer give large EE errors, and an unrealistically large lensing potential
  above `max_l` is an error rather than stopping the program.
- `get_lensed_gradient_cls(..., full_sky=True)` calculates the lensed gradient
  spectra on the full sky, with the curved-sky correlation-function method and
  accuracy of the lensed power spectra (full angular range if `AccurateBB`). It
  returns the same eight columns as the flat-sky calculation and is much faster
  (similar to the lensed spectra; the flat-sky code takes a few seconds). The
  flat-sky approximation has errors of a few 1e-3 in the spectra with an unlensed
  part, and about 1% (more at low L) in the lensing-generated `B grad B`,
  `PP_perp` and `TP_perp`. `correlations.lensed_gradient_cls` is a Python
  reference implementation.
- **Sign change in 2.0.6:** the two transverse ("perp") columns returned by
  `get_lensed_gradient_cls`, `PP_perp` and `TP_perp` (columns 3 and 5, zero
  based), have their overall sign flipped so that both follow the appendix C
  definitions of [1101.2234](https://arxiv.org/abs/1101.2234). The printed
  Eq. (C20) there has a sign typo: projecting Eq. (C13) on the transverse
  direction gives an overall `-2pi`, not `+2pi`, matching Eq. (C22), which is
  derived the same way. CAMB previously returned minus both corrected spectra:
  `PP_perp` followed the printed Eq. (C20), and `TP_perp` had a separate sign
  error in the code (the paper's Eq. (C22) is correct). Both signs are now
  checked against a direct first-order calculation from the definitions
  (Eqs. C16, C17). The other six columns are unchanged. The full-sky spectra use the same
  conventions.
- New `get_lensed_gradient_gradient_cls` returns twelve lensed spectra of the
  remapped gradients of the unlensed fields on both legs (the second-order
  lensing response of the lensed CMB covariance, for temperature and
  polarization), on the full sky or in the flat-sky approximation.
  `correlations.lensed_gradient_gradient_cls` is a Python reference
  implementation. See `docs/changelog/2026-12-18-lensed-gradient-gradient-cls.md`.

## Matter Power And Non-Linear Modelling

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
- The HMcode `sigma(R)` and `sigma_V(R)` integrands now use an integer exponent
  for their change of integration variable, replacing a library `pow` call per
  evaluation by multiplications. The HMcode step is about 30% faster (a few
  percent of a typical non-linear `get_results` call), with results unchanged to
  rounding error. The halo-model tables also no longer compute the `sigma_V(100)`
  and `sigma_8(z)` integrals that the selected HMcode version does not use (about
  1% of the HMcode step, results unchanged).
- The HMcode `sigma(R)` look-up table is now a sum over a fixed grid in `ln k`
  with a single precomputed top-hat kernel, rather than an adaptive integral
  for each `R`. The table is about 30 times faster and more accurate (about
  1e-5 rather than 1e-4); the HMcode step is about twice as fast, saving
  about 0.04s (single thread) in a default non-linear lensed run. Non-linear
  `P(k)` changes by less than 1e-4 for most models, at most about 6e-4 (mainly
  from isolated errors of the old integrals).
- `camb.get_matter_power_interpolator` no longer calculates the CMB, only the
  matter transfer functions, so a default call is over twice as fast. Results
  change by up to about 5e-4 (3e-4 in flat models), within the default accuracy.
  With `nonlinear=True`, the matter power is calculated to at least `kmax` = 1/Mpc, as
  the non-linear correction needs it (the CMB wavenumbers used to provide this).
  Transfer-only runs with `Transfer.high_precision` (as set by
  `set_matter_power`) now keep the full photon hierarchy and accurate
  polarization: the shortened hierarchy gave a P(k) bias of up to 1e-3 at
  `k` about 0.02/Mpc that did not decrease with `AccuracyBoost`. When the CMB is not
  calculated, the automatic transfer function wavenumber sampling now starts
  at the same largest scale as the CMB calculation (`k` about 7e-6/Mpc rather
  than 5e-5/Mpc), using a few extra sparsely sampled modes, and in closed
  models includes all of the lowest modes (`nu` from 3 to 20), so outputs of
  transfer-only runs gain a few low-`k` rows. A `Transfer.kmax` too small to
  sample at least two modes (e.g. below the lowest closed-universe mode) now
  gives an error rather than empty or out-of-bounds transfer data. The largest
  scales are sampled more densely for isocurvature initial conditions, where the
  sparse sampling gave P(k) errors of up to 7% below `k` of 1e-4/Mpc. If the
  initial power spectrum is not a power law, the default is now `k_per_logint = 30`,
  as primordial features at `k` below 0.02/Mpc would otherwise be missed (the CMB
  wavenumbers used to resolve them). Other transfer-only runs should set
  `k_per_logint` when interpolating a P(k) with features.

## Recombination, Reionization, And Backgrounds

- The `EarlyQuintessence` early dark energy model has been reviewed, fixed and
  sped up. The background table now uses a fixed number of steps in log scale
  factor that are refined only where the field oscillates (5000 points instead
  of about 140000 for a typical model, and for `n >= 3` hardly growing with
  `zc`), the
  solution for `f` and `m` giving a requested `zc` and `fde_zc` is a
  two-dimensional Newton iteration on the same integration that builds the
  table (so the result has the requested first peak, typically using 8
  background evolutions), and the field perturbations use their sub-horizon solution at
  late times instead of evolving the rapid oscillations (new
  `late_perturbation_tol`). Background set-up is more than ten times faster
  and full CMB+matter power calculations about 40% faster, with results
  unchanged at the 1e-5 level. Fixes: `zc` and `fde_zc` are no longer
  overwritten when `use_zc` is set; `fde` was wrong at late times (and its
  first element was uninitialized); `get_dark_energy_rho_w` returned unscaled
  densities; critical redshifts below a few hundred failed; invalid
  parameters now give errors rather than long failing searches or stopping
  the program; `.ini` files can now set the model parameters
  (`EarlyQuintessence_*`). The Python default `theta_i` is now 3.1 rather
  than the unusable 0. `AxionEffectiveFluid` with `fde_zc = 0` no longer
  corrupts memory. Copies of results (`results.copy()`) with
  `EarlyQuintessence` no longer depend on the original object. Early dark
  energy left today raises `H(z=0)` above the input `H0` (as does
  `frac_lambda0` other than 1, which can be used to compensate); there is
  now a warning when the change is above 1e-4 and an error above 1e-2 (for
  example `n=1`, `zc=1000`). Non-finite `w`, `wa`, `cs2` or tabulated `w`, and
  `AxionEffectiveFluid` `w_n` outside [0, 1], now give errors rather than long
  hangs and crashes, and phantom fluid models that touch `w=-1` are no longer
  rejected. See
  `docs/changelog/2026-12-13-early-dark-energy-review.md`.
- Conformal time and age integrals over wide ranges of scale factor are now
  integrated in sections of fixed scale factor ratio. Conformal times from
  the big bang are about 20 times faster (60 or more with early dark energy)
  and at least as accurate as before; the age is more accurate, which
  increases it by a fractional 2e-5. The sound horizon, `cosmomc_theta` and
  damping-scale integrals use the same sections: `sound_horizon(z)` at low
  redshift is about 25 times faster for LCDM and up to ~700 times with early
  dark energy (450 to 0.6 ms for `zc = 1e6`). Very high `AccuracyBoost` with
  `IntTolBoost` no longer asks for tolerances below rounding error, which made
  background calculations very slow. See
  `docs/changelog/2026-12-13-conformal-time-sections.md`.
- The default BBN consistency relation now uses the September 2024 PRIMAT
  helium and deuterium table, replacing the 2021 PRIMAT table. For typical
  Planck-like models this lowers the default helium mass fraction by about
  2e-4, with sub-per-mille effects on fixed-parameter CMB spectra.
- RECFAST solves its near-equilibrium regimes analytically, so a single explicit
  RK45 integrator suffices: the tight-coupling matter temperature is algebraic
  in the actual background H(z) (no approximate dH/dz, so it is consistent for
  early dark energy and other extra components), and the hydrogen and helium
  Saha solutions carry bounded first-order lag corrections. The HeIII Saha tail
  is no longer truncated at z = 5000, and helium-free (YHe = 0) models now work.
  The Rosenbrock integrator of CAMB 2.0.0-2.0.5 is removed; its `use_rosenbrock`,
  `rosenbrock_handoff_xH` and `rosenbrock_tol` settings are ignored (Python warns).
  The recombination step is slightly more accurate and about 10% faster, but
  histories are no longer bitwise identical to earlier releases.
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
- `set_cosmology(omnuh2_active=...)` (with `mnu=None`) sets `Omega_nu h^2` for
  the active neutrinos directly. `meffsterile` keeps its Planck-paper definition.
- `standard_neutrino_neff` is now applied consistently to the eigenstate
  degeneracies and mass splitting as well as the density conversion; previously
  the Fortran side always used 3.044 for the former.
- The neutrino mass inversion used to set the eigenstate masses from
  `Omega_nu h^2` is more accurate, and no longer fails just above the minimum
  mass sum for the inverted hierarchy. See
  `docs/changelog/2026-07-29-neutrino-mass-density-mapping.md`.

## Python Interface And New Capabilities

- A Python bispectrum wrapper is now available as `camb.bispectrum`. It runs the
  existing Fortran CMB-lensing or local-primordial bispectrum calculation using
  normal `CAMBparams` objects, writes large tables directly to files, and
  returns small Fisher summaries when the library is built with Fisher support.
- Matter transfer outputs now include the Newtonian-gauge potentials `Psi_N`
  (`Transfer_Psi_N = 14`) and `Phi_N` (`Transfer_Phi_N = 15`), scaled by `k^2`
  like `Weyl`. They differ from the Weyl potential by the anisotropic stress,
  and can be used as `var1`/`var2` in matter power spectra. Transfer function
  output files have two extra columns.
- `CAMBdata.get_sigma8()` and `get_fsigma8()` now work on results from
  `camb.get_transfer_functions` (calculating the power spectra first) rather
  than returning uninitialized values, and the sigma and matter-transfer
  getters raise an error instead of crashing when no transfer functions were
  calculated (e.g. after `camb.get_background`). The same applies to
  `calc_power_spectra`, `power_spectra_from_transfer` and the CMB power
  spectrum getters (including unlensed and lensing potential spectra from
  transfer-only runs), and `get_lensed_cls_with_spectrum` and
  `get_lensed_gradient_cls` now raise errors from the lensing calculation
  rather than returning zeros (and `get_lensed_cls_with_spectrum` raises an
  error rather than crashing when the CMB spectra were not calculated).
  These functions also raise an error for a custom `clpp` that is not one-dimensional,
  e.g. the full array from `get_lens_potential_cls` rather than its first column,
  which previously gave wrong lensed spectra without warning.
  `correlations.lensing_correlations` and `lensing_R` accept `lmax` below the
  length of the input spectrum. `max_zrei` is now read from `.ini` files, and
  parameters with `Reion.Reionization=False` can be written with `write_ini`.
- Extrapolating the matter power spectrum beyond the computed k range no longer
  reads out of bounds (returning garbage) when fewer than two requested points
  lie inside the computed range; it then extrapolates from the last two
  computed k values.
- Python sub-objects read from a parent (`pars.InitPower`, `pars.SourceWindows`,
  `pars.z_outputs`, ...) are views of the parent's memory. They now keep the
  parent alive (so `camb.set_params(...).InitPower` no longer reads freed
  memory), and assigning a view back to a member copies it first.
- Documentation now includes pages for the bispectrum wrapper, SP(k), nonlinear
  models, check-accuracy workflow, and math utilities.
- CAMB now targets Python 3.10+ and uses the ruff/pre-commit toolchain for
  Python formatting and linting.
- The development tree includes updated devcontainer and CI configuration, but
  those changes are primarily for contributors rather than result-facing users.

## Robustness Fixes

- Unlensed scalar spectra (`DoLensing = False`) are now accurate to about 1e-3 right up to
  the requested `lmax` and on large scales: extra multipole samples near `lmax`, a k range
  to `k tau0 = lmax + 2200`, and late-time sources kept to `k tau = 500` (previously up to
  0.5% error in the last 50 multipoles, 2% for `lmax = 600`, and 0.3% low TT at `l < 100`).
  This costs 7-23% of the time of an unlensed run, less than the speed-ups above save.
- Fixed out-of-bounds writes for very small unlensed `lmax`, for `lAccuracyBoost < 0.5`
  (hierarchies shorter than the equations use), and for 21cm `line_reionization` (the line
  multipole derivatives were offset by one, which also changes the 21cm polarization).
- The 21cm source from the photon quadrupole (`line_phot_quadrupole`, off by default) used the
  `l = 4` photon moment in place of the octupole.
- 21cm `line_reionization` (off by default) no longer gives NaNs when the window extends to times
  when the gas and CMB temperatures are equal, or stops with the default `AccurateReionization`.
  The source from scattering at reionization used the derivative of the wrong line multipole
  (up to 1% in the 21cm spectrum), and anything but a single 21cm window now raises an error.
- The 21cm redshift-distortion source (`line_distortions`, on by default) did not include 21cm
  self-absorption, making 21cm window spectra about 1% too high at `z = 50` and 3% at `z = 100`,
  and `line_extra` dropped the self-absorption of the density term (1% to 5%).
- The column labels of 21cm transfer function files were shifted by one from the monopole onwards.
- Fixed the power spectrum columns of the sharp-shell 21cm output files (which were always 1; they
  are now the dimensionless power at `k = L/chi`), and a crash for these with non-linear lensing.
- 21cm transfer functions output at `z` above about 900, before the matter temperature is
  evolved separately, used an uninitialized CMB temperature (NaNs or arbitrary values).
- Non-linear source windows or custom sources without CMB lensing now calculate the matter
  transfer functions they need rather than crashing.
- Tensor modes with neutrinos heavy enough to be evolved in the tensor hierarchy (about
  0.4 eV or more per eigenstate): the massive neutrino anisotropic stress summed the wrong
  multipoles and read outside the state, giving tensor spectra wrong by 2-10% that were not
  reproducible. Tensor spectra for lighter neutrinos are unchanged.
- Power spectra from time sources saved with `only_time_sources` no longer depend on other
  calculations done in between.
- `Log_lvalues` sampling now ends on `max_l` (spectra above the last sample were zero); a
  `max_l` too small for vector modes or for any lensed output is reported as an error.
- Power spectra calculated from saved transfer functions of tensor or vector only runs no longer
  crash with the default `DoLensing = True`; spectra of the previous parameters are removed when
  a results object is used to calculate new transfer functions; and transfer-only runs with
  accuracy boosts below about 0.6 no longer stop with "thermo out of bounds" for some `kmax`.
- `get_matter_power_spectrum` raises an error if the non-linear model fails (e.g. HMcode with a
  splined initial power spectrum and no `effective_ns_for_nonlinear`) rather than returning
  uninitialized values.
- `get_sigmaR` raises an error when `kmax` is too small to extrapolate the power (it could crash
  or return wrong values), as do transfer variable indices that are out of range and
  `use_tabulated_w` without a table.
- `get_time_evolution` and `get_redshift_evolution` no longer depend on calculations for other
  parameters done after the results object was calculated (with massive neutrinos up to 1.5% in
  the matter density and factors of a few in `delta_nu` at high redshift).
- Batched k evolution: a mode's approximation switches are no longer moved earlier when another
  mode of its batch switches just before (up to 1e-3 in single transfer modes with low
  `TimeSwitchBoost`), and the photon hierarchy is not dropped before a mode's own tight
  coupling has ended (very early reionization).

- Primordial (local `fnl`) bispectra were wrong and not reproducible with more than
  one thread, as threads added to the same array elements at the same time. With
  polarization and `DoLensing` they also read past the end of an array.
- High `lAccuracyBoost` (above about 4) no longer stops the program: the scalar
  multipole hierarchies are limited to `max_l_evolve`. `scalar_initial_condition="initial_vector"`
  without a full `InitialConditionVector` is an error rather than a crash.
- `results.calc_background(params)` drops earlier transfer functions and spectra
  unless called with `results.Params` itself (e.g. `get_sigma8` could return
  uninitialized numbers for new parameters). `get_BAO` no longer changes the results
  object it is called on.
- `limber_phi_lmin = 0` with source windows uses Limber for the lensing potential at
  all `L`, instead of giving zero lensing-potential spectra in `get_source_cls_dict`.

## Compatibility Notes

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
