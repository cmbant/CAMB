# Batched Evolution Of Scalar k Modes

## Summary

The scalar perturbation equations are now integrated for groups of four adjacent `k`
modes together (flat and non-flat models, all of CAMB's dark energy models, and with
evolved recombination or 21cm perturbations). The variables are
stored mode-first, `y(4, nvar)`, and the derivative routine works on all four modes
at once so that the compiler vectorizes over modes (one 256-bit register of doubles).
Background and thermodynamic quantities are computed once per group rather than once
per mode.

The switch is `camb.config.batched_k_evolution` (`batched_k_evolution` in `.ini`
files), default true. Setting it false uses the single-mode code for everything.

## Design

- The scalar equations, sources and transfer outputs have a single source,
  `fortran/equations_scalar.f90`, written for `W` modes: quantities that depend on `k`
  are arrays over the modes (mode index first), those that depend only on time are
  scalars. It is included (Fortran `include`) with `W = 1` in `derivs`
  (`equations.f90`), used for all models, and with `W = 4` in `derivs_batch`
  (`equations_batch.f90`). Model routines with scalar arguments (21cm,
  dark energy source terms) are called for each mode in turn. For batches, dark
  energy perturbations use `PerturbedStressEnergyModes` and
  `PerturbationEvolveModes` of the dark energy class, which take arrays over modes;
  single modes call `PerturbedStressEnergy` and `PerturbationEvolve` as before. The
  default mode versions in `TDarkEnergyModel` call the single-mode methods for each
  mode, which then must only use the dark energy variables `ay(w_ix:)`,
  `ayprime(w_ix:)`, as all classes in CAMB do: for several modes they are passed
  contiguous copies of just these, since copying whole rows of the mode-first
  arrays would cost more than the derivatives. Batches are only used if the dark
  energy class's `SupportsBatchedEvolution` returns true, which is false by default
  and true for CAMB's classes (so also for classes extending them, which must
  override the mode versions too if they change the single-mode methods that the
  parent class has mode versions of; see `docs/source/modifying_code.rst`). Other
  classes are evolved singly until they are checked (e.g. with
  `camb.tests.batched_evolution_test`) and opt in. Quintessence overrides the mode
  versions to interpolate the background field and potential once per time rather
  than once per mode (the per-mode calls were about a third of the batched evolution
  time for early dark energy). PPF overrides `PerturbationEvolveModes` to do
  nothing. For the fluid models calling the scalar methods twice per mode adds under
  3% to the evolution time, so they are not overridden. At `W = 1` the
  arrays have one element and the code compiles to the same scalar code as before
  (the single-mode evolution speed is unchanged, and results change only through
  different fused multiply-add contraction by the compiler: about 1e-7 for standard
  models and up to 2e-5 for early dark energy, the same size as the change from
  disabling contraction in the previous code; with `-ffp-contract=off` results are
  bit-identical). While the modes of a batch end
  tight coupling at different times, the few merges between tight coupling and full
  equations are guarded by a flag that is constant false for `W = 1`.
  `camb/tests/batched_evolution_test.py` checks that the `W = 4` and `W = 1`
  compilations agree to rounding error on states from real evolutions in every
  approximation regime, and that results with and without batching agree.
- The modes of a batch share the Dormand-Prince step (error norm over all modes).
  Each mode keeps the variables, truncations and switch times that it has when
  evolved alone: the switch logic of `GaugeInterface_EvolveScal` was split into
  `GetScalarSwitchTimes`/`ApplyScalarSwitch` so that it is applied mode by mode.
  While modes of a batch are briefly in different regimes the derivatives are
  evaluated mode by mode with `derivs`. Sharing switch times between modes instead
  changes results at the 1e-3 level and is not done. (Two switches with little effect are now shared at high `k`, see
  the [integrator note](2026-12-25-low-dispersion-integrator.md).)
- Only consecutive modes with the same variable layout and approximation choices
  (`ScalarBatchKey`), spanning at most a factor 1.3 in `k`, are batched. A mode whose
  batch would be more than 16% of the estimated work is evolved alone. The grouping
  depends only on the modes, so results do not depend on the number of threads.
- Non-flat models are batched like flat ones: the k-dependent curvature factors are
  per-mode arrays (`Kf`, `denlk`, ...), and in closed models the hierarchy lengths,
  which depend on `nu = qR`, are part of `ScalarBatchKey`, so only modes with the same
  truncations are batched (closed-model modes with hierarchies stopping at `l = 2`,
  `nu = 3`, evolve singly). The curved line-of-sight integration is unchanged and
  dominates the run time of non-flat models (1.4 s of 1.7 s single-threaded for
  `omk = 0.05` at `lmax = 2500`), so their overall speed-up is small.
- Evolved recombination (`Evolve_delta_xe`) and 21cm perturbations are batched too. The
  modes start evolving `x_e` and the matter temperature at the same times. The
  `dDeltaxe_dtau` method of the recombination class takes arrays over modes, so the
  background rates are only calculated once per time. The perturbation evolution
  with `Evolve_delta_xe` is about twice as fast as without batching.
- CMB, redshift window and custom sources are calculated by the batched derivatives.

## Fixes

- With `AccuracyBoost` or `TimeSwitchBoost` well below one, the photon hierarchy
  could be dropped before tight coupling or recombination had ended, giving negative
  or garbage `TT` (and a crash with batching). The no-photon-multipoles switch is now
  never before the end of recombination or of tight coupling. Results for boosts of
  one or more are unchanged.

## Validation

Single thread, time of the perturbation evolution, lensed `lmax = 4000` unless stated:

| Case | Single-mode | Batched | Speed-up | Largest change |
| --- | --- | --- | --- | --- |
| `mnu = 0.06` | 0.632 s | 0.321 s | 1.97 |
| with matter power to `kmax = 10` | 0.984 s | 0.582 s | 1.69 |
| `mnu = 0` | 0.421 s | 0.207 s | 2.03 |
| `AccuracyBoost = 2` | 4.75 s | 2.12 s | 2.24 |
| transfer functions only, `kmax = 10` | 0.358 s | 0.304 s | 1.18 |

Other models, lensed `lmax = 2500` with matter power not requested, `mnu = 0.06`,
time of the perturbation evolution (source calculation) and of the whole run, single
thread / four threads (changes: see the accuracy table below). These are before the
massive neutrino fluid (#250) and faster non-flat integration (#248), with which the whole
runs are 1.5-1.7 times faster with batching (1.2 for non-flat models), single thread:

| Case | Evolution 1 thread | Whole run 1 thread | Whole run 4 threads |
| --- | --- | --- | --- |
| LCDM | 0.44 → 0.21 s | 0.61 → 0.39 s | 0.23 → 0.13 s |
| PPF `w0 = -0.9, wa = 0.1` | 0.72 → 0.40 s | 0.94 → 0.54 s | 0.35 → 0.18 s |
| fluid `w0 = -0.9, wa = 0.05, cs2 = 0.1` | 1.00 → 0.55 s | 1.27 → 0.70 s | 0.51 → 0.32 s |
| early quintessence (`fde_zc = 0.1`) | 1.21 → 0.59 s | 1.54 → 0.72 s | 0.54 → 0.28 s |
| `omk = 0.05` | 0.44 → 0.23 s | 1.80 → 1.63 s | 0.67 → 0.55 s |
| `omk = -0.01` | 0.32 → 0.22 s | 1.21 → 1.13 s | 0.54 → 0.45 s |

Largest relative change of the unlensed CMB spectra (`l < 2000`, single thread,
`mnu = 0.06`, `TE` as `|ΔTE|/sqrt(TT EE)`) from batching, at the default CMB-only
accuracy and with matter power (`z = 0, 1`, `kmax = 2`, which sets
`Transfer.high_precision` and so a 100 times smaller integration tolerance):

| Model | CMB only TT / EE / TE | with P(k) TT / EE / TE | P(k) |
| --- | --- | --- | --- |
| ΛCDM | 3.4e-5 / 4.5e-5 / 4.2e-5 | 7.2e-7 / 5.8e-7 / 7.9e-7 | 2.8e-7 |
| PPF `w0 = -0.9, wa = 0.1` | 2.9e-5 / 3.7e-5 / 5.0e-5 | 5.6e-7 / 5.3e-7 / 6.5e-7 | 2.9e-7 |
| PPF `w0 = -0.8, wa = -0.6` (crossing -1) | 4.8e-5 / 3.8e-5 / 5.5e-5 | 7.8e-7 / 5.2e-7 / 8.4e-7 | 3.1e-7 |
| fluid `w0 = -0.9, wa = 0.05, cs2 = 0.1` | 1.0e-4 / 4.4e-5 / 1.1e-4 | 6.4e-7 / 5.3e-7 / 7.2e-7 | 2.2e-7 |
| early quintessence (`fde_zc = 0.1`) | 4.1e-5 / 5.4e-5 / 1.9e-5 | 5.5e-6 / 4.9e-7 / 2.3e-6 | 1.1e-6 |
| axion effective fluid (`w_n = 0.5`) | 2.9e-5 / 3.3e-5 / 2.8e-5 | 3.7e-7 / 9.2e-7 / 4.1e-7 | 2.4e-7 |
| `omk = 0.05` | 2.7e-5 / 3.5e-5 / 1.7e-5 | 4.6e-7 / 5.5e-7 / 4.1e-7 | 2.3e-7 |
| `omk = -0.01` | 2.7e-5 / 4.2e-5 / 5.3e-5 | 5.6e-7 / 5.8e-7 / 6.0e-7 | 2.3e-7 |
| `omk = -0.05` | 3.2e-5 / 4.3e-5 / 2.1e-5 | 3.1e-7 / 5.1e-7 / 4.0e-7 | 2.1e-7 |
| PPF crossing -1, `omk = -0.05` | 3.2e-5 / 3.5e-5 / 2.0e-5 | 3.4e-7 / 5.2e-7 / 3.4e-7 | 2.8e-7 |
| fluid `cs2 = 0.1`, `omk = -0.05` | 2.8e-5 / 3.7e-5 / 1.3e-5 | 5.3e-7 / 5.8e-7 / 5.5e-7 | 2.1e-7 |
| early quintessence, `omk = 0.05` | 4.0e-5 / 5.9e-5 / 1.9e-5 | 1.2e-5 / 6.6e-7 / 8.1e-6 | 1.3e-6 |

The lensed spectra and lensing potential change by similar or smaller amounts. (The early
quintessence results are with the 2 Mpc limit on evolution steps through recombination of #251.
Without it their default-accuracy `EE` had integration errors of 5e-3 at `l ~ 30`, also without
batching, and batching changed it by 1.5e-3.)

The changes are about ten times smaller than the difference between default and
high-accuracy settings, and are neither closer to nor further from a high-accuracy
reference overall. The transfer-only case gains little because nearly all its work
is in a few widely spaced high-`k` modes that are not batched.
