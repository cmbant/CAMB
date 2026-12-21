# Batched Evolution Of Scalar k Modes

## Summary

The scalar perturbation equations are now integrated for groups of four adjacent `k`
modes together (flat and non-flat models, any dark energy model). The variables are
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
  (`equations_batch.f90`). Model routines with scalar arguments (recombination, 21cm,
  dark energy source terms) are called for each mode in turn. Dark energy
  perturbations use `PerturbedStressEnergyModes` and `PerturbationEvolveModes` of
  the dark energy class, which take arrays over modes; the default implementations
  in `TDarkEnergyModel` call the single-mode `PerturbedStressEnergy` and
  `PerturbationEvolve` for each mode, so other dark energy classes work unchanged
  (as long as `PerturbedStressEnergy` only uses the dark energy variables
  `ay(w_ix:)`, `ayprime(w_ix:)`, as all classes in CAMB do: for several modes it is
  passed contiguous copies of just these, since copying whole rows of the mode-first
  arrays would cost more than the derivatives). Quintessence overrides the mode
  version to interpolate the background field and potential once per time rather
  than once per mode (the per-mode calls were about a third of the batched evolution
  time for early dark energy). For the fluid and PPF models calling the scalar
  methods twice per mode adds under 3% to the evolution time, so they are not
  overridden. Code for model features that
  batches do not support is constant-false and removed for `W > 1`. At `W = 1` the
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
  changes results at the 1e-3 level and is not done.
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
- 21cm and evolved recombination perturbations use the single-mode code as before,
  with identical results.
  Non-standard sources (windows, custom sources) use the batched evolution with the
  single-mode `output`.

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
| `mnu = 0.06` | 0.632 s | 0.321 s | 1.97 | EE 3.6e-5 |
| with matter power to `kmax = 10` | 0.984 s | 0.582 s | 1.69 | P(k) 4e-6 |
| `mnu = 0` | 0.421 s | 0.207 s | 2.03 | EE 3.9e-5 |
| `AccuracyBoost = 2` | 4.75 s | 2.12 s | 2.24 | EE 5e-6 |
| transfer functions only, `kmax = 10` | 0.358 s | 0.304 s | 1.18 | P(k) 4e-7 |

Other models, lensed `lmax = 2500` with matter power not requested, `mnu = 0.06`,
time of the perturbation evolution (source calculation) and of the whole run, single
thread / four threads:

| Case | Evolution 1 thread | Whole run 1 thread | Whole run 4 threads | Largest change (with P(k)) |
| --- | --- | --- | --- | --- |
| LCDM | 0.44 → 0.21 s | 0.61 → 0.39 s | 0.23 → 0.13 s | TT 7e-7 |
| PPF `w0 = -0.9, wa = 0.1` | 0.72 → 0.40 s | 0.94 → 0.54 s | 0.35 → 0.18 s | TT 6e-7 |
| fluid `w0 = -0.9, wa = 0.05, cs2 = 0.1` | 1.00 → 0.55 s | 1.27 → 0.70 s | 0.51 → 0.32 s | TE 7e-7 |
| early quintessence (`fde_zc = 0.1`) | 1.21 → 0.59 s | 1.54 → 0.72 s | 0.54 → 0.28 s | TT 1.3e-5 |
| `omk = 0.05` | 0.44 → 0.23 s | 1.80 → 1.63 s | 0.67 → 0.55 s | EE 5e-7 |
| `omk = -0.01` | 0.32 → 0.22 s | 1.21 → 1.13 s | 0.54 → 0.45 s | TE 6e-7 |

Early quintessence results are sensitive to the integration steps also without
batching (changing `IntTolBoost` from 1 to 1.02 changes `TT` by 6e-5).

The changes are about ten times smaller than the difference between default and
high-accuracy settings, and are neither closer to nor further from a high-accuracy
reference overall. The transfer-only case gains little because nearly all its work
is in a few widely spaced high-`k` modes that are not batched.
