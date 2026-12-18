# Batched Evolution Of Scalar k Modes

## Summary

For flat models with a cosmological constant, the scalar perturbation equations are
now integrated for groups of four adjacent `k` modes together. The variables are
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
  (`equations_batch.f90`). Model routines with scalar arguments (dark energy,
  recombination, 21cm) are called for each mode in turn. Code for model features that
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
- Non-flat models, other dark energy models, 21cm and evolved recombination
  perturbations use the single-mode code as before, with identical results.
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

The changes are about ten times smaller than the difference between default and
high-accuracy settings, and are neither closer to nor further from a high-accuracy
reference overall. The transfer-only case gains little because nearly all its work
is in a few widely spaced high-`k` modes that are not batched.
