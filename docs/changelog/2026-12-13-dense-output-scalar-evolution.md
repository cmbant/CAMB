# Dense output for the scalar perturbation evolution

The integrator and step limits described here are replaced by those in
[2026-12-25-low-dispersion-integrator.md](2026-12-25-low-dispersion-integrator.md).

## Summary

The scalar perturbation equations are integrated with the Dormand-Prince
`RungeKuttaDP45` stepper from one source output time to the next. A profile of
a default lensed-CMB run showed that about half of those output intervals take
a single step whose size is set by the output spacing, not by the error
tolerance: around recombination the outputs are 0.8 Mpc apart to sample the
visibility, while for smooth low-`k` modes the tolerance would allow a step
5-15 times longer. Those one-step intervals were about 30% of the evolution
work.

`RungeKuttaDP45` now has an optional dense-output mode. A step may run past the
requested output time, and the output is taken from the standard fourth-order
Dormand-Prince continuous extension of that step; further outputs that fall
inside the same step need no derivative evaluations. The scalar evolution uses
it for the source output times, letting a step run at most two output intervals
past the requested time (`dense_output_intervals` in `equations.f90`).

A step past an output time is only used when its error estimate is well inside
the tolerance, because the interpolated values are less accurate than the step
end points (see below).

A default run evaluates the perturbation derivatives 16% fewer times (21%
less derivative work when weighted by the number of equations) and executes
about 0.9e9 fewer instructions out of roughly 11e9 per call. Spectra change by
about 1e-6, far below the integration error.

## Details

- `RungeKuttaDP45Settings` has three new controls: `dense_output`,
  `dense_limit` (the furthest point a step may reach) and `dense_error_factor`
  (see the next section). With `dense_output` off the stepper behaves exactly
  as before, so recombination, the tensor and vector evolution and the
  dark-energy background integrations are untouched.
- When a step passes `xend`, the stepper keeps the step in its work array
  (`w(:,8)` and `w(:,9)` hold the solution at the two ends, `w(:,1)` and
  `w(:,7)` the derivatives there, `w(:,2)` the remaining combination of stages)
  and returns the interpolated solution. The next call either interpolates
  again or continues from the end of the stored step, reusing its last stage as
  the first derivative.
- The returned `x`, `y` are then behind the solver's own state. A caller that
  changes `y`, the number of equations or the equations themselves must reset
  `ind` or clear `dense_valid`; `GaugeInterface_EvolveScal` does this at every
  approximation switch, alongside the existing reset of the saved first
  derivative.
- A step never runs past the next approximation switch: `dense_limit` is the
  earliest of the next switch time, the last time step, and two output
  intervals beyond the requested output.
- Dense output is not used during tight coupling. `derivs` stores the
  tight-coupling quadrupole in `EV%pig`, `EV%pigdot` for use when tight
  coupling is switched off, so the last `derivs` call before that switch has to
  be at the switch time.
- Evolution to matter-transfer output times for wavenumbers that are not CMB
  source wavenumbers (`GetTransfer`) is unchanged; it has few outputs.

## Error control of the interpolated values

The solution the stepper propagates is fifth order, and its error is usually
far below the tolerance. The interpolated values are only fourth order: their
error is comparable to the step's error estimate, which the step-size control
keeps just below the tolerance. Interpolating inside a step that is as long as
the tolerance allows therefore gives outputs that are much less accurate than
the step end points that were used before.

So a step past the output time is only used when its error estimate is below
`dense_error_factor` (0.1) times the tolerance. If such a step turns out to
have a larger estimate it is rejected, and the step is repeated to end at the
output time as before. To avoid wasting steps that way, a step is only allowed
to pass the output time when the previous step's error estimate predicts that
it will pass the test, with a safety factor of 0.75 on the step length.

For the default model the test makes little difference, because the steps that
pass an output time are mostly far shorter than the tolerance would allow. It
matters where the step is limited by the tolerance, as in the early
quintessence model of `camb_test_slow.test_early_quintessence_zc`, whose
scalar field oscillates at late times. Rms error of its unlensed TT spectrum
at `L < 30`, relative to the same calculation with `IntTolBoost = 3`:

| | default accuracy | `check_accuracy` settings |
|---|---|---|
| `master` | 1.4e-3 | 2.0e-5 |
| dense output, no error test | 3.7e-3 | 1.5e-4 |
| dense output, as implemented | 6.9e-4 | 6.1e-5 |

At default accuracy the low-`L` temperature spectrum of such models has an
integration error of order 1e-3 in `master`, and it moves by that much in
either direction when the sequence of steps changes (with other parameters the
value here is larger than `master`'s rather than smaller). `L >= 30`, EE and
TE are unaffected.

## Why the step is also capped

Letting steps run as far as the error test allows needs about 5% fewer
derivative evaluations again, but gives up accuracy that the code currently
gets for free: with steps clipped to the output spacing, the smooth low-`k`
modes are integrated far more accurately than the tolerance asks. For the
default model the largest TT error at `L < 100` (relative to `IntTolBoost = 3`)
is 3.0e-6 in `master`, 3.6e-6 with a cap of two output intervals, 9.0e-6 with
five and 4.3e-5 with no cap; EE and TE errors do not change.

## Validation

Compared with `master` for 14 models (default with one massive neutrino,
massless and three degenerate massive neutrinos, open and closed, `w0`-`wa`
fluid and PPF dark energy, `AccuracyBoost = 2`, `lmax = 5000` with
`lens_potential_accuracy = 4`, matter power with non-linear corrections,
scalars with tensors, higher-accuracy transfer functions, a low-`H0` model, and
number-count and lensing source windows):

- Unlensed and lensed TT, EE, TE (as ΔTE/sqrt(TT·EE)) and BB, and the lensing
  potential, differ from `master` by at most 2e-6 for default-accuracy runs
  (1.1e-5 for unlensed TT at `lmax = 5000`), and by 6e-9 at `AccuracyBoost = 2`.
  Matter power differs by at most 1.2e-7 and `sigma8` by 1e-9; source-window
  spectra by 1e-7. Derived parameters are identical.
- Errors relative to an `IntTolBoost = 3` reference are the same as those of
  `master` for every one of these models and spectra (see above for early
  quintessence).
- Derivative work (calls weighted by the number of equations) falls by 21% for
  the default model, 25% with massless neutrinos, 23% with three massive
  neutrinos, 20% at `lmax = 5000`, 25% at `AccuracyBoost = 2`, 16% for an open
  model and 12% for early quintessence. Calls to `derivs` in a default run:
  4.40 million in `master`, 3.71 million here; instructions for the whole
  process (callgrind, same compiler flags): 16.49e9 and 15.56e9. Wall-clock
  gains are a few percent and were within timing noise on the test machine.
- A build with array bounds checking and floating-point traps ran flat, open
  and closed models, massive neutrinos, PPF and axion dark energy, tensors,
  non-linear matter power and source windows without error.
