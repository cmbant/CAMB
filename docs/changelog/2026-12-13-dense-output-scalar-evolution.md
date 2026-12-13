# Dense output for the scalar perturbation evolution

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

A default run evaluates the perturbation derivatives 16% fewer times and
executes about 8% fewer instructions (callgrind), with numerical errors
unchanged.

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

For the default model this does not matter much, because the steps that pass
an output time are mostly far shorter than the tolerance would allow. It does
matter where the step is limited by the tolerance, and the first version of
this change, which had no test, showed it in the early quintessence model of
`camb_test_slow.test_early_quintessence_zc`, where the scalar field oscillates
at late times: the low-`L` temperature error doubled or worse.

So a step past the output time is only used when its error estimate is below
`dense_error_factor` (0.1) times the tolerance. If such a step turns out to
have a larger estimate it is rejected, and the step is repeated to end at the
output time as before. To avoid wasting steps that way, a step is only allowed
to pass the output time when the previous step's error estimate predicts that
it will pass the test, with a safety factor of 0.75 on the step length; without
that margin, rejected steps cost about 2% of the derivative evaluations, most
of them just after tight coupling ends.

Early quintessence model, rms error of the unlensed TT spectrum relative to the
same calculation with `IntTolBoost = 3`:

| | `L < 30`, default accuracy | `L < 30`, `check_accuracy` settings | `L >= 30`, default accuracy |
|---|---|---|---|
| `master` | 1.4e-3 | 2.0e-5 | 1.3e-4 |
| dense output, no error test | 3.7e-3 | 1.5e-4 | 1.3e-4 |
| dense output, as implemented | 4.2e-4 | 4.3e-5 | 1.3e-4 |

At default accuracy the low-`L` spectrum of this model has an integration error
of order 1e-3 whatever is done, and it moves by that much when the sequence of
steps changes; EE and TE errors are the same in all three rows.

## Why the step is also capped

Letting steps run as far as the error test allows needs fewer derivative
evaluations still, but it gives up accuracy that the code currently gets for
free. With steps clipped to the output spacing, the smooth low-`k` modes are
integrated far more accurately than the tolerance asks, and long steps lose
that:

| steps may pass the output by | derivative work | TT error, `L < 100` | EE rms error | TE rms error |
|---|---|---|---|---|
| nothing (as before) | 1 | 3.0e-6 | 6.1e-5 | 2.3e-5 |
| 2 output intervals | 0.77 | 3.6e-6 | 6.1e-5 | 2.3e-5 |
| 3 output intervals | 0.76 | 5.2e-6 | 6.2e-5 | 2.3e-5 |
| 5 output intervals | 0.74 | 9.0e-6 | 6.2e-5 | 2.3e-5 |
| no cap | 0.73 | 4.3e-5 | 6.2e-5 | 2.3e-5 |
| 2 output intervals, no error test | 0.76 | 4.1e-6 | 6.1e-5 | 2.2e-5 |
| no cap, no error test | 0.69 | 6.6e-4 | 9.6e-5 | 5.5e-5 |

Errors are for unlensed scalar spectra of the default model to `L = 2500`,
relative to the same calculation with `IntTolBoost = 3`. Derivative work is the
number of derivative evaluations in integration steps weighted by the number of
equations, which is roughly half of the run time. A cap of two intervals keeps
the errors where they were; the remaining values are a few percent of run time
away at most.

## Validation

Compared with `master` for 14 models (default with one massive neutrino,
massless and three degenerate massive neutrinos, open and closed, `w0`-`wa`
fluid and PPF dark energy, `AccuracyBoost = 2`, `lmax = 5000` with
`lens_potential_accuracy = 4`, matter power with non-linear corrections,
scalars with tensors, higher-accuracy transfer functions, a low-`H0` model, and
number-count and lensing source windows):

- Unlensed and lensed TT, EE, TE (as ΔTE/sqrt(TT·EE)) and BB, and the lensing
  potential, differ from `master` by at most 7e-7 for default-accuracy runs
  (2.6e-6 for unlensed TT at `lmax = 5000`), and by 3e-9 at `AccuracyBoost = 2`.
  Linear and non-linear matter power, `sigma8` and the derived parameters are
  identical. Source-window spectra differ by 4e-8.
- Errors relative to an `IntTolBoost = 3` reference are the same as those of
  `master` for every model and spectrum.
- Instruction counts for one default run in a fresh process (callgrind, same
  compiler flags, including about 5e9 of one-off start-up work): 16.49e9 for
  `master`, 15.56e9 with this change. Calls to `derivs`: 4.40 million and
  3.71 million.
- `camb.tests.camb_test` passes. `camb.tests.camb_test_slow` has the same single
  failure as `master` (lensed BB at `L = 3000` in `test_early_quintessence_zc`,
  6.8e-4 from the stored value against a tolerance of 5e-4, with the same
  computed value to nine digits).
- A build with array bounds checking and floating-point traps ran flat, open
  and closed models, massive neutrinos, PPF and axion dark energy, tensors,
  non-linear matter power and source windows without error.

Run time, single thread, minimum over three alternating rounds of repeated
`get_results` calls, ratio to `master`. The machine used had timing noise of a
few percent between rounds, so individual values are only good to about 0.03;
the instruction and derivative counts above are exact.

| model | ratio |
|---|---|
| default | 0.94 |
| massless neutrinos | 1.04 |
| three massive neutrinos | 0.95 |
| `lmax = 5000`, `lens_potential_accuracy = 4` | 0.98 |
| low `H0` | 0.93 |
| with non-linear matter power | 0.94 |
| scalars and tensors | 0.96 |
| `w0`-`wa` fluid | 0.96 |
| PPF | 0.94 |
| source windows | 1.04 |
| open | 0.96 |
| closed | 0.98 |
| `AccuracyBoost = 2` | 0.94 |
| matter power only (no CMB) | 0.98 |

The closed model is dominated by the line-of-sight integration, and the
matter-power-only run has few source output times.
