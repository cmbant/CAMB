# Early dark energy correctness review and optimization

## Summary

Review of the early dark energy code (`TEarlyQuintessence` in `DarkEnergyQuintessence.f90`,
`TAxionEffectiveFluid` in `DarkEnergyFluid.f90`, and the Python wrappers). The scalar field equations
themselves were correct (the background was checked against an independent integration); the
problems were in the tables, the parameter search, derived outputs and input handling.

Timings below are for `n=3`, `theta_i=3.1`, `zc=1e4`, `fde_zc=0.1` with 4 threads.

| | before | after |
|---|---|---|
| background table points | 137662 | 5000 |
| background set-up (no thermo) | 103 ms | 8.5 ms |
| same for `zc=1e5` | 837 ms | 8.1 ms |
| `conformal_time(0)` | 10 ms | 0.17 ms |
| `set_params` with `thetastar` | 0.75 s | 0.06 s |
| `get_results`, lmax 2500 + P(k) to kmax=2 | 1.05 s | 0.65 s |

The same `get_results` call takes 0.56 s for LCDM.

## Problems fixed

- With `use_zc`, the fitted peak was only approximately at the requested values (`zc` off by 2e-5)
  because the search used a coarser integration than the final table, and the input `zc` and
  `fde_zc` were then overwritten by the values found. They are now inputs only, and are outputs
  only when `use_zc` is false.
- The `fde` array included the cosmological constant twice in the total density (giving 0.41 today)
  and its first element was never set.
- `get_dark_energy_rho_w` returned the density in internal units rather than relative to today
  (`BackgroundDensityAndPressure` ignored its `grhov` argument), and the density was zero rather
  than that of the frozen field before the start of the table.
- The table used a fixed step in `a` set by the fastest oscillation over the whole evolution, so
  its size grew with `zc` (1.5 million points for `zc=1e5`, 98 million for `zc=5e6`).
- The search for `f` and `m` (bounded NEWUOA minimization in a hard-coded box around the starting
  values) failed for `zc` below a few hundred, and with the Python default `theta_i=0` ran for about
  500 evaluations before failing. A helper for it used `stop`, ending the calling process.
- `ReadParams` read no model parameters, and `zc`, `fde_zc` had no default values, so the model
  could not be used from `.ini` files.
- Spline end conditions for the field tables assumed zero derivatives.
- `TAxionEffectiveFluid` with `fde_zc = 0` set `is_cosmological_constant` but still requested two
  perturbation equations, which were then written outside the perturbation array (heap corruption).
  `theta_i` outside (0, pi] gave NaN sound speeds and an unrelated error; it is now reported.

## Background table and parameter solution

`Evolve` integrates the field in `log a` with one Runge-Kutta call per table node, and is used both
for the search and to make the table, so the table has exactly the peak that was solved for. Each
log step is subdivided into equal steps in `a` only where needed for `min_steps_per_osc` samples
between turning points of the field. The peak of `fde` is located by golden-section search,
re-integrating from the bracketing node.

`MatchZcFde` solves for `(log f, log m)` by Newton iteration on `(log fde_zc, log(1+zc))` with a
finite-difference Jacobian followed by Broyden updates, with step limiting and a fallback starting
mass (field starts rolling at the requested `zc`) when the supplied starting values give no peak.
Tested for `zc` from 1 to 5e6, `fde_zc` from 1e-4 to 0.9 and `theta_i` from 0.1 to 3.14159.

## Late-time field perturbations

The field perturbation oscillates with frequency of at least `k` until today even when the early
dark energy density is negligible, which limited the time steps of the perturbation evolution
(about doubling the cost of the transfer functions relative to LCDM). In matter domination, once

    fde * (H_conformal^2 + a^2 |V''|) / k^2 < late_perturbation_tol / AccuracyBoost

(using the maximum of the left-hand side at all later times, with a safety factor of 3), the
perturbation is no longer evolved and the sub-horizon solution `k^2 dphi = -k z phi'` is used; where
`fde` itself is below the tolerance at all later times the perturbations are neglected. Simply
dropping the perturbations is not accurate: the sourced part is needed to get the right growth of
matter perturbations on small scales (errors of 4e-3 in P(k) at `k/h=2` otherwise).

With the default `late_perturbation_tol = 1e-6`, differences from evolving the perturbations
throughout (`late_perturbation_tol = 0`) for a range of `n`, `theta_i`, `zc`, `fde_zc`:

| | typical | worst case in tests |
|---|---|---|
| lensed TT, EE; TE/sqrt(TT EE) | 1e-6 to 5e-6 | 1e-4 (`n=6`, low-l TT) |
| lensing potential | 1e-7 to 1e-6 | 1e-6 |
| P(k) to `k/h=2` | 1e-6 to 1e-5 | 3e-5 |

The differences are several times larger with a tolerance of 1e-5, with no gain in speed.
Results for the test models with the old and new code agree to better than 1e-5, apart from the
solved `m` (4e-5, from the more accurate peak) and the numerically unstable `n=2.5` case below.

## Conformal time integration

`DeltaTime` and `DeltaPhysicalTimeGyr` used Romberg integration in `a` over the whole range. For a
range starting at `a=0` the number of steps was set by the structure at early times, which is very
inefficient. Wide ranges are now integrated in sections with `a` ratios of 4, with the tolerance
for each section 100 times smaller so that the result is no less accurate than before (the old
result was much more accurate than the tolerance at late times, which the consistency check on
transfer function output times relies on). Conformal time errors relative to an independent
integration are below 4e-9 for all models tested (previously 1e-9 for LCDM, up to 2e-6 for early
dark energy), and `conformal_time(0)` for LCDM takes 0.017 ms rather than 0.37 ms.

This affects all models: conformal times change at the 1e-9 level, and the age increases by a
fractional 2e-5 because the old age integral was only accurate to that level (it is now accurate to
better than 1e-9).

## Known limitations (not changed)

- Potentials with `n` below about 2.5 have unstable (resonant) field perturbations for large
  initial angles; `n=2`, `theta_i=3.1` fails in the transfer functions, and results for `n=2.5` are
  not numerically stable at low multipoles. `n=1` needs very many oscillations to be sampled, and
  fails cleanly for high `zc`.
- Any dark energy perturbation with unit sound speed (including the standard fluid with `w` not -1)
  has the same step size limitation from oscillations that the late-time approximation above
  removes for `EarlyQuintessence`.
