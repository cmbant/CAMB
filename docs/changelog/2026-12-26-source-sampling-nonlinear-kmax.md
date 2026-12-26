# Source sampling and `kmax` for non-linear lensing

## Interpolation of the sources in k

The sources are calculated at points separated by `h` in `k`, and cubic splined to the finer points used to integrate the `C_l`. The error of an
interpolating cubic spline between two points, a fraction `t` of the way from one to the other, is

    S - S_spline = h^4/24 S'''' t^2 (1-t)^2 + ...

which always has the same sign as `S''''`, and averages to `h^4/720 S''''`. The `C_l` are integrals over many points, so the average is what
matters most. It is now removed by adding `h^2/720 (D_{i-1} - 2 D_i + D_{i+1})` to the source at each point before interpolating, where `D` are the
second derivatives already calculated for the spline.

Closed models only use wavenumbers with integer `nu = q*curvature_radius`. If the points are `m` apart in `nu`, averaging `t^2 (1-t)^2` over
`t = j/m` gives `(1 - 1/m^4)/30`, rather than `1/30`, so the correction is multiplied by `1 - 1/m^4`. It is then zero if all of the integers are
calculated, when nothing is interpolated.

This makes the errors about five times smaller with the same points. The points have been separated by 20% more where they are linearly spaced
in `k`, which still gives errors about 2-3 times smaller than before, in less time. RMS differences from three times as many points (`1e-4`,
lensed for `l <= 2500`):

| | TT | EE | BB |
|---|---|---|---|
| before | 1.67 | 1.46 | 1.12 |
| corrected | 0.19 | 0.69 | 0.15 |
| corrected, 20% wider spacing | 0.47 | 0.80 | 0.27 |

Differences are similar for non-flat, isocurvature and other models. Most of the remaining EE error is at the lowest `l`. Redshift windows are not
changed much. For 21cm polarization from reionization (`line_reionization`) with a very narrow window the sources oscillate faster than the points
can follow, and results are only accurate when increasing `SourcekAccuracyBoost`, as before.

## Linear power used for the non-linear correction

HMcode integrates over halo masses using the linear power up to `k/h = 100`, and the original halofit needs small scales to find the non-linear
scale at high redshift. For CMB lensing the power was calculated to `k = 10/Mpc`, and extrapolated above this from the last two points. It is now
calculated up to `k/h = 100`. The transfer functions are very smooth there, so only 1.5 points are used per log interval above `k = 10/Mpc`,
rather than 3 (matter power interpolated from these changes by less than 1e-4).

The lensing potential increases by 0.1-0.2% for LCDM, and 0.3% for `mnu = 1` or a running of -0.02. Maximum differences from calculating the
power to `k/h = 200` with twice as many points (`1e-4`, for the lensing potential and lensed BB):

| | `l <= 2500` | | `l <= 4000` | |
|---|---|---|---|---|
| | PP | BB | PP | BB |
| before | 14.2 | 5.5 | 19.5 | 15.0 |
| after | 0.2 | 0.1 | 0.4 | 0.3 |

The largest is below 1e-4 in the 11 models and three non-linear models checked, up to the same `l`.

With `NonLinear_lens` or `NonLinear_both` the matter power outputs also extend to `k/h = 100`. With `NonLinear_pk`, as used by
`get_matter_power_interpolator`, the power is still only calculated up to the `kmax` requested. The non-linear power at high redshift then depends
on the extrapolation: with HMcode it is wrong by up to 5% at `z = 3` for `kmax = 2`, and 1.4% for `kmax = 5`, so a larger `kmax` should be used if
this matters (it is accurate at `z <= 1`).

## Speed

Together, times with one thread change by +1 to 3% for non-linear lensing, and by -3% for linear spectra. Early quintessence models take 12%
longer, as they need more time steps at large `k`.
