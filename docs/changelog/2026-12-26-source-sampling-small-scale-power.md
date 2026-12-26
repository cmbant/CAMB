# Source sampling and small-scale linear power

## Interpolation of the sources in k

The sources are calculated at points separated by `h` in `k`, and cubic splined to the finer points used to integrate the `C_l`. The error of an
interpolating cubic spline between two points, a fraction `t` of the way from one to the other, is

    S - S_spline = h^4/24 S'''' t^2 (1-t)^2 + ...

which always has the same sign as `S''''`, and averages to `h^4/720 S''''`. The `C_l` are integrals over many points, so the average is what
matters most. It is now removed by adding `h^4/720 S''''` to the source at each point before interpolating, with `S''''` from differences of the
second derivatives already calculated for the spline (allowing for different spacing on the two sides, where `h^4` is averaged).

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

## Extrapolating the linear power to small scales

HMcode integrates over halo masses using the linear power up to `k/h = 100`, and the original halofit needs small scales to find the non-linear
scale at high redshift. The power is only calculated to a smaller `kmax`, and was extrapolated above this as a power law from the last two points.
This gives much too much power, as the spectrum is steepening.

Perturbations that enter the horizon during radiation domination grow logarithmically, so on small scales the matter perturbation for unit primordial
curvature is `A log(k) + B`. This is now used for the extrapolation, with `A` and `B` from the last calculated points (at least 0.3 apart in
`log(k)`, so numerical noise is not important), multiplied by the actual primordial power spectrum. Percentage errors in the linear power for LCDM:

| calculated to | `k = 3 kmax`, before | after | `k = 67/Mpc`, before | after |
|---|---|---|---|---|
| `2/Mpc` | 10 | -0.9 | 65 | -1.8 |
| `5/Mpc` | 7 | -0.3 | 29 | 0.3 |
| `10/Mpc` | 6 | 0.0 | 14 | 0.9 |

These are nearly the same for massive neutrinos, other densities, early dark energy, and a running spectral index (as the primordial power is separate).
If the perturbations decrease with `k` near `kmax`, a power law is used as before. The one-loop perturbation theory integrals use the same extrapolation,
rather than their own version for a scale-invariant primordial spectrum.

For non-linear CMB lensing the power is now calculated to `k = 5/Mpc` rather than 10, and is still more accurate. Maximum differences of the lensing
potential for `L <= 2500` from calculating to `k = 100/Mpc` (`1e-4`):

| | HMcode, before | after | Takahashi, before | after |
|---|---|---|---|---|
| LCDM | 14 | 0.2 | 10 | 0.9 |
| `nrun = -0.03` | 31 | 0.2 | 5 | 1.2 |
| early quintessence, `fde_zc = 0.1`, `zc = 3000` | 16 | 0.3 | 9 | 1.0 |
| 5% oscillations in the primordial power | 55 | 1.7 | 53 | 0.7 |

Non-linear matter power at high redshift with a small `kmax` also improves. Maximum percentage errors at wavenumbers below `kmax` (for `z <= 1` they are all
at most 0.1%):

| | `z = 3`, before | after | `z = 6`, before | after |
|---|---|---|---|---|
| HMcode, `kmax = 2` | 4.7 | 0.35 | 7.6 | 0.2 |
| HMcode, `kmax = 5` | 1.4 | 0.07 | 6.6 | 0.5 |
| Takahashi, `kmax = 2` | 5.7 | 0.7 | 16 | 0.8 |

Integrals for `sigma(R)` with small `R` stopped at `k = 4/R`, which partly cancelled the error from the extrapolation. They now continue to `10/R`.
With `kmax = 2` the error for `R = 1` Mpc is 1e-4, rather than 2e-3.

### Warm dark matter

A cutoff at `k > kmax` cannot be extrapolated. If there are species with `m/T > 1e5` today (17 eV at the neutrino temperature), the power for non-linear lensing
is therefore calculated to `k/h = 100`. The lensing potential then changes by less than 3e-4 with larger `kmax`, for thermal relics of 0.5 to 10 keV.
The matter power is only calculated to the requested `kmax`, which should be well above the cutoff for non-linear power at `z > 1`.

Below the cutoff the power is only numerical noise. HMcode extrapolated this from its last two points, and gave an error if it was rising steeply (e.g. for
relics of 1 or 2 keV with `kmax = 100`). The slope is now limited.

## Speed

Times with one thread are 4-5% shorter for non-linear lensed spectra with `lmax` of 2500 or 4000, and 8% shorter for early quintessence. That is slow at large
`k` because the field perturbations oscillate with frequency larger than `k`, and have to be followed until well after matter-radiation equality.
