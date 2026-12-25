# Interpolating C_l using a fitted template

The unlensed `C_l` are calculated at about 130 multipoles for `lmax = 4500`, and TT, EE and TE are interpolated using the difference from
an accurately calculated Planck 2018 template (`use_cl_spline_template`). The template had a fixed amplitude, and was shifted in `l` by the
ratio of drag-epoch acoustic scales, only if this differed from the template by more than 1%. For models with different amplitude, damping or
acoustic scale the difference still oscillates, and this was one of the largest errors of default runs.

The template is now multiplied by `a + b l`, from a weighted least squares fit to the calculated values at `100 <= l <= 4000` (extrapolated outside
this range, and only `a` if the calculated range ends below `l = 1000`), separately for each spectrum. It is always shifted by the ratio of `theta_*`,
as for the lensing template (`CAMBdata.lensing_template_l_scale()`), which fits better than the drag scale. This has negligible cost.
The shifted template is read with cubic rather than linear interpolation, which was about 0.5% out for EE around `l = 15` (this matters most
for models with very different `theta_*`: for `omk = 0.15` the maximum EE interpolation error at `l < 600` is 7e-4 rather than 2.7e-3).

Error of lensed TT, TE, EE from interpolation, compared to calculating all `l` (`lSampleBoost = 50`), as the number of sigma
`sqrt(dC Cov^-1 dC)` for a Simons Observatory-like experiment with `f_sky = 0.4` and `lmax = 4500`:

| Model (varying all parameters over a wide range) | Before | Now |
|---|---|---|
| LCDM | 0.16 | 0.07 |
| `mnu` | 0.37 | 0.11 |
| `w0`, `wa` | 0.23 | 0.10 |
| `nnu`, `YHe` | 0.28 | 0.10 |
| `EarlyQuintessence` | 0.39 | 0.08 |

Errors for models close to the Planck fiducial are similar to before. Rms errors for `30 <= l <= 2500` are also smaller or similar for more extreme models
(e.g. EE from 2.8e-3 to 7e-4 for `ombh2 = 0.005`, and 1.5e-3 to 8e-4 for `omch2 = 0.3`), though the maximum error can be larger: for `omch2 = 0.05` it is 5.4e-4
in TT (4.0e-4 before) and 2.6e-3 in EE (2.1e-3 before). As the fit uses all `l`, unlensed `C_l` can also depend slightly on `lmax`
(EE by 1e-4 for LCDM). Extrapolating the fit avoids kinks at `l = 100` and 4000, which would increase the errors there (to 1e-3 or more at `l = 4000`). Cubic polynomials, or interpolating the ratio to the template, are not better.

For models with much more damping than the template (e.g. `ombh2 = 0.008`) a linear function would become negative at high `l`, so it is limited to be at least about 2% of its
value at `l = 100`, with a smooth transition. Template multipoles above 6000 are not used for the fit, as its EE is not accurate there (this affects closed models with
a large acoustic scale, for example the maximum error in EE for `omk = -0.296`, `H0 = 80` is 8e-4 rather than 1.5e-3).
Low `lmax`, or very small amplitudes, are also fitted: for `As = 1e-12` and `lmax = 120` EE was wrong by a factor of 5.

## Isocurvature modes

The template is adiabatic, and reading a `.ini` file with isocurvature initial conditions sets `use_cl_spline_template = False`. This was not done when
setting `scalar_initial_condition` from Python, giving large errors (also in 2.0.0). For `ns = 0.965` and `30 <= l <= 2500` the maximum errors of TT were 65% for `initial_iso_CDM`,
a factor of 20 for `initial_iso_baryon`, 1.5% for `initial_iso_neutrino` and 0.7% for `initial_iso_neutrino_vel`. The template is now not used for
pure isocurvature modes, and the errors are less than 1e-3 in TT and 7e-3 in EE. For an `initial_vector` the
fitted template is still used from Python, which is accurate for small isocurvature fractions. As before, `.ini` files do not use the template for any `initial_vector`.

`testClInterpolation` fails without these changes.
