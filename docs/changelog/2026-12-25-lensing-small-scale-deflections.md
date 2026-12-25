# Lensed spectra: deflections from small-scale lenses

The lensed `C_l` were calculated from the unlensed spectra and lensing potential up to the same maximum multipole, about `1.45 lmax + 450`. This is
enough for the unlensed spectra, but the lensing potential at higher `L` still contributes to the deflection variance. A variance `<alpha^2>_>` from
smaller-scale lenses reduces the lensed spectra by a fraction `l(l+1) <alpha^2>_>/4`, and decreases slowly with the maximum `L`: lensed TT and EE
were too large by 5e-4 at `l = 2000` for `lmax = 2500` (8e-4 near `lmax`), and 7e-4 at `l = 3500` for `lmax = 4500`. This is not new: it is
similar in 2.0.0. `LensingBoost` or `AccuracyBoost` reduced the error by increasing the range.

`sigma^2` and `C_gl,2` are now calculated from the lensing potential up to `L = 20000` (`lmax_extrap_lensing`, using the high-`L` template fitted to
the model above `max_l`), for the default and `AccurateBB` curved-sky methods, and the full-sky gradient spectra. Lenses at small scales also scatter
power to high `l`, which the Gauss-Legendre integration would alias to `l < lmax` (an error of 0.6% in TT at `l = 4250` if all `L` are included directly).
So the angular dependence is only included for `L` up to the number of integration points (`1.4` times the maximum multipole of the unlensed spectra),
and the total variance for higher `L`. The flat-sky methods and `lensing_method_curv_corr` are not changed.

Mean fractional differences (1e-5) from `LensingBoost = 8` with the same lensing potential, for ranges of `l`:

| `lmax` | `l` | TT before | TT now | EE before | EE now | BB before | BB now |
|---|---|---|---|---|---|---|---|
| 2500 | 1000-1500 | 29 | 0 | 29 | 0 | 15 | -4 |
| 2500 | 2000-2500 | 78 | -1.3 | 84 | -0.9 | -565 | -48 |
| 4500 | 2000-2500 | 35 | 0 | 36 | 0 | 24 | 0 |
| 4500 | 3500-4000 | 68 | -0.3 | 80 | 0 | -17 | -0.6 |
| 4500 | 4000-4500 | 23 | -1.2 | 51 | -0.2 | -176 | -1.4 |

The time for lensing is unchanged within noise. Lensing at `L > 20000` would reduce TT at `l = 3500` by about a further 2e-4 with the same extrapolation, and the
non-linear lensing potential at `L > 7000` is itself uncertain by much more than numerical errors.

`correlations.lensed_cls`, `lensed_correlations`, `lensed_gradient_cls` and `lensed_gradient_gradient_cls` have a new `lmax_phi` option for the maximum `L` of the
lensing potential. By default this is still `lmax`; use `lmax_phi=20000` with `use_lensing_template=True` to match the Fortran results.
`testLensingSmallScaleDeflections` fails without this change.
