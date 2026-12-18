# Shared vectorized lensing kernel; Gauss-Legendre lensing by default

## Summary

`LensedSpinCorrelationTransforms` in `fortran/lensing.f90` is a shared kernel for curved-sky
correlation-function lensing of any set of spin channels (u, v): Gauss-Legendre quadrature, the
truncation and taper used without `AccurateBB`, Wigner-d recurrences on blocks of 16 points (so they
vectorize) and the back-transform. It is used by

- `GetFullSkyCGrads` (full-sky lensed gradient spectra, nine channels), and
- `CorrFuncFullSky` (`lensing_method_curv_corr_full = 4`), with the four channels
  xi_TT (0,0), xi_+ (2,2), xi_- (2,-2) and xi_TE (2,0). The old second-order formulas are exactly the
  general kernel for these spins; the per-point Legendre-derived Wigner functions and their
  small-angle Taylor branch are gone.

The default `lensing_method_optimized = 5` now uses method 4 also when `AccurateBB = False`
(previously method 1, `CorrFuncFullSkyApodized`, which is still available as `lensing_method = 1`).
This supersedes the `AccurateBB = False` timing and accuracy comparisons in `lensing_curv_corr_direct.md`.

The C2 taper at the truncation angle is now at most a quarter of the integrated range
(`min(theta_max/4, 48*pi/lmax)`, in Fortran and in `correlations._apodize_theta_width`). At lmax
below about 2000 the previous `48*pi/lmax` covered most of the range and biased BB by a few percent;
at higher lmax nothing changes.

## Timing

Four threads, isolated lensing (`get_lensed_cls_with_spectrum`):

| lmax | old default (method 1) | new default (method 4, truncated) | AccurateBB before | AccurateBB now |
| --- | ---: | ---: | ---: | ---: |
| 2000 | 9 ms | 4 ms | 176 ms | 54 ms |
| 4500 | 47 ms | 10 ms | 0.78 s | 0.24 s |

## Accuracy

Method 4 with `AccurateBB` agrees with the Python reference `correlations.lensed_cls` (same inputs and
template support, untruncated, sampling factor 2-2.8) to about 1e-7. Against that reference, maximum
errors without `AccurateBB` (relative; BB band maxima as fractions of BB):

| lmax | method | TT | EE | TE / sqrt(TT EE) | BB L<400 | BB 400-1200 | BB L>1200 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2500 | method 1 | 1.1e-4 | 1.1e-4 | 4.9e-5 | 4.3e-3 | 1.4e-4 | 1.9e-3 |
| 2500 | method 4 | 3.6e-5 | 9.8e-5 | 4.8e-5 | 3.5e-3 | 1.0e-5 | 5.5e-6 |
| 4500 | method 1 | 4.6e-4 | 2.2e-4 | 6.4e-5 | 4.3e-3 | 6.1e-5 | 9.6e-4 |
| 4500 | method 4 | 4.3e-5 | 1.0e-4 | 6.4e-5 | 3.7e-3 | 1.5e-5 | 1.2e-6 |

At lmax 6000 (lens_potential_accuracy=4), truncated method 4 differs from untruncated method 4 by at
most 4e-5 in TT and 1e-4 in EE, against 1e-3 and 7e-4 for method 1. Low-L BB without `AccurateBB`
is still limited by the truncation (few 1e-3), as before.

Changing the default changes lensed spectra without `AccurateBB` by up to about 1e-4 at lmax 2500
and 5e-4 (TT) at lmax 4500, and BB by a few 1e-3. The Fortran regression tests against the 2.0.6
reference outputs pass.
