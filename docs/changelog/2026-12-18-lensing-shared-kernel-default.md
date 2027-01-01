# Shared vectorized lensing kernel; Gauss-Legendre lensing by default

## Summary

(Later, all the lensing calculations were changed to use this kernel, including the lensed gradient spectra and the
flat-sky approximation. Methods 1 and 4 below are now the same as the default, method 3 is removed, and `GetFullSkyCGrads`
is `GetLensedCGrads`.)

`LensedSpinCorrelationTransforms` in `fortran/lensing.f90` is a shared kernel for curved-sky
correlation-function lensing of any set of spin channels (u, v): Gauss-Legendre quadrature, the
truncation and taper used without `AccurateBB`, Wigner-d recurrences on blocks of 32 points (so they
vectorize) and the back-transform. It is used by

- `GetFullSkyCGrads` (full-sky lensed gradient spectra, nine channels), and
- `CorrFuncFullSky` (`lensing_method_curv_corr_full = 4`), with the four channels
  xi_TT (0,0), xi_+ (2,2), xi_- (2,-2) and xi_TE (2,0). The old second-order formulas are exactly the
  general kernel for these spins; the per-point Legendre-derived Wigner functions and their
  small-angle Taylor branch are gone.

The default `lensing_method_optimized = 5` now uses method 4 also when `AccurateBB = False`
(previously method 1, `CorrFuncFullSkyApodized`, which is still available as `lensing_method = 1`).
The choice of truncation range is described in [lensing_curv_corr_direct.md](lensing_curv_corr_direct.md).

The C2 taper at the truncation angle is now at most a quarter of the integrated range
(`min(theta_max/4, 48*pi/lmax)`, in Fortran and in `correlations._apodize_theta_width`). At lmax
below about 2000 the previous `48*pi/lmax` covered most of the range and biased BB by a few percent;
at higher lmax nothing changes.

Without `AccurateBB` only the Gauss-Legendre nodes inside the truncated range are calculated
(`Gauss_Legendre_Outer` in `MathUtils.f90`; the root finding costs O(npoints) per node). Computing all
of them made the first call in a process about 0.2 s (lmax 4500) to 0.3 s (lmax 6000) slower; the
nodes are cached for later calls. `Gauss_Legendre`, which python calls directly, is unchanged.

The Newton iterations for the nodes now run on blocks of eight nodes at once, with precomputed
recurrence coefficients, so the O(npoints) Legendre recurrence vectorizes (about 11x faster single
threaded; nodes unchanged to 1 ulp, weights closer to their exact values). This matters at higher
`LensingBoost`, where both npoints and the truncated range grow: the first call at lmax 2500 with
`LensingBoost = 4` (single thread) went from 3.3 s to 0.5 s (the method 1 lensing took 0.8 s), and at
lmax 4500 from 8.7 s to 1.3 s (method 1: 3.1 s). Lensed spectra change by less than 1e-9.

## Timing

Four threads, isolated lensing (`get_lensed_cls_with_spectrum`):

| lmax | old default (method 1) | new default (method 4, truncated) | AccurateBB before | AccurateBB now |
| --- | ---: | ---: | ---: | ---: |
| 2000 | 9 ms | 4 ms | 176 ms | 54 ms |
| 4500 | 47 ms | 10 ms | 0.78 s | 0.24 s |

Times are for repeated calls (cached quadrature nodes). Blocks of 32 rather than 16 points make the
`AccurateBB` case about 1.2 times faster again at lmax 4500 (and the default about 1.3 times faster on
one thread); the default on four threads is unchanged within timing noise.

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
and 5e-4 (TT) at lmax 4500, and BB by a few 1e-3. The Fortran regression tests against the
reference outputs pass.
