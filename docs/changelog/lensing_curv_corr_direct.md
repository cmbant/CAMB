# Truncation and sampling of the Gauss-Legendre lensing method

How the settings of the curved-sky Gauss-Legendre lensing method (`lensing_method_curv_corr_full = 4`, the default) were chosen
when it was added. The method is described in
[2026-12-18-lensing-shared-kernel-default.md](2026-12-18-lensing-shared-kernel-default.md).

## Short-Range Cut And Apodization Scan

The direct method's `AccurateBB=False` path was checked against the full-range
reference by varying:

- the angular cut `theta_max = pi / range_fac`, with `range_fac` tested at
  `24`, `32` and `40`,
- the apodization width in quadrature points.

Main outcome:

- `range_fac = 24` improves the `400..1200` BB band, but costs noticeably more
  CPU time and worsens the low-`l` tensor band.
- `range_fac = 40` is faster and somewhat better in the tensor band, but it
  degrades the `400..1200` band too much.
- `range_fac = 32` remains the best compromise when both BB bands matter.

For the taper, replacing the point-index half-Gaussian with a C2 smoothstep in
the physical angle gave a cleaner improvement, but only once the transition was
made broader than the nominal Gaussian width. The retained Fortran short-range
direct method uses

```fortran
apodize_theta_width = min(theta_max, 48*pi/lmax)  ! now min(theta_max/4, 48*pi/lmax)
```

and applies the smoothstep over `theta_max - apodize_theta_width < theta <
theta_max`. Narrower smoothstep widths, including `12*pi/lmax`, did not improve
the old taper: they left the `400..1200` band essentially unchanged and made the
low-`l` tensor band slightly worse. The wider C2 window improves the
tensor-sensitive `l < 400` BB band while leaving `400..1200` BB at the previous
level.

## Sampling factor

The current direct method uses

```fortran
sampling_factor = 1.4_dl*LensAccuracyBoost
```

An additional exploratory bump,

```fortran
if (lmax > 3500) sampling_factor = sampling_factor*1.1_dl
```

was tested and then removed. Under the corrected matched-support benchmark it
did not give any material accuracy improvement, but it did measurably slow the
direct method. For the same A/B, the matched-support accuracy differences were
negligible at the quoted precision.

So the extra high-`l` bump was not retained.
