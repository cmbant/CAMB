# Lensed gradient-gradient spectra (second-order lensing response)

## Summary

`CAMBdata.get_lensed_gradient_gradient_cls(lmax, CMB_unit, raw_cl, clpp, full_sky)` returns twelve
lensed spectra of the remapped gradients of the unlensed CMB on both legs, for temperature and
polarization. They give the non-perturbative response of the lensed CMB covariance to two lensing
modes, as the lensed gradient spectra do for one; in the flat-sky limit they are the angular harmonics
of the lens-averaged Hessian of the unlensed correlation functions at the lensed separation.

Each column is a spin channel (u, v): the lensed cross-spectrum of eth or ethbar of T or P^* = -(Q-iU)
(harmonic coefficients E-iB with the CAMB/HEALPix sign of E and B) on the first leg with eth or ethbar of T,
P^* or P = -(Q+iU) on the second, divided by the product of the harmonic derivative weights so that it
is the unlensed TT, EE+BB, EE-BB or TE spectrum without lensing (table in the docstring). The other
orderings follow by complex conjugation and parity. Columns 0 and 1 are the temperature `(grad T)^2` and
`grad T grad T` columns of `get_lensed_gradient_cls`.

- Full sky (`GetLensedCGradGrads`): the twelve channels through the shared kernel
  `LensedSpinCorrelationTransforms`, with the same approximation, truncation and accuracy as the
  full-sky gradient spectra. Python reference: `correlations.lensed_gradient_gradient_cls`
  (`lensed_gradient_cls` now shares its channel code).
- Flat sky (the same function with `full_sky = .false.`): the flat-sky limit, d^l_{ab}(beta) -> J_{b-a}(l beta), with
  C_gl,2 to second order. Channels with the same |v - u| and unlensed spectrum coincide (columns 2 and 3,
  9 and 10).
- On the full sky the spin +-3 fields have no modes at L=2; their columns are set equal to those with
  the spin +-1 field there. Polarization columns are zero at L < 2.

## Accuracy (fiducial LCDM, L <= 3000)

- Fortran and Python full-sky agree to 1e-9 (relative to the TT, EE+BB and TE scales).
- Flat-sky CAMB against an independent flat-sky Hankel-transform code with the same inputs: below
  6e-4 for all columns.
- Flat against full sky: 1.4e-3 for TT, 3.5e-3 for the polarization columns (relative to EE+BB), 2e-3
  for TE above L=100; a few percent for EE+BB at L < 100, where it is small.
- Without lensing both reproduce the unlensed spectra to rounding.
- Moving both derivatives to one leg (the Hessian of one field) changes the full-sky spectra by at most
  1.2e-5.

## Timing

At lmax 2500 on two threads 6 ms for the full sky (the default), and 12 ms for the flat sky.
