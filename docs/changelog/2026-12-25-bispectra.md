# Faster bispectra

The lensing and local primordial bispectra in `SeparableBispectrum.f90` were calculated from transfer functions at every `l` and
at up to 140,000 wavenumbers, and all bispectra were stored before output. Now they use the same sampling as the power spectra,
and one value of `l1` is calculated at a time, so only the output requested is stored.

## Primordial bispectra

The bispectrum is an integral over comoving distance `r` of products of

    alpha_l(r) = 2/pi int k^2 dk Delta_l(k) j_l(kr)
    beta_l(r)  = 2/pi int k^2 dk P(k) Delta_l(k) j_l(kr)

The very fine sampling did not help `alpha`. It has no power spectrum to make it converge, and the CMB transfer functions are
only calculated for `k*tau0 < 3.6*max(850, l)`. This sharp cut-off made `alpha` oscillate at all `r`, at about 1% of its peak.
Now the integrand goes smoothly to zero over the last 20% of the range for `l >= 850`, and the last half at low `l`. `alpha` is
then small except near recombination and at late times (for the ISW effect and reionization), and it is zero for `r > tau0`, as
required by causality.

The integral for `alpha` needs the transfer functions at larger `k` than the power spectrum does at low `l`. For lensed models
these are normally only sampled logarithmically at high `k`, which gave errors up to 1% for `l1 = 2`, and much more if the range
was increased with `BessIntBoost`. They are now calculated and finely sampled up to the cut-off when calculating primordial bispectra, even if
`max_eta_k` is smaller.

A good test is that `int r^2 dr alpha_l(r) beta_l(r) = C_l`. The maximum fractional errors for TT, using about 600 steps in `r`
for `lmax = 2000` and 700 for `lmax = 4000`, are:

| | l <= 10 | 30 <= l <= 1450 | l > 1450 |
|---|---|---|---|
| lmax = 2000 | 4e-4 | 7e-4 | 3e-4 |
| lmax = 4000 | 3e-4 | 7e-4 | 4e-4 |

With a sharp cut-off the steps in `r` also have to resolve the oscillations: using the time steps of the power spectrum
calculation, errors were 2% at low `l`.

The `r` steps are 8 Mpc from one recombination time before the big bang to just after recombination (smaller for
`lmax > 2100`, since the functions vary on scale `r/l`), and `tau0/500` later. Late times only contribute at low `l`, so are not
included where negligible.

For fixed `l1` and `l2`, the sum over `r` is done for all `l3` at once in blocks of `r`, so that it vectorizes.

### Equilateral and orthogonal shapes

These need two more functions, `gamma_l(r)` and `delta_l(r)`, defined as above but with `P^(1/3)` and `P^(2/3)`. Each bispectrum is a
sum of `alpha beta beta`, `beta gamma delta` and `delta delta delta` terms, normalized to be the same as the local bispectrum for equal
wavenumbers. The same smooth cut-off in `k` is used for all the functions, so it does not affect cancellation between the terms.

`gamma` and `delta` are not zero for `r > tau0`, unlike the product `alpha beta beta`. This range is needed at low `l`: without
it the equilateral bispectrum is wrong by a factor of a few for `l < 10`, by about 10% for `l = 40`, and by about 1e-4 for `l =
100`. The integral goes to `8 tau0`, using logarithmic steps.

There is large cancellation between terms at low `l`. Where the orthogonal bispectrum is close to zero, or the equilateral one is
much smaller than the local one (`l1 << l2, l3`), fractional errors are much larger than those of the separate terms (0.3% for
`l = 2`, and usually below 0.1% for `l > 40`).

An independent Python integral of the transfer functions agrees with the slices for all T and E combinations mostly to 1e-3 for
`l` of 40 to 100 (but around 0.1 where the orthogonal bispectrum nearly cancels, as for three equal `l` of 2 or 40). With `AccuracyBoost = 2` the errors on each `f_NL`
change by less than 1e-3 for `lmax` of 600 and 1000.

Forecast errors for a noise-free full sky with `lmax = 3000` agree with table 17 of [1612.08270](https://arxiv.org/abs/1612.08270),
using unlensed power spectra for the variance (lensed spectra, as used if the model has lensing, give errors 2-4% larger):

| | local | equilateral | orthogonal |
|---|---|---|---|
| T, published | 2.7 | 46 | 20 |
| T, here | 2.71 | 46.9 | 20.0 |
| T+E, published | 1.4 | 15 | 6.7 |
| T+E, here | 1.36 | 15.3 | 6.75 |

The shapes are correlated, so errors marginalized over the other amplitudes (`optimal_sigma_marginalized`) can be larger. For
noise-free T and E with `lmax = 600`, including lensing, the errors on local, equilateral and orthogonal `f_NL` are 7.0, 46 and
27 separately, and 9.7, 52 and 35 marginalized.

On 4 cores, all three shapes and lensing with T and E Fisher matrices take 1.4 s for `lmax = 600`, 4.6 s for `lmax = 2000` and
63 s for `lmax = 4000`. Local and lensing only take 0.4 s, 1.3 s and 14 s.

## Lensing bispectra

These only depend on the power spectra. For even `l1+l2+l3` the ratios of 3j symbols needed for polarization are simple functions
of the `l`, from acting twice with `J1.J2` on the state with zero `m`, so no recursions are needed:

    (l1 l2 l3; 2 -2 0) / (l1 l2 l3; 0 0 0) = [D (D+2)/(2 s) - s] / sqrt((L1-2)(L2-2))

with `Li = li(li+1)`, `D = L3-L1-L2` and `s = sqrt(L1 L2)`.

The response of the CMB to the lenses now uses the lensed gradient spectra of `get_lensed_gradient_cls` on the full sky, rather
than the lensed spectra. The result is then non-perturbative in the lensing power
([1101.2234](https://arxiv.org/abs/1101.2234)). For `l1 = 10` and equal `l2` and `l3`, the lensed spectra gave a TTT
bispectrum that was accurate to 1% for `l <= 1500`, but 2% too large at 2000 and 9% at 3000. The fractional difference can be
much larger for unequal `l2` and `l3`, where the bispectrum is close to zero. The error on the lensing amplitude changes by
about 0.1% for Planck-like noise with `lmax = 2000`. For 6 muK arcmin noise, a 1.4 arcmin beam and `lmax = 4000` it is 3%
larger for temperature (1% with polarization), or 0.6% (0.2%) including the lensing cosmic variance.

For polarization there are also terms from the part of the lensed gradient perpendicular to its wavevector, `C^{PP_perp}` and
`C^{TP_perp}`. The gradient of a spin-`s` field has spin `s+1` and `s-1` parts, for which these have opposite sign. The usual
lensing response of the field at `l2` to a lens at `l1`,

    (L1+L3-L2)/2 (l1 l3 l2; 0 -s s) C_par

then has in addition

    sqrt(L1)/2 [k+ (l1 l3 l2; 1 -s-1 s) - k- (l1 l3 l2; -1 -s+1 s)] C_perp,   k+- = sqrt(L3 - s(s+-1))

with `C_perp` equal to `C^{TP_perp}` or `C^{PP_perp}/2` for `s = -2`. For even `l1+l2+l3` and `D = L1-L2-L3`, the factor is

    (D+4)/2 (l1 l3 l2; 0 2 -2) - D/2 sqrt((L2-2)(L3-2)/(L2 L3)) (l1 l3 l2; 0 0 0)

Parity-odd bispectra also include lensing of the gradient of B by `C^{B grad B}`, which was neglected before. With `l1 = 12`
the terms from the perpendicular spectra and `B` are about 1% of the parity-odd bispectra at `l = 2500`. For those with only T
and E, the perpendicular spectra change TEE by 0.2% at `l = 500` and 1.5% at 2500 for `l2 = l3`, relative to the nearby maximum,
and TTE by less than half as much at 2500. For `l3 = l2 + l1` the changes are below 0.02%.

The gradient of the polarization correlated with T is assumed to have the same spectra as the gradient of T correlated with the
polarization, and `C^{PP_perp}/2` is used for both E and B. These are only exact on the flat sky, but the effect is less than
1e-4 of the nearby maximum. Apart from this, the code agrees with independent calculations using 3j symbols to 1e-13, and the
response functions with an independent code for lensing reconstruction.

Bispectra with one B, for odd `l1+l2+l3`, had the wrong relative sign of the two terms. The 3j symbol is then antisymmetric,
so these must change sign when two of the fields and their `l` are exchanged, and are zero if they are the same. Before, they
did not change sign. For example TTB with `l1 << l2, l3` is nearly unchanged but TBT changes sign, and BTT for
`l = 12, 100, 101` changes by 30%. Now they agree with an independent calculation.

## Fisher matrices

With lensing variance, the Fisher matrix at each `l1` is `(F^-1 + S)^-1`, where `S` is the covariance of the lensing modes
(now including any noise in the T and E modes at `l1`: this reduces the optimal lensing element by 3% for white noise of
9e-5 (T) and 3e-4 (E) muK^2 sr with a 7 arcmin beam and `lmax = 2000`, but is negligible for temperature or without noise).
`F` can have a condition number above 1e16, since the bispectra have very different sizes, and inverting it lost the small
elements (an error of 0.5% for `f_NL` with `lmax = 600`). This is now calculated as `F (1 + S F)^-1`, which agrees with
60-digit arithmetic. Only small matrices are inverted, so LAPACK is not needed.

The sum over `l1` is interpolated between samples. Terms with lensing do not have the acoustic oscillations of the temperature
power spectrum at `l1`, so the inverse power spectrum is now multiplied in after interpolating. Otherwise the lensing
element changes by 0.4% with `AccuracyBoost = 2` for `lmax = 4000`. The `l1` of any slices is calculated separately, so does
not affect the sum.

The lensing variance uses the same expression for lensing on its own. Before, E was dropped for `l1 > 40`, where the
correlation of E with the lensing potential is neglected, so the Fisher element changes by 0.3% for `lmax = 600`. The squeezed
kernel is also calculated at one sample of `l1` above the maximum of 300, where before it was interpolated to zero, which
changes the lensing Fisher element by 0.3% for `lmax = 2000`, and by 1.5% for `lmax = 4000`.

## Full output

Files with the full bispectra are now sampled so that they can be interpolated accurately. There is every `l1` up to 60, then
steps of 5 up to 100 and 10 above, where before steps increased to 50. Steps of `l3` are 10 for `l1 > 60`, as before for `l1 >
30`, but with every `l3` within 20 of the cut at `l = 300` in the correlation of temperature and lensing. Before, splines across
the cut gave errors of tens of per cent. Lensing bispectra with polarization are also not continuous at `l = 40`, above which
the correlation of E with the lensing potential is neglected, so should be interpolated separately on each side. Sparse output
has the same sampling for `l2` as for `l1`.

Interpolating sparse output for `lmax = 800` in all three `l` has errors of around 1e-5 of the local maximum for `f_NL`, and
below 1e-3 for lensing. It is worse within about 10 of the cut (1e-2) and at the edges of the triangle condition (up to 1e-3 for
`f_NL`). With steps of 50 in `l2` errors were 1e-2 to 0.5. For `lmax = 2000` sparse files have a total size of 180 MB
(previously 11 MB), and the others 1.6 GB (previously 0.4 GB).

## Validation

At `lmax = 600`, using the old sampling with the new code reproduces the old output (lensing to all digits, primordial to
1e-5). With the new sampling:

- Slices with `l1 = 10` change by up to 1e-3 of the local maximum. The lensing slices change by up to 1e-2 for polarization where
  the bispectrum is close to zero, similar to the change with higher accuracy settings before.
- Fisher elements for `f_NL` and lensing agree with a sum over every `l1` to 1.5e-4 for `lmax = 600` and `lmax = 2000`, and
  their correlation to 1e-3. For `lmax = 4000` the lensing element agrees to 4e-4 (4e-5 including lensing variance). Before, the
  correlation had an error of 0.5% for `lmax = 600`.
- With `AccuracyBoost = 3`, primordial slices with `l1` of 2, 10 and 200 change by up to 3e-3 of the local maximum for
  `lmax = 600` and `lmax = 2000`. With `AccuracyBoost = 2`, the `f_NL` Fisher element changes by
  4e-4 for `lmax = 600` and 7e-4 for `lmax = 2000`, and that for lensing by 1.4e-3 and 6e-4. For `lmax = 4000` the lensing
  element changes by 3e-4, and that for `f_NL` by 3e-4 with `AccuracyBoost = 1.6`.
- Slices with `l1` above 1000 can change by several percent with `AccuracyBoost` where the bispectrum is thousands of times
  smaller than for squeezed triangles, relative to the power spectra. There different terms nearly cancel.
