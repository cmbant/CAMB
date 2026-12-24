# One-loop perturbation theory non-linear models

## Fast one-loop integrals

`SecondOrderPK` calculated the one-loop power spectrum using nested adaptive integrals, which took about 40 seconds per redshift. The perturbation
theory kernels only depend on ratios of wavenumbers, so for spectra interpolated from an equally spaced grid in `log(k)` the integrals can be written

\[
P_{22}(k_j) + P_{13}(k_j) = \frac{k_j^3}{4\pi^2}\sum_i P_{j+i}\left[\sum_m W_{mi} P_{j+m} + V_i P_j\right],
\]

where the weights do not depend on cosmology, redshift or `k`. They are integrals of the kernels times the cubic interpolation weights, and are
calculated once (a few ms). Using the symmetry between `q` and `|k-q|`, only `q < |k-q|` is needed, and there are several thousand non-zero weights
for a spacing of 0.025. One redshift takes about 0.3 ms with one thread. The infrared contributions to the two terms cancel for each `q`.

Tests against direct integration for the density, velocity and cross spectra agree to 1e-6 of the linear power at `k < 0.03 h/Mpc`, 2e-5 at
`k < 0.2`, and a few 1e-4 at `0.4 < k < 0.6` at redshift zero (where the correction is larger than the linear power). The previous code had an error of 3e-4 at `k = 0.03`.
Linear power above the largest `k` calculated is extended as `log^2(k/k_0)/k^3`, matched to the slope. Results then change by less than 1e-4 if
only calculated to `k = 0.8/Mpc`. Before, power at larger `k` was not included.

## Perturbation theory and HMcode

Standard perturbation theory is not accurate at low redshift (4% error at `k = 0.12 h/Mpc` at redshift zero). The new `EFTNonLinear` model has infrared resummation of the BAO wiggles
([1605.02149](https://arxiv.org/abs/1605.02149), [2004.10607](https://arxiv.org/abs/2004.10607)), and an effective field theory counterterm,

\[
P_{\rm PT} = P_{\rm nw} + e^{-k^2\Sigma^2}(1+k^2\Sigma^2)P_{\rm w} + P_{\rm loop}[P_{\rm LO}] - 2c_s^2k^2P_{\rm LO},\qquad
P_{\rm LO} = P_{\rm nw} + e^{-k^2\Sigma^2}P_{\rm w}.
\]

With `c_s` fitted separately to each spectrum from EuclidEmulator1 ([1809.04695](https://arxiv.org/abs/1809.04695)), this has rms errors of 0.1-0.3% to
`k = 0.3 h/Mpc` at `z >= 1`. The fitted values are given by `c_s^2 = 0.95 sigma_g^2.8 (Mpc/h)^2`, where `sigma_g` is the rms linear density
smoothed by a Gaussian of width `2 Mpc/h`, with a scatter of 2% at `z = 0` and less than 5% at `z <= 1`. At larger redshifts the counterterm is small.
`c_s^2` also absorbs higher-order terms, so this is an empirical fit rather than a measurement of the low-`k` counterterm: the value fitted at `z = 0`
depends on the range of `k`.

The perturbation theory result is combined with HMcode (or another base model) as

\[
P = P_{\rm base}\left(\frac{P_{\rm PT}}{P_{\rm base,dm}}\right)^{W},\qquad W = e^{-(k/k_{\rm pt})^4},\qquad k_{\rm pt} = 0.34\,\sigma_g^{-1/2}\,h/{\rm Mpc},
\]

where `P_base,dm` is without baryonic feedback, so that the suppression from feedback is the same as in the base model.

Rms (and maximum) percent difference from EuclidEmulator1, for 17 models over its parameter range:

| z | model | k = 0.03-0.06 | 0.06-0.1 | 0.1-0.15 | 0.15-0.2 | 0.2-0.3 | 0.3-0.5 h/Mpc |
|---|---|---|---|---|---|---|---|
| 0 | HMcode | 0.56 (1.4) | 1.09 (2.0) | 0.91 (2.3) | 1.21 (3.6) | 1.12 (3.5) | 1.74 (4.4) |
| 0 | EFTNonLinear | 0.47 (0.8) | 0.91 (2.1) | 0.63 (1.7) | 0.78 (1.8) | 0.94 (2.9) | 1.69 (4.4) |
| 0.5 | HMcode | 0.30 (0.5) | 0.40 (1.5) | 1.54 (2.7) | 1.73 (3.7) | 1.58 (4.3) | 1.33 (4.6) |
| 0.5 | EFTNonLinear | 0.19 (0.3) | 0.34 (1.1) | 0.33 (0.9) | 0.49 (1.3) | 0.86 (3.1) | 1.20 (3.5) |
| 1 | HMcode | 0.41 (0.6) | 0.51 (1.3) | 1.35 (2.4) | 1.63 (3.1) | 1.59 (4.0) | 1.34 (4.4) |
| 1 | EFTNonLinear | 0.09 (0.2) | 0.17 (0.7) | 0.25 (0.7) | 0.33 (1.1) | 0.56 (2.4) | 0.93 (2.8) |
| 2 | HMcode | 0.28 (0.4) | 0.33 (0.6) | 0.46 (1.0) | 0.58 (1.4) | 0.72 (2.3) | 0.81 (2.5) |
| 2 | EFTNonLinear | 0.04 (0.1) | 0.07 (0.3) | 0.14 (0.4) | 0.20 (0.7) | 0.32 (1.3) | 0.74 (2.5) |
| 3 | HMcode | 0.17 (0.3) | 0.19 (0.3) | 0.17 (0.4) | 0.39 (1.0) | 0.61 (1.5) | 1.31 (3.2) |
| 3 | EFTNonLinear | 0.03 (0.1) | 0.04 (0.2) | 0.10 (0.3) | 0.12 (0.4) | 0.22 (0.9) | 0.71 (2.5) |

Using random halves of the models to fit the four parameters gives the same errors for the other half. Alternatives tested were not better:

- Using HMcode to set `c_s^2`, by matching at `k` of 0.2-0.4 (0.7-0.76% rms error to `k = 0.5 h/Mpc` for the test models, rather than 0.53%).
- Adding a one-halo term to filtered perturbation theory, as in [2004.09515](https://arxiv.org/abs/2004.09515), using the one-halo term from HMcode without refitting its parameters (2.9%).
- Without infrared resummation (0.57%). Different forms for the counterterm, or an additional `k^4` term, give similar results.

## Limitations

- The emulator is stated to be accurate to about 1%, and was also used for the fit, so these differences are not absolute accuracies. Its simulations all used
  the same random phases: at `z = 0` part of the difference is a noise-like pattern that is almost the same for all models. The perturbation theory is also 0.5-1% low at
  `0.04 < k < 0.1` at `z = 0`, the same as HMcode, which may be from missing two-loop terms or the emulator.
- There is no improvement above about `k = 0.4 h/Mpc`, where the base model dominates.
- The fit is only for `z <= 3`, LCDM and constant `w`, with `sigma_8` between 0.77 and 0.86, and massless neutrinos. The power-law dependence on
  `sigma_g` is mostly from the redshift dependence.
- The integrals use the total matter power. For neutrinos with a total mass of 0.06 eV the effect is less than 0.05% for `k < 0.2 h/Mpc`, and up to 0.5% for 0.3 eV.
- The Einstein-de Sitter kernels are used, with growth factors from the linear power spectrum.
