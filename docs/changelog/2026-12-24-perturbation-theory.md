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

The density spectrum agrees with FAST-PT ([1603.04826](https://arxiv.org/abs/1603.04826)) to better than 5e-6 of the linear power for `k < 0.2 h/Mpc`, and 2e-4 for `k < 1`,
at redshift zero. Tests against direct integration for the density, velocity and cross spectra agree to 1e-6 of the linear power at `k < 0.03 h/Mpc`, 2e-5 at
`k < 0.2`, and a few 1e-4 at `0.4 < k < 0.6` at redshift zero (where the correction is larger than the linear power). The previous code had an error of 3e-4 at `k = 0.03`.
Linear power above the largest `k` calculated is extended as `log^2(k/k_0)/k^3`, matched to the slope. Results then change by less than 1e-4 if
only calculated to `k = 0.8/Mpc`. Before, power at larger `k` was not included.

## Perturbation theory and HMcode

Standard perturbation theory is not accurate at low redshift (4% error at `k = 0.12 h/Mpc` at redshift zero). The new `EFTNonLinear` model has infrared
resummation of the BAO wiggles ([1605.02149](https://arxiv.org/abs/1605.02149), [2004.10607](https://arxiv.org/abs/2004.10607)), and an effective field theory counterterm,

\[
P_{\rm PT} = \left\{P_{\rm nw} + e^{-k^2\Sigma^2}(1+k^2\Sigma^2)P_{\rm w} + P_{\rm loop}[P_{\rm LO}]\right\}e^{-2c_s^2k^2},\qquad
P_{\rm LO} = P_{\rm nw} + e^{-k^2\Sigma^2}P_{\rm w}.
\]

The exponential is the same as the usual `-2 c_s^2 k^2 P_LO` to one-loop order. With the exponential, the `c_s^2` needed to match simulations is
nearly independent of `k` for `0.05 < k < 0.3 h/Mpc`. Using `-2 c_s^2 k^2 P_LO` was about 1% too low for `0.06 < k < 0.15` at `z = 0`.

The model for the counterterm is `c_s^2 = 0.8 sigma_g^2.5 (Mpc/h)^2`, where `sigma_g` is the rms linear density smoothed by a Gaussian of width `2 Mpc/h`. This is an
empirical fit to EuclidEmulator1 ([1809.04695](https://arxiv.org/abs/1809.04695)), EuclidEmulator2 ([2010.11288](https://arxiv.org/abs/2010.11288))
and BACCO ([2004.06245](https://arxiv.org/abs/2004.06245)), which are consistent with each other. The scatter for `z < 1.6` is about 9%. Also using the slope of `sigma_g` only reduces this to 7%.

The perturbation theory result is combined with HMcode (or another `halofit_version`) as

\[
P = P_{\rm base}\left(\frac{P_{\rm PT}}{P_{\rm base,dm}}\right)^{W},\qquad W = e^{-(k/k_{\rm pt})^4},\qquad k_{\rm pt} = 0.28\,\sigma_g^{-1}\,h/{\rm Mpc},
\]

where `P_base,dm` is without baryonic feedback, so that the suppression from feedback is the same as in the base model. `k_pt` is about 0.23 `h/Mpc` at `z = 0`.

Rms percent differences in the ratio of non-linear to linear power, for all redshifts up to 3 (1.45 for BACCO):

| Emulator | number of models | HMcode, k < 0.2 | EFTNonLinear, k < 0.2 | HMcode, k < 0.5 | EFTNonLinear, k < 0.5 h/Mpc |
|---|---|---|---|---|---|
| EuclidEmulator1 (LCDM, constant w) | 17 | 0.63 | 0.25 | 0.83 | 0.55 |
| EuclidEmulator2 (LCDM) | 16 | 0.74 | 0.43 | 1.06 | 0.71 |
| EuclidEmulator2 (massive neutrinos) | 16 | 0.84 | 0.43 | 1.13 | 0.67 |
| EuclidEmulator2 (w0, wa) | 16 | 0.79 | 0.45 | 1.12 | 0.74 |
| BACCO (LCDM) | 16 | 0.64 | 0.28 | 0.86 | 0.57 |
| BACCO (massive neutrinos) | 16 | 0.69 | 0.32 | 0.99 | 0.62 |
| BACCO (w0, wa) | 16 | 0.74 | 0.38 | 1.04 | 0.62 |

By redshift, for all of these models (where the emulators have that redshift):

| z | model | k = 0.03-0.06 | 0.06-0.1 | 0.1-0.15 | 0.15-0.2 | 0.2-0.3 | 0.3-0.5 h/Mpc |
|---|---|---|---|---|---|---|---|
| 0 | HMcode | 0.65 | 1.26 | 0.84 | 1.26 | 1.13 | 1.47 |
| 0 | EFTNonLinear | 0.33 | 0.76 | 0.96 | 0.98 | 0.95 | 1.51 |
| 0.5 | HMcode | 0.33 | 0.39 | 1.22 | 1.94 | 1.84 | 1.33 |
| 0.5 | EFTNonLinear | 0.17 | 0.38 | 0.53 | 0.70 | 0.89 | 1.26 |
| 1 | HMcode | 0.40 | 0.51 | 1.20 | 1.90 | 1.95 | 1.70 |
| 1 | EFTNonLinear | 0.12 | 0.24 | 0.35 | 0.42 | 0.58 | 1.47 |
| 2 | HMcode | 0.25 | 0.35 | 0.63 | 1.07 | 1.37 | 1.72 |
| 2 | EFTNonLinear | 0.08 | 0.13 | 0.22 | 0.27 | 0.43 | 1.54 |
| 3 | HMcode | 0.15 | 0.22 | 0.39 | 0.71 | 1.18 | 2.05 |
| 3 | EFTNonLinear | 0.08 | 0.09 | 0.15 | 0.17 | 0.29 | 1.06 |

The models with massive neutrinos (total mass up to 0.14 eV for EuclidEmulator2, 0.36 eV for BACCO) and `w0, wa` were not used to fit `c_s^2`. Fitting to EuclidEmulator1 and only one of the other two emulators
gives similar errors for the emulator that was not used (for `k < 0.2`, 0.44% for EuclidEmulator2 and 0.38% for BACCO).

Alternatives tested, which were not better:

- Using HMcode to set `c_s^2`, by matching at `k` of 0.2-0.4.
- Adding a one-halo term to filtered perturbation theory, as in [2004.09515](https://arxiv.org/abs/2004.09515), using the one-halo term from HMcode without refitting its parameters.
- Without infrared resummation, or an additional `k^4` counterterm. The differences are small.

## Limitations

- The emulators have errors of around 1%, and were used for the fit, so these differences are not absolute accuracies.
- At `z = 0` there is little improvement for `k > 0.2 h/Mpc`, where the base model dominates, and it is slightly worse for `0.1 < k < 0.15`. The improvement for `k > 0.3` is small for `z < 3`.
- The parameters are only tested for `z <= 3` (at higher redshift differences from HMcode are up to about 5%, for `k` around 1 `h/Mpc` at `z = 10`), and `sigma_8` between about 0.65 and 1. Differences from HMcode can be larger outside this range (e.g. 3-4% at `k = 0.05` and `z = 0` for `sigma_8 = 1.1`).
- The integrals use the total matter power, and Einstein-de Sitter kernels with growth from the linear power spectrum.
