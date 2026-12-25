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
at redshift zero. Tests against direct integration for the density, velocity and cross spectra agree to 1e-6 of the linear power at `k < 0.03 h/Mpc`, 4e-5 at
`k <= 0.2`, and a few 1e-4 at `0.4 < k < 0.6` at redshift zero (where the correction is larger than the linear power). The previous code had an error of 3e-4 at `k = 0.03`.
Linear power above the largest `k` calculated is extended as `log^2(k/k_0)/k^3`, matched to the slope. Results then change by less than 1e-4 if
only calculated to `k = 0.8/Mpc`. Before, power at larger `k` was not included.

## Perturbation theory and HMcode

Standard perturbation theory is not accurate at low redshift (4% error at `k = 0.12 h/Mpc` at redshift zero). The new `PTHalofit` model has infrared
resummation of the BAO wiggles ([1605.02149](https://arxiv.org/abs/1605.02149), [2004.10607](https://arxiv.org/abs/2004.10607)), and a counterterm as in effective field theory (EFT), but with a calibrated coefficient rather than a free parameter,

\[
P_{\rm PT} = \left\{P_{\rm nw} + e^{-k^2\Sigma^2}(1+k^2\Sigma^2)P_{\rm w} + P_{\rm loop}[P_{\rm LO}]\right\}e^{-2c_s^2k^2T(k)},\qquad
P_{\rm LO} = P_{\rm nw} + e^{-k^2\Sigma^2}P_{\rm w},\qquad T(k) = e^{-(k/k_{\rm cut})^4}.
\]

The power without wiggles is from smoothing in `log(k)`, similar to [1509.02120](https://arxiv.org/abs/1509.02120), and `Sigma^2` uses the scales in [2004.10607](https://arxiv.org/abs/2004.10607). The forms of
`T(k)`, and of `c_s^2` and the matching to HMcode below, are empirical rather than from a reference.

The exponential is the same as the usual `-2 c_s^2 k^2 P_LO` to one-loop order. With the exponential, the `c_s^2` needed to match simulations is
nearly independent of `k` for `0.05 < k < 0.3 h/Mpc`. Using `-2 c_s^2 k^2 P_LO` was about 1% too low for `0.06 < k < 0.15` at `z = 0`.
At higher `k` the correction needed goes to zero for `k` around `1 h/Mpc`, with nearly the same shape at all redshifts from 0 to 6, due to higher-order terms.
This is approximated by `T(k)`, with `k_cut = 0.55 h/Mpc`. It only matters for `z > 2`, where perturbation theory can be used to larger `k`.

The model for the counterterm is `c_s^2 = 4 sigma_g^2.6 (Mpc/h)^2`, where `sigma_g` is the rms linear density smoothed by a Gaussian of width `5 Mpc/h` (0.67 at `z = 0`, so `c_s^2` is about 1.4). This is an
empirical fit to EuclidEmulator1 ([1809.04695](https://arxiv.org/abs/1809.04695)), EuclidEmulator2 ([2010.11288](https://arxiv.org/abs/2010.11288))
and BACCO ([2004.06245](https://arxiv.org/abs/2004.06245)), using redshifts up to 2, 10 and 1.45 respectively. All are for gravity only (for BACCO, without its separate
baryonic correction), so nothing here is calibrated to baryonic effects, which are only from the base model. The emulators are consistent with each other. With separate fits for each model, `c_s^2` depends on both the amplitude and shape of the linear power spectrum,
in a similar way for all emulators and `z <= 1`. This is close to a power of the rms density smoothed on 5-10 `Mpc/h`. Using a smaller width of `2 Mpc/h` gives larger errors for `k < 0.2 h/Mpc`, by up to 25% for BACCO at `z = 0`,
but slightly smaller errors for `0.2 < k < 0.5`.

The perturbation theory result is combined with HMcode (or another `halofit_version`) as

\[
P = P_{\rm base}\left(\frac{P_{\rm PT}}{P_{\rm base,dm}}\right)^{W},\qquad W = e^{-(k/k_{\rm pt})^4},\qquad k_{\rm pt} = 0.12\,\sigma_g^{-1.5}\,h/{\rm Mpc},
\]

where `P_base,dm` is without baryonic feedback, so that the suppression from feedback is the same as in the base model. `k_pt` is about 0.22 `h/Mpc` at `z = 0`, 0.5 at `z = 1`, and 1.2 at `z = 3`.

Rms percent differences in the ratio of non-linear to linear power, for all redshifts up to 3 (1.45 for BACCO):

| Emulator | number of models | HMcode, k < 0.2 | PTHalofit, k < 0.2 | HMcode, k < 0.5 | PTHalofit, k < 0.5 h/Mpc |
|---|---|---|---|---|---|
| EuclidEmulator1 (LCDM, constant w) | 17 | 0.63 | 0.25 | 0.83 | 0.49 |
| EuclidEmulator2 (LCDM) | 16 | 0.74 | 0.42 | 1.06 | 0.66 |
| EuclidEmulator2 (massive neutrinos) | 16 | 0.84 | 0.41 | 1.13 | 0.62 |
| EuclidEmulator2 (w0, wa) | 16 | 0.79 | 0.44 | 1.12 | 0.70 |
| BACCO (LCDM) | 16 | 0.64 | 0.26 | 0.86 | 0.54 |
| BACCO (massive neutrinos) | 16 | 0.69 | 0.28 | 0.99 | 0.59 |
| BACCO (w0, wa) | 16 | 0.74 | 0.35 | 1.04 | 0.60 |

By redshift, for all of these models (where the emulators have that redshift):

| z | model | k = 0.03-0.06 | 0.06-0.1 | 0.1-0.15 | 0.15-0.2 | 0.2-0.3 | 0.3-0.5 h/Mpc |
|---|---|---|---|---|---|---|---|
| 0 | HMcode | 0.65 | 1.26 | 0.84 | 1.26 | 1.13 | 1.47 |
| 0 | PTHalofit | 0.34 | 0.79 | 0.92 | 0.80 | 1.03 | 1.49 |
| 0.5 | HMcode | 0.33 | 0.39 | 1.22 | 1.94 | 1.84 | 1.33 |
| 0.5 | PTHalofit | 0.17 | 0.37 | 0.50 | 0.60 | 0.93 | 1.32 |
| 1 | HMcode | 0.40 | 0.51 | 1.20 | 1.90 | 1.95 | 1.70 |
| 1 | PTHalofit | 0.12 | 0.23 | 0.33 | 0.39 | 0.62 | 1.45 |
| 2 | HMcode | 0.25 | 0.35 | 0.63 | 1.07 | 1.37 | 1.72 |
| 2 | PTHalofit | 0.08 | 0.13 | 0.22 | 0.27 | 0.41 | 0.86 |
| 3 | HMcode | 0.15 | 0.22 | 0.39 | 0.71 | 1.18 | 2.05 |
| 3 | PTHalofit | 0.08 | 0.09 | 0.14 | 0.16 | 0.26 | 0.46 |

At higher redshift HMcode is several percent too low on quasi-linear scales. Mean percent differences from EuclidEmulator1 for nine models, which were not used in the fit at these redshifts (EuclidEmulator2 gives similar results up to `z = 10`):

| z | model | k = 0.1-0.2 | 0.2-0.3 | 0.3-0.5 | 0.5-0.8 | 0.8-1.2 h/Mpc |
|---|---|---|---|---|---|---|
| 4 | HMcode | -0.3 | -1.0 | -1.8 | -3.3 | -3.8 |
| 4 | PTHalofit | 0.0 | 0.0 | 0.2 | 1.0 | 1.1 |
| 4.9 | HMcode | -0.3 | -1.2 | -2.2 | -3.7 | -4.6 |
| 4.9 | PTHalofit | 0.0 | 0.1 | 0.3 | 1.2 | 2.1 |

EuclidEmulator2 is only recommended by its authors for `z <= 3`, as the simulations are less well converged at higher redshift, though the code allows `z <= 10`. The results at `z > 3`,
including for CMB lensing below, are therefore less certain. The agreement with EuclidEmulator1 in the table is a separate check of these redshifts up to `z = 4.9`.

As a separate check, the Aletheia emulator (as used in [2605.13948](https://arxiv.org/abs/2605.13948), and not used for the fit) can be inferred from the plotted fits of that paper for one LCDM model. For `z <= 1` and `k <= 0.2/Mpc` it agrees with `PTHalofit` to 0.7%.
At `z = 4.2` and `0.2 < k < 0.53/Mpc` it agrees to 1.2%, with HMcode 3-6% too low.

The scales are in `h` units, but results for the same power spectrum in `Mpc` units hardly depend on `h`: for `h` from 0.55 to 0.8, `c_s^2` in `Mpc^2` changes by 2% and `k_pt` by 4%, as the dependence of `sigma_g` on the smoothing scale nearly cancels the change of units.
Using `k_cut` in `1/Mpc` instead gives very similar errors compared to EuclidEmulator2.

The models with massive neutrinos (total mass up to 0.14 eV for EuclidEmulator2, 0.36 eV for BACCO) and `w0, wa` were not used in the fit.

Alternatives tested, which were not better:

- Using HMcode to set `c_s^2`, by matching at `k` of 0.2-0.4.
- Adding a one-halo term to filtered perturbation theory, as in [2004.09515](https://arxiv.org/abs/2004.09515), using the one-halo term from HMcode without refitting its parameters.
- Without infrared resummation, or an additional `k^4` counterterm. The differences are small.
- Setting `c_s^2` and `k_pt` from the scale where `sigma = 1`, rather than from powers of `sigma_g`. This is similar at high redshift, but worse for `z < 1`.

## Velocities

The velocity and density-velocity ratios of `SecondOrderPK` are now used for non-linear power spectra of `v_newtonian_cdm` and `v_newtonian_baryon` (before, only for
sharp-shell 21cm files, and other velocity spectra used the density ratio). Other models still use the density ratio, which is not realistic, and give an error for sharp-shell 21cm files.

`PTHalofit` also has velocities, combining one-loop results in the same way as for the density, but with the fits to simulations of [2605.13948](https://arxiv.org/abs/2605.13948) (Esposito et al., MNRAS 552, stag1648) on smaller scales.
With `x` the one-loop correction relative to the linear power (with infrared resummation) and `theta` the velocity divergence, scaled to equal the density at linear order,

\[
\frac{P_{\theta\theta}}{P_{\rm lin}} = \left(\frac{1}{1-x_{\theta\theta}}\right)^{W_1}\left(\frac{P^{\rm fit}_{\theta\theta}}{P_{\rm lin}}\right)^{1-W_1},\qquad
P_{\delta\theta} = r\sqrt{P_{\delta\delta}P_{\theta\theta}},\qquad
\ln r = W_2\left[x_{\delta\theta} - \tfrac{1}{2}(x_{\delta\delta}+x_{\theta\theta})\right] + (1-W_2)\ln r^{\rm fit},
\]

where `W_1 = exp[-(4k/k_pt)^4]`, `W_2 = exp[-(2k/k_pt)^4]`, and `P_dd` is the `PTHalofit` density power (including any baryonic feedback, which is assumed not to change the velocity).

- One-loop corrections are several times larger for `theta` than for the density at `k < 0.1 h/Mpc`. At `z = 0` one-loop is 10% too low at `k = 0.15 h/Mpc`. `1/(1-x)` is the same as `1+x` at one-loop order, but closer to the simulations, and `k_pt/4` gives the
  smallest errors.
- Adding a counterterm for `theta`, with an amplitude and power of `sigma_g` fitted to the simulations, only reduces the rms error from 0.69% to 0.67%, so it is not included.
- Counterterms cancel in the one-loop correlation coefficient `r`, which agrees with the simulations with no free parameters: `1-r` at `k` of 0.05, 0.07, 0.1, 0.14 `1/Mpc` and `z = 0` is 0.6, 1.2, 2.2, 3.6%, compared to 0.7, 1.1, 2.5, 4.3%.

The fits alone are accurate for the cosmology they are calibrated on, but are about 0.5-0.8% too low at `0.02 < k < 0.08/Mpc`, only depend on the shape of the linear power spectrum through its BAO and amplitude, and do not become linear at high redshift.
For `omch2` of 0.105 or 0.14 rather than 0.12, one-loop results at the same `sigma_12 = 0.45` differ by up to 1% at `k = 0.1/Mpc` relative to the fit. The polynomials are only used for `0.2 < sigma_12 < 1` (`sigma_12` is the linear rms in spheres of radius `12 Mpc`):
below this the correction to the velocity power is scaled by `sigma_12^2` (`c_1` and `c_2` below already have this limit), and above it is kept constant. The damping is extended as a power law in `k` above `0.56/Mpc`, or as a constant where it would increase
(for `0.2 < sigma_12 < 0.42`). This is not calibrated, and is only intended to be well behaved. At high redshift the velocity power then goes back to nearly linear for `k > k_pt/4`: at `z = 10` and `k = 2 h/Mpc` the ratio is 1.005, compared to 1.063 at one-loop.
At `sigma_12 = 0.2` and `k = 0.55/Mpc` the simulations are between the two, so for small scales at high redshift the difference from `SecondOrderPK` is an indication of the uncertainty.

Two equations in version 1 of the paper do not agree with the results in its figures (the only arXiv version; the published version has not been checked). The coefficients `c_1` and `c_2` (its equation 11) should have powers 2, 4 and 6 of `sigma_12` rather than 1, 2 and 3.
This agrees with the curves in the paper's figure of the parameters to 0.0014 for all `sigma_12`, while the printed powers differ by up to 0.09 for `c_1` and 0.48 for `c_2`. They would also give `1 - r` proportional to `sigma_12` at low amplitude, rather than `sigma_12^2` as in perturbation theory.
The BAO damping (equation 4) should be `exp(-k^2 sigma_v^2)`, without the factor of 1/2, which is also the form used in the authors' emulator code (`aletheiacosmo` 1.1.0). The width of the Gaussian term is also given inconsistently (`S` or `S^2`), and the figures need `exp[-(ln k - C)^2/1.245]`. With these changes the fit for `P_tt` here agrees with the plotted one to 0.2% rms.

Rms percent differences from the simulations of that paper, as read from the vector graphics of its Figure 1, for `0.2 <= sigma_12 <= 0.825` (`0 <= z <= 4.2`). This is not an independent test, as the fits and the choice of `k_pt/4` and `k_pt/2` use the same simulations.
Differences for the density-velocity spectrum at `k > 0.2/Mpc` and `z = 0` (about 2%) are mostly from the density power of HMcode.

| | k = 0.015-0.04 | 0.04-0.08 | 0.08-0.12 | 0.12-0.2 | 0.2-0.3 | 0.3-0.45 1/Mpc |
|---|---|---|---|---|---|---|
| Velocity, `PTHalofit` | 0.35 | 0.40 | 0.41 | 0.63 | 0.83 | 1.22 |
| Velocity, fit of 2605.13948 | 0.65 | 0.62 | 0.24 | 0.55 | 0.77 | 1.21 |
| Velocity, fit of [1809.09338](https://arxiv.org/abs/1809.09338) | 0.99 | 1.49 | 2.95 | 3.14 | 5.36 | 11.3 |
| Density-velocity, `PTHalofit` | 0.26 | 0.39 | 0.45 | 0.42 | 0.61 | 0.93 |
| Density-velocity, fit of 2605.13948 using the Aletheia emulator | 0.57 | 0.67 | 0.51 | 0.39 | 0.41 | 0.52 |

Ratio of non-linear to linear power at `k = 0.1` and `0.2 h/Mpc`, for the cosmology of these simulations:

| | Density ratio (HMcode) | `SecondOrderPK` | `PTHalofit` | Simulations |
|---|---|---|---|---|
| Velocity, `z = 0` | 1.01, 1.16 | 0.80, 0.62 | 0.84, 0.73 | 0.84, 0.72 |
| Velocity, `z = 1` | 1.02, 1.09 | 0.93, 0.86 | 0.93, 0.87 | 0.93, 0.87 |
| Density-velocity, `z = 0` | 1.01, 1.16 | 0.91, 0.92 | 0.91, 0.88 | 0.91, 0.88 |
| Density-velocity, `z = 1` | 1.02, 1.09 | 0.97, 0.97 | 0.96, 0.95 | 0.96, 0.95 |

Velocities add about 0.8 ms per redshift with one thread (21 ms for 100 redshifts with 4 threads), and are only calculated if needed.

### Independent tests of the velocities

The velocity simulations of 2605.13948 are well suited to this: they have five box sizes, each with two resolutions, and only use wavenumbers where these agree to 1%. However the velocity results above all depend on one group's simulations and
velocity estimator (the velocity of the nearest particle), and the paper only tests the fits against its own simulations. These are tests against other groups' results, which were not used for the fits or for choosing any parameters here.

The public simulation results of [2608.16489](https://arxiv.org/abs/2608.16489) (Lepori et al.) use a different N-body code (`gevolution`) and velocity estimator. There are two cosmologies: `h = 0.676`, `omch2 = 0.120` and `h = 0.6`, `omch2 = 0.13`. They have the
same random seed, 379 Mpc box and one particle for each 8 mesh cells, so are not independent of each other, and most cells use an approximation for the velocity where there are no particles.

The density and velocity power in the simulations are both 4-8% lower than `PTHalofit` at `z = 2` for `0.06 < k < 0.56/Mpc`, where they are nearly linear, but their ratio agrees to 1%. This is therefore an overall difference of amplitude, not of the velocities (the reason is not known),
and absolute velocity power cannot be compared to better than this. The table has two statistics which are not affected: the ratio of the power to that at `z = 2` in the same simulation, and the ratio of velocity to density power. The second does not use another redshift, but
includes errors of HMcode for the density. Values are percent differences of the power averaged over each range of `k`, as rms and then largest over nine redshifts with `0 <= z <= 1.6` (`0.35 < sigma_12 < 0.84`):

| | k = 0.06-0.1 | 0.1-0.2 | 0.2-0.3 | 0.3-0.4 | 0.4-0.56 | 0.56-0.8 | 0.8-1 1/Mpc |
|---|---|---|---|---|---|---|---|
| `omch2 = 0.120`: velocity relative to `z = 2` | 0.2, 0.2 | 0.2, 0.3 | 1.7, 3.1 | 1.5, 2.4 | 2.3, 3.5 | 1.6, 1.8 | 9.5, 12 |
| velocity/density | 2.8, 3.3 | 2.8, 4.1 | 4.0, 5.7 | 2.5, 4.5 | 2.5, 3.5 | 1.9, 3.0 | 12, 16 |
| `omch2 = 0.13`: velocity relative to `z = 2` | 0.3, 0.6 | 0.8, 1.6 | 0.2, 0.3 | 0.8, 1.9 | 0.8, 2.2 | 5.1, 8.2 | 14, 17 |
| velocity/density | 2.4, 2.8 | 2.0, 3.1 | 2.9, 3.7 | 0.6, 1.0 | 2.0, 4.3 | 7.9, 12 | 20, 26 |
| Fit of 1809.09338, `omch2 = 0.120`: velocity relative to `z = 2` (rms) | 0.6 | 2.2 | 6.6 | 10 | 19 | 41 | 72 |

- For `k < 0.56/Mpc` and `z < 1.6` the velocities are supported to about 2-4%, with differences of up to 6% in the velocity to density ratio at `z = 0`. This is not precise enough to confirm the 1% accuracy of the paper. The older fits, which 2605.13948 says are
  affected by limited resolution for `k > 0.15/Mpc`, are also much too low compared to these simulations.
- Above `0.56/Mpc`, where the fits are only extrapolated, `PTHalofit` is systematically too high, by 4-26% for `0.8 < k < 1/Mpc` depending on the redshift, cosmology and statistic. This has not been used to change the extrapolation, as there is only one
  realization, and no test of the convergence of the velocity power (rather than of ratios) on these scales.

There is no density-velocity spectrum in those results. The fits of [1404.2280](https://arxiv.org/abs/1404.2280) (Hahn et al.) at `z = 0`, using interpolation of the phase-space sheet, are stated to be accurate to about 5%. Multiplying these by the `PTHalofit` density power,
`PTHalofit` agrees to 5% for `k <= 0.2 h/Mpc` for both velocity spectra, and 8% for `k <= 0.5 h/Mpc`. For the correlation coefficient `r` it is within 0.007 for `k <= 0.3 h/Mpc`, and 0.02 lower at `0.5 h/Mpc` (0.84 rather than 0.86).

## CMB lensing

About a third of the lensing power at `L = 1000` is from `3 < z < 10`, so the high-redshift improvement is important. Rms percent differences in the lensing potential power relative to results using
EuclidEmulator2 for `z < 10`, for 28 models (LCDM, massive neutrinos and `w0, wa`). EuclidEmulator2 agrees with the lensing power from the FLAMINGO simulations to 1% for `L < 3000` ([2308.09755](https://arxiv.org/abs/2308.09755)):

| L = | 100 | 300 | 500 | 1000 | 2000 | 3000 | 5000 |
|---|---|---|---|---|---|---|---|
| HMcode-2020 | 0.37 | 0.53 | 0.59 | 0.52 | 1.30 | 1.92 | 2.32 |
| Halofit (`takahashi`) | 0.28 | 0.69 | 0.96 | 1.34 | 1.69 | 1.76 | 1.60 |
| PTHalofit | 0.12 | 0.05 | 0.09 | 0.26 | 0.44 | 0.62 | 1.21 |

The remaining difference for `L > 1000` is mostly from HMcode at `k > 0.5 h/Mpc` and `z < 2`. The default parameters are chosen to work for both the matter power spectrum and lensing. The lensing results change by less than about 0.15% for `L < 3000`
when changing `k_pt` by 20%, and 0.3% when changing `k_cut` by 10%. No changes are needed to the default `lens_potential_accuracy` or number of redshifts: these give errors below 0.03% for `L < 2000`, which is smaller than with HMcode only (0.1%), as there is less dependence on the maximum wavenumber.

For lensing reconstruction noise and CMB noise similar to Simons Observatory (`6 muK arcmin`, 40% of the sky), the difference between `PTHalofit` and EuclidEmulator2 for the FLAMINGO LCDM model corresponds to `Delta chi^2` of 0.02 for the lensing power at `L < 1000` and 0.03 for lensed TT, TE and EE, compared to 0.18 and 0.17 for HMcode instead of `PTHalofit`.
Baryonic feedback is more important: for `mead2020_feedback` the lensing power is 1% lower at `L = 1000` and 4% lower at `L = 3000`, with `Delta chi^2` of 0.3 and 0.8.

[2611.03556](https://arxiv.org/abs/2611.03556) forecasts one- and two-loop effective field theory for Simons Observatory lensing, using HMcode as the true model, and a counterterm with free time dependence for `k < k_max,0/D(z)`. Above this it uses the HMcode ratio, scaled to be continuous. Results are consistent:

- Sensitivity to `k > k_max,0/D(z)` is small for `k_max,0 = 0.3`: only including feedback on these scales gives `Delta chi^2 = 0.14` for lensing at `L < 1000` (0.21 for `k_max,0 = 0.2`), consistent with all lensing scales being kept there with their criterion of 0.2.
- Changing the counterterm amplitude has almost the same effect as changing the HMcode feedback temperature: the cosine similarity is 0.94, 0.98, 0.99 for `k_max,0` of 0.1, 0.2, 0.3.
- Using the prescription of that paper with `c_s^2(z)` fitted to HMcode gives a total `Delta chi^2` of 0.13-0.15 from HMcode for `k_max,0` of 0.2-0.5. This is similar to their one-loop results with one free parameter (0.1-0.25, read from their figure).
- With `c_s^2(z)` instead fitted to EuclidEmulator2 it gives 0.07-0.1 for `k_max,0` of 0.2-0.3, compared to 0.05 for `PTHalofit` with no free parameters, and 0.34 for HMcode. So part of the difference between the one-loop model and HMcode is from HMcode, not the perturbation theory.

`PT_cs2_amp` cannot be used as a feedback parameter in this way, since here only `k < k_pt` depends on it. Use a base model with feedback.

## Speed

Times are for a single thread on the same machine, with the linear power spectrum already calculated (except as noted). One redshift for models with a cost proportional to the number of redshifts:

| | Time for one redshift | Notes |
|---|---|---|
| CAMB `SecondOrderPK` | 0.33 ms | one-loop matter power, error 3e-5; also needs 13 ms once per process |
| FAST-PT 4.1 | 1.8 ms | one-loop matter power, same spacing in `log k`, error 1e-3 |
| FAST-PT 4.1 | 15 ms | one-loop matter power, 3000 `k` values, for a similar accuracy |
| CAMB `PTHalofit(BaseModel=None)` | 0.37 ms | one-loop with infrared resummation and counterterm |
| velocileptors (LPT) | 200 ms | matter terms only, 100 `k` values |
| CAMB HMcode-2020 | 0.3-0.4 ms | |
| Python HMcode-2020 | 130 ms | 200 `k` values |
| CAMB `PTHalofit` | 0.6 ms | default, including HMcode-2020 |
| EuclidEmulator2 | 4 ms (40 ms for 100 redshifts) | |
| BACCO | 6 ms (23 ms for 100 redshifts) | |

Errors are the maximum for `0.03 < k < 0.3 h/Mpc` at `z = 0`, relative to the linear power. HMcode-2020 in CLASS 3.4.5 adds about 430 ms (360 ms with 4 threads) to a run for 100 redshifts, compared to 30-40 ms (10 ms) here, although it calculates at its own choice of redshifts and wavenumbers.
CLASS-PT ([2004.10607](https://arxiv.org/abs/2004.10607), current version) with infrared resummation for the matter power only (no bias or redshift distortions) adds 1.2 s to a run for one redshift, and about 40 ms for each additional redshift.
With 4 threads it adds 0.4 s and 43 ms, compared to 0.13 ms for each redshift here. Part of the fixed cost may be from calculating the linear power to larger wavenumbers. CLASS 3.4.5 itself does not have one-loop results.

Maximum differences between CAMB and CLASS-PT (percent of linear power, no counterterm):

| z | | k = 0.01-0.05 | 0.05-0.1 | 0.1-0.2 | 0.2-0.3 | 0.3-0.5 h/Mpc |
|---|---|---|---|---|---|---|
| 0 | standard one-loop | 0.001 | 0.02 | 0.06 | 0.07 | 0.5 |
| 0 | with infrared resummation | 0.005 | 0.10 | 0.15 | 0.09 | 0.15 |
| 0.61 | standard one-loop | 0.001 | 0.01 | 0.04 | 0.03 | 0.2 |
| 0.61 | with infrared resummation | 0.002 | 0.03 | 0.07 | 0.04 | 0.09 |
| 2 | standard one-loop | 0.001 | 0.003 | 0.03 | 0.02 | 0.05 |
| 2 | with infrared resummation | 0.001 | 0.005 | 0.03 | 0.02 | 0.04 |

Differences with infrared resummation are mostly from the choice of how to separate the BAO wiggles, which is a higher-order effect. The standard one-loop difference at `k > 0.3` is smaller with more accurate CLASS-PT settings (0.2% for 0.3-0.5), and CAMB agrees with FAST-PT to
about 0.02% there.

## Limitations

- The emulators have errors of around 1%, and were used for the fit, so these differences are not absolute accuracies.
- At `z = 0` there is little improvement for `k > 0.2 h/Mpc`, where the base model dominates, and it is slightly worse for `0.1 < k < 0.15`. The one-loop correction is no longer small there, and errors in `c_s^2` for each model matter more: with `c_s^2` fitted separately for each model the BACCO errors for `0.1 < k < 0.15` would halve, to 0.4-0.5%. The improvement for `k > 0.3` is small for `z < 1`.
- The parameters are only tested for `z <= 10`, using only EuclidEmulator2 for `z > 5` (which is less accurate for `z > 3`), and for `sigma_8` between about 0.65 and 1. Differences from HMcode can be larger outside this range (e.g. 3-4% at `k = 0.05` and `z = 0` for `sigma_8 = 1.1`).
- Velocities are for the volume-weighted velocity divergence, and assume it is not affected by baryonic feedback. The fits are calibrated with one spectrum shape (they agree with other shapes to about 2% according to the paper), and independent tests only support them to about 2-4%, for `z < 1.6` and `k < 0.56/Mpc`. For `k` around `1/Mpc` the velocity power is probably 5-20% too high. For `sigma_12 > 0.85` the density-velocity errors are larger (6% at `k = 0.4/Mpc` for `sigma_12 = 1`), from HMcode.
- The integrals use the total matter power, and Einstein-de Sitter kernels with growth from the linear power spectrum.
