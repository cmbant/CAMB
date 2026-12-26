# Heavy neutrinos in the non-linear models, and warm dark matter

## Unclustered fraction from the transfer functions

Halofit and HMcode use the neutrino fraction $f_\nu$ to allow for neutrinos not clustering in haloes, and HMcode also needs the
ratio of the cold and total matter transfer functions. All of `omnuh2` was counted as neutrinos, and HMcode used the fit of
Eisenstein & Hu (1999), which is for equal-mass neutrinos with the standard temperature. Sterile neutrinos heavy enough to
behave as CDM were therefore not treated as CDM.

`GetColdMatter` in `halofit.f90` now uses the calculated transfer functions at each redshift. If

$$\Delta_{\rm cold} = f_b \Delta_b + (1-f_b)\Delta_c, \qquad d(k) = 1 - \Delta_{\rm tot}/\Delta_{\rm cold},$$

then $d(k)$ is the fraction of matter that is not clustered with the cold matter. It is used with

- $f_\nu = d(k_\star)$ with $k_\star = 3\,h/{\rm Mpc}$, limited to the range from zero to the total fraction in massive species
- cold to total ratio $1/(1-\min[d(k), f_\nu])$, so species that are clustered at $k_\star$ are part of the cold matter

If `kmax` is too low to reach $k_\star$, $d(k)$ is extrapolated using that perturbations of species with free-streaming wavenumber
$k_{\rm fs}$ are about $(1+k/k_{\rm fs})^{-2}$ of those of the CDM, so that $(1-d/f)^{-1/2}$ is linear in $k$, where $f$ is the total fraction in
massive species. With the default `kmax` of 1.2 the error in $d$ is at most 4e-4 for neutrinos and sterile neutrinos.

There is no mass threshold, so the result is continuous in the masses, and any combination of species can be used.
$\Delta_c$ is used rather than the CDM and baryon total (`delta_nonu`) so that this also works without any CDM, when the CDM
perturbation is that of test particles. `delta_nonu` is then only the baryons, which are less clustered by about 0.4% at $z=0$ and
1.3% at $z=3$: enough to hide the effect of a 0.06 eV neutrino.

The choice of $k_\star$ is a compromise. It is about the scale of $10^{12} M_\odot$ haloes. A smaller value treats more of the
intermediate-mass species as clustered, but also starts to change $f_\nu$ for the 0.3-0.9 eV neutrinos used to calibrate the
models. With 3 $h$/Mpc a 0.6 eV neutrino is 98% unclustered at $z=0$. The non-linear power at $k = 1\,h/{\rm Mpc}$ differs by up to about
2% between $k_\star = 1$ and $5\,h/{\rm Mpc}$ for the most affected masses, with sterile neutrinos 3.6% of the dark matter.

Non-linear power relative to the same density of CDM, for sterile neutrinos that are 5% of the dark matter at $z=0$ and heavy enough
(1 keV or more) to be the same as CDM for these $k$. It should be 1:

| | $k=0.3\,h$/Mpc | 1 | 3 | 10 | now, all $k$ |
|---|---|---|---|---|---|
| `mead2020` | 0.991 | 1.002 | 1.008 | 1.018 | 1.000 |
| `mead2016` | 1.009 | 1.043 | 1.068 | 1.084 | 1.000 |
| `takahashi` | 1.075 | 1.055 | 1.041 | 1.041 | 1.000 |

Changes for standard neutrinos ($k < 20\,h$/Mpc, $z = 0, 1, 3$) are zero without massive neutrinos, and otherwise at most

| Total mass | one massive neutrino (default) | three |
|---|---|---|
| 0.06 eV | 1.3e-4 | |
| 0.3 eV | 6e-4 | 4.5e-4 |
| 0.6 eV | 5e-3 | |
| 0.9 eV | 1.2e-2 | 5.5e-3 |

(except 1.7e-2 for `bird` with one 0.9 eV neutrino, at $k = 20\,h$/Mpc and $z=3$)

Most of this for the larger masses is because the actual ratio of transfer functions is 0.1-0.4% larger than the fit at
$k = 0.05$-$0.3\,h$/Mpc. The HMcode benchmark spectra use the fit, so for the 0.9 eV
benchmark cosmology the largest difference increases from 0.4% to 0.8%, and the tolerance in `hmcode_test.py` is 1% for this case.

## Warm dark matter

`set_cosmology(omwdmh2=..., m_wdm=...)` adds a massive eigenstate for a thermal relic. A species with a Fermi-Dirac distribution is
determined by its density and its contribution to $N_{\rm eff}$ when relativistic, which with
$\Omega_{\rm wdm}h^2 \propto m T^3$ is

$$\Delta N_{\rm eff} = (T/T_\nu)^4 = (94.07\,{\rm eV}\;\Omega_{\rm wdm}h^2/m)^{4/3},$$

e.g. 5.9e-4 for 3 keV. Species that are cold well before matter-radiation equality (`nu_masses` above 1e5, or 17 eV at the neutrino
temperature) are counted as matter for `zeq`, `keq` and `thetaeq`, for the time after which massless neutrinos can be neglected, and
for the matter density used by HyRec (the CMB spectra would otherwise be wrong by up to 0.8%).
CosmoRec only uses the Hubble rate. With either, 3 keV and CDM agree as well as with Recfast.

Baryon isocurvature modes can also be used without any CDM. The CDM isocurvature mode is then not defined, and gives an error.
As other massive neutrinos, warm dark matter has the initial perturbation of the massless neutrinos in the neutrino density isocurvature mode.

The suppression of the linear power relative to CDM, compared to CLASS without its fluid approximation:

| $P_{\rm WDM}/P_{\rm CDM}$ | default | `neutrino_q_boost = 4` |
|---|---|---|
| > 0.5 | < 1e-3 | < 1e-3 |
| 0.25 | 3e-3 | 1e-3 to 3e-3 |
| 0.1 | 1-2% | < 1% |
| 0.01 (1 and 3 keV) | 13-16% | 4%, 0.2% |

With mixed dark matter the error can be larger for the same suppression: 2% for a suppression by six at $k = 38\,h$/Mpc, with half of the dark
matter at 1 keV. It is less than 1e-4 with `neutrino_q_boost = 4`.

The unlensed CMB for 3 keV is the same as for CDM to 1e-4 at default accuracy, and to 4e-6 at $l>30$ with `AccuracyBoost = 2`.

The non-linear models are not calibrated for a cutoff in the linear power. They are close to CDM at $z = 0$ (within 1e-3 for 3 keV at
$k < 3\,h$/Mpc), but at higher redshift give more power than CDM, when it should be less: by up to 0.2% at $z=1$, 2% at $z=2$ and 20% at
$z=3$ for 3 keV with `mead2020`, and more for lower masses. The lensing potential power is then about 2% too high at $L=2000$.
`kmax` should be well above the cutoff to calculate the non-linear matter power at high redshift (for CMB lensing this is automatic).

The perturbation theory models are better. They have also not been compared to warm dark matter simulations, but
`SecondOrderPK` only depends on the total linear power, and does not have the spurious excess. Non-linear power relative to CDM at
$z = 3$ (the one-loop correction is only small for $k \lesssim 0.5\,h$/Mpc, so larger $k$ only shows that the behaviour is
reasonable):

| | $k$ [$h$/Mpc] | linear | `SecondOrderPK` | `mead2020` |
|---|---|---|---|---|
| 3 keV | 1 | 0.9996 | 1.0001 | 1.17 |
| 3 keV | 3 | 0.994 | 0.999 | 1.19 |
| 1 keV | 1 | 0.993 | 0.997 | 1.15 |
| 1 keV | 3 | 0.902 | 0.951 | 1.13 |
| 50% 1 keV, 50% CDM | 3 | 0.968 | 0.986 | 1.18 |

`PTHalofit` uses the same integrals on larger scales, with HMcode on smaller scales. It is recommended for CMB lensing, where most
of the excess in the lensing potential power relative to CDM is removed:

| | $L = 1000$ | 2000 | 4500 |
|---|---|---|---|
| 3 keV, `mead2020` | 1.0% | 1.8% | 2.5% |
| 3 keV, `PTHalofit` | 0.02% | 0.1% | 0.9% |
| 1 keV, `mead2020` | 3.8% | 5.7% | 6.6% |
| 1 keV, `PTHalofit` | 0.4% | 1.7% | 5.0% |
