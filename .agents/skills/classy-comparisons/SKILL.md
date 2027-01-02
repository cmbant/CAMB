---
name: classy-comparisons
description: "Use when comparing CAMB outputs against a local CLASS/classy install on Unix-like systems. Documents how to install the latest released CLASS version, and match parameters, conventions and accuracy settings."
argument-hint: "Describe what to compare, such as background quantities, CMB Cls, transfer functions, or matter power, and include the parameter set if known."
user-invocable: true
---

# CLASSy Comparisons

Use this skill when you need to compare CAMB against a local install of the
latest released CLASS/classy version. It does not run on Windows.

## Install

The `classy` package on PyPI includes CLASS itself. Install the latest release
outside the CAMB environment (it is compiled, which takes about a minute):

```bash
CLASS_WORKDIR=/tmp/classy-comparisons  # or anywhere outside the CAMB checkout
python -m pip install --upgrade --target "${CLASS_WORKDIR}/classy-local" classy
python -m pip list --path "${CLASS_WORKDIR}/classy-local" | grep classy
```

Report the version printed. The CLASS source, `class` binary, `explanatory.ini`
and `CPU.py` are only needed to run CLASS from the command line: get them from
the matching `vX.Y.Z` tag of <https://github.com/lesgourg/class_public>.

## How to Run Comparisons

There is no CAMB-vs-CLASS driver in CAMB. Run your comparison script from the
root of the CAMB checkout. Append the install to the path, so that its copies of
numpy and scipy are not used instead of the ones CAMB uses:

```python
import sys

import camb

sys.path.append("/tmp/classy-comparisons/classy-local")
from classy import Class
```

Set `OMP_NUM_THREADS` before the imports if a specific number of threads is needed.

## Matched Conventions

Always match recombination, helium, CMB temperature, lensing, units, and output
normalization explicitly. For RECFAST comparisons:

```python
pars.set_classes(recombination_model="Recfast")
class_params["recombination"] = "RECFAST"
```

Set the helium mass fraction explicitly on both sides; do not rely on a BBN
default or a code-specific inferred value:

```python
pars.set_cosmology(..., YHe=0.245, TCMB=2.7255)
class_params["YHe"] = 0.245
class_params["T_cmb"] = 2.7255
```

For Planck-era RECFAST matching in CAMB, use
`pars.Recomb.set_params(recfast_approx_model="planck")`.  CLASS/RecFastCLASS
defaults are close to these Planck-era RECFAST knobs, but robust comparison
drivers should still set them explicitly when the exact RECFAST approximation is
part of the test.

CLASS `lensed_cl` and `raw_cl` are dimensionless: compare with CAMB
`get_cmb_power_spectra(CMB_unit=None, raw_cl=True)` and
`get_lens_potential_cls(raw_cl=True)`.

## Known Definition Differences

The last scattering parameters are not defined in the same way: `z_star` is where the
optical depth is one, which for CLASS includes reionization, but for CAMB does not. With
tau = 0.054, `z_star` from CLASS is 0.4% lower than `zstar` from CAMB (1085.1, not 1089.9),
`rs_star` is 0.3% larger and `100*theta_star` is 0.3% larger (1.0446, not 1.0415). This is not
an error in either code, but `theta_star_100` of CLASS and `thetastar` of CAMB cannot be used
to match models: match `H0`. To compare the values, turn reionization off in both codes, when
they agree to 3e-6:

```python
pars.Reion.Reionization = False
class_params["reio_parametrization"] = "reio_none"  # and do not set tau_reio or z_reio
```

`100*theta_s` and `rs_rec` of CLASS are different again, at the maximum of the visibility
function. The drag epoch is comparable with reionization (`rs_d` and `rdrag` agree to 3e-5).

Number counts: CAMB multiplies the CDM perturbation by the bias, and CLASS the total matter
perturbation (0.2% in the counts at high l). The Newtonian gauge terms are in `counts_density` for
CAMB, but in `gr` for CLASS, so compare with all terms on. Use `counts_evolve = False` unless CLASS
has `dNdz_evolution`. They then agree to 3e-4 for l < 15. Galaxy lensing from CLASS is for the
lensing potential: multiply by (l(l+1)/2)^2 to compare with the convergence from CAMB.

## CAMB Neutrino Mapping

Map CAMB massive neutrinos after `pars.set_cosmology(...)` as one CLASS
`ncdm` species per CAMB mass eigenstate:

```python
T_std = (4 / 11) ** (1 / 3)
n = pars.nu_mass_eigenstates
class_params.update({
    "N_ur": pars.num_nu_massless,
    "N_ncdm": n,
    "deg_ncdm": ",".join(str(pars.nu_mass_numbers[i]) for i in range(n)),
    "T_ncdm": ",".join(
        str(T_std * (pars.nu_mass_degeneracies[i] / pars.nu_mass_numbers[i]) ** 0.25)
        for i in range(n)
    ),
    "omega_ncdm": ",".join(str(pars.omnuh2 * pars.nu_mass_fractions[i]) for i in range(n)),
})
```

Use `omega_ncdm`, not `m_ncdm`, when trying to reproduce CAMB exactly: CAMB's
`mnu` is first converted to `omnuh2`, then CAMB solves the thermal mass that
gives that density, including a small velocity correction.

Example: CAMB `mnu=0.21, nnu=3.044, num_massive_neutrinos=3,
neutrino_hierarchy="degenerate"` becomes one CLASS species with
`N_ur=0`, `N_ncdm=1`, `deg_ncdm=3`, `T_ncdm=(4/11)**(1/3)*(3.044/3)**0.25`,
and `omega_ncdm=pars.omnuh2`.

CLASS neutrino-related parameters to check:

- Physics mapping: `N_ur`, `N_ncdm`, `omega_ncdm`/`Omega_ncdm`/`m_ncdm`,
  `T_ncdm`, `deg_ncdm`, and `ksi_ncdm`. For CAMB standard thermal neutrinos
  use `ksi_ncdm=0` or leave it unset.
- Numerical neutrino controls: `tol_ncdm_bg`, `tol_ncdm_synchronous` (setting
  `tol_ncdm` has no effect, it is overwritten by the value for the gauge used),
  `tol_M_ncdm`, `ncdm_N_momentum_bins`, `ncdm_quadrature_strategy`, `ncdm_maximum_q`,
  `l_max_ncdm`, `ncdm_fluid_approximation`, and
  `ncdm_fluid_trigger_tau_over_tau_k`. Record these when changed.

## CLASS Precision Settings

CLASS defaults are not accurate enough to test CAMB below about 0.3%. For a
0.21 eV neutrino mass sum, CLASS 3.4.5 with default precision differs from its
own converged result by up to 0.25% in lensed EE, 0.1% in TT, and 0.2-0.3% in the
lensing potential and matter power. Two defaults cause most of the last one:

- `tol_ncdm_synchronous = 1e-3` is too coarse a momentum sampling: P(k) is low by
  up to 0.3%, growing with k, even for almost massless neutrinos;
- the massive neutrino fluid approximation makes P(k) low by 0.2% at
  k = 0.03-0.05/Mpc.

For matter power and lensing potential to about 0.1%, change these (3 turns the
fluid approximation off):

```python
class_params.update({"tol_ncdm_synchronous": 1e-5, "ncdm_fluid_approximation": 3, "l_max_ncdm": 40})
```

For a CMB reference, or better than 0.1%, add these (about a minute with four
threads for lmax 4500):

```python
class_params.update({
    "perturbations_sampling_stepsize": 0.04, "tol_perturbations_integration": 1e-5,
    "k_step_sub": 0.04, "k_step_super": 0.001, "q_linstep": 0.25, "l_linstep": 20, "l_logstep": 1.05,
    "tight_coupling_trigger_tau_c_over_tau_h": 0.005, "tight_coupling_trigger_tau_c_over_tau_k": 0.008,
    "start_sources_at_tau_c_over_tau_h": 0.006, "l_max_g": 25, "l_max_pol_g": 20, "l_max_ur": 30,
    "radiation_streaming_trigger_tau_over_tau_k": 100, "ur_fluid_trigger_tau_over_tau_k": 80,
    "transfer_neglect_delta_k_S_t0": 100, "transfer_neglect_delta_k_S_t1": 100,
    "transfer_neglect_delta_k_S_t2": 100, "transfer_neglect_delta_k_S_e": 100,
    "neglect_CMB_sources_below_visibility": 1e-30, "transfer_neglect_late_source": 3000,
})
```

With these and matched parameters, without non-linear corrections, expect
differences for 100 < l < 2500 of about 2e-4 in lensed TT and EE and 1e-4 in the
lensing potential, and 7e-5 in P(k) for k < 0.1/Mpc, for CAMB with
`set_accuracy(AccuracyBoost=2, lAccuracyBoost=2, lSampleBoost=2)` and
`lens_potential_accuracy=8`. Default CAMB is within 5e-4. If differences are much
larger, converge each code separately before deciding which one is wrong.

These settings are not enough for some comparisons. With the changes here the
codes agree to about the accuracy shown:

- P(k) for k > 0.1/Mpc is low by 1e-3 at 4/Mpc from the radiation streaming
  approximation. Use `"radiation_streaming_trigger_tau_over_tau_k": 240, "l_max_g": 60,
  "l_max_pol_g": 50, "l_max_ur": 80` (1e-4).
- The full-Limber lensing potential is wrong by up to 7e-4 for l < 100, and 2.4e-3 in
  very closed models. Use `"want_lcmb_full_limber": "no", "l_switch_limber": 400,
  "k_max_tau0_over_l_max": 25` with `l_max_scalars` of 400 (1e-4 for 5 < l < 100, or 3e-4
  in non-flat models).
- Low-l TT of non-flat models is wrong in the default synchronous gauge, by 0.7% at l = 2
  for Omega_k of 0.03. Use `"gauge": "newtonian"` and `tol_ncdm_newtonian` in place of
  `tol_ncdm_synchronous` (3e-4). For l > 1000 use `"hyper_flat_approximation_nu": 1e6,
  "hyper_sampling_curved_low_nu": 14, "hyper_sampling_curved_high_nu": 6,
  "hyper_sampling_flat": 16` (2e-4).
- Tensor modes have their own tight coupling settings, and the defaults make polarization
  wrong by 0.7% for l < 30. Use `"tight_coupling_trigger_tau_c_over_tau_h_ten": 0.003,
  "tight_coupling_trigger_tau_c_over_tau_k_ten": 0.003, "l_max_g_ten": 30,
  "l_max_pol_g_ten": 30` (1e-3), and for l > 200 also `"k_max_tau0_over_l_max": 15`.

Non-linear P(k) agrees to 1e-3 for `mead2020` (`hmcode_version` of `2020`),
`mead2020_feedback` and `takahashi` (`non_linear` of `halofit`). For HMcode this is only
with one massive neutrino: CLASS has `Nnu = 1` fixed in the fitting formula for the ratio of
the cold and total matter (`hmcode_cbnu_ratio`), where CAMB uses the calculated transfer
functions. With three degenerate neutrinos CLASS is low by up to 1.3% for a mass sum of 0.3 eV
(3.6% for 0.6 eV), which is not an error in CAMB.

## Lensed CMB Accuracy Checks

- Lensed spectra have high-ell convolution edge effects. For a plotted range
  ending at `lmax_plot`, compute CLASS lensed spectra beyond the plotted range
  and truncate only for the comparison. As a starting point, use
  `l_max_scalars = lmax_plot + 2000`
- For purely numerical comparisons, match the effective lensing/source cutoff,
  not just the named accuracy setting. Convert `max_eta_k` of the CAMB run being
  compared to a physical source cutoff using CAMB's conformal age:

```python
camb_kmax_1Mpc = results.Params.max_eta_k / results.tau0
```

- For CLASS 3.2 and later, the default CMB lensing-potential calculation uses
  the full-Limber scheme (`want_lcmb_full_limber = yes`) for `lCl`. Match the
  CAMB source reach by setting

```python
class_params["k_max_limber_over_l_max_scalars"] = camb_kmax_1Mpc / class_l_max_scalars
```

  Here `class_l_max_scalars` is the CLASS compute value, including any
  high-ell margin used before truncating to the plotted range. If you change the
  CLASS compute `l_max_scalars`, recompute this ratio so the physical
  `k_max [1/Mpc]` remains fixed.

- `k_max_tau0_over_l_max` (primary CMB cutoff) and `P_k_max_h/Mpc` or
  `P_k_max_1/Mpc` (matter power output) do not set the lensing source reach with
  full Limber, so do not use them to match it.
