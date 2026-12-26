---
name: classy-comparisons
description: "Use when comparing CAMB outputs against a local CLASS/classy install on Unix-like systems. Documents how to install the latest released CLASS version, and match parameters, conventions and accuracy settings."
argument-hint: "Describe what to compare, such as background quantities, CMB Cls, transfer functions, or matter power, and include the parameter set if known."
user-invocable: true
---

# CLASSy Comparisons

Use this skill when you need to compare CAMB against a local install of the
latest released CLASS/classy version.
CLASS/classy does not run on Windows, so these commands assume a Unix-like
shell.

## Install

The `classy` package on PyPI includes CLASS itself. Install the latest release
outside the CAMB environment (it is compiled, which takes about a minute):

```bash
export CLASS_WORKDIR=${CLASS_WORKDIR:-${TMPDIR:-/tmp}/classy-comparisons}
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
import os
import sys

import camb

sys.path.append(os.path.join(os.environ["CLASS_WORKDIR"], "classy-local"))
from classy import Class
```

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

For a hand-specified CAMB model with general eigenstate degeneracies, use the
same rule. For example, if CAMB has two eigenstates with
`nu_mass_numbers=[2, 1]`, `nu_mass_degeneracies=[2.1, 0.944]`, and
`nu_mass_fractions=[0.75, 0.25]`, then CLASS should use
`deg_ncdm="2,1"`,
`T_ncdm=f"{T_std*(2.1/2)**0.25},{T_std*(0.944/1)**0.25}"`, and
`omega_ncdm=f"{pars.omnuh2*0.75},{pars.omnuh2*0.25}"`.

CLASS neutrino-related parameters to check:

- Physics mapping: `N_ur`, `N_ncdm`, `omega_ncdm`/`Omega_ncdm`/`m_ncdm`,
  `T_ncdm`, `deg_ncdm`, and `ksi_ncdm`. For CAMB standard thermal neutrinos
  use `ksi_ncdm=0` or leave it unset.
- Nonthermal distributions: `use_ncdm_psd_files`, `ncdm_psd_filenames`, and
  `ncdm_psd_parameters`. Leave unset for CAMB thermal Fermi-Dirac neutrinos.
- Numerical neutrino controls: `tol_ncdm_bg`, `tol_ncdm_synchronous` (setting
  `tol_ncdm` has no effect, it is overwritten by this), `tol_M_ncdm`,
  `ncdm_N_momentum_bins`, `ncdm_quadrature_strategy`, `ncdm_maximum_q`,
  `l_max_ncdm`, `ncdm_fluid_approximation`, and
  `ncdm_fluid_trigger_tau_over_tau_k`. Record these when changed.
- Massless-neutrino perturbation parameters: `ceff2_ur`, `cvis2_ur`,
  `ur_fluid_approximation`, and `ur_fluid_trigger_tau_over_tau_k`. Leave at
  defaults for standard CAMB comparisons unless deliberately testing altered
  massless-neutrino physics.

## Comparison Rules

- Match cosmological parameters explicitly. Do not assume CAMB and CLASS
  defaults use the same neutrino, helium, or recombination conventions.
- Compare like with like: unlensed with unlensed, lensed with lensed, raw `C_l`
  with raw `C_l`, and the same unit normalization.
- Put both codes on a common `ell`, `k`, or redshift grid before taking
  differences.
- Record any non-default CLASS precision file or precision overrides used in the
  comparison.
- When debugging a discrepancy, first confirm that CLASS runs standalone before
  changing CAMB or CLASS precision settings.

## CLASS Precision Settings

CLASS defaults are not accurate enough to test CAMB below about 0.3%. For a
0.21 eV neutrino mass sum, CLASS 3.4.5 with default precision differs from its
own converged result by up to 0.25% in lensed EE, 0.1% in TT, and 0.2-0.3% in the
lensing potential and matter power. Two defaults cause most of the last one:

- `tol_ncdm_synchronous = 1e-3` is too coarse a momentum sampling: P(k) is low by
  up to 0.3%, growing with k, even for almost massless neutrinos;
- the massive neutrino fluid approximation makes P(k) low by 0.2% at
  k = 0.03-0.05/Mpc.

For matter power and lensing potential these are enough:

```python
class_params.update({"tol_ncdm_synchronous": 1e-5, "ncdm_fluid_approximation": 3, "l_max_ncdm": 40})
```

For a CMB reference also use (about 40s with four threads for lmax 4500):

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

With these, matched parameters and boosted CAMB accuracy, expect differences for
100 < l < 2500 of at most 2e-4 in lensed TT and EE and 5e-5 in the lensing
potential, and 3e-4 in linear P(k) for k < 1/Mpc. Default CAMB is within 5e-4 for
l > 100. A larger difference means that something is not matched or not converged:
converge each code separately before deciding which one is wrong.

## Lensed CMB Accuracy Checks

- Lensed spectra have high-ell convolution edge effects. For a plotted range
  ending at `lmax_plot`, compute CLASS lensed spectra beyond the plotted range
  and truncate only for the comparison. As a starting point, use
  `l_max_scalars = lmax_plot + 2000`
- For purely numerical comparisons, match the effective lensing/source cutoff,
  not just the named accuracy setting. If CAMB's reference has `max_eta_k`, first
  convert it to a physical source cutoff using CAMB's conformal age:

```python
camb_kmax_1Mpc = camb_max_eta_k / camb_eta0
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

- Do not use `k_max_tau0_over_l_max` to match the high-k CMB lensing reach for
  CLASS 3.2+ full-Limber `lCl` comparisons. That parameter controls the primary
  CMB transfer/source cutoff and can make flat lensed-CMB runs much slower
  without matching the full-Limber lensing cutoff being tested. Use it only when
  deliberately matching primary-CMB transfer cutoffs, or explicitly setting
  `want_lcmb_full_limber = no`.

- `P_k_max_h/Mpc` and `P_k_max_1/Mpc` control output matter-power calculations.
  They are not the CMB-lensing source cutoff and should not be used to match
  CAMB lensed-CMB source reach unless the comparison is explicitly about
  exported matter power.

## Timing Hygiene

- Set the environment variable OMP_NUM_THREADS before importing CLASS if a
  specific thread number is needed. Discard the first run, which may be doing
  one-off cached calculations (esp. for non-flat).
