# lensing-potential-above-template: continue the lensing potential above the template's L = 8000

- Date / issue id: 2026-12-16. Follow-up to `2026-12-16-lensing-template-tail-fit.md` (open items #4/#6 of a review
  of the merged lensing code: percent-level lensed errors for `lmax` above ~6000, and closed models).
- Symptom: lensed spectra within ~1500 of `lmax` are wrong by ~1% at `lmax = 6000` and ~20-30% at `lmax` 7500-8000
  (Planck-like model, `lens_potential_accuracy = 8`, against `lmax = 12000`), similarly for closed models.
- Root cause: not the template's unlensed spectra (which are poor above `L ~ 6000`), but the lensing potential.
  Lensed power at these L is dominated by lensing (lensed/unlensed TT is ~26 at `L = 6000`, ~75 at 8000) and depends
  on `C_L^phiphi` several thousand L higher, while `LensingExtrapLmax` was capped at the end of the template,
  `lmax_extrap_highl = 8000`. With converged inputs to `correlations.lensed_cls` (`lmax = 11000`):

  | change to the inputs                    | lensed TT/EE change at `L` 6000 / 7000 / 7500 |
  |-----------------------------------------|-----------------------------------------------|
  | unlensed x1.3 above `L = 6000`          | 1e-2 / 6e-3 / 5e-3                            |
  | unlensed zero above `L = 8000`          | 6e-5 / 4e-4 / 1.4e-3                          |
  | `C_L^phiphi` zero above `L = 8000`      | 1e-2 / 0.1 / 0.2                              |
  | `C_L^phiphi` zero above `L = 10000`     | 4e-5 / 1e-3 / 4e-3                            |

- Fix:
  - `CheckLoadedHighLTemplate` (`fortran/config.f90`) continues the template from `lmax_extrap_highl = 8000` to
    `lmax_extrap_lensing = 20000`: `[L(L+1)]^2 C_L^phiphi/2pi` as a power law with the index over the last 1000 L
    (-1.60; a converged CAMB calculation gives -1.62, and the power law fitted to its L 7000-8000 matches it to
    `0.2%, 1.1%, 1.7%` at L 9000, 11000, 12000), and the unlensed TT, EE, TE decaying with the TT log slope over the
    last 500 L. `LensingExtrapLmax` is capped at `lmax_extrap_lensing`. The fit windows of `FitTemplateTail` stay
    within the template data; `FitPhiTail` now also fits when `Max_l > 8000`.
  - `FitPhiTail` fits `log(CPP/template)` linearly in `log L` (a power-law correction, index clipped to 3; fitted indices are 0 to -0.1 for non-linear and -0.1 to -0.8
    for linear lensing, steepening with `lcut`) rather
    than in `L`, as the tail now extends over thousands of L. Fitting at the cut `lcut` and comparing to converged
    `C_L^phiphi`, worst error over `lcut + 4500`: linear lensing `-18% -> +6%` (`lcut = 4500`), `-12% -> +2.4%`
    (`lcut = 6500`), `-7% -> +3%` (8200); non-linear about unchanged (`0.3-2.7%`).
  - `correlations._lensing_template` builds the same continued template and `_fit_phi_tail` the same fit;
    `lensed_cls(..., use_lensing_template=True)` accepts `lmax` up to 20000. Python and Fortran lensed spectra
    (`lmax = 7000`) agree to `~3e-4` below `L = 5000` and `~1.5e-3` above, as before.
- Result (Fortran, `lens_potential_accuracy = 8`, max error over the top 1500 output L, TT/EE/BB):
  - flat, against `lmax = 12000`: `lmax 6000`: `9.9e-3/1.4e-2/1.9e-2 -> 1.2e-3/1.3e-3/1.9e-3`;
    `7000`: `9.4e-2/0.11/0.16 -> 8.6e-4/5.1e-4/6.4e-4`; `7500`: `0.22/0.20/0.30 -> 1.2e-3/1.2e-3/1.4e-3`;
    `8000`: `0.31/0.24/0.35 -> 4.3e-4/2.0e-4/3.4e-4`. `lmax` 4000 and 5000 essentially unchanged.
  - closed `omk = -0.1`: `lmax 7500`: `0.22/0.22/0.30 -> 1.3e-3/1.0e-3/1.3e-3` (similar at other `lmax`).
  - against `lmax = 14000`, `lmax` 9000 and 10000: `<= 8e-4` (non-linear), `<= 2.1e-3` (linear lensing).
  - default settings (`lmax` 2000-4000, top 500 L, against `lens_potential_accuracy = 4`, `lmax = 6000`):
    non-linear unchanged; linear-lensing BB `1.0e-2 -> 8.7e-3` (2000), `5.5e-3 -> 2.3e-3` (4000), TT/EE `<= 3e-4`.
  - The lensing convolution goes to higher L for `lmax` above ~5000, e.g. `lmax = 7000` 3.8 s -> 4.1 s.
- `camb_test_slow` EDE regression value for lensed BB at `L = 3000` (`lmax = 3000`, `lens_potential_accuracy = 2`)
  updated `0.0177003 -> 0.0177135` (power-law phi fit). That test's `Max_l = 5200` comparison (`0.0176896`) shares the
  unconverged `C_L^phiphi` of `lens_potential_accuracy = 2` above `L ~ 3000`; with `lens_potential_accuracy = 8`,
  against `lmax = 6000`, the `lmax = 3000` BB(3000) error is `-3.6e-4 -> +2e-5`.
