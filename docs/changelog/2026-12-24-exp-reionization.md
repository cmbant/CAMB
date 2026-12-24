# Smoother exponential reionization model

The `ExpReionization` model had errors of several percent in the temperature spectrum at low `L` with default accuracy (4% at `L = 2` and 1% at
`L = 10` for optical depth 0.06, and a similar size with the opposite sign in 2.0.5). The CMB sources depend on derivatives of the visibility, and
the ionization fraction was not smooth in two places:

- **Start of reionization.** The exponential was cut off where it is 1e-4 of the final value (redshift 25 for the default parameters), so the
  ionization fraction jumped. A time step is always placed there, so the error depended on the step sizes, and did not decrease regularly with
  smaller steps. The ionization fraction now goes smoothly to its value before reionization. This was most of the error.
- **End of reionization.** The model is smoothed over a redshift range of about `sqrt(reion_exp_smooth_width)` above `reion_redshift_complete`.
  The default `reion_exp_smooth_width` is now 0.1 rather than 0.02, so a range of 0.3 rather than 0.14, which was not much more than one time step.

Errors in TT at `L = 2` compared to time steps 8 times shorter are now 8e-4 for the default parameters and optical depth 0.06, at most 2.6e-3 for
`reion_exp_power` of 1 or 2, optical depths of 0.05 to 0.09, and `reion_redshift_complete` of 5.5 to 7, and 6e-3 for `reion_exp_power = 0.5`, which has a
sharp fall in the ionization fraction. They are smaller at higher `L`. The larger default smoothing changes the converged spectra at fixed optical depth by
at most 3e-4 in TT, and 6e-3 in EE at `L` of about 10. Set `reion_exp_smooth_width = 0.02` for the previous
smoothing (errors at `L = 2` are then 5e-3, and still 6e-2 for no smoothing). The default reionization model is not affected.
