# Batched flat line-of-sight integration

After the batched evolution of the scalar modes, more than half of the time of a flat lensed CMB run was in the
line-of-sight integration, although its loop over multipoles was already vectorized. It took about 1.3 ns for each Bessel
function used, four times more than the arithmetic needs: most of the time was spent reading the Bessel table (tens of MB) from
memory, and on short vector loops, as there are only about 40 multipoles for each time step.

Changes (flat models without source windows or custom sources, `FlatStandardTransfers` in `cmbmain.f90`):

- The Bessel table is stored in blocks of 8 multipoles, each contiguous in `x`. An integral over time for one block reads the
  table in order, and has a fixed vector length with the sums kept in registers.
- 32 neighbouring wavenumbers are done together, with the loop over blocks outside the loop over wavenumbers. Neighbouring
  wavenumbers use nearby parts of the table, so more of it is read from cache.
- The range of time steps is found once for each block, and the positions in the Bessel table with a vectorized loop.
- For the multipoles where Limber is already used for the lensing potential (`l > 400` by default), it is also used for
  the late-time part of the temperature and polarization sources (integrated Sachs-Wolfe and reionization). The change is smooth
  between 2.5 and 8 times the time of peak visibility. A sharp change gives errors of 6e-4, from the edge of the integral.
- The integrals for `l < 32` cover a longer range of time. The previous range (`x < 80 l`) gave errors of 5e-4 in TT and 1e-3 in
  the tensor E and B spectra at `l < 30`. These are now below 1e-5.

## Speed

Time in seconds, for `camb.get_results` with `mnu = 0.06` and default accuracy settings (including non-linear lensing):

| | threads | before | after |
|---|---|---|---|
| `lmax = 2500` | 1 | 0.230 | 0.175 |
| `lmax = 4500` | 1 | 0.330 | 0.220 |
| `lmax = 2500` | 4 | 0.064 | 0.050 |
| `lmax = 4500` | 4 | 0.090 | 0.062 |

The loop over wavenumbers alone is about 3 times faster. The remaining time is mostly the evolution (0.10s) and the non-linear
corrections (0.025s).

## Accuracy

Without the Limber change the results agree with the previous code to 1e-6 for TT, EE and TE at `l > 32`, and 2e-5 for the
lensing potential. The largest changes from using Limber at late times, for the unlensed spectra at `l > 400`, are:

- 2e-5 in TT and TE at `l < 2500` for standard parameters.
- 2e-4 in TT and 3e-4 in TE, just above `l = 400`, for an optical depth of 0.12. Here the source from reionization is larger and
  is not completely smooth over the peak of the Bessel function.
- At `l > 2500`, TT is not further from a calculation with 4 times more time steps than before (4e-4).

Non-flat models, and models with source windows, give identical results.
