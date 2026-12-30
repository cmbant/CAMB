    ! CMB temperature line of sight source terms for W modes, after integrating by parts in conformal time.
    ! This file is not compiled on its own: it is included (Fortran include) as executable statements, for the
    ! primary in equations_scalar.f90, and for the total at each Rayleigh scattering node frequency in
    ! equations_scalar_rayleigh.f90, which sets clxg, polter, polterdot, polterddot and the visibility variables.

    ! 2phi' term (\phi' + \psi' in Newtonian gauge), phi is the Weyl potential
    ISW = 2*phidot*exptau
    monopole_source = (-etak/(k*Kf(:, 1)) + 2*phi + clxg/4)*visibility
    doppler = ((sigma + vb)*dvisibility + (sigmadot + vbdot)*visibility)/k
    quadrupole_source = (5.0d0/8.0d0)*(3*polter*ddvisibility + 6*polterdot*dvisibility &
        + (k**2*polter + 3*polterddot)*visibility)/k**2
