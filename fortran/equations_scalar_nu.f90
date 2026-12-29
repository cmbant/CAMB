    ! Hierarchy modes, photon sources and massive neutrino integrals for the scalar perturbation equations of W modes (see
    ! equations_scalar.f90).
    ! This file is not compiled on its own: it is included (Fortran include) as internal procedures of routines
    ! that define the integer parameter W, the number of modes; y(m, i) is variable i of mode m.

    subroutine HierarchyTail(nmode, all_modes, kv, scatter, coupling, y, yprime)
    ! Effect of the multipoles l > 3 on l = 3, from nmode damped modes u_j. y(:, 0) is l = 3 and is followed by the real and
    ! imaginary parts of each u_j. all_modes is tail_modes_T or tail_modes_E (see equations.f90).
    integer, intent(in) :: nmode
    real(dl), intent(in) :: all_modes(4, *), kv(W), scatter, coupling(W)
    real(dl), intent(in) :: y(W, 0:2*nmode)
    real(dl), intent(inout) :: yprime(W, 0:2*nmode)
    real(dl) :: sum_u(W), kv_y0(W), damp(W), freq(W), u_re(W), u_im(W)
    integer j

    sum_u = 0
    kv_y0 = kv*y(:, 0)
    associate(modes => all_modes(:, nmode*(nmode - 1)/2:(nmode + 2)*(nmode - 1)/2))
        do j = 1, nmode
            u_re = y(:, 2*j - 1)
            u_im = y(:, 2*j)
            sum_u = sum_u + u_re
            damp = kv*modes(1, j) - scatter
            freq = kv*modes(2, j)
            yprime(:, 2*j - 1) = damp*u_re - freq*u_im + modes(3, j)*kv_y0
            yprime(:, 2*j) = damp*u_im + freq*u_re + modes(4, j)*kv_y0
        end do
    end associate
    yprime(:, 0) = yprime(:, 0) - coupling*sum_u

    end subroutine HierarchyTail

    subroutine PhotonSources(k, Kf2, phidot, potential, velocity, velocitydot, metric_polterddot, clxg, qgdot, &
        pig, pigdot, octgdot, E, Edot, opacity, dopacity, visibility, dvisibility, ddvisibility, exptau, &
        polter, polterdot, polterddot, source_T, source_E)
    ! Line of sight sources for the CMB temperature and E polarization (without the factor of 1/(distance*k)**2), for photons
    ! with the given perturbations and opacity. The arguments up to metric_polterddot are the same for all frequencies.
    real(dl), intent(in), dimension(W) :: k, Kf2, phidot, potential, velocity, velocitydot, metric_polterddot
    real(dl), intent(in), dimension(W) :: clxg, qgdot, pig, pigdot, octgdot
    real(dl), intent(in) :: E(W, 2:3), Edot(W, 2:3)
    real(dl), intent(in) :: opacity, dopacity, visibility, dvisibility, ddvisibility, exptau
    real(dl), intent(out), dimension(W) :: polter, polterdot, polterddot, source_T, source_E
    real(dl), dimension(W) :: ISW, monopole_source, doppler, quadrupole_source

    ! quadrupole source derivatives; polter = pi_g/10 + 3/5 E_2
    polter = pig/10 + 9._dl/15*E(:, 2)
    polterdot = (1.0d0/10.0d0)*pigdot + (3.0d0/5.0d0)*Edot(:, 2)
    polterddot = metric_polterddot - 3.0d0/ &
        50.0d0*k*octgdot*Kf2 + (1.0d0/25.0d0)*k*qgdot - 1.0d0/5.0d0 &
        *k*Kf2*Edot(:, 3) + (-1.0d0/10.0d0*pig + (7.0d0/10.0d0)* &
        polter - 3.0d0/5.0d0*E(:, 2))*dopacity + (-1.0d0/10.0d0*pigdot &
        + (7.0d0/10.0d0)*polterdot - 3.0d0/5.0d0*Edot(:, 2))*opacity
    ! Temperature source terms, after integrating by parts in conformal time

    ! 2phi' term (\phi' + \psi' in Newtonian gauge), phi is the Weyl potential
    ISW = 2*phidot*exptau
    monopole_source = (potential + clxg/4)*visibility
    doppler = (velocity*dvisibility + velocitydot*visibility)/k
    quadrupole_source = (5.0d0/8.0d0)*(3*polter*ddvisibility + 6*polterdot*dvisibility &
        + (k**2*polter + 3*polterddot)*visibility)/k**2

    source_T = ISW + doppler + monopole_source + quadrupole_source
    source_E = visibility*polter*(15._dl/8._dl)

    end subroutine PhotonSources

    subroutine MassiveNuVars(EV, y, a, grho, gpres, dgrho, dgq, wnu_arr)
    implicit none
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(W, *), a
    real(dl), intent(inout) :: grho, gpres, dgrho(W), dgq(W)
    real(dl), intent(out) :: wnu_arr(max_nu)
    ! grho = a^2 kappa rho
    ! gpres = a^2 kappa p
    ! dgrho = a^2 kappa \delta\rho
    ! dgp = a^2 kappa \delta p
    ! dgq = a^2 kappa q (heat flux)
    ! wnu_arr = equation of state of each eigenstate
    integer nu_i
    real(dl) grhormass_t, rhonu, grhonu_t, gpnu_t, pnu
    real(dl), dimension(W) :: qnu, clxnu

    do nu_i = 1, CP%Nu_mass_eigenstates
        grhormass_t = State%grhormass(nu_i)/a**2

        ! Get density and pressure as ratio to massless neutrinos.
        call ThermalNuBackground%rho_P(a*State%nu_masses(nu_i), rhonu, pnu)

        if (EV%nu_fluid(nu_i)) then
            clxnu = y(:, EV%nu_ix(nu_i))
            qnu = y(:, EV%nu_ix(nu_i) + 2)
        else
            ! Integrate over q
            call Nu_Integrate_L01(EV, y, a, nu_i, clxnu, qnu)
            ! clxnu_here = rhonu*clxnu, qnu_here = qnu*rhonu
            qnu = qnu/rhonu
            clxnu = clxnu/rhonu
        end if

        grhonu_t = grhormass_t*rhonu
        gpnu_t = grhormass_t*pnu

        grho = grho + grhonu_t
        gpres = gpres + gpnu_t
        dgrho = dgrho + grhonu_t*clxnu
        dgq = dgq + grhonu_t*qnu

        wnu_arr(nu_i) = pnu/rhonu
    end do

    end subroutine MassiveNuVars

    subroutine Nu_Integrate_L01(EV, y, a, nu_i, drhonu, fnu)
    type(EvolutionVars), intent(in) :: EV
    !  Compute the perturbations of density and energy flux
    !  of one eigenstate of massive neutrinos, in units of the mean
    !  density of one eigenstate of massless neutrinos, by integrating over
    !  momentum.
    integer, intent(in) :: nu_i
    real(dl), intent(in) :: a, y(W, *)
    real(dl), intent(out) :: drhonu(W), fnu(W)
    real(dl) tmp(W), am, aq, pert_scale, mass
    integer iq, ind

    ! q is the comoving momentum in units of k_B*T_nu0/c.

    drhonu = 0
    fnu = 0
    mass = State%nu_masses(nu_i)
    am = a*mass
    ind = EV%nu_ix(nu_i)
    associate(nu_q => State%NuPerturbations%nu_q, nu_int_kernel => State%NuPerturbations%nu_int_kernel)
        do iq = 1, EV%nq(nu_i)
            aq = am/nu_q(iq)
            drhonu = drhonu + nu_int_kernel(iq)*y(:, ind)*sqrt(1._dl + aq*aq)
            fnu = fnu + nu_int_kernel(iq)*y(:, ind + 1)
            ind = ind + EV%lmaxnu_tau(nu_i) + 1
        end do
        ind = EV%nu_pert_ix
        do iq = EV%nq(nu_i) + 1, State%NuPerturbations%nqmax
            ! Get the rest from perturbatively relativistic expansion
            aq = am/nu_q(iq)
            pert_scale = (mass/nu_q(iq))**2/2
            tmp = nu_int_kernel(iq)*(y(:, EV%r_ix) + pert_scale*y(:, ind))
            drhonu = drhonu + tmp*sqrt(1._dl + aq*aq)
            fnu = fnu + nu_int_kernel(iq)*(y(:, EV%r_ix + 1) + pert_scale*y(:, ind + 1))
        end do
    end associate

    end subroutine Nu_Integrate_L01

    subroutine MassiveNuVarsOut(EV, y, yprime, a, adotoa, dgpi, dgpi_diff, pidot_sum, clxnu_all)
    implicit none
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(W, *), yprime(W, *), a, adotoa
    real(dl), intent(inout), dimension(W) :: dgpi, dgpi_diff, pidot_sum
    real(dl), intent(out), optional :: clxnu_all(W)
    ! dgpi = a^2 kappa pi (anisotropic stress)
    ! dgpi_diff = a^2 kappa (3*p -rho)*pi
    ! clxnu_all = total density perturbation of the massive neutrinos (only calculated if present)

    integer nu_i
    real(dl) grhormass_t, rhonu, pnu, rhonudot
    real(dl) grhonu_t, gpnu_t, grhonu
    real(dl), dimension(W) :: pinudot, clxnu, qnu, pinu, dgrhonu

    grhonu = 0
    dgrhonu = 0
    do nu_i = 1, CP%Nu_mass_eigenstates
        grhormass_t = State%grhormass(nu_i)/a**2

        ! Get density and pressure as ratio to massless neutrinos.
        call ThermalNuBackground%rho_P(a*State%nu_masses(nu_i), rhonu, pnu)

        if (EV%nu_fluid(nu_i)) then
            clxnu = y(:, EV%nu_ix(nu_i))
            pinu = y(:, EV%nu_ix(nu_i) + 3)
            pinudot = yprime(:, EV%nu_ix(nu_i) + 3)
        else
            ! Integrate over q
            call Nu_pinudot(EV, y, yprime, a, adotoa, nu_i, pinu, pinudot)
            if (present(clxnu_all)) then
                call Nu_Integrate_L01(EV, y, a, nu_i, clxnu, qnu)
                ! clxnu_here = rhonu*clxnu
                clxnu = clxnu/rhonu
            end if
            pinu = pinu/rhonu
            rhonudot = ThermalNuBackground%drho(a*State%nu_masses(nu_i), adotoa)
            pinudot = pinudot/rhonu - rhonudot/rhonu*pinu
        end if

        grhonu_t = grhormass_t*rhonu
        gpnu_t = grhormass_t*pnu

        grhonu = grhonu + grhonu_t

        if (present(clxnu_all)) dgrhonu = dgrhonu + grhonu_t*clxnu
        dgpi = dgpi + grhonu_t*pinu
        dgpi_diff = dgpi_diff + pinu*(3*gpnu_t - grhonu_t)
        pidot_sum = pidot_sum + grhonu_t*pinudot
    end do
    if (present(clxnu_all)) clxnu_all = dgrhonu/grhonu

    end subroutine MassiveNuVarsOut

    subroutine Nu_Integrate_L012(EV, y, a, nu_i, drhonu, fnu, dpnu, pinu)
    type(EvolutionVars), intent(in) :: EV
    !  Compute the perturbations of density and energy flux
    !  of one eigenstate of massive neutrinos, in units of the mean
    !  density of one eigenstate of massless neutrinos, by integrating over
    !  momentum.
    integer, intent(in) :: nu_i
    real(dl), intent(in) :: a, y(W, *)
    real(dl), intent(out), dimension(W) :: drhonu, fnu, dpnu, pinu
    real(dl) tmp(W), am, aq, v, pert_scale
    integer iq, ind

    ! q is the comoving momentum in units of k_B*T_nu0/c.

    drhonu = 0
    fnu = 0
    dpnu = 0
    pinu = 0
    am = a*State%nu_masses(nu_i)
    ind = EV%nu_ix(nu_i)
    associate(nu_q => State%NuPerturbations%nu_q, nu_int_kernel => State%NuPerturbations%nu_int_kernel)
        do iq = 1, EV%nq(nu_i)
            aq = am/nu_q(iq)
            v = 1._dl/sqrt(1._dl + aq*aq)
            drhonu = drhonu + nu_int_kernel(iq)*y(:, ind)/v
            fnu = fnu + nu_int_kernel(iq)*y(:, ind + 1)
            dpnu = dpnu + nu_int_kernel(iq)*y(:, ind)*v
            pinu = pinu + nu_int_kernel(iq)*y(:, ind + 2)*v
            ind = ind + EV%lmaxnu_tau(nu_i) + 1
        end do
        ind = EV%nu_pert_ix
        do iq = EV%nq(nu_i) + 1, State%NuPerturbations%nqmax
            ! Get the rest from perturbatively relativistic expansion
            aq = am/nu_q(iq)
            v = 1._dl/sqrt(1._dl + aq*aq)
            pert_scale = (State%nu_masses(nu_i)/nu_q(iq))**2/2
            tmp = nu_int_kernel(iq)*(y(:, EV%r_ix) + pert_scale*y(:, ind))
            drhonu = drhonu + tmp/v
            fnu = fnu + nu_int_kernel(iq)*(y(:, EV%r_ix + 1) + pert_scale*y(:, ind + 1))
            dpnu = dpnu + tmp*v
            pinu = pinu + nu_int_kernel(iq)*(y(:, EV%r_ix + 2) + pert_scale*y(:, ind + 2))*v
        end do
    end associate
    dpnu = dpnu/3

    end subroutine Nu_Integrate_L012

    subroutine Nu_pinudot(EV, y, ydot, a, adotoa, nu_i, pinu, pinudot)
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: nu_i
    real(dl), intent(in) :: a, adotoa, y(W, *), ydot(W, *)
    real(dl), intent(out) :: pinu(W), pinudot(W)

    !  Compute the shear perturbation of one eigenstate of massive neutrinos and its time derivative
    !  (excluding that of the mean density), in units of the mean density of one eigenstate of massless neutrinos.
    real(dl) aq, q, v, aqdot, vdot
    real(dl), dimension(W) :: psi2, psi2dot
    real(dl) am, pert_scale
    integer iq, ind

    ! q is the comoving momentum in units of k_B*T_nu0/c.
    pinu = 0._dl
    pinudot = 0._dl
    ind = EV%nu_ix(nu_i) + 2
    am = a*State%nu_masses(nu_i)
    do iq = 1, EV%nq(nu_i)
        q = State%NuPerturbations%nu_q(iq)
        aq = am/q
        aqdot = aq*adotoa
        v = 1._dl/sqrt(1._dl + aq*aq)
        vdot = -aq*aqdot/(1._dl + aq*aq)**1.5d0
        pinu = pinu + State%NuPerturbations%nu_int_kernel(iq)*y(:, ind)*v
        pinudot = pinudot + State%NuPerturbations%nu_int_kernel(iq)*(ydot(:, ind)*v + y(:, ind)*vdot)
        ind = ind + EV%lmaxnu_tau(nu_i) + 1
    end do
    ind = EV%nu_pert_ix + 2
    do iq = EV%nq(nu_i) + 1, State%NuPerturbations%nqmax
        q = State%NuPerturbations%nu_q(iq)
        aq = am/q
        aqdot = aq*adotoa
        pert_scale = (State%nu_masses(nu_i)/q)**2/2
        v = 1._dl/sqrt(1._dl + aq*aq)
        vdot = -aq*aqdot/(1._dl + aq*aq)**1.5d0
        psi2dot = ydot(:, EV%r_ix + 2) + pert_scale*ydot(:, ind)
        psi2 = y(:, EV%r_ix + 2) + pert_scale*y(:, ind)
        pinu = pinu + State%NuPerturbations%nu_int_kernel(iq)*psi2*v
        pinudot = pinudot + State%NuPerturbations%nu_int_kernel(iq)*(psi2dot*v + psi2*vdot)
    end do

    end subroutine Nu_pinudot
