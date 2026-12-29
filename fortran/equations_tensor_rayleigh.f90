    ! Rayleigh scattering terms of the tensor perturbation equations. This file is not compiled on its own: it is
    ! included (Fortran include) in the GaugeInterface module of equations.f90. Flat models only.
    !
    ! As for scalars (see equations_scalar_rayleigh.f90), the photon perturbations at node frequency i are X + D_i
    ! (i = 1, ..., EV%n_ray_tens), with
    !   D_i' = streaming(D_i) - (opacity + kappa_i)*C[D_i] - kappa_i*C[X],
    ! where now C[X]_2 = X_2 - polter for temperature and E, and C[X]_l = X_l otherwise (all l for B). The shear only
    ! sources the primary.
    !
    ! Each D_i has temperature l = 2..lmaxt, then E and B l = 2..lmaxpolt, from
    ! EV%ray_tens_ix + (i - 1)*(EV%lmaxt - 1 + 2*(EV%lmaxpolt - 1)).
    !
    ! The procedures are not inlined so that the code generated for the other equations does not depend on them.

    pure subroutine RayleighTensorOffsets(EV, i, it, ie, ib)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTensorOffsets
    ! Multipole l of temperature, E and B of D_i is at index it + l, ie + l and ib + l
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: i
    integer, intent(out) :: it, ie, ib

    it = EV%ray_tens_ix + (i - 1)*(EV%lmaxt - 1 + 2*(EV%lmaxpolt - 1)) - 2
    ie = it + EV%lmaxt - 1
    ib = ie + EV%lmaxpolt - 1

    end subroutine RayleighTensorOffsets

    pure real(dl) function RayleighTensorAverageStress(EV, y) result(average)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTensorAverageStress
    ! Average change of the photon quadrupole over the CMB spectrum
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(*)
    integer i, it, ie, ib

    average = 0
    do i = 1, EV%n_ray_tens
        call RayleighTensorOffsets(EV, i, it, ie, ib)
        average = average + EV%ThermoData%Rayleigh%weights(i)*y(it + 2)
    end do

    end function RayleighTensorAverageStress

    subroutine RayleighTensorDerivs(EV, y, yprime, tau, opacity)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTensorDerivs
    ! Time derivatives of the change at each node frequency
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(*), tau, opacity
    real(dl), intent(inout) :: yprime(*)
    real(dl) kappa(max_rayleigh_nodes), cothxor, polter, polter_0, rate, total
    integer i, l, it, ie, ib, lt, lp

    call EV%ThermoData%RayleighOpacities(tau, kappa)
    cothxor = 1._dl/tau
    lt = EV%lmaxt
    lp = EV%lmaxpolt
    polter_0 = 0.1_dl*y(EV%g_ix + 2) + 9._dl/15._dl*y(EV%E_ix + 2)
    do i = 1, EV%n_ray_tens
        call RayleighTensorOffsets(EV, i, it, ie, ib)
        rate = kappa(i)
        total = opacity + rate

        polter = 0.1_dl*y(it + 2) + 9._dl/15._dl*y(ie + 2)
        yprime(it + 2) = -EV%denlkt(2, 2)*y(it + 3) - total*(y(it + 2) - polter) - rate*(y(EV%g_ix + 2) - polter_0)
        do l = 3, lt - 1
            yprime(it + l) = EV%denlkt(1, l)*y(it + l - 1) - EV%denlkt(2, l)*y(it + l + 1) - total*y(it + l)
        end do
        yprime(it + lt) = EV%k_buf*lt/(lt - 2._dl)*y(it + lt - 1) - ((lt + 3._dl)*cothxor + total)*y(it + lt)
        yprime(it + 3:it + lt) = yprime(it + 3:it + lt) - rate*y(EV%g_ix + 3:EV%g_ix + lt)

        yprime(ie + 2) = -total*(y(ie + 2) - polter) + EV%denlkt(4, 2)*y(ib + 2) - EV%denlkt(3, 2)*y(ie + 3) &
            - rate*(y(EV%E_ix + 2) - polter_0)
        yprime(ib + 2) = -EV%denlkt(3, 2)*y(ib + 3) - EV%denlkt(4, 2)*y(ie + 2) - total*y(ib + 2)
        do l = 3, lp - 1
            yprime(ie + l) = EV%denlkt(1, l)*y(ie + l - 1) - EV%denlkt(3, l)*y(ie + l + 1) &
                + EV%denlkt(4, l)*y(ib + l) - total*y(ie + l)
            yprime(ib + l) = EV%denlkt(1, l)*y(ib + l - 1) - EV%denlkt(3, l)*y(ib + l + 1) &
                - EV%denlkt(4, l)*y(ie + l) - total*y(ib + l)
        end do
        yprime(ie + lp) = EV%denlkt(1, lp)*y(ie + lp - 1) + EV%denlkt(4, lp)*y(ib + lp) - total*y(ie + lp)
        yprime(ib + lp) = EV%denlkt(1, lp)*y(ib + lp - 1) - EV%denlkt(4, lp)*y(ie + lp) - total*y(ib + lp)
        yprime(ie + 3:ie + lp) = yprime(ie + 3:ie + lp) - rate*y(EV%E_ix + 3:EV%E_ix + lp)
        yprime(ib + 2:ib + lp) = yprime(ib + 2:ib + lp) - rate*y(EV%B_ix + 2:EV%B_ix + lp)
    end do

    end subroutine RayleighTensorDerivs

    subroutine GetRayleighTensorSources(EV, sources, y, yprime, tau, opacity, dopacity, ddopacity, exptau, shear, &
        sinhxr, cothxor, prefac, polter, polterdot, polterddot)
    !GCC$ ATTRIBUTES NOINLINE :: GetRayleighTensorSources
    ! Line of sight sources of the change at each node frequency, sources(3i-2:3i) for T, E and B. These are the primary
    ! source expressions with the visibility and polarization source at that frequency, minus the primary sources.
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(out) :: sources(:)
    real(dl), intent(in) :: y(*), yprime(*)
    real(dl), intent(in) :: tau, opacity, dopacity, ddopacity, exptau, shear, sinhxr, cothxor, prefac
    real(dl), intent(in) :: polter, polterdot, polterddot ! of the primary
    real(dl) CR, k, total, dtotal
    real(dl), dimension(max_rayleigh_nodes) :: kappa, dkappa
    real(dl), dimension(0:max_rayleigh_nodes) :: e, g, dg, ddg
    real(dl) pol, poldot, polddot, piddot, E2ddot, gpol, dgpol, ddgpol ! changes from the primary
    integer i, it, ie, ib

    k = EV%k_buf
    CR = State%curvature_radius
    call EV%ThermoData%RayleighVisibility(tau, opacity, dopacity, ddopacity, exptau, kappa, dkappa, e, g, dg, ddg)

    do i = 1, EV%n_ray_tens
        call RayleighTensorOffsets(EV, i, it, ie, ib)
        total = opacity + kappa(i)
        dtotal = dopacity + dkappa(i)
        pol = 0.1_dl*y(it + 2) + 9._dl/15._dl*y(ie + 2)
        poldot = 0.1_dl*yprime(it + 2) + 9._dl/15._dl*yprime(ie + 2)
        ! Second derivatives from the time derivatives of the equations for D_i
        piddot = -EV%denlkt(2, 2)*yprime(it + 3) - dtotal*(y(it + 2) - pol) - total*(yprime(it + 2) - poldot) &
            - dkappa(i)*(y(EV%g_ix + 2) - polter) - kappa(i)*(yprime(EV%g_ix + 2) - polterdot)
        E2ddot = EV%denlkt(4, 2)*yprime(ib + 2) - EV%denlkt(3, 2)*yprime(ie + 3) &
            - dtotal*(y(ie + 2) - pol) - total*(yprime(ie + 2) - poldot) &
            - dkappa(i)*(y(EV%E_ix + 2) - polter) - kappa(i)*(yprime(EV%E_ix + 2) - polterdot)
        polddot = 0.1_dl*piddot + 9._dl/15._dl*E2ddot

        ! Visibility times polarization source, and its time derivatives
        gpol = (g(i) - g(0))*polter + g(i)*pol
        dgpol = (dg(i) - dg(0))*polter + dg(i)*pol + (g(i) - g(0))*polterdot + g(i)*poldot
        ddgpol = (ddg(i) - ddg(0))*polter + ddg(i)*pol + 2*((dg(i) - dg(0))*polterdot + dg(i)*poldot) &
            + (g(i) - g(0))*polterddot + g(i)*polddot
        sources(3*i - 2) = (shear*(e(i) - e(0)) + (15._dl/8._dl)*gpol/k)*CR/sinhxr**2/prefac
        sources(3*i - 1) = CR*15._dl/8._dl/k/prefac*(ddgpol + 4*cothxor*dgpol - gpol*(EV%k2_buf - 6*cothxor**2))
        sources(3*i) = 15._dl/4._dl*EV%q*CR/k/prefac*(2._dl*cothxor*gpol + dgpol)
    end do

    end subroutine GetRayleighTensorSources
