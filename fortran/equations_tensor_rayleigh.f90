    ! Rayleigh scattering terms of the tensor perturbation equations. This file is not compiled on its own: it is
    ! included (Fortran include) in the GaugeInterface module of equations.f90. Flat models only.
    !
    ! As for scalars (see equations_scalar_rayleigh.f90), the photon perturbations at observed frequency nu are
    ! X + sum_i (nu/nu_ref)^p_i X_i with p_i = 2i + 2 (i = 1, ..., EV%n_ray_tens), and the templates have
    !   X_i' = streaming(X_i) - opacity*C[X_i] - sum_{0 <= j < i} kappa_{p_i - p_j} C[X_j],     X_0 = X,
    ! where now C[X]_2 = X_2 - polter for temperature and E, and C[X]_l = X_l otherwise (all l for B). The shear only
    ! sources the primary, and the back-reaction of the templates on the metric is neglected: it changes the tensor
    ! spectra by a negligible amount.
    !
    ! Each template has temperature l = 2..lmaxt, then E and B l = 2..lmaxpolt, from
    ! EV%ray_tens_ix + (i - 1)*(EV%lmaxt - 1 + 2*(EV%lmaxpolt - 1)).
    !
    ! The procedures are not inlined so that the code generated for the other equations does not depend on them.

    pure subroutine RayleighTensorOffsets(EV, i, it, ie, ib)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTensorOffsets
    ! Multipole l of temperature, E and B of template i is at index it + l, ie + l and ib + l
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: i
    integer, intent(out) :: it, ie, ib

    it = EV%ray_tens_ix + (i - 1)*(EV%lmaxt - 1 + 2*(EV%lmaxpolt - 1)) - 2
    ie = it + EV%lmaxt - 1
    ib = ie + EV%lmaxpolt - 1

    end subroutine RayleighTensorOffsets

    subroutine RayleighTensorDerivs(EV, y, yprime, tau, a, opacity)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTensorDerivs
    ! Time derivatives of the templates
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(*), tau, a, opacity
    real(dl), intent(inout) :: yprime(*)
    real(dl) kappa(max_rayleigh_orders), cothxor, polter, rate
    integer i, j, l, it, ie, ib, jt, je, jb, lt, lp

    call EV%ThermoData%RayleighOpacities(tau, a, kappa)
    cothxor = 1._dl/tau
    lt = EV%lmaxt
    lp = EV%lmaxpolt
    do i = 1, EV%n_ray_tens
        call RayleighTensorOffsets(EV, i, it, ie, ib)

        ! Streaming and Thomson scattering, as for the primary
        polter = 0.1_dl*y(it + 2) + 9._dl/15._dl*y(ie + 2)
        yprime(it + 2) = -EV%denlkt(2, 2)*y(it + 3) - opacity*(y(it + 2) - polter)
        do l = 3, lt - 1
            yprime(it + l) = EV%denlkt(1, l)*y(it + l - 1) - EV%denlkt(2, l)*y(it + l + 1) - opacity*y(it + l)
        end do
        yprime(it + lt) = EV%k_buf*lt/(lt - 2._dl)*y(it + lt - 1) - ((lt + 3._dl)*cothxor + opacity)*y(it + lt)

        yprime(ie + 2) = -opacity*(y(ie + 2) - polter) + EV%denlkt(4, 2)*y(ib + 2) - EV%denlkt(3, 2)*y(ie + 3)
        yprime(ib + 2) = -EV%denlkt(3, 2)*y(ib + 3) - EV%denlkt(4, 2)*y(ie + 2) - opacity*y(ib + 2)
        do l = 3, lp - 1
            yprime(ie + l) = EV%denlkt(1, l)*y(ie + l - 1) - EV%denlkt(3, l)*y(ie + l + 1) &
                + EV%denlkt(4, l)*y(ib + l) - opacity*y(ie + l)
            yprime(ib + l) = EV%denlkt(1, l)*y(ib + l - 1) - EV%denlkt(3, l)*y(ib + l + 1) &
                - EV%denlkt(4, l)*y(ie + l) - opacity*y(ib + l)
        end do
        yprime(ie + lp) = EV%denlkt(1, lp)*y(ie + lp - 1) + EV%denlkt(4, lp)*y(ib + lp) - opacity*y(ie + lp)
        yprime(ib + lp) = EV%denlkt(1, lp)*y(ib + lp - 1) - EV%denlkt(4, lp)*y(ie + lp) - opacity*y(ib + lp)

        ! Rayleigh scattering of the primary (j = 0) and of lower-order templates
        do j = 0, i - 1
            if (j == 0) then
                rate = kappa(i)
                jt = EV%g_ix
                je = EV%E_ix
                jb = EV%B_ix
            else if (j < i - 1) then
                rate = kappa(i - j - 1) ! power p_i - p_j
                call RayleighTensorOffsets(EV, j, jt, je, jb)
            else
                cycle ! no power p = 2
            end if
            polter = 0.1_dl*y(jt + 2) + 9._dl/15._dl*y(je + 2)
            yprime(it + 2) = yprime(it + 2) - rate*(y(jt + 2) - polter)
            yprime(it + 3:it + lt) = yprime(it + 3:it + lt) - rate*y(jt + 3:jt + lt)
            yprime(ie + 2) = yprime(ie + 2) - rate*(y(je + 2) - polter)
            yprime(ie + 3:ie + lp) = yprime(ie + 3:ie + lp) - rate*y(je + 3:je + lp)
            yprime(ib + 2:ib + lp) = yprime(ib + 2:ib + lp) - rate*y(jb + 2:jb + lp)
        end do
    end do

    end subroutine RayleighTensorDerivs

    subroutine GetRayleighTensorSources(EV, sources, y, yprime, tau, opacity, dopacity, ddopacity, exptau, shear, &
        sinhxr, cothxor, prefac, polter, polterdot, polterddot)
    !GCC$ ATTRIBUTES NOINLINE :: GetRayleighTensorSources
    ! Line of sight sources of the templates, sources(3i-2:3i) for T, E and B. These are the order p_i terms of the
    ! primary source expressions, with the visibility, its derivatives, exp(-optical depth) and polarization source
    ! all series in frequency.
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(out) :: sources(:)
    real(dl), intent(in) :: y(*), yprime(*)
    real(dl), intent(in) :: tau, opacity, dopacity, ddopacity, exptau, shear, sinhxr, cothxor, prefac
    real(dl), intent(in) :: polter, polterdot, polterddot ! of the primary
    real(dl) a, adot, unused, adotoa, adotoadot, a_next, adot_next, step, CR, k, k2
    real(dl), dimension(max_rayleigh_orders) :: kappa, dkappa
    real(dl), dimension(0:max_rayleigh_orders) :: e, g, dg, ddg
    ! Series of the quadrupole, E_2 and polarization source (index 0 the primary)
    real(dl), dimension(0:EV%n_ray_tens) :: pig, pigdot, E2, E2dot, pol, poldot, polddot, gpol, gpoldot, dgpol
    real(dl), dimension(0:EV%n_ray_tens) :: E_series
    real(dl) piddot, E2ddot
    integer i, j, n, it, ie, ib, jt

    n = EV%n_ray_tens
    k = EV%k_buf
    k2 = EV%k2_buf
    CR = State%curvature_radius

    ! Time derivative of the expansion rate, only needed for that of the Rayleigh opacity
    step = 1e-4_dl*tau
    call EV%ThermoData%ExpansionValues(tau - step, a, adot, unused)
    call EV%ThermoData%ExpansionValues(min(tau + step, State%tau0), a_next, adot_next, unused)
    adotoadot = (adot_next/a_next - adot/a)/(min(tau + step, State%tau0) - tau + step)
    call EV%ThermoData%ExpansionValues(tau, a, adot, unused)
    adotoa = adot/a
    call EV%ThermoData%RayleighSeries(tau, a, adotoa, adotoadot, opacity, dopacity, ddopacity, exptau, &
        kappa, dkappa, e, g, dg, ddg)

    pol(0) = polter
    poldot(0) = polterdot
    polddot(0) = polterddot
    pig(0) = y(EV%g_ix + 2)
    pigdot(0) = yprime(EV%g_ix + 2)
    E2(0) = y(EV%E_ix + 2)
    E2dot(0) = yprime(EV%E_ix + 2)
    do i = 1, n
        call RayleighTensorOffsets(EV, i, it, ie, ib)
        pig(i) = y(it + 2)
        pigdot(i) = yprime(it + 2)
        E2(i) = y(ie + 2)
        E2dot(i) = yprime(ie + 2)
        pol(i) = 0.1_dl*pig(i) + 9._dl/15._dl*E2(i)
        poldot(i) = 0.1_dl*pigdot(i) + 9._dl/15._dl*E2dot(i)
        ! Second derivatives from the time derivatives of the template equations
        piddot = -EV%denlkt(2, 2)*yprime(it + 3) - dopacity*(pig(i) - pol(i)) - opacity*(pigdot(i) - poldot(i))
        E2ddot = -dopacity*(E2(i) - pol(i)) - opacity*(E2dot(i) - poldot(i)) + EV%denlkt(4, 2)*yprime(ib + 2) &
            - EV%denlkt(3, 2)*yprime(ie + 3)
        do j = 0, i - 1
            if (j == i - 1 .and. j > 0) cycle
            jt = merge(i, i - j - 1, j == 0)
            piddot = piddot - dkappa(jt)*(pig(j) - pol(j)) - kappa(jt)*(pigdot(j) - poldot(j))
            E2ddot = E2ddot - dkappa(jt)*(E2(j) - pol(j)) - kappa(jt)*(E2dot(j) - poldot(j))
        end do
        polddot(i) = 0.1_dl*piddot + 9._dl/15._dl*E2ddot
    end do

    gpol = RayleighSeriesMul(n, g(0:n), pol)
    gpoldot = RayleighSeriesMul(n, g(0:n), poldot)
    dgpol = RayleighSeriesMul(n, dg(0:n), pol)
    E_series = RayleighSeriesMul(n, ddg(0:n), pol) + 2*RayleighSeriesMul(n, dg(0:n), poldot) &
        + RayleighSeriesMul(n, g(0:n), polddot) + 4*cothxor*(dgpol + gpoldot) - gpol*(k2 - 6*cothxor**2)
    do i = 1, n
        sources(3*i - 2) = (shear*e(i) + (15._dl/8._dl)*gpol(i)/k)*CR/sinhxr**2/prefac
        sources(3*i - 1) = CR*15._dl/8._dl/k/prefac*E_series(i)
        sources(3*i) = 15._dl/4._dl*EV%q*CR/k/prefac*(2._dl*cothxor*gpol(i) + gpoldot(i) + dgpol(i))
    end do

    end subroutine GetRayleighTensorSources
