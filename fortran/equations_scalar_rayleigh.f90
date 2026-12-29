    ! Rayleigh scattering terms of the scalar perturbation equations of W modes (see equations_scalar.f90).
    ! This file is not compiled on its own: it is included (Fortran include) as internal procedures of routines
    ! that define the integer parameter W, the number of modes; y(m, i) is variable i of mode m.
    !
    ! The photon perturbations at node frequency i (see Rayleigh.f90; i = 1, ..., EV%n_ray) are X + D_i. X is the primary,
    ! the low-frequency limit with Thomson scattering only, and is evolved as without Rayleigh scattering. The change D_i
    ! has the variables of the photon hierarchy, including the damped modes for l > 3, in the same order: from
    ! EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol), temperature l = 0..lmaxg followed by polarization l = 2..lmaxgpol.
    ! Flat models only.
    !
    ! Writing C[X] for the collision terms (C[X]_0 = 0, C[X]_1 = q - 4/3 v_b for the primary and q for D_i,
    ! C[X]_2 = pi - polter, C[X]_l = X_l otherwise, and similarly for E), and kappa_i for the Rayleigh opacity, the
    ! difference of the Boltzmann equations with total opacity (opacity + kappa_i) and opacity is
    !   D_i' = streaming(D_i) - (opacity + kappa_i)*C[D_i] - kappa_i*C[X].
    ! The metric and baryon velocity only appear through C[X].
    !
    ! The average of a photon perturbation over the CMB spectrum is X + sum_i weights(i) D_i.
    !
    ! The procedures are not inlined so that the code generated for the other equations does not depend on them
    ! (otherwise, with -ffast-math, results change by rounding errors even without Rayleigh scattering).

    subroutine RayleighAverage(EV, y, offset, weights, average)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighAverage
    ! Average change over the CMB spectrum, sum_i weights(i)*D_i, for the variable at this offset in each D_i
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(W, *), weights(*)
    integer, intent(in) :: offset
    real(dl), intent(out) :: average(W)
    integer i

    average = 0
    do i = 1, EV%n_ray
        average = average + weights(i)*y(:, EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol) + offset)
    end do

    end subroutine RayleighAverage

    subroutine RayleighDerivs(EV, ay, ayprime, k, denlk, denlk2, polfack, Kf, opacity, kappa, qg, vb, pig, E2)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighDerivs
    ! Time derivatives of the change at each node frequency
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: ay(W, *)
    real(dl), intent(inout) :: ayprime(W, *)
    real(dl), intent(in) :: k(W)
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, polfack, Kf
    real(dl), intent(in) :: opacity, kappa(*)
    real(dl), intent(in), dimension(W) :: qg, vb, pig, E2 ! of the primary
    real(dl), dimension(W) :: polter, polter_0
    real(dl) total, rate
    integer i, l, ix, ie

    polter_0 = pig/10 + 9._dl/15*E2
    do i = 1, EV%n_ray
        ix = EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol) ! temperature l is at ix + l
        ie = ix + EV%lmaxg - 1 ! polarization l is at ie + l
        rate = kappa(i)
        total = opacity + rate

        polter = ay(:, ix + 2)/10 + 9._dl/15*ay(:, ie + 2)
        ayprime(:, ix) = -k*ay(:, ix + 1)
        ayprime(:, ix + 1) = denlk(:, 1)*ay(:, ix) - denlk2(:, 1)*ay(:, ix + 2) - total*ay(:, ix + 1) &
            - rate*(qg - 4._dl/3*vb)
        ayprime(:, ix + 2) = denlk(:, 2)*ay(:, ix + 1) - denlk2(:, 2)*ay(:, ix + 3) &
            - total*(ay(:, ix + 2) - polter) - rate*(pig - polter_0)
        ayprime(:, ix + 3) = denlk(:, 3)*ay(:, ix + 2) - total*ay(:, ix + 3)
        call HierarchyTail(EV%tail_g, tail_modes_T, k, total, denlk2(:, 3), ay(1, ix + 3), ayprime(1, ix + 3))
        ayprime(:, ie + 2) = -total*(ay(:, ie + 2) - polter) - k/3._dl*Kf(:, 2)*ay(:, ie + 3) - rate*(E2 - polter_0)
        ayprime(:, ie + 3) = denlk(:, 3)*ay(:, ie + 2) - total*ay(:, ie + 3)
        call HierarchyTail(EV%tail_pol, tail_modes_E, k, total, polfack(:, 3), ay(1, ie + 3), ayprime(1, ie + 3))
        do l = 3, EV%lmaxg
            ayprime(:, ix + l) = ayprime(:, ix + l) - rate*ay(:, EV%g_ix + l)
        end do
        do l = 3, EV%lmaxgpol
            ayprime(:, ie + l) = ayprime(:, ie + l) - rate*ay(:, EV%polind + l)
        end do
    end do

    end subroutine RayleighDerivs

    subroutine RayleighBaryonForce(EV, ay, opacity, kappa, weights, qg, vb, force)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighBaryonForce
    ! Rayleigh terms of the collision part of the average photon momentum, q + sum_i weights(i) q_i, so that the baryon
    ! velocity derivative has an extra -photbar*force and momentum is exactly conserved
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: ay(W, *)
    real(dl), intent(in) :: opacity, kappa(*), weights(*)
    real(dl), intent(in), dimension(W) :: qg, vb ! of the primary
    real(dl), intent(out) :: force(W)
    integer i

    force = 0
    do i = 1, EV%n_ray
        force = force + weights(i)*(kappa(i)*(4._dl/3*vb - qg) &
            - (opacity + kappa(i))*ay(:, EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol) + 1))
    end do

    end subroutine RayleighBaryonForce

    subroutine GetRayleighSources(EV, num, sources, ay, ayprime, k, k2, denlk, denlk2, Kf, opacity, dopacity, &
        kappa, dkappa, e, g, dg, ddg, phidot, etak, phi, sigma, vb, sigmadot, vbdot, clxg, pig, pigdot, E2, E2dot, &
        polter, polterdot, polterddot, E_fac)
    !GCC$ ATTRIBUTES NOINLINE :: GetRayleighSources
    ! Line of sight sources of the change at each node frequency, sources(m, 2i-1) for temperature and sources(m, 2i) for
    ! E. These are the primary source expressions using the photon perturbations and visibility at that frequency, minus
    ! the primary sources.
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: num ! number of nodes (which are only evolved after tight coupling)
    real(dl), intent(out) :: sources(W, 2*num)
    real(dl), intent(in) :: ay(W, *), ayprime(W, *)
    real(dl), intent(in), dimension(W) :: k, k2
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, Kf
    real(dl), intent(in) :: opacity, dopacity, kappa(*), dkappa(*)
    ! exp(-optical depth), visibility and its derivatives, index 0 for Thomson scattering only
    real(dl), intent(in), dimension(0:num) :: e, g, dg, ddg
    ! Primary quantities: metric and baryon terms, photons and polarization source
    real(dl), intent(in), dimension(W) :: phidot, etak, phi, sigma, vb, sigmadot, vbdot, clxg, pig, pigdot, E2, &
        E2dot, polter, polterdot, polterddot
    real(dl), intent(in) :: E_fac(W) ! factor multiplying visibility*polter for the E source
    ! Changes of the monopole source and of the polarization source and its derivatives
    real(dl), dimension(W) :: mono, pol, poldot, polddot, piddot, E2ddot
    real(dl) total, dtotal
    integer i, ix, ie

    mono = 0
    pol = 0
    poldot = 0
    polddot = 0
    do i = 1, num
        if (EV%n_ray > 0) then
            ix = EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol)
            ie = ix + EV%lmaxg - 1
            total = opacity + kappa(i)
            dtotal = dopacity + dkappa(i)
            mono = ay(:, ix)/4
            pol = ay(:, ix + 2)/10 + 9._dl/15*ay(:, ie + 2)
            poldot = ayprime(:, ix + 2)/10 + 9._dl/15*ayprime(:, ie + 2)
            ! Second derivatives from the time derivatives of the equations for D_i
            piddot = denlk(:, 2)*ayprime(:, ix + 1) - denlk2(:, 2)*ayprime(:, ix + 3) &
                - dtotal*(ay(:, ix + 2) - pol) - total*(ayprime(:, ix + 2) - poldot) &
                - dkappa(i)*(pig - polter) - kappa(i)*(pigdot - polterdot)
            E2ddot = -k/3._dl*Kf(:, 2)*ayprime(:, ie + 3) &
                - dtotal*(ay(:, ie + 2) - pol) - total*(ayprime(:, ie + 2) - poldot) &
                - dkappa(i)*(E2 - polter) - kappa(i)*(E2dot - polterdot)
            polddot = piddot/10 + 9._dl/15*E2ddot
        end if

        ! Changes in visibility multiply the primary perturbations; Kf(:, 1) = 1 as flat
        sources(:, 2*i - 1) = 2*phidot*(e(i) - e(0)) &
            + (g(i) - g(0))*(clxg/4 - etak/k + 2*phi) + g(i)*mono &
            + ((sigma + vb)*(dg(i) - dg(0)) + (sigmadot + vbdot)*(g(i) - g(0)))/k &
            + (5._dl/8)*(3*((ddg(i) - ddg(0))*polter + ddg(i)*pol) &
            + 6*((dg(i) - dg(0))*polterdot + dg(i)*poldot) &
            + (g(i) - g(0))*(k2*polter + 3*polterddot) + g(i)*(k2*pol + 3*polddot))/k2
        sources(:, 2*i) = ((g(i) - g(0))*polter + g(i)*pol)*E_fac
    end do

    end subroutine GetRayleighSources
