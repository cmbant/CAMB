    ! Rayleigh scattering terms of the scalar perturbation equations of W modes (see equations_scalar.f90).
    ! This file is not compiled on its own: it is included (Fortran include) as internal procedures of routines
    ! that define the integer parameter W, the number of modes; y(m, i) is variable i of mode m.
    !
    ! The photon perturbations at observed frequency nu are X + sum_i (nu/nu_ref)^p_i X_i, with p_i = 2i + 2
    ! (i = 1, ..., EV%n_ray). X is the primary, the low-frequency limit with Thomson scattering only, and is evolved
    ! as without Rayleigh scattering. Each template X_i has the variables of the photon hierarchy, including the
    ! damped modes for l > 3, in the same order: from EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol), temperature
    ! l = 0..lmaxg followed by polarization l = 2..lmaxgpol. Flat models only.
    !
    ! Writing C[X] for the Thomson collision terms (C[X]_0 = 0, C[X]_1 = q - 4/3 v_b for the primary and q_i for
    ! templates, C[X]_2 = pi - polter, C[X]_l = X_l otherwise, and similarly for E), and kappa_p for the Rayleigh
    ! opacity of power p,
    !   X_i' = streaming(X_i) - opacity*C[X_i] - sum_{0 <= j < i} kappa_{p_i - p_j} C[X_j],     X_0 = X.
    ! There are no metric or baryon velocity terms in X_i except through C[X].
    !
    ! The procedures are not inlined so that the code generated for the other equations does not depend on them
    ! (otherwise, with -ffast-math, results change by rounding errors even without Rayleigh scattering).

    subroutine RayleighMomentSum(EV, y, offset, moments, total)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighMomentSum
    ! sum_i moments(i)*X_i over the templates, for the variable at this offset in each template
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: y(W, *), moments(*)
    integer, intent(in) :: offset
    real(dl), intent(out) :: total(W)
    integer i

    total = 0
    do i = 1, EV%n_ray
        total = total + moments(i)*y(:, EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol) + offset)
    end do

    end subroutine RayleighMomentSum

    subroutine RayleighDerivs(EV, ay, ayprime, k, denlk, denlk2, polfack, Kf, opacity, kappa, qg, vb, pig, E2)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighDerivs
    ! Time derivatives of the templates
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: ay(W, *)
    real(dl), intent(inout) :: ayprime(W, *)
    real(dl), intent(in) :: k(W)
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, polfack, Kf
    real(dl), intent(in) :: opacity, kappa(*)
    real(dl), intent(in), dimension(W) :: qg, vb, pig, E2 ! of the primary
    real(dl), dimension(W) :: polter, C1, C2, CE2
    real(dl) rate
    integer i, j, l, nvar, ix, ie, jx, je

    nvar = EV%lmaxg + EV%lmaxgpol
    do i = 1, EV%n_ray
        ix = EV%ray_ix + (i - 1)*nvar ! temperature l is at ix + l
        ie = ix + EV%lmaxg - 1 ! polarization l is at ie + l

        ! Streaming and Thomson scattering, as for the primary
        polter = ay(:, ix + 2)/10 + 9._dl/15*ay(:, ie + 2)
        ayprime(:, ix) = -k*ay(:, ix + 1)
        ayprime(:, ix + 1) = denlk(:, 1)*ay(:, ix) - denlk2(:, 1)*ay(:, ix + 2) - opacity*ay(:, ix + 1)
        ayprime(:, ix + 2) = denlk(:, 2)*ay(:, ix + 1) - denlk2(:, 2)*ay(:, ix + 3) &
            - opacity*(ay(:, ix + 2) - polter)
        ayprime(:, ix + 3) = denlk(:, 3)*ay(:, ix + 2) - opacity*ay(:, ix + 3)
        call HierarchyTail(EV%tail_g, tail_modes_T, k, opacity, denlk2(:, 3), ay(1, ix + 3), ayprime(1, ix + 3))
        ayprime(:, ie + 2) = -opacity*(ay(:, ie + 2) - polter) - k/3._dl*Kf(:, 2)*ay(:, ie + 3)
        ayprime(:, ie + 3) = denlk(:, 3)*ay(:, ie + 2) - opacity*ay(:, ie + 3)
        call HierarchyTail(EV%tail_pol, tail_modes_E, k, opacity, polfack(:, 3), ay(1, ie + 3), ayprime(1, ie + 3))

        ! Rayleigh scattering of the primary (j = 0) and of lower-order templates
        do j = 0, i - 1
            if (j == 0) then
                rate = kappa(i)
                jx = EV%g_ix
                je = EV%polind
                C1 = qg - 4._dl/3*vb
                C2 = pig
                CE2 = E2
            else if (j < i - 1) then
                rate = kappa(i - j - 1) ! power p_i - p_j
                jx = EV%ray_ix + (j - 1)*nvar
                je = jx + EV%lmaxg - 1
                C1 = ay(:, jx + 1)
                C2 = ay(:, jx + 2)
                CE2 = ay(:, je + 2)
            else
                cycle ! no power p = 2
            end if
            polter = C2/10 + 9._dl/15*CE2
            ayprime(:, ix + 1) = ayprime(:, ix + 1) - rate*C1
            ayprime(:, ix + 2) = ayprime(:, ix + 2) - rate*(C2 - polter)
            do l = 3, EV%lmaxg
                ayprime(:, ix + l) = ayprime(:, ix + l) - rate*ay(:, jx + l)
            end do
            ayprime(:, ie + 2) = ayprime(:, ie + 2) - rate*(CE2 - polter)
            do l = 3, EV%lmaxgpol
                ayprime(:, ie + l) = ayprime(:, ie + l) - rate*ay(:, je + l)
            end do
        end do
    end do

    end subroutine RayleighDerivs

    subroutine RayleighBaryonForce(EV, ay, opacity, kappa, moments, qg, vb, force)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighBaryonForce
    ! Rayleigh terms of the collision part of the total photon momentum, q + sum_i moments(i) q_i, so that the baryon
    ! velocity derivative has an extra -photbar*force. Terms of order above the highest template are dropped in the
    ! same way as in the template equations, so momentum is exactly conserved.
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(in) :: ay(W, *)
    real(dl), intent(in) :: opacity, kappa(*), moments(*)
    real(dl), intent(in), dimension(W) :: qg, vb
    real(dl), intent(out) :: force(W)
    integer i, j, nvar

    nvar = EV%lmaxg + EV%lmaxgpol
    force = 0
    do i = 1, EV%n_ray
        force = force - opacity*moments(i)*ay(:, EV%ray_ix + (i - 1)*nvar + 1) &
            + kappa(i)*moments(i)*(4._dl/3*vb - qg)
        do j = 1, EV%n_ray - i - 1
            force = force - kappa(i)*moments(i + j + 1)*ay(:, EV%ray_ix + (j - 1)*nvar + 1)
        end do
    end do

    end subroutine RayleighBaryonForce

    pure function RayleighTerm(i, a, b) result(c)
    !GCC$ ATTRIBUTES NOINLINE :: RayleighTerm
    ! Coefficient of template i (power 2i + 2) in the product of the series in frequency a (the same for all modes)
    ! and b (for each mode), with index 0 the frequency-independent term
    integer, intent(in) :: i
    real(dl), intent(in) :: a(0:*), b(W, 0:*)
    real(dl) c(W)
    integer j

    c = a(0)*b(:, i) + a(i)*b(:, 0)
    do j = 1, i - 2
        c = c + a(j)*b(:, i - 1 - j)
    end do

    end function RayleighTerm

    subroutine GetRayleighSources(EV, num, sources, ay, ayprime, k, k2, denlk, denlk2, Kf, opacity, dopacity, &
        kappa, dkappa, e, g, dg, ddg, phidot, etak, phi, sigma, vb, sigmadot, vbdot, clxg, pig, pigdot, E2, E2dot, &
        polter, polterdot, polterddot, E_fac)
    !GCC$ ATTRIBUTES NOINLINE :: GetRayleighSources
    ! Line of sight sources of the templates, sources(m, 2i-1) for temperature and sources(m, 2i) for E. These are
    ! the order p_i terms of the primary source expressions, with the visibility, its derivatives, exp(-optical depth),
    ! monopole and polarization source all series in frequency.
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: num ! number of templates (which are only evolved after tight coupling)
    real(dl), intent(out) :: sources(W, 2*num)
    real(dl), intent(in) :: ay(W, *), ayprime(W, *)
    real(dl), intent(in), dimension(W) :: k, k2
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, Kf
    real(dl), intent(in) :: opacity, dopacity, kappa(*), dkappa(*)
    real(dl), intent(in), dimension(0:num) :: e, g, dg, ddg
    ! Primary quantities: metric and baryon terms, photons and polarization source
    real(dl), intent(in), dimension(W) :: phidot, etak, phi, sigma, vb, sigmadot, vbdot, clxg, pig, pigdot, E2, &
        E2dot, polter, polterdot, polterddot
    real(dl), intent(in) :: E_fac(W) ! factor multiplying visibility*polter for the E source
    ! Series of the monopole, quadrupole, E_2 and polarization source (index 0 the primary)
    real(dl), dimension(W, 0:num) :: mono, pi_s, pidot_s, E2_s, E2dot_s, pol, poldot, polddot
    real(dl), dimension(W) :: piddot, E2ddot, monopole_metric, vel, veldot
    real(dl) rate, ratedot
    integer i, j, nvar, ix, ie

    nvar = EV%lmaxg + EV%lmaxgpol
    ! Kf(:, 1) = 1 as flat
    monopole_metric = -etak/(k*Kf(:, 1)) + 2*phi
    vel = sigma + vb
    veldot = sigmadot + vbdot
    mono = 0
    pi_s = 0
    pidot_s = 0
    E2_s = 0
    E2dot_s = 0
    pol = 0
    poldot = 0
    polddot = 0
    mono(:, 0) = clxg/4
    pi_s(:, 0) = pig
    pidot_s(:, 0) = pigdot
    E2_s(:, 0) = E2
    E2dot_s(:, 0) = E2dot
    pol(:, 0) = polter
    poldot(:, 0) = polterdot
    polddot(:, 0) = polterddot
    do i = 1, EV%n_ray
        ix = EV%ray_ix + (i - 1)*nvar
        ie = ix + EV%lmaxg - 1
        mono(:, i) = ay(:, ix)/4
        pi_s(:, i) = ay(:, ix + 2)
        pidot_s(:, i) = ayprime(:, ix + 2)
        E2_s(:, i) = ay(:, ie + 2)
        E2dot_s(:, i) = ayprime(:, ie + 2)
        pol(:, i) = pi_s(:, i)/10 + 9._dl/15*E2_s(:, i)
        poldot(:, i) = pidot_s(:, i)/10 + 3._dl/5*E2dot_s(:, i)
        ! Second derivatives from the time derivatives of the template equations
        piddot = denlk(:, 2)*ayprime(:, ix + 1) - denlk2(:, 2)*ayprime(:, ix + 3) &
            - dopacity*(pi_s(:, i) - pol(:, i)) - opacity*(pidot_s(:, i) - poldot(:, i))
        E2ddot = -dopacity*(E2_s(:, i) - pol(:, i)) - opacity*(E2dot_s(:, i) - poldot(:, i)) &
            - k/3._dl*Kf(:, 2)*ayprime(:, ie + 3)
        do j = 0, i - 1
            if (j == i - 1 .and. j > 0) cycle
            rate = kappa(merge(i, i - j - 1, j == 0))
            ratedot = dkappa(merge(i, i - j - 1, j == 0))
            piddot = piddot - ratedot*(pi_s(:, j) - pol(:, j)) - rate*(pidot_s(:, j) - poldot(:, j))
            E2ddot = E2ddot - ratedot*(E2_s(:, j) - pol(:, j)) - rate*(E2dot_s(:, j) - poldot(:, j))
        end do
        polddot(:, i) = piddot/10 + 3._dl/5*E2ddot
    end do

    do i = 1, num
        sources(:, 2*i - 1) = 2*phidot*e(i) + monopole_metric*g(i) + RayleighTerm(i, g, mono) &
            + (vel*dg(i) + veldot*g(i))/k &
            + (5._dl/8)*(3*RayleighTerm(i, ddg, pol) + 6*RayleighTerm(i, dg, poldot) &
            + k2*RayleighTerm(i, g, pol) + 3*RayleighTerm(i, g, polddot))/k2
        sources(:, 2*i) = RayleighTerm(i, g, pol)*E_fac
    end do

    end subroutine GetRayleighSources
