    ! Scalar perturbation equations: time derivatives, and the line of sight sources and transfer outputs.
    !
    ! This file is not compiled on its own. It is a block construct included (Fortran include) in two routines,
    ! which define the integer parameter W, the number of k modes evaluated together, and the names used here:
    !   derivs_modes, internal to derivs (equations.f90), W = 1: a single mode, used for all models
    !   derivs_batch (equations_batch.f90), W = batch_width: modes evolved in lockstep (see that file)
    ! and in versions of these for Rayleigh scattering, with the logical parameter rayleigh true (otherwise false),
    ! so the equations are written once and both get any change. The massive neutrino routines it calls are in
    ! equations_scalar_nu.f90, included as internal procedures of the same routines.
    !
    ! Names supplied by the including routine (dummy arguments, declared in equations_scalar_args.f90):
    !   EV: the EvolutionVars of the (first) mode, giving the variable layout, approximations and flags
    !   n, tau, ay(W, n/W), ayprime(W, n/W): number of variables, time, variables and their derivatives
    !   k(W), k2(W), denlk, denlk2, polfack, Kf (W, max_l_evolve): data of each mode,
    !     EV%k_buf, EV%denlk etc. for a single mode
    !   tight(W): modes using the tight coupling equations
    !   pig_tc, pigdot_tc (W): set if any mode is tightly coupled, the tight coupling photon anisotropic stress and
    !     its derivative (EV%pig, EV%pigdot)
    !   OutputSources (real(dl) pointer (W, :)), OutputTransfer (real pointer (W, :)): if associated, the
    !     sources or transfer outputs are calculated for each mode
    !   CustomSources (real(dl) pointer (W, :)): if associated (with OutputSources), where to put custom sources
    !   custom_sources_func: a procedure(TSource_func) pointer variable (declared there, as gfortran 13 fails
    !     to compile the block with it declared here)
    ! The including routine also uses MassiveNu, Recombination (CB1) and constants (barssc0, Compton_CT, line21_const).
    !
    ! Conventions: anything that depends on k is an array over the W modes, mode index first, e.g. ay(:, ix_clxc) is
    ! the CDM density of each mode, k(:) the wavenumbers, denlk(:, l) the hierarchy coefficients EV%denlk(l) of each
    ! mode. Quantities depending only on time (a, opacity, adotoa, ...) are scalars. All modes have the variables,
    ! approximations and flags of EV (for a batch, those of its first mode). At W = 1 the arrays have one element
    ! and compile to the same scalar code as without arrays. Routines of models that take scalar arguments
    ! (21cm, custom sources, the dark energy source terms) are called for each mode in turn (loops over m = 1, W);
    ! for W > 1 the dark energy perturbation equations use mode-array versions (PerturbedStressEnergyModes,
    ! PerturbationEvolveModes, by default looping over the modes), for W = 1 the single-mode procedures.
    ! Local arrays are passed to them in parentheses, i.e. as values, so that the arrays are not addressable and
    ! are kept in registers.
    !
    ! Tight coupling: tight(m) is true for modes using the tight coupling equations. Normally either all modes are
    ! tightly coupled (EV%TightCoupling) or none are. In a batch, modes end tight coupling at their own times; in
    ! between, all modes have the variables without tight coupling but some still use the tight coupling equations
    ! (mixed is true). This is handled where marked "mixed" (mixed is always false at W = 1).
    !
    ! Equations and relation to synchronous gauge variables documented in the notes:
    ! https://cosmologist.info/notes/CAMB.pdf

    block
        integer nu_i, m
        real(dl) opacity
        real(dl) photbar, cs2, pb43, grho, adotdota, gpres
        real(dl) q, aq, v
        real(dl) wnu_arr(max_nu)

        real(dl) grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t
        real(dl) w_dark_energy_t ! equation of state of dark energy
        real(dl) gpres_noDE ! Pressure with matter and radiation, no dark energy
        real(dl) adotoa
        real(dl) a, a2
        real(dl) dopacity
        integer l, i, ind, ind2, off_ix, ix
        real(dl) grho_matter, gpres_nu
        ! non-flat vars
        real(dl) cothxor ! 1/tau in flat case
        real(dl) cothxor_phot ! same for photons, from the time of last scattering after recombination
        real(dl) xe, Trad, Tmat
        real(dl) wing_t, wing2_t, winv_t
        real(dl) Tspin, tau_eps, tau_fac, Tb, monopole_fac
        integer lineoff, lineoffpol
        real(dl) ddopacity, visibility, dvisibility, ddvisibility, exptau, lenswindow, tau0, ang_dist
        real(dl) cs2_de, grhov_nonzero, dgrho_de_m, dgq_de_m
        logical TightCoupling, any_tight, mixed
        logical expand_slip(W) ! modes where the baryon-photon slip is found by expansion in its relaxation time
        logical cosmological_constant, flat, evolve_baryon_cs, evolve_delta_xe, do21cm, windows, custom_sources, &
            baryon_effect
        ! Quantities of each mode
        real(dl), dimension(W) :: slip, clxgdot, clxcdot, clxbdot, clxrdot, etak
        real(dl), dimension(W) :: dgq, sigma, polter, qgdot, qrdot, pigdot, pirdot, vbdot, dgrho
        real(dl), dimension(W) :: z, clxc, clxb, vb, clxg, qg, pig, clxr, qr, pir, E2
        real(dl), dimension(W) :: sigmadot, sigma_g, sigma_gdot, vbdot_0, vgdot, dz
        real(dl) tau_c, tau_slip, dln_tau_c, dln_tau_slip, slip_fac, fb, drag
        ! Massive neutrino fluid
        logical nu_fluid
        real(dl) am, wnu, nu_pdot, nu_cs2, nu_growth
        real(dl), dimension(W) :: dpnu, pinu, qnu, Hsigma_k, psi_N, nu_G11, nu_relax, nu_damp, nu_static, nu_target
        real(dl), dimension(W) :: dgpi, dgrho_matter, clxnu
        real(dl), dimension(W) :: Delta_TM, Delta_TCMB, delta_p_b, Delta_source2, polter_line, Delta_xe
        ! Variables for source calculation
        real(dl), dimension(W) :: diff_rhopi, pidot_sum, dgpi_diff, phi
        real(dl) E(W, 2:3), Edot(W, 2:3)
        real(dl) E_free(W, 2:3), Edot_free(W, 2:3)
        real(dl), dimension(W) :: octg_free, octgdot_free
        real(dl), dimension(W) :: phidot, polterdot, polterddot, octg, octgdot
        real(dl), dimension(W) :: ISW, quadrupole_source, doppler, monopole_source
        real(dl), dimension(W) :: dgrho_de, dgq_de
        ! Rayleigh scattering channels, with _b for the photons above
        integer channel, num_rayleigh, thomson_channel, ix_pol, ix_source
        real(dl) extra, channel_opacity, ratio, opacity_b
        real(dl), dimension(W) :: drag_g, dipole, polter_D, clxg_b, qg_b, qgdot_b, pig_b, pigdot_b, octg_b, octgdot_b
        real(dl) E_b(W, 2:3), Edot_b(W, 2:3)

        ! Model features, all supported for any W (dark energy for classes with SupportsBatchedEvolution; k dependent
        ! curvature factors are in Kf(:, l), denlk etc.)
        cosmological_constant = EV%is_cosmological_constant
        flat = State%flat
        evolve_baryon_cs = EV%evolve_baryon_cs
        evolve_delta_xe = State%CP%Evolve_delta_xe
        do21cm = State%CP%Do21cm
        windows = State%num_redshiftwindows > 0
        custom_sources = associated(CustomSources)
        num_rayleigh = 0
        if (rayleigh) num_rayleigh = EV%num_rayleigh
        baryon_effect = rayleigh .and. EV%ThermoData%rayleigh_baryon_effect
        nu_fluid = State%CP%Num_Nu_massive > 0 .and. any(EV%nu_fluid(1:State%CP%Nu_mass_eigenstates))

        ! All modes tightly coupled, with the variables for tight coupling
        TightCoupling = EV%TightCoupling
        any_tight = any(tight)
        ! Only some modes of a batch tightly coupled
        mixed = W > 1 .and. any_tight .and. .not. TightCoupling

        ! Get background scale factor, sound speed and ionisation fraction.
        if (any_tight .or. (.not. EV%no_phot_multpoles .and. tau < EV%ThermoData%tight_tau)) then
            ! (dopacity is also used for the slip after tight coupling, before tight_tau)
            call EV%ThermoData%Values(tau, a, cs2, opacity, dopacity)
        else
            call EV%ThermoData%Values(tau, a, cs2, opacity)
        end if
        a2 = a*a

        etak = ay(:, ix_etak)

        ! CDM variables
        clxc = ay(:, ix_clxc)

        ! Baryon variables
        clxb = ay(:, ix_clxb)
        vb = ay(:, ix_vb)
        ! Compute expansion rate from: grho 8*pi*rho*a**2

        grhob_t = State%grhob/a
        grhoc_t = State%grhoc/a
        grhor_t = State%grhornomass/a2
        grhog_t = State%grhog/a2

        if (cosmological_constant) then
            grhov_t = State%grhov*a2
            w_dark_energy_t = -1_dl
        else
            call State%CP%DarkEnergy%BackgroundDensityAndPressure(State%grhov, a, grhov_t, w_dark_energy_t)
        end if

        ! total perturbations: matter terms first, then add massive nu, de and radiation
        !  8*pi*a*a*SUM[rho_i*clx_i]
        dgrho_matter = grhob_t*clxb + grhoc_t*clxc
        ! 8*pi*a*a*SUM[(rho_i+p_i)*v_i]
        dgq = grhob_t*vb

        gpres_nu = 0
        grhonu_t = 0

        if (State%CP%Num_Nu_massive > 0) then
            call MassiveNuVars(EV, ay, a, grhonu_t, gpres_nu, dgrho_matter, dgq, wnu_arr)
        end if

        grho_matter = grhonu_t + grhob_t + grhoc_t
        grho = grho_matter + grhor_t + grhog_t + grhov_t
        gpres_noDE = gpres_nu + (grhor_t + grhog_t)/3

        if (flat) then
            adotoa = sqrt(grho/3)
            cothxor = 1._dl/tau
        else
            adotoa = sqrt((grho + State%grhok)/3._dl)
            cothxor = 1._dl/State%tanfunc(tau/State%curvature_radius)/State%curvature_radius
            cothxor_phot = cothxor ! (flat models always use modes for the photons)
            if (tau > max(State%taurend, 1.1_dl*State%tau_maxvis)) cothxor_phot = &
                1._dl/State%tanfunc((tau - State%tau_maxvis)/State%curvature_radius)/State%curvature_radius
        end if

        dgrho = dgrho_matter

        if (EV%no_nu_multpoles) then
            ! RSA approximation of arXiv:1104.2933, dropping opacity terms in the velocity
            ! Approximate total density variables with just matter terms
            z = (0.5_dl*dgrho/k + etak)/adotoa
            dz = -adotoa*z - 0.5_dl*dgrho/k
            clxr = -4*dz/k
            qr = -4._dl/3*z
            pir = 0
        else
            ! Massless neutrinos
            clxr = ay(:, EV%r_ix)
            qr = ay(:, EV%r_ix + 1)
            pir = ay(:, EV%r_ix + 2)
        end if

        pig = 0
        if (EV%no_phot_multpoles) then
            if (.not. EV%no_nu_multpoles) then
                z = (0.5_dl*dgrho/k + etak)/adotoa
                dz = -adotoa*z - 0.5_dl*dgrho/k
                clxg = -4*dz/k - 4/k*opacity*(vb + z)
                qg = -4._dl/3*z
            else
                clxg = clxr - 4/k*opacity*(vb + z)
                qg = qr
            end if
        else
            ! Photons
            clxg = ay(:, EV%g_ix)
            qg = ay(:, EV%g_ix + 1)
            if (.not. TightCoupling) pig = ay(:, EV%g_ix + 2)
        end if

        ! 8*pi*a*a*SUM[rho_i*clx_i] - radiation terms
        dgrho = dgrho + grhog_t*clxg + grhor_t*clxr

        ! 8*pi*a*a*SUM[(rho_i+p_i)*v_i]
        dgq = dgq + grhog_t*qg + grhor_t*qr

        ! Photon mass density over baryon mass density
        photbar = grhog_t/grhob_t
        pb43 = 4._dl/3*photbar

        if (.not. cosmological_constant) then
            if (W == 1) then
                ! Single mode: the single-mode procedure, given all the variables
                do m = 1, W
                    call State%CP%DarkEnergy%PerturbedStressEnergy(dgrho_de_m, dgq_de_m, &
                        a, (dgq(m)), (dgrho(m)), grho, grhov_t, w_dark_energy_t, gpres_noDE, (etak(m)), &
                        adotoa, k(m), Kf(m, 1), ay(m, :), ayprime(m, :), EV%w_ix)
                    dgrho_de(m) = dgrho_de_m
                    dgq_de(m) = dgq_de_m
                end do
            else
                call State%CP%DarkEnergy%PerturbedStressEnergyModes(dgrho_de, dgq_de, a, (dgq), (dgrho), grho, &
                    grhov_t, w_dark_energy_t, gpres_noDE, (etak), adotoa, k, Kf(:, 1), ay, ayprime, EV%w_ix)
            end if
            dgrho = dgrho + dgrho_de
            dgq = dgq + dgq_de
        end if

        !  Get sigma (shear) and z from the constraints
        ! have to get z from eta for numerical stability
        z = (0.5_dl*dgrho/k + etak)/adotoa
        if (flat) then
            ! eta*k equation
            sigma = (z + 1.5_dl*dgq/k2)
            ayprime(:, ix_etak) = 0.5_dl*dgq
        else
            sigma = (z + 1.5_dl*dgq/k2)/Kf(:, 1)
            ayprime(:, ix_etak) = 0.5_dl*dgq + State%curv*z
        end if

        if (.not. cosmological_constant) then
            if (W == 1) then
                do m = 1, W
                    call State%CP%DarkEnergy%PerturbationEvolve(ayprime(m, :), w_dark_energy_t, &
                        EV%w_ix, a, adotoa, k(m), (z(m)), ay(m, :))
                end do
            else
                call State%CP%DarkEnergy%PerturbationEvolveModes(ayprime, w_dark_energy_t, EV%w_ix, a, adotoa, k, &
                    (z), ay)
            end if
        end if

        ! CDM equation of motion
        clxcdot = -k*z
        ayprime(:, ix_clxc) = clxcdot

        ! Baryon equation of motion.
        clxbdot = -k*(z + vb)
        ayprime(:, ix_clxb) = clxbdot
        ! Photon equation of motion
        clxgdot = -k*(4._dl/3._dl*z + qg)

        ! Sources
        if (evolve_baryon_cs) then
            if (a > State%CP%Recomb%min_a_evolve_Tm) then
                Tmat = State%CP%Recomb%T_m(a)
            else
                Tmat = State%CP%TCMB/a
            end if
            if (EV%evolve_TM) then
                Delta_TM = ay(:, EV%Tg_ix)
            else
                Delta_TM = clxg/4
            end if
            xe = opacity*a2/State%akthom
            ! (the first Rayleigh scattering channel then has only Thomson scattering)
            if (baryon_effect) xe = (opacity + EV%ThermoData%RayleighOpacity(tau, 1))*a2/State%akthom
            delta_p_b = barssc0*(1._dl - 0.75d0*State%CP%Yhe + (1._dl - State%CP%Yhe)*xe)*Tmat*(clxb + Delta_TM)
        else
            Delta_TM = clxg/4
            delta_p_b = cs2*clxb
        end if

        if (evolve_delta_xe) then
            if (EV%saha) then
                xe = State%CP%Recomb%x_e(a)
                Delta_xe = (1 - xe)/(2 - xe)*(-clxb + (3._dl/2 + CB1/Tmat)*Delta_TM)
            else
                Delta_xe = ay(:, EV%xe_ix)
            end if
        else
            Delta_xe = 0
        end if

        ! Easy to see instability in k \sim 1e-3 by tracking evolution of vb

        if (.not. TightCoupling .and. .not. EV%no_phot_multpoles) then
            E2 = ay(:, EV%polind + 2)
            polter = pig/10 + 9._dl/15*E2 ! 2/15*(3/4 pig + 9/2 E2)
            pigdot = denlk(:, 2)*qg - opacity*(pig - polter) + 8._dl/15._dl*k*sigma
            ! (no l=3 in closed models with hierarchies stopping at l=2)
            if (EV%lmaxg > 2) pigdot = pigdot - denlk2(:, 2)*ay(:, EV%g_ix + 3)
        end if

        ! Baryon velocity equation
        if (EV%no_phot_multpoles) then
            ! The velocity relative to the photons relaxes to its terminal value at the drag rate (limited if very fast)
            drag = pb43*opacity + adotoa
            vbdot = -dz - min(drag, baryon_drag_max_rate_boosted*adotoa)* &
                (vb - 0.75_dl*qg - (dz - 0.75_dl*adotoa*qg + k*delta_p_b)/drag)
        else
            vbdot = -adotoa*vb + k*delta_p_b - photbar*opacity*(4._dl/3*vb - qg)

            tau_c = 1/opacity
            fb = 1/(1 + pb43)
            tau_slip = tau_c*fb ! relaxation time of vb - 3/4*qg
            expand_slip = tight .or. (k*tau_slip < slip_ep_boosted .and. tau < EV%ThermoData%tight_tau)
            if (any(expand_slip)) then
                ! Expansion in tau_c = 1/opacity, derived in docs/TightCoupling.ipynb. With slip = (vb - 3/4*qg)', the
                ! exact equations are
                !   vb' = [-adotoa*vb + k*delta_p_b + k/4*pb43*(clxg - 2*Kf(1)*pig)]/(1 + pb43) + pb43/(1 + pb43)*slip
                !   3/4*qg' = vb' - slip
                ! and slip and (in tight coupling) pig are expanded in tau_c, leaving out some small terms given in the
                ! notebook. After tight coupling ends, the slip is found in the same way from the evolved pig.
                dln_tau_c = -dopacity*tau_c
                dln_tau_slip = dln_tau_c + adotoa*pb43*fb
                slip_fac = dln_tau_c - 2*adotoa*fb
                ! ddota/a
                gpres = gpres_noDE + w_dark_energy_t*grhov_t
                adotdota = (adotoa*adotoa - State%curv - gpres)/2

                ! First order. Uses the expansion of vb - 3/4*qg, as errors in the evolved difference would otherwise
                ! grow
                slip = tau_slip*(slip_fac*(-adotoa*vb + k*(delta_p_b - clxg/4)) &
                    - adotdota*vb - k/2*adotoa*clxg + k*(cs2*clxbdot - clxgdot/4))
                vbdot_0 = (-adotoa*vb + k*delta_p_b + k/4*pb43*clxg)*fb

                if (any_tight) then
                    sigma_g = sigma + 3._dl/4*qg ! Newtonian gauge photon velocity
                    pig_tc = 32._dl/45*k*tau_c*sigma_g
                    ! Time derivatives of the shear + 3/4*qg, and pig, from the first-order results
                    vgdot = vbdot_0 - (k/2*pb43*Kf(:, 1)*pig_tc + slip)*fb
                    sigma_gdot = -2*adotoa*sigma - (grhog_t*pig_tc + grhor_t*pir)/k + etak/Kf(:, 1) + vgdot
                    pigdot_tc = 32._dl/45*k*tau_c*(sigma_gdot + dln_tau_c*sigma_g)
                    if (TightCoupling) then
                        pig = pig_tc
                        pigdot = pigdot_tc
                    else
                        pig = merge(pig_tc, pig, tight)
                        pigdot = merge(pigdot_tc, pigdot, tight)
                    end if
                end if

                ! Main second-order terms of the slip
                vgdot = vbdot_0 - (k/2*pb43*Kf(:, 1)*pig + slip)*fb
                slip = slip + tau_slip*(k/2*Kf(:, 1)*(pigdot + (2*adotoa + slip_fac)*pig) &
                    - (2*dln_tau_slip + 2*adotoa + slip_fac)*slip - tau_slip*k2/3*vgdot)

                ! After tight coupling, also relax vb - 3/4*qg to its value in the expansion (at a rate that does not limit the
                ! step size), otherwise errors in the slip accumulate
                slip = merge(slip, slip - k*(vb - 3._dl/4*qg - tau_slip*(-adotoa*vb + k*(delta_p_b - clxg/4 &
                    + Kf(:, 1)*pig/2) - slip)), tight)

                if (any_tight) then
                    ! pig to third order: [1 - 11/6*tau_c*d/dtau + 83/18*(tau_c*d/dtau)**2 - 29/70*(k*tau_c)**2*Kf(2)]
                    ! acting on 32/45*k*tau_c*(sigma + 3/4*qg), where in the third-order terms qg'' is from the pressure
                    pig_tc = pig_tc - 11._dl/6*tau_c*pigdot_tc + &
                        32._dl/45*k*tau_c**3*(83._dl/18* &
                        (3*dln_tau_c*sigma_gdot + 2*dln_tau_c**2*sigma_g + pb43*fb*k/4*clxgdot) - &
                        29._dl/70*k2*Kf(:, 2)*sigma_g)
                    if (TightCoupling) then
                        pig = pig_tc
                    else
                        pig = merge(pig_tc, pig, tight)
                    end if
                end if

                vbdot = merge(vbdot_0 + pb43*fb*(slip - k/2*Kf(:, 1)*pig), vbdot, expand_slip)
            end if
        end if

        ayprime(:, ix_vb) = vbdot

        if (.not. EV%no_phot_multpoles) then
            ! Photon equations of motion
            ayprime(:, EV%g_ix) = clxgdot
            qgdot = 4._dl/3*(-vbdot - adotoa*vb + delta_p_b*k)/pb43 &
                + denlk(:, 1)*clxg - denlk2(:, 1)*pig
            ayprime(:, EV%g_ix + 1) = qgdot

            ! Use explicit equations for photon moments if appropriate
            if (.not. TightCoupling) then
                ayprime(:, EV%g_ix + 2) = pigdot
                if (EV%tail_g > 0) then
                    ix = EV%g_ix + 3
                    ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1) - opacity*ay(:, ix)
                    call HierarchyTail(EV%tail_g, tail_modes_T, k, opacity, denlk2(:, 3), &
                        ay(1, ix), ayprime(1, ix))
                else if (EV%lmaxg > 2) then
                    ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
                    ix = EV%g_ix
                    do l = 3, EV%lmaxg - 1
                        ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1)) &
                            - opacity*ay(:, ix + l)
                    end do
                    ix = EV%g_ix + EV%lmaxg
                    ! Truncate the photon moment expansion, assuming free streaming from last scattering. In closed models
                    ! the longest modes have no higher multipoles (Kf = 0 for the last), so there the equation is exact.
                    ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxg + 1)*cothxor_phot*ay(:, ix) - opacity*ay(:, ix)
                    if (State%closed) ayprime(:, ix) = merge(denlk(:, EV%lmaxg)*ay(:, ix - 1) - opacity*ay(:, ix), &
                        ayprime(:, ix), abs(Kf(:, EV%lmaxg)) < 1e-6_dl)
                end if
                !  Polarization
                ! l = 2
                ix = EV%polind + 2
                if (EV%tail_pol > 0) then
                    ayprime(:, ix) = -opacity*(ay(:, ix) - polter) - k/3._dl*Kf(:, 2)*ay(:, ix + 1)
                    ix = EV%polind + 3
                    ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1) - opacity*ay(:, ix)
                    call HierarchyTail(EV%tail_pol, tail_modes_E, k, opacity, polfack(:, 3), &
                        ay(1, ix), ayprime(1, ix))
                else if (EV%lmaxgpol > 2) then
                    ayprime(:, ix) = -opacity*(ay(:, ix) - polter) - k/3._dl*Kf(:, 2)*ay(:, ix + 1)
                    ix = EV%polind
                    do l = 3, EV%lmaxgpol - 1
                        ayprime(:, ix + l) = -opacity*ay(:, ix + l) &
                            + (denlk(:, l)*ay(:, ix + l - 1) - polfack(:, l)*ay(:, ix + l + 1))
                    end do
                    ix = EV%polind + EV%lmaxgpol
                    ! truncate
                    ayprime(:, ix) = -opacity*ay(:, ix) + &
                        k*EV%poltruncfac*ay(:, ix - 1) - (EV%lmaxgpol + 3)*cothxor_phot*ay(:, ix)
                    if (State%closed) ayprime(:, ix) = merge(denlk(:, EV%lmaxgpol)*ay(:, ix - 1) - opacity*ay(:, ix), &
                        ayprime(:, ix), abs(Kf(:, EV%lmaxgpol)) < 1e-6_dl)
                else ! closed case
                    ayprime(:, ix) = -opacity*(ay(:, ix) - polter)
                end if
                if (mixed) then
                    ! Photon moments above the dipole of tightly coupled modes are not used
                    do ix = EV%g_ix + 2, EV%g_ix + EV%lmaxg
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                    do ix = EV%polind + 2, EV%polind + EV%lmaxgpol
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                end if
            end if
        end if

        if (rayleigh .and. .not. EV%no_phot_multpoles) then
            ! Difference of the photon perturbations at each frequency from those above, where the opacity is larger by
            ! extra (negative for the first channel if including the effect on the baryons, see Rayleigh.f90). The equations
            ! are the difference of the Boltzmann equations, so the gravitational sources cancel and scattering of the
            ! base distribution with the extra opacity is the source.
            ! 4/3*vb - qg, from qgdot so that it is accurate when the slip is found by expansion
            drag_g = (qgdot - denlk(:, 1)*clxg + denlk2(:, 1)*pig)/opacity
            do channel = 1, num_rayleigh
                extra = EV%ThermoData%RayleighOpacity(tau, channel)
                channel_opacity = opacity + extra
                ix = EV%rayleigh_ix + (channel - 1)*EV%rayleigh_stride ! l = 0
                ! In tight coupling, the dipole for scattering balancing its sources
                if (any_tight) dipole = (extra*drag_g + denlk(:, 1)*ay(:, ix))/channel_opacity
                if (TightCoupling) then
                    ayprime(:, ix) = -k*dipole
                    cycle
                end if
                ix_pol = ix + EV%lmaxg - 1 ! ix_pol + l for polarization
                polter_D = ay(:, ix + 2)/10 + 9._dl/15*ay(:, ix_pol + 2)

                ayprime(:, ix) = -k*ay(:, ix + 1)
                ayprime(:, ix + 1) = denlk(:, 1)*ay(:, ix) - denlk2(:, 1)*ay(:, ix + 2) &
                    - channel_opacity*ay(:, ix + 1) + extra*drag_g
                ayprime(:, ix + 2) = denlk(:, 2)*ay(:, ix + 1) - channel_opacity*(ay(:, ix + 2) - polter_D) &
                    - extra*(pig - polter)
                ayprime(:, ix_pol + 2) = -channel_opacity*(ay(:, ix_pol + 2) - polter_D) - extra*(E2 - polter)
                if (EV%lmaxg > 2) ayprime(:, ix + 2) = ayprime(:, ix + 2) - denlk2(:, 2)*ay(:, ix + 3)
                if (EV%lmaxgpol > 2) ayprime(:, ix_pol + 2) = ayprime(:, ix_pol + 2) - k/3*Kf(:, 2)*ay(:, ix_pol + 3)

                ! Higher multipoles, or the modes used for them, as above
                if (EV%tail_g > 0) then
                    ayprime(:, ix + 3) = denlk(:, 3)*ay(:, ix + 2) - channel_opacity*ay(:, ix + 3)
                    call HierarchyTail(EV%tail_g, tail_modes_T, k, channel_opacity, denlk2(:, 3), &
                        ay(1, ix + 3), ayprime(1, ix + 3))
                else if (EV%lmaxg > 2) then
                    do l = 3, EV%lmaxg - 1
                        ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1)) &
                            - channel_opacity*ay(:, ix + l)
                    end do
                    l = EV%lmaxg
                    ayprime(:, ix + l) = k*ay(:, ix + l - 1) - ((l + 1)*cothxor_phot + channel_opacity)*ay(:, ix + l)
                    if (State%closed) ayprime(:, ix + l) = merge(denlk(:, l)*ay(:, ix + l - 1) &
                        - channel_opacity*ay(:, ix + l), ayprime(:, ix + l), abs(Kf(:, l)) < 1e-6_dl)
                end if
                if (EV%tail_pol > 0) then
                    ayprime(:, ix_pol + 3) = denlk(:, 3)*ay(:, ix_pol + 2) - channel_opacity*ay(:, ix_pol + 3)
                    call HierarchyTail(EV%tail_pol, tail_modes_E, k, channel_opacity, polfack(:, 3), &
                        ay(1, ix_pol + 3), ayprime(1, ix_pol + 3))
                else if (EV%lmaxgpol > 2) then
                    do l = 3, EV%lmaxgpol - 1
                        ayprime(:, ix_pol + l) = -channel_opacity*ay(:, ix_pol + l) &
                            + (denlk(:, l)*ay(:, ix_pol + l - 1) - polfack(:, l)*ay(:, ix_pol + l + 1))
                    end do
                    l = EV%lmaxgpol
                    ayprime(:, ix_pol + l) = k*EV%poltruncfac*ay(:, ix_pol + l - 1) &
                        - ((l + 3)*cothxor_phot + channel_opacity)*ay(:, ix_pol + l)
                    if (State%closed) ayprime(:, ix_pol + l) = merge(denlk(:, l)*ay(:, ix_pol + l - 1) &
                        - channel_opacity*ay(:, ix_pol + l), ayprime(:, ix_pol + l), abs(Kf(:, l)) < 1e-6_dl)
                end if
                do l = 3, EV%lmaxg
                    ayprime(:, ix + l) = ayprime(:, ix + l) - extra*ay(:, EV%g_ix + l)
                end do
                do l = 3, EV%lmaxgpol
                    ayprime(:, ix_pol + l) = ayprime(:, ix_pol + l) - extra*ay(:, EV%polind + l)
                end do
                if (mixed) then
                    ayprime(:, ix) = merge(-k*dipole, ayprime(:, ix), tight)
                    do l = ix + 1, ix + EV%rayleigh_stride - 1
                        ayprime(:, l) = merge(0._dl, ayprime(:, l), tight)
                    end do
                end if
            end do
        end if

        if (.not. EV%no_nu_multpoles) then
            ! Massless neutrino equations of motion.
            clxrdot = -k*(4._dl/3._dl*z + qr)
            ayprime(:, EV%r_ix) = clxrdot
            qrdot = denlk(:, 1)*clxr - denlk2(:, 1)*pir
            ayprime(:, EV%r_ix + 1) = qrdot
            if (EV%high_ktau_neutrino_approx) then
                ! ufa approximation for k*tau>>1, more accurate when there are reflections from lmax
                ! Method from arXiv:1104.2933
                !                if (.not. EV%TightCoupling) then
                !                 gpres = gpres + (grhog_t + grhor_t)/3 + grhov_t*w_lam
                !                 adotdota = (adotoa*adotoa-gpres)/2
                !                end if
                !                ddz = (2*adotoa**2 - adotdota)*z  &
                !                  + adotoa/(2*k)*( 6*(grhog_t*clxg+grhor_t*clxr) + 2*(grhoc_t*clxc+grhob_t*clxb) ) &
                !                   - 1._dl/(2*k)*( 2*(grhog_t*clxgdot+grhor_t*clxrdot)
                !                       + grhoc_t*clxcdot + grhob_t*clxbdot )
                !                dz = -adotoa*z - 0.5_dl*dgrho/k
                !                pirdot = -3*pir*cothxor + k*(qr + 4._dl/3*z)
                pirdot = -3*pir*cothxor - clxrdot
                ayprime(:, EV%r_ix + 2) = pirdot

                !                pirdot = k*(0.4_dl*qr-0.6_dl*ay(EV%lmaxg + 10) + 8._dl/15._dl*sigma)
                !                ayprime(EV%lmaxg + 9) = pirdot
                !                ayprime(3 + EV%lmaxg + 7) = k*ay(3 + EV%lmaxg + 6)- &
                !                                      (3+1)*cothxor*ay(3+EV%lmaxg+7)
                !               ayprime(3 + EV%lmaxg + 7 + 1:EV%lmaxnr + EV%lmaxg + 7) = 0
            else
                ix = EV%r_ix + 2
                if (EV%lmaxnr > 2) then
                    pirdot = denlk(:, 2)*qr - denlk2(:, 2)*ay(:, ix + 1) + 8._dl/15._dl*k*sigma
                    ayprime(:, ix) = pirdot
                    if (EV%tail_nu > 0) then
                        ix = ix + 1
                        ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1)
                        call HierarchyTail(EV%tail_nu, tail_modes_T, k, 0._dl, denlk2(:, 3), &
                            ay(1, ix), ayprime(1, ix))
                    else
                        ix = EV%r_ix
                        do l = 3, EV%lmaxnr - 1
                            ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1))
                        end do
                        ! Truncate the neutrino expansion
                        ix = EV%r_ix + EV%lmaxnr
                        ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxnr + 1)*cothxor*ay(:, ix)
                        if (State%closed) ayprime(:, ix) = merge(denlk(:, EV%lmaxnr)*ay(:, ix - 1), &
                            ayprime(:, ix), abs(Kf(:, EV%lmaxnr)) < 1e-6_dl)
                    end if
                else
                    pirdot = denlk(:, 2)*qr + 8._dl/15._dl*k*sigma
                    ayprime(:, ix) = pirdot
                end if
            end if
        end if ! no_nu_multpoles

        if (evolve_baryon_cs) then
            if (EV%evolve_TM) then
                Delta_TCMB = clxg/4
                xe = State%CP%Recomb%x_e(a)
                Trad = State%CP%TCMB/a

                ! Matter temperature
                ! Recfast_CT = (8./3.)*(sigma_T/(m_e*C))*a_R in Mpc [a_R = radiation constant]
                ayprime(:, EV%Tg_ix) = -2*k*(z + vb)/3 - a*Compton_CT*(Trad**4)*xe/(1._dl + xe + State%fHe)* &
                    ((1 - Trad/Tmat)*(Delta_TCMB*4 + Delta_xe/(1 + xe/(1 + State%fHe))) &
                    + Trad/Tmat*(Delta_TM - Delta_TCMB))

                if (State%CP%Evolve_delta_Ts) then
                    do m = 1, W
                        ayprime(m, EV%Ts_ix) = &
                            Get21cm_dTs(a, (clxb(m)), ay(m, EV%Ts_ix), (Delta_TCMB(m)), (Delta_TM(m)), Tmat, Trad, xe)
                    end do
                end if
            else
                if (State%CP%Evolve_delta_Ts) then
                    ayprime(:, EV%Ts_ix) = -k*(4._dl/3._dl*z + qg)/4 ! Assume follows Delta_TM which follows clxg
                end if
            end if
        end if

        if (evolve_delta_xe .and. .not. EV%saha) then
            ayprime(:, EV%xe_ix) = State%CP%Recomb%dDeltaxe_dtau(a, Delta_xe, clxb, Delta_TM, k*z/3, k*vb, adotoa)
        end if

        if (do21cm .and. State%CP%SourceTerms%line_reionization) then
            ! Multipoles of 21cm: temperature l = 0..lmaxline at lineoff + l, polarization l = 2..lmaxline at
            ! lineoffpol + l
            lineoff = EV%reion_line_ix
            lineoffpol = lineoff + EV%lmaxline - 1

            if (EV%evolve_TM .and. tau > EV%ThermoData%tau_start_redshiftwindows) then
                polter_line = ay(:, lineoff + 2)/10 + 9._dl/15*ay(:, lineoffpol + 2)

                call interp_window(State%TimeSteps, State%Redshift_W(1), tau, wing_t, wing2_t, winv_t)

                do m = 1, W
                    Delta_source2(m) = Get21cm_source2(a, (clxb(m)), (Delta_TCMB(m)), (Delta_TM(m)), &
                        (Delta_xe(m)), Tmat, Trad, xe, k(m)*(z(m) + vb(m))/adotoa/3)
                end do

                ! Drop some small terms since mulipoles only enter into reionzation anyway
                ! monopole
                ayprime(:, lineoff) = -k*ay(:, lineoff + 1) + wing_t*clxb + wing2_t*Delta_source2 + k*z/3*winv_t

                ! dipole
                ! vb/3*WinV_t)
                ayprime(:, lineoff + 1) = denlk(:, 1)*ay(:, lineoff) - denlk2(:, 1)*ay(:, lineoff + 2) - &
                    opacity*ay(:, lineoff + 1) - wing2_t*(qg/4 - vb/3)

                ! quadrupole
                ayprime(:, lineoff + 2) = denlk(:, 2)*ay(:, lineoff + 1) - denlk2(:, 2)*ay(:, lineoff + 3) &
                    + opacity*(polter_line - ay(:, lineoff + 2)) - 2._dl/15*k*sigma*winv_t &
                    - wing2_t*pig/4

                ! higher multipoles (source windows are only supported in flat models, which always use the modes for l > 3)
                ayprime(:, lineoff + 3) = denlk(:, 3)*ay(:, lineoff + 2) - opacity*ay(:, lineoff + 3)
                call HierarchyTail(EV%tail_g, tail_modes_T, k, opacity, denlk2(:, 3), &
                    ay(1, lineoff + 3), ayprime(1, lineoff + 3))
                if (.not. TightCoupling) then
                    ! Photon multipoles above the quadrupole (negligible, and not evolved, in tight coupling;
                    ! the photon hierarchy is not truncated at late times when line_reionization is set). The equations
                    ! are linear, so the same applies to the modes used for l > 3.
                    do l = 3, EV%lmaxline
                        ayprime(:, lineoff + l) = ayprime(:, lineoff + l) - wing2_t*ay(:, EV%g_ix + l)/4
                    end do
                end if

                !  21cm Polarization
                ! l = 2
                ayprime(:, lineoffpol + 2) = -opacity*(ay(:, lineoffpol + 2) - polter_line) &
                    - k/3._dl*Kf(:, 2)*ay(:, lineoffpol + 3)
                ! and the rest
                ayprime(:, lineoffpol + 3) = denlk(:, 3)*ay(:, lineoffpol + 2) - opacity*ay(:, lineoffpol + 3)
                call HierarchyTail(EV%tail_pol, tail_modes_E, k, opacity, polfack(:, 3), &
                    ay(1, lineoffpol + 3), ayprime(1, lineoffpol + 3))
                ! (there are fewer modes than for the temperature)
                ayprime(:, lineoffpol + 4 + 2*EV%tail_pol:lineoffpol + EV%lmaxline) = 0
            else
                ayprime(:, lineoff:lineoffpol + EV%lmaxline) = 0
            end if
        end if

        ! Massive neutrino equations of motion.
        if (State%CP%Num_Nu_massive > 0) then
            if (nu_fluid) Hsigma_k = adotoa*sigma/k
            !DIR$ LOOP COUNT MIN(1), AVG(1)
            do nu_i = 1, State%CP%Nu_mass_eigenstates
                if (EV%nu_fluid(nu_i)) then
                    ! Density, pressure, heat flux and anisotropic stress perturbations, divided by the mean density:
                    ! velocity moments of the Boltzmann equation as in astro-ph/0203507, closed by relaxation of the
                    ! stress on the free-streaming time. In the Newtonian gauge the pressure relaxes to its value in
                    ! a static potential, nu_cs2*density, and the anisotropic stress to zero.
                    off_ix = EV%nu_ix(nu_i)
                    am = a*State%nu_masses(nu_i)
                    wnu = wnu_arr(nu_i)
                    call NuFluidCoefficients(am, wnu, nu_pdot, nu_cs2)
                    clxnu = ay(:, off_ix)
                    dpnu = ay(:, off_ix + 1)
                    qnu = ay(:, off_ix + 2)
                    pinu = ay(:, off_ix + 3)
                    nu_relax = k*nu_fluid_relax/sqrt(am**2 + nu_fluid_relax_am2)
                    nu_damp = adotoa*(wnu*(9.1_dl - 9.3_dl*wnu) - 2) - nu_relax
                    ! Newtonian gauge flux of the pressure
                    nu_G11 = nu_fluid_compress*nu_pdot*(qnu/(1 + wnu) + sigma)

                    ayprime(:, off_ix) = -k*((1 + wnu)*z + qnu) + 3*adotoa*(wnu*clxnu - dpnu)
                    ayprime(:, off_ix + 1) = nu_damp*dpnu - k/3*(nu_G11 + nu_pdot*(z - sigma)) &
                        + nu_relax*(nu_pdot*Hsigma_k + nu_cs2*(clxnu - 3*(1 + wnu)*Hsigma_k))
                    ayprime(:, off_ix + 2) = (3*wnu - 1)*adotoa*qnu + k*(dpnu - 2._dl/3*Kf(:, 1)*pinu)
                    ayprime(:, off_ix + 3) = nu_damp*pinu + 0.4_dl*k*nu_G11

                    nu_static = 1 - min(1._dl, nu_fluid_max_rate_boosted*adotoa/nu_relax)**2
                    if (EV%no_phot_multpoles .and. any(nu_static > 0)) then
                        ! Relaxation too fast to be worth following (when the density perturbation is tiny): change
                        ! continuously to following the response to a slowly-growing potential psi_N at a limited rate.
                        ! nu_growth is about dln(static density)/dln(a), which gives the lag behind the static response
                        psi_N = -(dgrho + 3*adotoa*dgq/k)/(2*k2*Kf(:, 1))
                        nu_growth = 1 - 6*nu_cs2 + (grho_matter/(3*adotoa**2))**0.55_dl
                        nu_target = -(1 + wnu)*psi_N/nu_cs2/ &
                            (1 + nu_fluid_lag/(1 + 10*nu_cs2)*nu_growth*adotoa/nu_relax)
                        ayprime(:, off_ix) = (1 - nu_static)*ayprime(:, off_ix) + nu_static*adotoa* &
                            (nu_fluid_max_rate_boosted*((1 + wnu)*3*Hsigma_k + nu_target - clxnu) + nu_growth*nu_target)
                        ayprime(:, off_ix + 1) = (1 - nu_static)*ayprime(:, off_ix + 1) + nu_static* &
                            nu_fluid_max_rate_boosted*adotoa*(nu_pdot*Hsigma_k - (1 + wnu)*psi_N - dpnu)
                        ayprime(:, off_ix + 2) = (1 - nu_static)*ayprime(:, off_ix + 2) + nu_static* &
                            (adotoa*((3*wnu - 1)*qnu + nu_pdot*sigma - nu_fluid_max_rate_boosted* &
                            ((1 + wnu)*sigma + nu_growth*adotoa/k*nu_target + qnu)) - k*(1 + wnu)*psi_N)
                        ayprime(:, off_ix + 3) = (1 - nu_static)*ayprime(:, off_ix + 3) &
                            - nu_static*nu_fluid_max_rate_boosted*adotoa*pinu
                    end if
                else
                    ind = EV%nu_ix(nu_i)
                    !DIR$ LOOP COUNT MIN(3), AVG(3)
                    do i = 1, EV%nq(nu_i)
                        q = State%NuPerturbations%nu_q(i)
                        aq = a*State%nu_masses(nu_i)/q
                        v = 1._dl/sqrt(1._dl + aq*aq)

                        ayprime(:, ind) = -k*(4._dl/3._dl*z + v*ay(:, ind + 1))
                        ind = ind + 1
                        ayprime(:, ind) = v*(denlk(:, 1)*ay(:, ind - 1) - denlk2(:, 1)*ay(:, ind + 1))
                        ind = ind + 1
                        if (EV%lmaxnu_tau(nu_i) == 2) then
                            ayprime(:, ind) = -ayprime(:, ind - 2) - 3*cothxor*ay(:, ind)
                        else
                            ayprime(:, ind) = v*(denlk(:, 2)*ay(:, ind - 1) - denlk2(:, 2)*ay(:, ind + 1)) &
                                + k*8._dl/15._dl*sigma
                            ind = ind - 2 ! ind + l is now the index of multipole l
                            if (EV%tail_nu_tau(nu_i) > 0) then
                                ayprime(:, ind + 3) = v*denlk(:, 3)*ay(:, ind + 2)
                                call HierarchyTail(EV%tail_nu_tau(nu_i), tail_modes_T, &
                                    k*v, 0._dl, v*denlk2(:, 3), ay(1, ind + 3), ayprime(1, ind + 3))
                                ind = ind + EV%lmaxnu_tau(nu_i)
                            else
                                do l = 3, EV%lmaxnu_tau(nu_i) - 1
                                    ayprime(:, ind + l) = &
                                        v*(denlk(:, l)*ay(:, ind + l - 1) - denlk2(:, l)*ay(:, ind + l + 1))
                                end do
                                ! Truncate moment expansion.
                                ind = ind + EV%lmaxnu_tau(nu_i)
                                ayprime(:, ind) = k*v*ay(:, ind - 1) - (EV%lmaxnu_tau(nu_i) + 1)*cothxor*ay(:, ind)
                                if (State%closed) ayprime(:, ind) = merge( &
                                    v*denlk(:, EV%lmaxnu_tau(nu_i))*ay(:, ind - 1), &
                                    ayprime(:, ind), abs(Kf(:, EV%lmaxnu_tau(nu_i))) < 1e-6_dl)
                            end if
                        end if
                        ind = ind + 1
                    end do
                end if
            end do

            if (EV%has_nu_relativistic) then
                ind = EV%nu_pert_ix
                ayprime(:, ind) = +k*a2*qr - k*ay(:, ind + 1)
                ind2 = EV%r_ix
                do l = 1, merge(2, EV%lmaxnu_pert - 1, EV%tail_nu > 0)
                    ind = ind + 1
                    ind2 = ind2 + 1
                    ayprime(:, ind) = -a2*(denlk(:, l)*ay(:, ind2 - 1) - denlk2(:, l)*ay(:, ind2 + 1)) &
                        + (denlk(:, l)*ay(:, ind - 1) - denlk2(:, l)*ay(:, ind + 1))
                end do
                ind = ind + 1
                ind2 = ind2 + 1
                if (EV%tail_nu > 0) then
                    ayprime(:, ind) = denlk(:, 3)*ay(:, ind - 1)
                    call HierarchyTail(EV%tail_nu, tail_modes_T, k, 0._dl, denlk2(:, 3), &
                        ay(1, ind), ayprime(1, ind))
                    do l = 0, 2*EV%tail_nu
                        ayprime(:, ind + l) = ayprime(:, ind + l) - a2*ayprime(:, ind2 + l)
                    end do
                else
                    ayprime(:, ind) = k*(ay(:, ind - 1) - a2*ay(:, ind2 - 1)) - (EV%lmaxnu_pert + 1)*cothxor*ay(:, ind)
                    if (State%closed) ayprime(:, ind) = merge( &
                        denlk(:, EV%lmaxnu_pert)*(ay(:, ind - 1) - a2*ay(:, ind2 - 1)), &
                        ayprime(:, ind), abs(Kf(:, EV%lmaxnu_pert)) < 1e-6_dl)
                end if
            end if
        end if

        if (associated(OutputTransfer) .or. associated(OutputSources)) then
            if (TightCoupling .or. EV%no_phot_multpoles) then
                E = 0
                Edot = 0
            else
                E(:, 2) = ay(:, EV%polind + 2)
                Edot(:, 2) = ayprime(:, EV%polind + 2)
                if (EV%lmaxgpol > 2) then
                    E(:, 3) = ay(:, EV%polind + 3)
                    Edot(:, 3) = ayprime(:, EV%polind + 3)
                else ! closed case
                    E(:, 3) = 0
                    Edot(:, 3) = 0
                end if
            end if
            if (EV%no_nu_multpoles) then
                pirdot = 0
                qrdot = -4*dz/3
            end if
            if (EV%no_phot_multpoles) then
                pigdot = 0
                octg = 0
                octgdot = 0
                qgdot = -4*dz/3
            else
                if (EV%lmaxg == 2) then ! closed case
                    octg = 0
                    octgdot = 0
                else if (.not. TightCoupling) then
                    octg = ay(:, EV%g_ix + 3)
                    octgdot = ayprime(:, EV%g_ix + 3)
                end if
                if (any_tight) then
                    if (mixed) then
                        ! values of the modes without tight coupling, restored below
                        octg_free = octg
                        octgdot_free = octgdot
                        E_free = E
                        Edot_free = Edot
                    end if
                    E(:, 2) = pig/4 - 5._dl/8*pigdot/opacity
                    octg = 3._dl/7*k/opacity*pig
                    E(:, 3) = 3._dl/7*k/opacity*E(:, 2)
                    Edot(:, 2) = pigdot/4
                    Edot(:, 3) = 0
                    octgdot = 0
                    if (mixed) then
                        ! tight coupling values only for the tightly coupled modes
                        octg = merge(octg, octg_free, tight)
                        octgdot = merge(octgdot, octgdot_free, tight)
                        E(:, 2) = merge(E(:, 2), E_free(:, 2), tight)
                        E(:, 3) = merge(E(:, 3), E_free(:, 3), tight)
                        Edot(:, 2) = merge(Edot(:, 2), Edot_free(:, 2), tight)
                        Edot(:, 3) = merge(Edot(:, 3), Edot_free(:, 3), tight)
                    end if
                end if
            end if
            if (cosmological_constant) then
                dgrho_de = 0
                dgq_de = 0
            end if

            dgpi = grhor_t*pir + grhog_t*pig
            dgpi_diff = 0 ! sum (3*p_nu -rho_nu)*pi_nu
            pidot_sum = grhog_t*pigdot + grhor_t*pirdot
            clxnu = 0
            if (State%CP%Num_Nu_massive /= 0) then
                ! clxnu only needed for transfer, window and custom source outputs
                if (associated(OutputTransfer) .or. windows .or. custom_sources) then
                    call MassiveNuVarsOut(EV, ay, ayprime, a, adotoa, dgpi, dgpi_diff, pidot_sum, clxnu)
                else
                    call MassiveNuVarsOut(EV, ay, ayprime, a, adotoa, dgpi, dgpi_diff, pidot_sum)
                end if
            end if
            gpres = gpres_noDE + w_dark_energy_t*grhov_t
            diff_rhopi = pidot_sum - (4*dgpi + dgpi_diff)*adotoa
            ! dark energy classes with is_cosmological_constant set are assumed to have no anisotropic stress term
            if (.not. cosmological_constant) then
                do m = 1, W
                    diff_rhopi(m) = diff_rhopi(m) + &
                        State%CP%DarkEnergy%diff_rhopi_Add_Term((dgrho_de(m)), (dgq_de(m)), grho, &
                        gpres, w_dark_energy_t, State%grhok, adotoa, &
                        Kf(m, 1), k(m), grhov_t, (z(m)), k2(m), ayprime(m, :), ay(m, :), EV%w_ix)
                end do
            end if
            phi = -((dgrho + 3*dgq*adotoa/k)/Kf(:, 1) + dgpi)/(2*k2)

            if (associated(OutputTransfer)) then
                OutputTransfer(:, Transfer_kh) = k/(State%CP%H0/100._dl)
                OutputTransfer(:, Transfer_cdm) = clxc
                OutputTransfer(:, Transfer_b) = clxb
                OutputTransfer(:, Transfer_g) = clxg
                OutputTransfer(:, Transfer_r) = clxr
                OutputTransfer(:, Transfer_nu) = clxnu
                OutputTransfer(:, Transfer_tot) = dgrho_matter/grho_matter ! includes neutrinos
                OutputTransfer(:, Transfer_nonu) = (grhob_t*clxb + grhoc_t*clxc)/(grhob_t + grhoc_t)
                OutputTransfer(:, Transfer_tot_de) = dgrho/grho_matter
                ! Transfer_Weyl is k^2Phi, where Phi is the Weyl potential
                OutputTransfer(:, Transfer_Weyl) = k2*phi
                ! k^2 times the Newtonian-gauge potentials, which differ from the Weyl potential
                ! by the total anisotropic stress: Psi_N = Phi - dgpi/2/k^2, Phi_N = Phi + dgpi/2/k^2
                OutputTransfer(:, Transfer_Psi_N) = k2*phi - dgpi/2
                OutputTransfer(:, Transfer_Phi_N) = k2*phi + dgpi/2
                OutputTransfer(:, Transfer_Newt_vel_cdm) = -k*sigma/adotoa
                OutputTransfer(:, Transfer_Newt_vel_baryon) = -k*(vb + sigma)/adotoa
                OutputTransfer(:, Transfer_vel_baryon_cdm) = vb
                if (do21cm) then
                    Tspin = State%CP%Recomb%T_s(a)
                    xe = State%CP%Recomb%x_e(a)
                    Trad = State%CP%TCMB/a

                    tau_eps = a*line21_const*State%Nnow/a**3/adotoa/Tspin/1000
                    do m = 1, W
                        Delta_source2(m) = Get21cm_source2(a, (clxb(m)), clxg(m)/4, (Delta_TM(m)), (Delta_xe(m)), &
                            Tmat, Trad, xe, k(m)*(z(m) + vb(m))/adotoa/3)
                    end do
                    tau_fac = tau_eps/(exp(tau_eps) - 1)
                    if (State%CP%SourceTerms%use_21cm_mK) then
                        Tb = (1 - exp(-tau_eps))*a*1000 ! times Tspin - Trad, which is zero at high redshift
                        monopole_fac = Tb*Trad
                        Tb = Tb*(Tspin - Trad)
                    else
                        Tb = 1
                        monopole_fac = Trad/(Tspin - Trad)
                    end if
                    OutputTransfer(:, Transfer_monopole) = Tb*clxb + monopole_fac*Delta_source2 &
                        + Tb*(tau_fac - 1)*(clxb - (Delta_source2 + clxg/4))
                    OutputTransfer(:, Transfer_vnewt) = Tb*tau_fac*k*(vb + sigma)/adotoa
                    OutputTransfer(:, Transfer_Tmat) = Tb*Delta_TM
                end if
            end if
            if (associated(OutputSources)) then

                OutputSources = 0
                call EV%ThermoData%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
                    visibility, dvisibility, ddvisibility, exptau, lenswindow)

                tau0 = State%tau0
                phidot = (1.0d0/2.0d0)*(adotoa*(-dgpi - 2*k2*phi) + dgq*k - &
                    diff_rhopi + k*sigma*(gpres + grho))/k2
                ! time derivative of shear
                sigmadot = -adotoa*sigma - 1.0d0/2.0d0*dgpi/k + k*phi
                if (flat) then
                    ang_dist = tau0 - tau ! f_K(x) = x
                else
                    ang_dist = f_K(tau0 - tau)
                end if

                if (rayleigh) then
                    clxg_b = clxg
                    qg_b = qg
                    qgdot_b = qgdot
                    pig_b = pig
                    pigdot_b = pigdot
                    octg_b = octg
                    octgdot_b = octgdot
                    E_b = E
                    Edot_b = Edot
                    opacity_b = opacity
                    ix_source = 3 + State%num_redshiftwindows + State%num_extra_redshiftwindows + &
                        State%CP%CustomSources%num_custom_sources
                end if
                thomson_channel = merge(1, 0, baryon_effect .and. num_rayleigh > 0)
                ! Channel 0 has the photons above, the only channel without Rayleigh scattering. The last channel done has only
                ! Thomson scattering. This gives the standard sources, and the photon variables and opacity are also those
                ! for any other sources below
                do channel = num_rayleigh, thomson_channel, -1
                    if (rayleigh) then
                        clxg = clxg_b
                        qg = qg_b
                        qgdot = qgdot_b
                        pig = pig_b
                        pigdot = pigdot_b
                        octg = octg_b
                        octgdot = octgdot_b
                        E = E_b
                        Edot = Edot_b
                        if (channel == 0) then
                            call EV%ThermoData%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
                                visibility, dvisibility, ddvisibility, exptau, lenswindow)
                        else
                            call EV%ThermoData%RayleighIonizationFunctions(channel, tau, opacity, dopacity, ddopacity, &
                                visibility, dvisibility, ddvisibility, exptau)
                            extra = EV%ThermoData%RayleighOpacity(tau, channel)
                            if (EV%no_phot_multpoles) then
                                clxg = clxg - 4/k*extra*(vb + z)
                            else
                                ix = EV%rayleigh_ix + (channel - 1)*EV%rayleigh_stride
                                clxg = clxg + ay(:, ix)
                                if (any_tight) then
                                    qg = qg + (extra*drag_g + denlk(:, 1)*ay(:, ix))/(opacity_b + extra)
                                    ! quadrupoles inversely proportional to the opacity
                                    ratio = opacity_b/(opacity_b + extra)
                                    pig = ratio*pig
                                    pigdot = ratio*pigdot
                                    E = ratio*E
                                    Edot = ratio*Edot
                                end if
                                if (.not. TightCoupling) then
                                    ix_pol = ix + EV%lmaxg - 1
                                    ! (variables are zero for tightly coupled modes of a batch)
                                    qg = merge(qg, qg_b + ay(:, ix + 1), tight)
                                    qgdot = qgdot + ayprime(:, ix + 1)
                                    pig = merge(pig, pig_b + ay(:, ix + 2), tight)
                                    pigdot = merge(pigdot, pigdot_b + ayprime(:, ix + 2), tight)
                                    if (EV%lmaxg > 2) then
                                        octg = octg + ay(:, ix + 3)
                                        octgdot = octgdot + ayprime(:, ix + 3)
                                    end if
                                    do l = 2, min(3, EV%lmaxgpol)
                                        E(:, l) = merge(E(:, l), E_b(:, l) + ay(:, ix_pol + l), tight)
                                        Edot(:, l) = merge(Edot(:, l), Edot_b(:, l) + ayprime(:, ix_pol + l), tight)
                                    end do
                                end if
                            end if
                        end if
                    end if

                    ! quadrupole source derivatives; polter = pi_g/10 + 3/5 E_2
                    polter = pig/10 + 9._dl/15*E(:, 2)
                    polterdot = (1.0d0/10.0d0)*pigdot + (3.0d0/5.0d0)*Edot(:, 2)
                    polterddot = -2.0d0/25.0d0*adotoa*dgq/(k*Kf(:, 1)) - 4.0d0/75.0d0*adotoa* &
                        k*sigma - 4.0d0/75.0d0*dgpi - 2.0d0/75.0d0*dgrho/Kf(:, 1) - 3.0d0/ &
                        50.0d0*k*octgdot*Kf(:, 2) + (1.0d0/25.0d0)*k*qgdot - 1.0d0/5.0d0 &
                        *k*Kf(:, 2)*Edot(:, 3) + (-1.0d0/10.0d0*pig + (7.0d0/10.0d0)* &
                        polter - 3.0d0/5.0d0*E(:, 2))*dopacity + (-1.0d0/10.0d0*pigdot &
                        + (7.0d0/10.0d0)*polterdot - 3.0d0/5.0d0*Edot(:, 2))*opacity
                    ! Temperature source terms, after integrating by parts in conformal time

                    ! 2phi' term (\phi' + \psi' in Newtonian gauge), phi is the Weyl potential
                    ISW = 2*phidot*exptau
                    monopole_source = (-etak/(k*Kf(:, 1)) + 2*phi + clxg/4)*visibility
                    doppler = ((sigma + vb)*dvisibility + (sigmadot + vbdot)*visibility)/k
                    quadrupole_source = (5.0d0/8.0d0)*(3*polter*ddvisibility + 6*polterdot*dvisibility &
                        + (k**2*polter + 3*polterddot)*visibility)/k**2

                    OutputSources(:, 1) = ISW + doppler + monopole_source + quadrupole_source
                    if (tau < tau0) then
                        ! E polarization source
                        OutputSources(:, 2) = visibility*polter*(15._dl/8._dl)/(ang_dist**2*k2)
                        ! factor of four because no 1/16 later
                    end if
                    ! (exit on a constant, as gfortran does not vectorize the equations above if they are in a loop)
                    if (.not. rayleigh) exit
                    if (channel > thomson_channel) then
                        ! T and E sources for each frequency are after all the other integrated sources
                        ix = ix_source + 2*(channel - thomson_channel)
                        if (ix <= size(OutputSources, 2)) OutputSources(:, ix - 1:ix) = OutputSources(:, 1:2)
                    end if
                end do
                if (rayleigh) then
                    ! Use differences from the standard sources
                    do ix = ix_source + 2, ix_source + 2*(num_rayleigh - thomson_channel), 2
                        if (ix <= size(OutputSources, 2)) &
                            OutputSources(:, ix - 1:ix) = OutputSources(:, ix - 1:ix) - OutputSources(:, 1:2)
                    end do
                end if

                if (size(OutputSources, 2) > 2) then
                    ! Get lensing sources
                    if (tau > State%tau_maxvis .and. tau0 - tau > 0.1_dl) then
                        if (flat) then
                            OutputSources(:, 3) = -2*phi*(tau - State%tau_maxvis)/((tau0 - State%tau_maxvis)*ang_dist)
                        else
                            OutputSources(:, 3) = -2*phi*f_K(tau - State%tau_maxvis)/(f_K(tau0 - State%tau_maxvis)* &
                                ang_dist)
                        end if
                        ! We include the lensing factor of two here
                    end if
                end if
                if (windows .and. size(OutputSources, 2) > 3) then
                    ! Window sources need room in OutputSources and EV%OutputStep on the TimeSteps grid; the time
                    ! evolution (GetOutputEvolutionFork) passes only the 3 CMB sources, with OutputStep = 0
                    ! (mode by mode: the window terms are not written for W modes)
                    do m = 1, W
                        call output_window_sources(EV, OutputSources(m, :), ay(m, :), ayprime(m, :), tau, a, adotoa, &
                            grho, gpres, k(m), (etak(m)), (z(m)), ayprime(m, ix_etak), (phi(m)), (phidot(m)), &
                            (sigma(m)), (sigmadot(m)), (dgrho(m)), (clxg(m)), (clxb(m)), (clxc(m)), (clxnu(m)), &
                            (Delta_TM(m)), (Delta_xe(m)), (dgq(m)), (qg(m)), (vb(m)), (qgdot(m)), (vbdot(m)), &
                            (dgpi(m)), (pig(m)), (pigdot(m)), (diff_rhopi(m)), (polter(m)), (polterdot(m)), &
                            (polterddot(m)), (octg(m)), (octgdot(m)), (E(m, :)), (Edot(m, :)), opacity, dopacity, &
                            ddopacity, visibility, dvisibility, ddvisibility, exptau, Kf(m, 1), Kf(m, 2))
                    end do
                end if
                if (custom_sources) then
                    select type (DE => State%CP%DarkEnergy)
                    class is (TDarkEnergyEqnOfState)
                        cs2_de = DE%cs2_lam
                    class default
                        cs2_de = 1
                    end select
                    ! dark energy density can be set to zero early on
                    grhov_nonzero = merge(grhov_t, 1._dl, grhov_t /= 0)
                    call c_f_procpointer(CP%CustomSources%c_source_func, custom_sources_func)

                    do m = 1, W
                        call custom_sources_func(CustomSources(m, :), tau, a, adotoa, grho, gpres, w_dark_energy_t, &
                            cs2_de, grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t, k(m), (etak(m)), &
                            ayprime(m, ix_etak), (phi(m)), (phidot(m)), (sigma(m)), (sigmadot(m)), (dgrho(m)), &
                            (clxg(m)), (clxb(m)), (clxc(m)), (clxr(m)), (clxnu(m)), dgrho_de(m)/grhov_nonzero, &
                            (delta_p_b(m)), (dgq(m)), (qg(m)), (qr(m)), dgq_de(m)/grhov_nonzero, (vb(m)), (qgdot(m)), &
                            (qrdot(m)), (vbdot(m)), (dgpi(m)), (pig(m)), (pir(m)), (pigdot(m)), (pirdot(m)), &
                            (diff_rhopi(m)), (polter(m)), (polterdot(m)), (polterddot(m)), (octg(m)), &
                            (octgdot(m)), (E(m, :)), (Edot(m, :)), opacity, dopacity, ddopacity, visibility, &
                            dvisibility, ddvisibility, exptau, tau0, State%tau_maxvis, Kf(m, :), f_K)
                    end do
                end if
            end if
        end if
    end block
