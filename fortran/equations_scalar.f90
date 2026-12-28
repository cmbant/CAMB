    ! Generated from fortran/equations/scalar.eqs by fortran/equations/generate.py: do not edit. Change the equations
    ! file and run "python fortran/equations/generate.py"; the format is described in fortran/equations/README.md.
    !
    ! Scalar perturbation equations: time derivatives, and the line of sight sources and transfer outputs.
    !
    ! This file is not compiled on its own. It is a block construct included (Fortran include) in two routines,
    ! which define the integer parameter W, the number of k modes evaluated together, and the names used here:
    !   derivs_modes, internal to derivs (equations.f90), W = 1: a single mode, used for all models
    !   derivs_batch (equations_batch.f90), W = batch_width: modes evolved in lockstep (see that file)
    ! so both get the same equations. The helper routines it calls are in equations_scalar_helpers.f90, included as
    ! internal procedures of the same routines.
    !
    ! Names supplied by the including routine (as dummy arguments for W = 1, associated with the components of
    ! the batch for W = batch_width):
    !   EV: the EvolutionVars of the (first) mode, giving the variable layout, approximations and flags
    !   n, tau, ay(W, n/W), ayprime(W, n/W): number of variables, time, variables and their derivatives
    !   k(W), k2(W), denlk, denlk2, polfack, Kf (W, max_l_evolve): data of each mode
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
    ! Anything that depends on k is an array over the W modes, mode index first. Arrays passed to routines are
    ! parenthesised, i.e. passed as values, so that they are not addressable and are kept in registers.
    ! In a batch, modes end tight coupling at their own times: in between, all modes have the variables without tight
    ! coupling but some still use the tight coupling equations (mixed is true).

    block
        integer l, ix, iq, nu, m
        logical mixed
        real(dl) :: a, cs2, opacity, opacitydot, a2, grhob_t, grhoc_t, grhor_t
        real(dl) :: grhog_t, grhov_t, w_dark_energy_t, grhormass, rhonu(max_nu), pnu(max_nu), am, aq
        real(dl) :: grhonu_i, gpnu_i, grhonu_t, gpres_nu, wnu(max_nu), grho_matter, grho, gpres_noDE
        real(dl) :: adotoa, cothxor, cothxor_phot, photbar, pb43, Tmat, xe_saha, drag
        real(dl) :: tau_c, fb, tau_slip, dln_tau_c, dln_tau_slip, slip_fac, gpres_bg, adotdota
        real(dl) :: xe, Trad, wing_t, wing2_t, winv_t, am_f, nu_pdot, nu_cs2
        real(dl) :: v, grhormass_o, am_o, aqdot, vdot, rhonudot, grho_o, gpnu_o
        real(dl) :: grhonu_sum, gpres, Tspin_t, xe_t, Trad_t, tau_eps, tau_fac, Tb_1
        real(dl) :: monopole_fac, Tb, a_s, opacity_s, opacity_sdot, opacity_sddot, visibility, visibilitydot
        real(dl) :: visibilityddot, exptau, lenswindow, ang_dist, cs2_de, grhov_nonzero
        real(dl), dimension(W) :: etak, clxc, clxb, vb, dgrho_cb, dgq_b, f_clx, f_q
        real(dl), dimension(W) :: clx_nu, q_nu, clx_int, flux_int, dgrho_matter, dgq_matter, z_m, dz
        real(dl), dimension(W) :: clxr, qr, pir, pig, clxg, qg, dgrho_noDE, dgq_noDE
        real(dl), dimension(W) :: dgrho_de, dgq_de, dgrho, dgq, z, sigma, etakdot, clxcdot
        real(dl), dimension(W) :: clxbdot, clxgdot, Tg, Delta_TM, delta_p_b, Delta_xe, xe_pert, E2
        real(dl), dimension(W) :: polter, pigdot_2, octg, pigdot, vbdot, vbdot_exact, slip_1, vbdot_0
        real(dl), dimension(W) :: sigma_g, pig_1, vgdot_1, sigma_gdot, vgdot, slip_2, slip, qgdot
        real(dl), dimension(W) :: E3, E2dot, clxrdot, qrdot, pirdot, octr, Delta_TCMB, Tgdot
        real(dl), dimension(W) :: Ts, Tsdot, xe_pertdot, polter_line, Delta_source2, f_p, f_pi, Hsigma_k
        real(dl), dimension(W) :: nu_relax, nu_damp, nu_G11, clx_rate, p_rate, q_rate, pi_rate, nu_static
        real(dl), dimension(W) :: psi_N, f_clxdot, f_pdot, f_qdot, f_pidot, E2_s, E3_s, E2_sdot
        real(dl), dimension(W) :: E3_sdot, octg_s, octg_sdot, clxnu_i, pinu, pinudot, pi_int, pidot_int
        real(dl), dimension(W) :: clxnu_int, dgrhonu, dgpi, dgpi_diff, pidot_sum, clxnu, diff_rhopi_noDE, diff_rhopi
        real(dl), dimension(W) :: phi, source2_t, phidot, sigmadot, polter_s, polter_sdot, polter_sddot, ISW
        real(dl), dimension(W) :: monopole, doppler, quadrupole, E2_s_free, E2_sdot_free, E3_s_free, E3_sdot_free, &
            octg_s_free
        real(dl), dimension(W) :: octg_sdot_free, pig_free, pigdot_free
        logical expand_slip(W)

        ! Only some modes of a batch tightly coupled
        mixed = W > 1 .and. any(tight) .and. .not. EV%TightCoupling

        ! ================================================================================================= Background
        if (any(tight) .or. (.not. EV%no_phot_multpoles .and. tau < EV%ThermoData%tight_tau)) then
            ! opacity' is also used for the slip after tight coupling, before tight_tau
            call EV%ThermoData%Values(tau, a, cs2, opacity, opacitydot)
        else
            call EV%ThermoData%Values(tau, a, cs2, opacity)
        end if
        a2 = a*a
        etak = ay(:, ix_etak)
        clxc = ay(:, ix_clxc)
        clxb = ay(:, ix_clxb)
        vb = ay(:, ix_vb)
        grhob_t = State%grhob/a
        grhoc_t = State%grhoc/a
        grhor_t = State%grhornomass/a2
        grhog_t = State%grhog/a2
        if (EV%is_cosmological_constant) then
            grhov_t = State%grhov*a2
            w_dark_energy_t = -1._dl
        else
            call State%CP%DarkEnergy%BackgroundDensityAndPressure(State%grhov, a, grhov_t, w_dark_energy_t)
        end if
        ! 8 pi a^2 sum rho_i clx_i, baryons and CDM
        dgrho_cb = grhob_t*clxb + grhoc_t*clxc
        ! 8 pi a^2 sum (rho_i + p_i) v_i, baryons
        dgq_b = grhob_t*vb
        ! ========================================================================================== Massive
        ! neutrinos
        ! Densities and heat fluxes, as fractions of the mean density of each eigenstate, and totals
        grhonu_t = 0
        gpres_nu = 0
        dgrho_matter = dgrho_cb
        dgq_matter = dgq_b
        !DIR$ LOOP COUNT MIN(1), AVG(1)
        do nu = 1, State%CP%Nu_mass_eigenstates
            grhormass = State%grhormass(nu)/a**2
            ! Density and pressure as ratio to massless neutrinos
            call ThermalNuBackground%rho_P(a*State%nu_masses(nu), rhonu(nu), pnu(nu))
            if (EV%nu_fluid(nu)) then
                f_clx = ay(:, EV%nu_ix(nu))
                f_q = ay(:, EV%nu_ix(nu) + 2)
                clx_nu = f_clx
                q_nu = f_q
            else
                am = a*State%nu_masses(nu)
                clx_int = 0
                flux_int = 0
                !DIR$ LOOP COUNT MIN(3), AVG(3)
                do iq = 1, EV%nq(nu)
                    aq = am/State%NuPerturbations%nu_q(iq)
                    clx_int = clx_int + State%NuPerturbations%nu_int_kernel(iq)*ay(:, EV%nu_ix(nu) + (iq - &
                        1)*(EV%lmaxnu_tau(nu) + 1))*sqrt(1._dl + aq*aq)
                    flux_int = flux_int + State%NuPerturbations%nu_int_kernel(iq)*ay(:, EV%nu_ix(nu) + (iq - &
                        1)*(EV%lmaxnu_tau(nu) + 1) + 1)
                end do
                do iq = EV%nq(nu) + 1, State%NuPerturbations%nqmax
                    aq = am/State%NuPerturbations%nu_q(iq)
                    clx_int = clx_int + State%NuPerturbations%nu_int_kernel(iq)*(ay(:, EV%r_ix) + &
                        (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ay(:, &
                        EV%nu_pert_ix))*sqrt(1._dl + aq*aq)
                    flux_int = flux_int + State%NuPerturbations%nu_int_kernel(iq)*(ay(:, EV%r_ix + 1) + &
                        (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ay(:, EV%nu_pert_ix + 1))
                end do
                q_nu = flux_int/rhonu(nu)
                clx_nu = clx_int/rhonu(nu)
            end if
            grhonu_i = grhormass*rhonu(nu)
            gpnu_i = grhormass*pnu(nu)
            grhonu_t = grhonu_t + grhonu_i
            gpres_nu = gpres_nu + gpnu_i
            ! 8 pi a^2 sum rho_i clx_i, all matter
            dgrho_matter = dgrho_matter + grhonu_i*clx_nu
            dgq_matter = dgq_matter + grhonu_i*q_nu
            wnu(nu) = pnu(nu)/rhonu(nu)
        end do
        grho_matter = grhonu_t + grhob_t + grhoc_t
        grho = grho_matter + grhor_t + grhog_t + grhov_t
        ! without dark energy
        gpres_noDE = gpres_nu + (grhor_t + grhog_t)/3._dl
        if (State%flat) then
            adotoa = sqrt(grho/3._dl)
            cothxor = 1._dl/tau
        else
            adotoa = sqrt((grho + State%grhok)/3._dl)
            ! 1/tau in the flat case
            cothxor = 1._dl/State%tanfunc(tau/State%curvature_radius)/State%curvature_radius
            ! The same for photons, from the time of last scattering after recombination
            if (tau > max(State%taurend, 1.1_dl*State%tau_maxvis)) then
                cothxor_phot = 1._dl/State%tanfunc((tau - &
                    State%tau_maxvis)/State%curvature_radius)/State%curvature_radius
            else
                ! (flat models always use the tail for the photons)
                cothxor_phot = cothxor
            end if
        end if
        ! ================================================================================================= Densities
        if (EV%no_nu_multpoles) then
            ! Radiation streaming approximation (arXiv:1104.2933), dropping opacity terms in the velocity: the
            ! radiation
            ! follows the potentials of the matter alone
            z_m = (0.5_dl*dgrho_matter/k + etak)/adotoa
            dz = -adotoa*z_m - 0.5_dl*dgrho_matter/k
            clxr = -4._dl*dz/k
            qr = -4._dl/3._dl*z_m
            pir = 0._dl
        else
            clxr = ay(:, EV%r_ix)
            qr = ay(:, EV%r_ix + 1)
            pir = ay(:, EV%r_ix + 2)
        end if
        if (EV%no_phot_multpoles) then
            pig = 0._dl
            if (.not. EV%no_nu_multpoles) then
                z_m = (0.5_dl*dgrho_matter/k + etak)/adotoa
                dz = -adotoa*z_m - 0.5_dl*dgrho_matter/k
                clxg = -4._dl*dz/k - 4._dl/k*opacity*(vb + z_m)
                qg = -4._dl/3._dl*z_m
            else
                clxg = clxr - 4._dl/k*opacity*(vb + z_m)
                qg = qr
            end if
        else
            clxg = ay(:, EV%g_ix)
            qg = ay(:, EV%g_ix + 1)
            if (.not. EV%TightCoupling) then
                pig = ay(:, EV%g_ix + 2)
            else
                pig = 0._dl
            end if
        end if
        dgrho_noDE = dgrho_matter + grhog_t*clxg + grhor_t*clxr
        dgq_noDE = dgq_matter + grhog_t*qg + grhor_t*qr
        ! photon over baryon density
        photbar = grhog_t/grhob_t
        pb43 = 4._dl/3._dl*photbar
        ! ================================================================================================ Dark
        ! energy
        if (.not. EV%is_cosmological_constant) then
            call DarkEnergyStressEnergy(a, (dgq_noDE), (dgrho_noDE), grho, grhov_t, w_dark_energy_t, gpres_noDE, &
                (etak), adotoa, k, Kf(:, 1), ay, ayprime, n/W, EV%w_ix, dgrho_de, dgq_de)
            dgrho = dgrho_noDE + dgrho_de
            dgq = dgq_noDE + dgq_de
        else
            dgrho = dgrho_noDE
            dgq = dgq_noDE
        end if
        ! ================================================================================================
        ! Constraints
        ! z from eta, for numerical stability
        z = (0.5_dl*dgrho/k + etak)/adotoa
        if (State%flat) then
            sigma = z + 1.5_dl*dgq/k2
            etakdot = 0.5_dl*dgq
            ayprime(:, ix_etak) = etakdot
        else
            sigma = (z + 1.5_dl*dgq/k2)/Kf(:, 1)
            etakdot = 0.5_dl*dgq + State%curv*z
            ayprime(:, ix_etak) = etakdot
        end if
        if (.not. EV%is_cosmological_constant) then
            call DarkEnergyEvolve(w_dark_energy_t, EV%w_ix, a, adotoa, k, (z), ay, ayprime, n/W)
        end if
        ! ================================================================================================= Matter
        clxcdot = -k*z
        ayprime(:, ix_clxc) = clxcdot
        clxbdot = -k*(z + vb)
        ayprime(:, ix_clxb) = clxbdot
        ! also needed where clxg is not evolved
        clxgdot = -k*(4._dl/3._dl*z + qg)
        ! Baryon pressure perturbation, from the sound speed or the matter temperature
        if (EV%evolve_baryon_cs) then
            if (a > State%CP%Recomb%min_a_evolve_Tm) then
                Tmat = State%CP%Recomb%T_m(a)
            else
                Tmat = State%CP%TCMB/a
            end if
            if (EV%evolve_TM) then
                Tg = ay(:, EV%Tg_ix)
                Delta_TM = Tg
            else
                Delta_TM = clxg/4._dl
            end if
            delta_p_b = barssc0*(1._dl - 0.75_dl*State%CP%Yhe + (1._dl - &
                State%CP%Yhe)*opacity*a2/State%akthom)*Tmat*(clxb + Delta_TM)
        else
            Delta_TM = clxg/4._dl
            delta_p_b = cs2*clxb
        end if
        if (State%CP%Evolve_delta_xe) then
            if (EV%saha) then
                xe_saha = State%CP%Recomb%x_e(a)
                Delta_xe = (1._dl - xe_saha)/(2._dl - xe_saha)*(-clxb + (3._dl/2._dl + CB1/Tmat)*Delta_TM)
            else
                xe_pert = ay(:, EV%xe_ix)
                Delta_xe = xe_pert
            end if
        else
            Delta_xe = 0._dl
        end if
        if (.not. EV%TightCoupling .and. .not. EV%no_phot_multpoles) then
            E2 = ay(:, EV%polind + 2)
            ! 2/15*(3/4 pig + 9/2 E2)
            polter = pig/10._dl + 9._dl/15._dl*E2
            pigdot_2 = denlk(:, 2)*qg - opacity*(pig - polter) + 8._dl/15._dl*k*sigma
            ! (no l=3 in closed models with hierarchies stopping at l=2)
            if (EV%lmaxg > 2) then
                octg = ay(:, EV%g_ix + 3)
                pigdot = pigdot_2 - denlk2(:, 2)*octg
                ayprime(:, EV%g_ix + 2) = pigdot
            else
                pigdot = pigdot_2
                ayprime(:, EV%g_ix + 2) = pigdot
            end if
        end if
        ! ============================================================================================ Baryon
        ! velocity
        if (EV%no_phot_multpoles) then
            ! The velocity relative to the photons relaxes to its terminal value at the drag rate (limited if very
            ! fast)
            drag = pb43*opacity + adotoa
            vbdot = -dz - min(drag, baryon_drag_max_rate_boosted*adotoa)*(vb - 0.75_dl*qg - (dz - 0.75_dl*adotoa*qg &
                + k*delta_p_b)/drag)
            ayprime(:, ix_vb) = vbdot
        else
            vbdot_exact = -adotoa*vb + k*delta_p_b - photbar*opacity*(4._dl/3._dl*vb - qg)
            tau_c = 1._dl/opacity
            fb = 1._dl/(1._dl + pb43)
            ! relaxation time of vb - 3/4*qg
            tau_slip = tau_c*fb
            expand_slip = tight .or. (k*tau_slip < slip_ep_boosted .and. tau < EV%ThermoData%tight_tau)
            if (any(expand_slip)) then
                ! Expansion in tau_c = 1/opacity, derived in docs/TightCoupling.ipynb. With slip = (vb - 3/4*qg)', the
                ! exact equations are
                ! vb' = [-adotoa*vb + k*delta_p_b + k/4*pb43*(clxg - 2*Kf(1)*pig)]/(1 + pb43) + pb43/(1 + pb43)*slip
                ! 3/4*qg' = vb' - slip
                ! and slip and (in tight coupling) pig are expanded in tau_c, leaving out some small terms given in
                ! the
                ! notebook. After tight coupling ends, the slip is found in the same way from the evolved pig.
                dln_tau_c = -opacitydot*tau_c
                dln_tau_slip = dln_tau_c + adotoa*pb43*fb
                slip_fac = dln_tau_c - 2._dl*adotoa*fb
                gpres_bg = gpres_noDE + w_dark_energy_t*grhov_t
                adotdota = (adotoa*adotoa - State%curv - gpres_bg)/2._dl
                ! First order. Uses the expansion of vb - 3/4*qg, as errors in the evolved difference would otherwise
                ! grow
                slip_1 = tau_slip*(slip_fac*(-adotoa*vb + k*(delta_p_b - clxg/4._dl)) - adotdota*vb - &
                    k/2._dl*adotoa*clxg + k*(cs2*clxbdot - clxgdot/4._dl))
                vbdot_0 = (-adotoa*vb + k*delta_p_b + k/4._dl*pb43*clxg)*fb
                if (any(tight)) then
                    if (mixed) then
                        ! values of the modes without tight coupling, restored below
                        pig_free = pig
                        pigdot_free = pigdot
                    end if
                    ! Newtonian gauge photon velocity
                    sigma_g = sigma + 3._dl/4._dl*qg
                    pig_1 = 32._dl/45._dl*k*tau_c*sigma_g
                    ! Time derivatives of the shear + 3/4*qg, and pig, from the first-order results
                    vgdot_1 = vbdot_0 - (k/2._dl*pb43*Kf(:, 1)*pig_1 + slip_1)*fb
                    sigma_gdot = -2._dl*adotoa*sigma - (grhog_t*pig_1 + grhor_t*pir)/k + etak/Kf(:, 1) + vgdot_1
                    pigdot_tc = 32._dl/45._dl*k*tau_c*(sigma_gdot + dln_tau_c*sigma_g)
                    pig = pig_1
                    pigdot = pigdot_tc
                    if (mixed) then
                        pig = merge(pig, pig_free, tight)
                        pigdot = merge(pigdot, pigdot_free, tight)
                    end if
                end if
                ! Main second-order terms of the slip
                vgdot = vbdot_0 - (k/2._dl*pb43*Kf(:, 1)*pig + slip_1)*fb
                slip_2 = slip_1 + tau_slip*(k/2._dl*Kf(:, 1)*(pigdot + (2._dl*adotoa + slip_fac)*pig) - &
                    (2._dl*dln_tau_slip + 2._dl*adotoa + slip_fac)*slip_1 - tau_slip*k2/3._dl*vgdot)
                ! After tight coupling, also relax vb - 3/4*qg to its value in the expansion (at a rate that does not
                ! limit
                ! the step size), otherwise errors in the slip accumulate
                slip = merge(slip_2, slip_2 - k*(vb - 3._dl/4._dl*qg - tau_slip*(-adotoa*vb + k*(delta_p_b - &
                    clxg/4._dl + Kf(:, 1)*pig/2._dl) - slip_2)), tight)
                if (any(tight)) then
                    if (mixed) then
                        ! values of the modes without tight coupling, restored below
                        pig_free = pig
                    end if
                    ! pig to third order: [1 - 11/6*tau_c*d/dtau + 83/18*(tau_c*d/dtau)**2 - 29/70*(k*tau_c)**2*Kf(2)]
                    ! acting on 32/45*k*tau_c*(sigma + 3/4*qg), where in the third-order terms qg'' is from the
                    ! pressure
                    pig_tc = pig_1 - 11._dl/6._dl*tau_c*pigdot_tc + &
                        32._dl/45._dl*k*tau_c**3*(83._dl/18._dl*(3._dl*dln_tau_c*sigma_gdot + &
                        2._dl*dln_tau_c**2*sigma_g + pb43*fb*k/4._dl*clxgdot) - 29._dl/70._dl*k2*Kf(:, 2)*sigma_g)
                    pig = pig_tc
                    if (mixed) then
                        pig = merge(pig, pig_free, tight)
                    end if
                end if
                vbdot = merge(vbdot_0 + pb43*fb*(slip - k/2._dl*Kf(:, 1)*pig), vbdot_exact, expand_slip)
                ayprime(:, ix_vb) = vbdot
            else
                vbdot = vbdot_exact
                ayprime(:, ix_vb) = vbdot
            end if
        end if
        ! ================================================================================================= Photons
        if (.not. EV%no_phot_multpoles) then
            ayprime(:, EV%g_ix) = clxgdot
            qgdot = 4._dl/3._dl*(-vbdot - adotoa*vb + delta_p_b*k)/pb43 + denlk(:, 1)*clxg - denlk2(:, 1)*pig
            ayprime(:, EV%g_ix + 1) = qgdot
            if (.not. EV%TightCoupling) then
                ! Temperature
                ! Truncate assuming free streaming from last scattering
                ! In closed models the longest modes have no higher multipoles (Kf = 0), so this is exact
                if (EV%tail_g > 0) then
                    ix = EV%g_ix + 3
                    ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1) - opacity*ay(:, ix)
                    call HierarchyTail(EV%tail_g, tail_modes_T, k, opacity, denlk2(:, 3), &
                        ay(1, ix), ayprime(1, ix))
                else if (EV%lmaxg > 2) then
                    ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
                    ix = EV%g_ix
                    do l = 3, EV%lmaxg - 1
                        ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1)) - &
                            opacity*ay(:, ix + l)
                    end do
                    ix = EV%g_ix + EV%lmaxg
                    ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxg + 1._dl)*cothxor_phot*ay(:, ix) - opacity*ay(:, ix)
                    if (State%closed) ayprime(:, ix) = merge(denlk(:, EV%lmaxg)*ay(:, ix - 1) - opacity*ay(:, ix), &
                        ayprime(:, ix), abs(Kf(:, EV%lmaxg)) < 1e-6_dl)
                end if
                ! Polarization
                if (EV%tail_pol > 0 .or. EV%lmaxgpol > 2) then
                    E3 = ay(:, EV%polind + 3)
                    E2dot = -opacity*(E2 - polter) - k/3._dl*Kf(:, 2)*E3
                    ayprime(:, EV%polind + 2) = E2dot
                else
                    ! closed case
                    E2dot = -opacity*(E2 - polter)
                    ayprime(:, EV%polind + 2) = E2dot
                end if
                if (EV%tail_pol > 0) then
                    ix = EV%polind + 3
                    ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1) - opacity*ay(:, ix)
                    call HierarchyTail(EV%tail_pol, tail_modes_E, k, opacity, polfack(:, 3), &
                        ay(1, ix), ayprime(1, ix))
                else if (EV%lmaxgpol > 2) then
                    ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
                    ix = EV%polind
                    do l = 3, EV%lmaxgpol - 1
                        ayprime(:, ix + l) = -opacity*ay(:, ix + l) + (denlk(:, l)*ay(:, ix + l - 1) - polfack(:, &
                            l)*ay(:, ix + l + 1))
                    end do
                    ix = EV%polind + EV%lmaxgpol
                    ayprime(:, ix) = -opacity*ay(:, ix) + k*EV%poltruncfac*ay(:, ix - 1) - (EV%lmaxgpol + &
                        3._dl)*cothxor_phot*ay(:, ix)
                    if (State%closed) ayprime(:, ix) = merge(denlk(:, EV%lmaxgpol)*ay(:, ix - 1) - opacity*ay(:, &
                        ix), ayprime(:, ix), abs(Kf(:, EV%lmaxgpol)) < 1e-6_dl)
                end if
                if (mixed) then
                    do ix = EV%g_ix + 2, EV%g_ix + EV%lmaxg
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                    do ix = EV%polind + 2, EV%polind + EV%lmaxgpol
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                end if
            end if
        end if
        ! ========================================================================================= Massless
        ! neutrinos
        if (.not. EV%no_nu_multpoles) then
            clxrdot = -k*(4._dl/3._dl*z + qr)
            ayprime(:, EV%r_ix) = clxrdot
            qrdot = denlk(:, 1)*clxr - denlk2(:, 1)*pir
            ayprime(:, EV%r_ix + 1) = qrdot
            if (EV%high_ktau_neutrino_approx) then
                ! Fluid approximation for k tau >> 1, more accurate when there are reflections from lmax
                ! (arXiv:1104.2933)
                pirdot = -3._dl*pir*cothxor - clxrdot
                ayprime(:, EV%r_ix + 2) = pirdot
            else
                if (EV%lmaxnr > 2) then
                    octr = ay(:, EV%r_ix + 3)
                    pirdot = denlk(:, 2)*qr - denlk2(:, 2)*octr + 8._dl/15._dl*k*sigma
                    ayprime(:, EV%r_ix + 2) = pirdot
                    if (EV%tail_nu > 0) then
                        ix = EV%r_ix + 3
                        ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1)
                        call HierarchyTail(EV%tail_nu, tail_modes_T, k, 0._dl, denlk2(:, 3), &
                            ay(1, ix), ayprime(1, ix))
                    else if (EV%lmaxnr > 2) then
                        ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
                        ix = EV%r_ix
                        do l = 3, EV%lmaxnr - 1
                            ayprime(:, ix + l) = denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1)
                        end do
                        ix = EV%r_ix + EV%lmaxnr
                        ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxnr + 1._dl)*cothxor*ay(:, ix)
                    end if
                else
                    pirdot = denlk(:, 2)*qr + 8._dl/15._dl*k*sigma
                    ayprime(:, EV%r_ix + 2) = pirdot
                end if
            end if
        end if
        ! ========================================================================================= Baryon
        ! temperature
        if (EV%evolve_baryon_cs) then
            if (EV%evolve_TM) then
                Delta_TCMB = clxg/4._dl
                xe = State%CP%Recomb%x_e(a)
                Trad = State%CP%TCMB/a
                ! Matter temperature. Recfast_CT = (8/3)*(sigma_T/(m_e*C))*a_R in Mpc [a_R = radiation constant]
                Tgdot = -2._dl*k*(z + vb)/3._dl - a*Compton_CT*(Trad**4)*xe/(1._dl + xe + State%fHe)*((1._dl - &
                    Trad/Tmat)*(Delta_TCMB*4._dl + Delta_xe/(1._dl + xe/(1._dl + State%fHe))) + Trad/Tmat*(Delta_TM &
                    - Delta_TCMB))
                ayprime(:, EV%Tg_ix) = Tgdot
                if (State%CP%Evolve_delta_Ts) then
                    Ts = ay(:, EV%Ts_ix)
                    do m = 1, W
                        ayprime(m, EV%Ts_ix) = Get21cm_dTs(a, (clxb(m)), (Ts(m)), (Delta_TCMB(m)), (Delta_TM(m)), &
                            Tmat, Trad, xe)
                    end do
                end if
            else
                if (State%CP%Evolve_delta_Ts) then
                    Ts = ay(:, EV%Ts_ix)
                    ! assume it follows Delta_TM, which follows clxg
                    Tsdot = -k*(4._dl/3._dl*z + qg)/4._dl
                    ayprime(:, EV%Ts_ix) = Tsdot
                end if
            end if
        end if
        if (State%CP%Evolve_delta_xe .and. .not. EV%saha) then
            xe_pertdot = State%CP%Recomb%dDeltaxe_dtau(a, Delta_xe, clxb, Delta_TM, k*z/3, k*vb, adotoa)
            ayprime(:, EV%xe_ix) = xe_pertdot
        end if
        ! ================================================================================================= 21cm line
        ! Multipoles of the 21cm temperature (l = 0 .. lmaxline) and polarization (l = 2 .. lmaxline), for
        ! reionization
        if (State%CP%Do21cm .and. State%CP%SourceTerms%line_reionization) then
            if (EV%evolve_TM .and. tau > EV%ThermoData%tau_start_redshiftwindows) then
                polter_line = ay(:, EV%reion_line_ix + 2)/10._dl + 9._dl/15._dl*ay(:, EV%reion_line_ix + &
                    EV%lmaxline - 1 + 2)
                call interp_window(State%TimeSteps, State%Redshift_W(1), tau, wing_t, wing2_t, winv_t)
                do m = 1, W
                    Delta_source2(m) = Get21cm_source2(a, (clxb(m)), (Delta_TCMB(m)), (Delta_TM(m)), (Delta_xe(m)), &
                        Tmat, Trad, xe, k(m)*(z(m) + vb(m))/adotoa/3._dl)
                end do
                ! Drop some small terms, since the multipoles only enter into reionization anyway
                ayprime(:, EV%reion_line_ix) = -k*ay(:, EV%reion_line_ix + 1) + wing_t*clxb + wing2_t*Delta_source2 &
                    + k*z/3._dl*winv_t
                ayprime(:, EV%reion_line_ix + 1) = denlk(:, 1)*ay(:, EV%reion_line_ix) - denlk2(:, 1)*ay(:, &
                    EV%reion_line_ix + 2) - opacity*ay(:, EV%reion_line_ix + 1) - wing2_t*(qg/4._dl - vb/3._dl)
                ayprime(:, EV%reion_line_ix + 2) = denlk(:, 2)*ay(:, EV%reion_line_ix + 1) - denlk2(:, 2)*ay(:, &
                    EV%reion_line_ix + 3) + opacity*(polter_line - ay(:, EV%reion_line_ix + 2)) - &
                    2._dl/15._dl*k*sigma*winv_t - wing2_t*pig/4._dl
                ! Higher multipoles (source windows are only supported in flat models, which always use the modes for
                ! l > 3)
                ayprime(:, EV%reion_line_ix + 3) = denlk(:, 3)*ay(:, EV%reion_line_ix + 2) - opacity*ay(:, &
                    EV%reion_line_ix + 3)
                call HierarchyTail(EV%tail_g, tail_modes_T, k, opacity, denlk2(:, 3), &
                    ay(1, EV%reion_line_ix + 3), ayprime(1, EV%reion_line_ix + 3))
                if (.not. EV%TightCoupling) then
                    ! Photon multipoles above the quadrupole (negligible, and not evolved, in tight coupling; the
                    ! photon
                    ! hierarchy is not truncated at late times when line_reionization is set). The equations are
                    ! linear, so
                    ! the same applies to the modes used for l > 3.
                    do l = 3, EV%lmaxline
                        ayprime(:, EV%reion_line_ix + l) = ayprime(:, EV%reion_line_ix + l) - wing2_t*ay(:, EV%g_ix &
                            + l)/4._dl
                    end do
                end if
                ayprime(:, EV%reion_line_ix + EV%lmaxline - 1 + 2) = -opacity*(ay(:, EV%reion_line_ix + EV%lmaxline &
                    - 1 + 2) - polter_line) - k/3._dl*Kf(:, 2)*ay(:, EV%reion_line_ix + EV%lmaxline - 1 + 3)
                ayprime(:, EV%reion_line_ix + EV%lmaxline - 1 + 3) = denlk(:, 3)*ay(:, EV%reion_line_ix + &
                    EV%lmaxline - 1 + 2) - opacity*ay(:, EV%reion_line_ix + EV%lmaxline - 1 + 3)
                call HierarchyTail(EV%tail_pol, tail_modes_E, k, opacity, polfack(:, 3), &
                    ay(1, EV%reion_line_ix + EV%lmaxline - 1 + 3), ayprime(1, EV%reion_line_ix + EV%lmaxline - 1 + 3))
                ! (there are fewer modes than for the temperature)
                ayprime(:, EV%reion_line_ix + EV%lmaxline - 1 + 4 + 2*EV%tail_pol:EV%reion_line_ix + EV%lmaxline - &
                    1 + EV%lmaxline) = 0
            else
                ayprime(:, EV%reion_line_ix:EV%reion_line_ix + EV%lmaxline) = 0
                ayprime(:, EV%reion_line_ix + EV%lmaxline - 1 + 2:EV%reion_line_ix + EV%lmaxline - 1 + EV%lmaxline) &
                    = 0
            end if
        end if
        ! ========================================================================================== Massive
        ! neutrinos
        !DIR$ LOOP COUNT MIN(1), AVG(1)
        do nu = 1, State%CP%Nu_mass_eigenstates
            if (EV%nu_fluid(nu)) then
                ! Density, pressure, heat flux and anisotropic stress perturbations, divided by the mean density:
                ! velocity
                ! moments of the Boltzmann equation as in astro-ph/0203507, closed by relaxation of the stress on the
                ! free-streaming time. In the Newtonian gauge the pressure relaxes to its value in a static potential,
                ! nu_cs2*density, and the anisotropic stress to zero.
                am_f = a*State%nu_masses(nu)
                call NuFluidCoefficients(am_f, wnu(nu), nu_pdot, nu_cs2)
                f_clx = ay(:, EV%nu_ix(nu))
                f_p = ay(:, EV%nu_ix(nu) + 1)
                f_q = ay(:, EV%nu_ix(nu) + 2)
                f_pi = ay(:, EV%nu_ix(nu) + 3)
                Hsigma_k = adotoa*sigma/k
                nu_relax = k*nu_fluid_relax/sqrt(am_f**2 + nu_fluid_relax_am2)
                nu_damp = adotoa*(wnu(nu)*(9.1_dl - 9.3_dl*wnu(nu)) - 2._dl) - nu_relax
                ! Newtonian gauge flux of the pressure
                nu_G11 = nu_fluid_compress*nu_pdot*(f_q/(1._dl + wnu(nu)) + sigma)
                clx_rate = -k*((1._dl + wnu(nu))*z + f_q) + 3._dl*adotoa*(wnu(nu)*f_clx - f_p)
                p_rate = nu_damp*f_p - k/3._dl*(nu_G11 + nu_pdot*(z - sigma)) + nu_relax*(nu_pdot*Hsigma_k + &
                    nu_cs2*(f_clx - 3._dl*(1._dl + wnu(nu))*Hsigma_k))
                q_rate = (3._dl*wnu(nu) - 1._dl)*adotoa*f_q + k*(f_p - 2._dl/3._dl*Kf(:, 1)*f_pi)
                pi_rate = nu_damp*f_pi + 0.4_dl*k*nu_G11
                nu_static = 1._dl - min(1._dl, nu_fluid_max_rate*adotoa/nu_relax)**2
                if (any(nu_static > 0)) then
                    ! Relaxation too fast to be worth following (when the density perturbation is tiny): change
                    ! continuously
                    ! to following the response to a static potential psi_N at a limited rate
                    psi_N = -(dgrho + 3._dl*adotoa*dgq/k)/(2._dl*k2*Kf(:, 1))
                    f_clxdot = (1._dl - nu_static)*clx_rate + nu_static*nu_fluid_max_rate*adotoa*((1._dl + &
                        wnu(nu))*(3._dl*Hsigma_k - psi_N/nu_cs2) - f_clx)
                    ayprime(:, EV%nu_ix(nu)) = f_clxdot
                    f_pdot = (1._dl - nu_static)*p_rate + nu_static*nu_fluid_max_rate*adotoa*(nu_pdot*Hsigma_k - &
                        (1._dl + wnu(nu))*psi_N - f_p)
                    ayprime(:, EV%nu_ix(nu) + 1) = f_pdot
                    f_qdot = (1._dl - nu_static)*q_rate + nu_static*(adotoa*((3._dl*wnu(nu) - 1._dl)*f_q + &
                        nu_pdot*sigma - nu_fluid_max_rate*((1._dl + wnu(nu))*sigma + f_q)) - k*(1._dl + &
                        wnu(nu))*psi_N)
                    ayprime(:, EV%nu_ix(nu) + 2) = f_qdot
                    f_pidot = (1._dl - nu_static)*pi_rate - nu_static*nu_fluid_max_rate*adotoa*f_pi
                    ayprime(:, EV%nu_ix(nu) + 3) = f_pidot
                else
                    f_clxdot = clx_rate
                    ayprime(:, EV%nu_ix(nu)) = f_clxdot
                    f_pdot = p_rate
                    ayprime(:, EV%nu_ix(nu) + 1) = f_pdot
                    f_qdot = q_rate
                    ayprime(:, EV%nu_ix(nu) + 2) = f_qdot
                    f_pidot = pi_rate
                    ayprime(:, EV%nu_ix(nu) + 3) = f_pidot
                end if
            else
                !DIR$ LOOP COUNT MIN(3), AVG(3)
                do iq = 1, EV%nq(nu)
                    aq = a*State%nu_masses(nu)/State%NuPerturbations%nu_q(iq)
                    ! velocity q/eps
                    v = 1._dl/sqrt(1._dl + aq*aq)
                    ayprime(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1)) = -k*(4._dl/3._dl*z + v*ay(:, &
                        EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 1))
                    ayprime(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 1) = v*(denlk(:, 1)*ay(:, &
                        EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1)) - denlk2(:, 1)*ay(:, EV%nu_ix(nu) + (iq - &
                        1)*(EV%lmaxnu_tau(nu) + 1) + 2))
                    if (EV%lmaxnu_tau(nu) == 2) then
                        ayprime(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 2) = -ayprime(:, EV%nu_ix(nu) &
                            + (iq - 1)*(EV%lmaxnu_tau(nu) + 1)) - 3._dl*cothxor*ay(:, EV%nu_ix(nu) + (iq - &
                            1)*(EV%lmaxnu_tau(nu) + 1) + 2)
                    else
                        ayprime(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 2) = v*(denlk(:, 2)*ay(:, &
                            EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 1) - denlk2(:, 2)*ay(:, EV%nu_ix(nu) &
                            + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 3)) + k*8._dl/15._dl*sigma
                        if (EV%tail_nu_tau(nu) > 0) then
                            ix = EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 3
                            ayprime(:, ix) = v*denlk(:, 3)*ay(:, ix - 1)
                            call HierarchyTail(EV%tail_nu_tau(nu), tail_modes_T, k*v, 0._dl, v*denlk2(:, 3), &
                                ay(1, ix), ayprime(1, ix))
                        else if (EV%lmaxnu_tau(nu) > 2) then
                            ! Index the hierarchy loops by l directly rather than by a running index, so they
                            ! vectorize
                            ix = EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1)
                            do l = 3, EV%lmaxnu_tau(nu) - 1
                                ayprime(:, ix + l) = v*(denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + &
                                    1))
                            end do
                            ix = EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + EV%lmaxnu_tau(nu)
                            ayprime(:, ix) = k*v*ay(:, ix - 1) - (EV%lmaxnu_tau(nu) + 1._dl)*cothxor*ay(:, ix)
                        end if
                    end if
                end do
            end if
        end do
        ! First order mass correction, used for the momenta that are not evolved
        if (State%CP%Num_Nu_massive > 0 .and. EV%has_nu_relativistic) then
            ayprime(:, EV%nu_pert_ix) = +k*a2*qr - k*ay(:, EV%nu_pert_ix + 1)
            ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
            ix = EV%nu_pert_ix
            do l = 1, merge(2, EV%lmaxnu_pert - 1, EV%tail_nu > 0)
                ayprime(:, ix + l) = -a2*(denlk(:, l)*ay(:, EV%r_ix + l - 1) - denlk2(:, l)*ay(:, EV%r_ix + l + 1)) &
                    + (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1))
            end do
            if (EV%tail_nu > 0) then
                ix = EV%nu_pert_ix + 3
                ayprime(:, ix) = denlk(:, 3)*ay(:, ix - 1)
                call HierarchyTail(EV%tail_nu, tail_modes_T, k, 0._dl, denlk2(:, 3), &
                    ay(1, ix), ayprime(1, ix))
            else
                ix = EV%nu_pert_ix + EV%lmaxnu_pert
                ayprime(:, ix) = k*(ay(:, ix - 1) - a2*ay(:, EV%r_ix + EV%lmaxnu_pert - 1)) - (EV%lmaxnu_pert + &
                    1._dl)*cothxor*ay(:, ix)
            end if
            if (EV%tail_nu > 0) then
                ! forcing by the massless multipole l = 3 and its damped modes
                do l = 0, 2*EV%tail_nu
                    ayprime(:, EV%nu_pert_ix + 3 + l) = ayprime(:, EV%nu_pert_ix + 3 + l) - a2*ayprime(:, EV%r_ix + &
                        3 + l)
                end do
            end if
        end if
        ! ================================================================================================= Outputs
        if (associated(OutputTransfer) .or. associated(OutputSources)) then
            ! Polarization and octopole, and derivatives, as given by the evolved variables or their approximations
            if (EV%TightCoupling .or. EV%no_phot_multpoles) then
                E2_s = 0._dl
                E3_s = 0._dl
                E2_sdot = 0._dl
                E3_sdot = 0._dl
            else
                E2_s = ay(:, EV%polind + 2)
                E2_sdot = ayprime(:, EV%polind + 2)
                if (EV%lmaxgpol > 2) then
                    E3_s = ay(:, EV%polind + 3)
                    E3_sdot = ayprime(:, EV%polind + 3)
                else
                    E3_s = 0._dl
                    E3_sdot = 0._dl
                end if
            end if
            if (EV%no_nu_multpoles) then
                pirdot = 0._dl
                qrdot = -4._dl*dz/3._dl
            end if
            if (EV%no_phot_multpoles) then
                pigdot = 0._dl
                octg_s = 0._dl
                octg_sdot = 0._dl
                qgdot = -4._dl*dz/3._dl
            else
                if (EV%lmaxg == 2) then
                    octg_s = 0._dl
                    octg_sdot = 0._dl
                else if (.not. EV%TightCoupling) then
                    octg_s = ay(:, EV%g_ix + 3)
                    octg_sdot = ayprime(:, EV%g_ix + 3)
                end if
                ! (ApplyScalarSwitch in equations.f90 uses the same expansion, with l = 3 to higher order)
                if (any(tight)) then
                    if (mixed) then
                        ! values of the modes without tight coupling, restored below
                        E2_s_free = E2_s
                        octg_s_free = octg_s
                        E3_s_free = E3_s
                        E2_sdot_free = E2_sdot
                        E3_sdot_free = E3_sdot
                        octg_sdot_free = octg_sdot
                    end if
                    E2_s = pig/4._dl - 5._dl/8._dl*pigdot/opacity
                    octg_s = 3._dl/7._dl*k/opacity*pig
                    E3_s = 3._dl/7._dl*k/opacity*E2_s
                    E2_sdot = pigdot/4._dl
                    E3_sdot = 0._dl
                    octg_sdot = 0._dl
                    if (mixed) then
                        E2_s = merge(E2_s, E2_s_free, tight)
                        octg_s = merge(octg_s, octg_s_free, tight)
                        E3_s = merge(E3_s, E3_s_free, tight)
                        E2_sdot = merge(E2_sdot, E2_sdot_free, tight)
                        E3_sdot = merge(E3_sdot, E3_sdot_free, tight)
                        octg_sdot = merge(octg_sdot, octg_sdot_free, tight)
                    end if
                end if
            end if
            if (EV%is_cosmological_constant) then
                dgrho_de = 0._dl
                dgq_de = 0._dl
            end if
            ! Massive neutrino anisotropic stress and its derivative (and density, if needed)
            grhonu_sum = 0
            dgrhonu = 0
            dgpi = grhor_t*pir + grhog_t*pig
            dgpi_diff = 0
            pidot_sum = grhog_t*pigdot + grhor_t*pirdot
            !DIR$ LOOP COUNT MIN(1), AVG(1)
            do nu = 1, State%CP%Nu_mass_eigenstates
                grhormass_o = State%grhormass(nu)/a**2
                if (EV%nu_fluid(nu)) then
                    f_clx = ay(:, EV%nu_ix(nu))
                    f_pi = ay(:, EV%nu_ix(nu) + 3)
                    f_pidot = ayprime(:, EV%nu_ix(nu) + 3)
                    if (associated(OutputTransfer) .or. State%num_redshiftwindows > 0 .or. &
                        associated(CustomSources)) then
                        clxnu_i = f_clx
                    end if
                    pinu = f_pi
                    pinudot = f_pidot
                else
                    am_o = a*State%nu_masses(nu)
                    pi_int = 0
                    pidot_int = 0
                    !DIR$ LOOP COUNT MIN(3), AVG(3)
                    do iq = 1, EV%nq(nu)
                        aq = am_o/State%NuPerturbations%nu_q(iq)
                        aqdot = aq*adotoa
                        v = 1._dl/sqrt(1._dl + aq*aq)
                        vdot = -aq*aqdot/(1._dl + aq*aq)**1.5_dl
                        pi_int = pi_int + State%NuPerturbations%nu_int_kernel(iq)*ay(:, EV%nu_ix(nu) + (iq - &
                            1)*(EV%lmaxnu_tau(nu) + 1) + 2)*v
                        pidot_int = pidot_int + State%NuPerturbations%nu_int_kernel(iq)*(ayprime(:, EV%nu_ix(nu) + &
                            (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 2)*v + ay(:, EV%nu_ix(nu) + (iq - &
                            1)*(EV%lmaxnu_tau(nu) + 1) + 2)*vdot)
                    end do
                    do iq = EV%nq(nu) + 1, State%NuPerturbations%nqmax
                        aq = am_o/State%NuPerturbations%nu_q(iq)
                        aqdot = aq*adotoa
                        v = 1._dl/sqrt(1._dl + aq*aq)
                        vdot = -aq*aqdot/(1._dl + aq*aq)**1.5_dl
                        pi_int = pi_int + State%NuPerturbations%nu_int_kernel(iq)*(ay(:, EV%r_ix + 2) + &
                            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ay(:, EV%nu_pert_ix + 2))*v
                        pidot_int = pidot_int + State%NuPerturbations%nu_int_kernel(iq)*((ayprime(:, EV%r_ix + 2) + &
                            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ayprime(:, EV%nu_pert_ix &
                            + 2))*v + (ay(:, EV%r_ix + 2) + &
                            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ay(:, EV%nu_pert_ix + &
                            2))*vdot)
                    end do
                    if (associated(OutputTransfer) .or. State%num_redshiftwindows > 0 .or. &
                        associated(CustomSources)) then
                        clxnu_int = 0
                        !DIR$ LOOP COUNT MIN(3), AVG(3)
                        do iq = 1, EV%nq(nu)
                            aq = am_o/State%NuPerturbations%nu_q(iq)
                            clxnu_int = clxnu_int + State%NuPerturbations%nu_int_kernel(iq)*ay(:, EV%nu_ix(nu) + &
                                (iq - 1)*(EV%lmaxnu_tau(nu) + 1))*sqrt(1._dl + aq*aq)
                        end do
                        do iq = EV%nq(nu) + 1, State%NuPerturbations%nqmax
                            aq = am_o/State%NuPerturbations%nu_q(iq)
                            clxnu_int = clxnu_int + State%NuPerturbations%nu_int_kernel(iq)*(ay(:, EV%r_ix) + &
                                (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*ay(:, &
                                EV%nu_pert_ix))*sqrt(1._dl + aq*aq)
                        end do
                        clxnu_i = clxnu_int/rhonu(nu)
                    end if
                    pinu = pi_int/rhonu(nu)
                    rhonudot = ThermalNuBackground%drho(a*State%nu_masses(nu), adotoa)
                    pinudot = pidot_int/rhonu(nu) - rhonudot/rhonu(nu)*pinu
                end if
                grho_o = grhormass_o*rhonu(nu)
                gpnu_o = grhormass_o*pnu(nu)
                grhonu_sum = grhonu_sum + grho_o
                if (associated(OutputTransfer) .or. State%num_redshiftwindows > 0 .or. associated(CustomSources)) then
                    dgrhonu = dgrhonu + grho_o*clxnu_i
                end if
                ! total anisotropic stress
                dgpi = dgpi + grho_o*pinu
                ! sum (3 p_nu - rho_nu) pi_nu
                dgpi_diff = dgpi_diff + pinu*(3._dl*gpnu_o - grho_o)
                pidot_sum = pidot_sum + grho_o*pinudot
            end do
            if (State%CP%Num_Nu_massive /= 0 .and. (associated(OutputTransfer) .or. State%num_redshiftwindows > 0 &
                .or. associated(CustomSources))) then
                clxnu = dgrhonu/grhonu_sum
            else
                clxnu = 0._dl
            end if
            gpres = gpres_noDE + w_dark_energy_t*grhov_t
            diff_rhopi_noDE = pidot_sum - (4._dl*dgpi + dgpi_diff)*adotoa
            ! dark energy classes with is_cosmological_constant set are assumed to have no anisotropic stress term
            if (.not. EV%is_cosmological_constant) then
                do m = 1, W
                    diff_rhopi(m) = diff_rhopi_noDE(m) + State%CP%DarkEnergy%diff_rhopi_Add_Term((dgrho_de(m)), &
                        (dgq_de(m)), grho, gpres, w_dark_energy_t, State%grhok, adotoa, Kf(m, 1), k(m), grhov_t, &
                        (z(m)), k2(m), ayprime(m, :), ay(m, :), EV%w_ix)
                end do
            else
                diff_rhopi = diff_rhopi_noDE
            end if
            ! Weyl potential
            phi = -((dgrho + 3._dl*dgq*adotoa/k)/Kf(:, 1) + dgpi)/(2._dl*k2)
            if (associated(OutputTransfer)) then
                OutputTransfer(:, Transfer_kh) = k/(State%CP%H0/100._dl)
                OutputTransfer(:, Transfer_cdm) = clxc
                OutputTransfer(:, Transfer_b) = clxb
                OutputTransfer(:, Transfer_g) = clxg
                OutputTransfer(:, Transfer_r) = clxr
                OutputTransfer(:, Transfer_nu) = clxnu
                ! includes neutrinos
                OutputTransfer(:, Transfer_tot) = dgrho_matter/grho_matter
                OutputTransfer(:, Transfer_nonu) = (grhob_t*clxb + grhoc_t*clxc)/(grhob_t + grhoc_t)
                OutputTransfer(:, Transfer_tot_de) = dgrho/grho_matter
                ! k^2 times the Weyl potential
                OutputTransfer(:, Transfer_Weyl) = k2*phi
                ! k^2 times the Newtonian gauge potentials, which differ from the Weyl potential by the total
                ! anisotropic
                ! stress: Psi_N = Phi - dgpi/2/k^2, Phi_N = Phi + dgpi/2/k^2
                OutputTransfer(:, Transfer_Psi_N) = k2*phi - dgpi/2._dl
                OutputTransfer(:, Transfer_Phi_N) = k2*phi + dgpi/2._dl
                OutputTransfer(:, Transfer_Newt_vel_cdm) = -k*sigma/adotoa
                OutputTransfer(:, Transfer_Newt_vel_baryon) = -k*(vb + sigma)/adotoa
                OutputTransfer(:, Transfer_vel_baryon_cdm) = vb
                if (State%CP%Do21cm) then
                    Tspin_t = State%CP%Recomb%T_s(a)
                    xe_t = State%CP%Recomb%x_e(a)
                    Trad_t = State%CP%TCMB/a
                    tau_eps = a*line21_const*State%Nnow/a**3/adotoa/Tspin_t/1000._dl
                    do m = 1, W
                        source2_t(m) = Get21cm_source2(a, (clxb(m)), clxg(m)/4._dl, (Delta_TM(m)), (Delta_xe(m)), &
                            Tmat, Trad_t, xe_t, k(m)*(z(m) + vb(m))/adotoa/3._dl)
                    end do
                    tau_fac = tau_eps/(exp(tau_eps) - 1._dl)
                    if (State%CP%SourceTerms%use_21cm_mK) then
                        ! times Tspin - Trad, which is zero at high redshift
                        Tb_1 = (1._dl - exp(-tau_eps))*a*1000._dl
                        monopole_fac = Tb_1*Trad_t
                        Tb = Tb_1*(Tspin_t - Trad_t)
                    else
                        Tb = 1._dl
                        monopole_fac = Trad_t/(Tspin_t - Trad_t)
                    end if
                    OutputTransfer(:, Transfer_monopole) = (Tb*clxb + monopole_fac*source2_t + Tb*(tau_fac - &
                        1._dl)*(clxb - (source2_t + clxg/4._dl)))
                    OutputTransfer(:, Transfer_vnewt) = Tb*tau_fac*k*(vb + sigma)/adotoa
                    OutputTransfer(:, Transfer_Tmat) = Tb*Delta_TM
                end if
            end if
            if (associated(OutputSources)) then
                OutputSources = 0
                call EV%ThermoData%IonizationFunctionsAtTime(tau, a_s, opacity_s, opacity_sdot, opacity_sddot, &
                    visibility, visibilitydot, visibilityddot, exptau, lenswindow)
                phidot = (1._dl/2._dl)*(adotoa*(-dgpi - 2._dl*k2*phi) + dgq*k - diff_rhopi + k*sigma*(gpres + &
                    grho))/k2
                ! time derivative of shear
                sigmadot = -adotoa*sigma - 1._dl/2._dl*dgpi/k + k*phi
                ! Quadrupole source and derivatives, polter = pi_g/10 + 3/5 E_2
                polter_s = pig/10._dl + 9._dl/15._dl*E2_s
                polter_sdot = (1._dl/10._dl)*pigdot + (3._dl/5._dl)*E2_sdot
                polter_sddot = -2._dl/25._dl*adotoa*dgq/(k*Kf(:, 1)) - 4._dl/75._dl*adotoa*k*sigma - &
                    4._dl/75._dl*dgpi - 2._dl/75._dl*dgrho/Kf(:, 1) - 3._dl/50._dl*k*octg_sdot*Kf(:, 2) + &
                    (1._dl/25._dl)*k*qgdot - 1._dl/5._dl*k*Kf(:, 2)*E3_sdot + (-1._dl/10._dl*pig + &
                    (7._dl/10._dl)*polter_s - 3._dl/5._dl*E2_s)*opacity_sdot + (-1._dl/10._dl*pigdot + &
                    (7._dl/10._dl)*polter_sdot - 3._dl/5._dl*E2_sdot)*opacity_s
                ! Temperature source terms, after integrating by parts in conformal time
                ! phi' + psi' in Newtonian gauge
                ISW = 2._dl*phidot*exptau
                monopole = (-etak/(k*Kf(:, 1)) + 2._dl*phi + clxg/4._dl)*visibility
                doppler = ((sigma + vb)*visibilitydot + (sigmadot + vbdot)*visibility)/k
                quadrupole = (5._dl/8._dl)*(3._dl*polter_s*visibilityddot + 6._dl*polter_sdot*visibilitydot + &
                    (k**2*polter_s + 3._dl*polter_sddot)*visibility)/k**2
                OutputSources(:, 1) = ISW + doppler + monopole + quadrupole
                if (State%flat) then
                    ! f_K(x) = x
                    ang_dist = State%tau0 - tau
                else
                    ang_dist = f_K(State%tau0 - tau)
                end if
                if (tau < State%tau0) then
                    ! E polarization; factor of four as no 1/16 later
                    OutputSources(:, 2) = visibility*polter_s*(15._dl/8._dl)/(ang_dist**2*k2)
                end if
                if (size(OutputSources, 2) > 2) then
                    if (tau > State%tau_maxvis .and. State%tau0 - tau > 0.1_dl) then
                        ! Lensing potential, including the factor of two
                        if (State%flat) then
                            OutputSources(:, 3) = -2._dl*phi*(tau - State%tau_maxvis)/((State%tau0 - &
                                State%tau_maxvis)*ang_dist)
                        else
                            OutputSources(:, 3) = -2._dl*phi*f_K(tau - State%tau_maxvis)/(f_K(State%tau0 - &
                                State%tau_maxvis)*ang_dist)
                        end if
                    end if
                end if
                if (State%num_redshiftwindows > 0 .and. size(OutputSources, 2) > 3) then
                    ! Window sources need room in OutputSources and EV%OutputStep on the TimeSteps grid; the time
                    ! evolution
                    ! (GetOutputEvolutionFork) passes only the 3 CMB sources, with OutputStep = 0
                    do m = 1, W
                        call output_window_sources(EV, OutputSources(m, :), ay(m, :), ayprime(m, :), tau, a, &
                            adotoa, grho, gpres, k(m), (etak(m)), (z(m)), (etakdot(m)), (phi(m)), (phidot(m)), &
                            (sigma(m)), (sigmadot(m)), (dgrho(m)), (clxg(m)), (clxb(m)), (clxc(m)), (clxnu(m)), &
                            (Delta_TM(m)), (Delta_xe(m)), (dgq(m)), (qg(m)), (vb(m)), (qgdot(m)), (vbdot(m)), &
                            (dgpi(m)), (pig(m)), (pigdot(m)), (diff_rhopi(m)), (polter_s(m)), (polter_sdot(m)), &
                            (polter_sddot(m)), (octg_s(m)), (octg_sdot(m)), [E2_s(m), E3_s(m)], [E2_sdot(m), &
                            E3_sdot(m)], opacity_s, opacity_sdot, opacity_sddot, visibility, visibilitydot, &
                            visibilityddot, exptau, Kf(m, 1), Kf(m, 2))
                    end do
                end if
                if (associated(CustomSources)) then
                    call DarkEnergySoundSpeed(cs2_de)
                    ! dark energy density can be set to zero early on
                    grhov_nonzero = merge(grhov_t, 1._dl, grhov_t /= 0._dl)
                    call c_f_procpointer(CP%CustomSources%c_source_func, custom_sources_func)
                    do m = 1, W
                        call custom_sources_func(CustomSources(m, :), tau, a, adotoa, grho, gpres, w_dark_energy_t, &
                            cs2_de, grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t, k(m), (etak(m)), &
                            (etakdot(m)), (phi(m)), (phidot(m)), (sigma(m)), (sigmadot(m)), (dgrho(m)), (clxg(m)), &
                            (clxb(m)), (clxc(m)), (clxr(m)), (clxnu(m)), dgrho_de(m)/grhov_nonzero, (delta_p_b(m)), &
                            (dgq(m)), (qg(m)), (qr(m)), dgq_de(m)/grhov_nonzero, (vb(m)), (qgdot(m)), (qrdot(m)), &
                            (vbdot(m)), (dgpi(m)), (pig(m)), (pir(m)), (pigdot(m)), (pirdot(m)), (diff_rhopi(m)), &
                            (polter_s(m)), (polter_sdot(m)), (polter_sddot(m)), (octg_s(m)), (octg_sdot(m)), &
                            [E2_s(m), E3_s(m)], [E2_sdot(m), E3_sdot(m)], opacity_s, opacity_sdot, opacity_sddot, &
                            visibility, visibilitydot, visibilityddot, exptau, State%tau0, State%tau_maxvis, Kf(m, &
                            :), f_K)
                    end do
                end if
            end if
        end if
        ! ================================================================================================= Integrals
        ! Also needed when an eigenstate is changed from momentum to fluid variables (SetNuFluidVariables)
    end block
