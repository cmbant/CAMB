    ! Scalar perturbation equations: time derivatives, and the line of sight sources and transfer outputs.
    !
    ! This file is not compiled on its own. It is a block construct included (Fortran include) in two routines,
    ! which define the integer parameter W, the number of k modes evaluated together, and the names used here:
    !   derivs_modes, internal to derivs (equations.f90), W = 1: a single mode, used for all models
    !   derivs_batch (equations_batch.f90), W = batch_width: modes evolved in lockstep (see that file)
    ! so the equations are written once and both get any change. The massive neutrino routines it calls are in
    ! equations_scalar_nu.f90, included as internal procedures of the same routines.
    !
    ! Names supplied by the including routine (as dummy arguments for W = 1, associated with the components of
    ! the batch for W = batch_width):
    !   EV: the EvolutionVars of the (first) mode, giving the variable layout, approximations and flags
    !   n, tau, ay(W, n/W), ayprime(W, n/W): number of variables, time, variables and their derivatives
    !   k(W), k2(W), denlk, denlk2, polfack, Kf (W, max_l_evolve), G11, G30 (W, max_nu): data of each mode,
    !     EV%k_buf, EV%denlk etc. for a single mode
    !   tight(W): modes using the tight coupling equations
    !   pig_tc, pigdot_tc (W): set if any mode is tightly coupled, the tight coupling photon anisotropic stress and
    !     its derivative (EV%pig, EV%pigdot)
    !   OutputSources (real(dl) pointer (W, :)), OutputTransfer (real pointer (W, :)): if associated, the
    !     sources or transfer outputs are calculated for each mode
    !   custom_sources_func: a procedure(TSource_func) pointer variable (declared there, as gfortran 13 fails
    !     to compile the block with it declared here)
    ! The including routine also uses MassiveNu, Recombination (CB1) and constants (barssc0, Compton_CT, line21_const).
    !
    ! Conventions: anything that depends on k is an array over the W modes, mode index first, e.g. ay(:, ix_clxc) is
    ! the CDM density of each mode, k(:) the wavenumbers, denlk(:, l) the hierarchy coefficients EV%denlk(l) of each
    ! mode. Quantities depending only on time (a, opacity, adotoa, ...) are scalars. All modes have the variables,
    ! approximations and flags of EV (for a batch, those of its first mode). At W = 1 the arrays have one element
    ! and compile to the same scalar code as without arrays. Routines of models that take scalar arguments
    ! (recombination, 21cm, the dark energy source terms) are called for each mode in turn (loops over m = 1, W);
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
        real(dl) wnu
        real(dl) opacity
        real(dl) photbar, cs2, pb43, grho, adotdota, gpres
        real(dl) q, aq, v
        real(dl) wnu_arr(max_nu), rhonu_arr(max_nu)

        real(dl) grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t
        real(dl) w_dark_energy_t ! equation of state of dark energy
        real(dl) gpres_noDE ! Pressure with matter and radiation, no dark energy
        real(dl) adotoa
        real(dl) a, a2
        real(dl) dopacity
        integer l, i, ind, ind2, off_ix, ix
        real(dl) grho_matter, gpres_nu
        real(dl) grhonu_i
        ! non-flat vars
        real(dl) cothxor ! 1/tau in flat case
        real(dl) xe, Trad, Tmat
        real(dl) wing_t, wing2_t, winv_t
        real(dl) Tspin, tau_eps, tau_fac, Tb
        integer lineoff, lineoffpol
        real(dl) ddopacity, visibility, dvisibility, ddvisibility, exptau, lenswindow, tau0, ang_dist
        real(dl) cs2_de, dgrho_de_m, dgq_de_m
        logical TightCoupling, any_tight, mixed
        logical cosmological_constant, flat, evolve_baryon_cs, evolve_delta_xe, do21cm, windows, custom_sources
        ! Quantities of each mode
        real(dl), dimension(W) :: G11_t, G30_t
        real(dl), dimension(W) :: slip, clxgdot, clxcdot, clxbdot, clxrdot, etak
        real(dl), dimension(W) :: dgq, sigma, polter, qgdot, qrdot, pigdot, pirdot, vbdot, dgrho
        real(dl), dimension(W) :: z, clxc, clxb, vb, clxg, qg, pig, clxr, qr, pir, E2
        real(dl), dimension(W) :: dgs, sigmadot, dz, nu_stream_src, nu_stream_srcdot, nu_stream_relax, nu_stream_advance
        real(dl) resp, dlnresp, am, nu_stream_gauge
        real(dl) :: clxnu_stream(W, max_nu), qnu_stream(W)
        real(dl), dimension(W) :: dgpi, dgrho_matter, clxnu, dgrho_nu_stream, vbdot_tc
        real(dl), dimension(W) :: Delta_TM, Delta_TCMB, delta_p_b, Delta_source2, polter_line, Delta_xe
        ! Variables for source calculation
        real(dl), dimension(W) :: diff_rhopi, pidot_sum, dgpi_diff, phi
        real(dl) E(W, 2:3), Edot(W, 2:3)
        real(dl) E_free(W, 2:3), Edot_free(W, 2:3)
        real(dl), dimension(W) :: octg_free, octgdot_free, pigdot_free
        real(dl), dimension(W) :: phidot, polterdot, polterddot, octg, octgdot
        real(dl), dimension(W) :: ISW, quadrupole_source, doppler, monopole_source
        real(dl), dimension(W) :: dgrho_de, dgq_de

        ! Model features. Batches (W > 1) are not used with evolved recombination or 21cm, and their sources are only
        ! calculated here without custom sources (see BatchedEvolutionSupported, OutputBatch); so for W > 1 these
        ! are constants and the code for them is removed. Dark energy and curvature are supported for any W (dark
        ! energy classes with SupportsBatchedEvolution; k dependent curvature factors are in Kf(:, l), denlk etc.).
        cosmological_constant = EV%is_cosmological_constant
        flat = State%flat
        evolve_baryon_cs = W == 1 .and. EV%evolve_baryon_cs
        evolve_delta_xe = W == 1 .and. State%CP%Evolve_delta_xe
        do21cm = W == 1 .and. State%CP%Do21cm
        windows = State%num_redshiftwindows > 0
        custom_sources = W == 1 .and. associated(EV%CustomSources)

        ! All modes tightly coupled, with the variables for tight coupling
        TightCoupling = EV%TightCoupling
        any_tight = any(tight)
        ! Only some modes of a batch tightly coupled
        mixed = W > 1 .and. any_tight .and. .not. TightCoupling

        ! Get background scale factor, sound speed and ionisation fraction.
        if (any_tight) then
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
            call MassiveNuVars(EV, ay, a, grhonu_t, gpres_nu, dgrho_matter, dgq, wnu_arr, rhonu_arr)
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
        end if

        if (EV%nu_streaming_approx) then
            ! Massive neutrinos well inside the free-streaming scale, the analogue of the RSA approximation below.
            ! The Newtonian gauge density is the linear response to the potential -X = -dgrho_N/(2 k^2),
            ! delta_N(s) = int dx g(x) [R X](s - x m/k) in terms of ds = dtau/a, where R is the static response
            ! (4 when relativistic, ~ (am)^2 ln2/1.803 when non-relativistic) and g is the normalized kernel
            ! for a thermal distribution. Approximating g by two exponentials gives two relaxation equations
            ! per eigenstate. The heat flux follows from the continuity equation.
            ! Transforming to the synchronous gauge adds 3*adotoa*(1+w)*z/k to delta and -(1+w)*z to the heat flux
            dgrho_nu_stream = 0
            nu_stream_gauge = 0
            do nu_i = 1, State%CP%Nu_mass_eigenstates
                off_ix = EV%nu_ix(nu_i)
                grhonu_i = State%grhormass(nu_i)/a2*rhonu_arr(nu_i)
                clxnu_stream(:, nu_i) = nu_stream_wt(1)*ay(:, off_ix) + nu_stream_wt(2)*ay(:, off_ix + 1)
                dgrho_nu_stream = dgrho_nu_stream + grhonu_i*clxnu_stream(:, nu_i)
                nu_stream_gauge = nu_stream_gauge + grhonu_i*(1 + wnu_arr(nu_i))
            end do
            dgrho_matter = dgrho_matter + dgrho_nu_stream
            ! z from the total density, including the gauge term in the neutrino density
            z = (0.5_dl*dgrho_matter/k + etak)/(adotoa*(1 - 1.5_dl*nu_stream_gauge/k2))
            ! Minus the potential (neglecting anisotropic stress), and its time derivative when needed below
            nu_stream_src = (dgrho_matter + 3*adotoa*dgq/k)/(2*k2*Kf(:, 1))
            nu_stream_srcdot = -(k*z*(grhob_t + grhoc_t) + k*vb*grhob_t + adotoa*(grhob_t*clxb + grhoc_t*clxc)) &
                /(2*k2*Kf(:, 1))
            do nu_i = 1, State%CP%Nu_mass_eigenstates
                off_ix = EV%nu_ix(nu_i)
                am = a*State%nu_masses(nu_i)
                call nu_stream_response(am, resp, dlnresp)
                do i = 1, 2
                    ! nu_stream_relaxation (equations.f90), written out so that it is inlined (and vectorized) in
                    ! derivs_batch, which is in a different file
                    nu_stream_relax = k*nu_stream_rate(i)/am
                    nu_stream_advance = max(0._dl, 1/(nu_stream_max_rate*adotoa) - 1/nu_stream_relax)
                    nu_stream_relax = min(nu_stream_relax, nu_stream_max_rate*adotoa)
                    ayprime(:, off_ix + i - 1) = nu_stream_relax*(resp*(nu_stream_src &
                        + nu_stream_advance*(dlnresp*adotoa*nu_stream_src + nu_stream_srcdot)) - ay(:, off_ix + i - 1))
                end do
                qnu_stream = -(1 + wnu_arr(nu_i))*z &
                    - (nu_stream_wt(1)*ayprime(:, off_ix) + nu_stream_wt(2)*ayprime(:, off_ix + 1))/k
                clxnu_stream(:, nu_i) = clxnu_stream(:, nu_i) + 3*adotoa*(1 + wnu_arr(nu_i))*z/k
                grhonu_i = State%grhormass(nu_i)/a2*rhonu_arr(nu_i)
                dgrho_matter = dgrho_matter + grhonu_i*3*adotoa*(1 + wnu_arr(nu_i))*z/k
                dgq = dgq + grhonu_i*qnu_stream
            end do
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
            delta_p_b = barssc0*(1._dl - 0.75d0*State%CP%Yhe + (1._dl - State%CP%Yhe)*opacity*a2/State%akthom) &
                *Tmat*(clxb + Delta_TM)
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

        ! Use explicit equation for vb if appropriate

        if (any_tight) then
            ! ddota/a
            gpres = gpres_noDE + w_dark_energy_t*grhov_t
            adotdota = (adotoa*adotoa - gpres)/2

            pig_tc = 32._dl/45/opacity*k*(sigma + vb)

            ! First-order approximation to baryon-photon splip
            slip = -(2*adotoa/(1 + pb43) + dopacity/opacity)*(vb - 3._dl/4*qg) &
                + (-adotdota*vb - k/2*adotoa*clxg + k*(cs2*clxbdot - clxgdot/4))/(opacity*(1 + pb43))

            pigdot_tc = 0
            if (second_order_tightcoupling) then
                ! by Francis-Yan Cyr-Racine simplified (inconsistently) by AL assuming flat
                ! AL: First order slip seems to be fine here to 2e-4

                ! 8*pi*G*a*a*SUM[rho_i*sigma_i]
                dgs = grhog_t*pig_tc + grhor_t*pir

                ! Define shear derivative to first order
                sigmadot = -2*adotoa*sigma - dgs/k + etak

                ! Once know slip, recompute qgdot, pig, pigdot
                qgdot = k*(clxg/4._dl - pig_tc/2._dl) + opacity*slip

                pig_tc = 32._dl/45/opacity*k*(sigma + 3._dl*qg/4._dl)*(1 + (dopacity*11._dl/6._dl/opacity**2)) &
                    + (32._dl/45._dl/opacity**2)*k*(sigmadot + 3._dl*qgdot/4._dl)*(-11._dl/6._dl)

                pigdot_tc = -(32._dl/45._dl)*(dopacity/opacity**2)*k*(sigma + 3._dl*qg/4._dl)*(1 + &
                    dopacity*11._dl/6._dl/opacity**2) &
                    + (32._dl/45._dl/opacity)*k*(sigmadot + 3._dl*qgdot/4._dl)*(1 + (11._dl/6._dl) &
                    *(dopacity/opacity**2))
            end if

            !  Use tight-coupling approximation for vb
            !  zeroth order approximation to vbdot + the pig term
            vbdot_tc = (-adotoa*vb + cs2*k*clxb + k/4*pb43*(clxg - 2*Kf(:, 1)*pig_tc))/(1 + pb43)

            vbdot_tc = vbdot_tc + pb43/(1 + pb43)*slip
        end if

        if (TightCoupling) then
            pig = pig_tc
            pigdot = pigdot_tc
            vbdot = vbdot_tc
        else
            vbdot = -adotoa*vb + k*delta_p_b - photbar*opacity*(4._dl/3*vb - qg)
            if (mixed) then
                pig = merge(pig_tc, pig, tight)
                vbdot = merge(vbdot_tc, vbdot, tight)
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
                E2 = ay(:, EV%polind + 2)
                polter = pig/10 + 9._dl/15*E2 ! 2/15*(3/4 pig + 9/2 E2)
                ix = EV%g_ix + 2
                if (EV%lmaxg > 2) then
                    pigdot = denlk(:, 2)*qg - denlk2(:, 2)*ay(:, ix + 1) - opacity*(pig - polter) &
                        + 8._dl/15._dl*k*sigma
                    ayprime(:, ix) = pigdot
                    ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize
                    ix = EV%g_ix
                    do l = 3, EV%lmaxg - 1
                        ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1)) &
                            - opacity*ay(:, ix + l)
                    end do
                    ix = EV%g_ix + EV%lmaxg
                    ! Truncate the photon moment expansion
                    ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxg + 1)*cothxor*ay(:, ix) - opacity*ay(:, ix)
                else ! closed case
                    pigdot = denlk(:, 2)*qg - opacity*(pig - polter) + 8._dl/15._dl*k*sigma
                    ayprime(:, ix) = pigdot
                end if
                !  Polarization
                ! l = 2
                ix = EV%polind + 2
                if (EV%lmaxgpol > 2) then
                    ayprime(:, ix) = -opacity*(ay(:, ix) - polter) - k/3._dl*Kf(:, 2)*ay(:, ix + 1)
                    ix = EV%polind
                    do l = 3, EV%lmaxgpol - 1
                        ayprime(:, ix + l) = -opacity*ay(:, ix + l) &
                            + (denlk(:, l)*ay(:, ix + l - 1) - polfack(:, l)*ay(:, ix + l + 1))
                    end do
                    ix = EV%polind + EV%lmaxgpol
                    ! truncate
                    ayprime(:, ix) = -opacity*ay(:, ix) + &
                        k*EV%poltruncfac*ay(:, ix - 1) - (EV%lmaxgpol + 3)*cothxor*ay(:, ix)
                else ! closed case
                    ayprime(:, ix) = -opacity*(ay(:, ix) - polter)
                end if
                if (mixed) then
                    ! Photon moments above the dipole of tightly coupled modes are not used
                    pigdot = merge(pigdot_tc, pigdot, tight)
                    do ix = EV%g_ix + 2, EV%g_ix + EV%lmaxg
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                    do ix = EV%polind + 2, EV%polind + EV%lmaxgpol
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                end if
            end if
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
                    ix = EV%r_ix
                    do l = 3, EV%lmaxnr - 1
                        ayprime(:, ix + l) = (denlk(:, l)*ay(:, ix + l - 1) - denlk2(:, l)*ay(:, ix + l + 1))
                    end do
                    ! Truncate the neutrino expansion
                    ix = EV%r_ix + EV%lmaxnr
                    ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxnr + 1)*cothxor*ay(:, ix)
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
            do m = 1, W
                ayprime(m, EV%xe_ix) = State%CP%Recomb%dDeltaxe_dtau(a, (Delta_xe(m)), (clxb(m)), (Delta_TM(m)), &
                    k(m)*z(m)/3, k(m)*vb(m), adotoa)
            end do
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

                do l = 3, EV%lmaxline - 1
                    ayprime(:, lineoff + l) = denlk(:, l)*ay(:, lineoff + l - 1) &
                        - denlk2(:, l)*ay(:, lineoff + l + 1) - opacity*ay(:, lineoff + l)
                end do
                ! truncate
                ayprime(:, lineoff + EV%lmaxline) = k*ay(:, lineoff + EV%lmaxline - 1) &
                    - (EV%lmaxline + 1)*cothxor*ay(:, lineoff + EV%lmaxline) &
                    - opacity*ay(:, lineoff + EV%lmaxline)
                if (.not. TightCoupling) then
                    ! Photon multipoles above the quadrupole (negligible, and not evolved, in tight coupling;
                    ! the photon hierarchy is not truncated at late times when line_reionization is set)
                    do l = 3, EV%lmaxline
                        ayprime(:, lineoff + l) = ayprime(:, lineoff + l) - wing2_t*ay(:, EV%g_ix + l)/4
                    end do
                end if

                !  21cm Polarization
                ! l = 2
                ayprime(:, lineoffpol + 2) = -opacity*(ay(:, lineoffpol + 2) - polter_line) &
                    - k/3._dl*Kf(:, 2)*ay(:, lineoffpol + 3)
                ! and the rest
                do l = 3, EV%lmaxline - 1
                    ayprime(:, lineoffpol + l) = -opacity*ay(:, lineoffpol + l) &
                        + denlk(:, l)*ay(:, lineoffpol + l - 1) - polfack(:, l)*ay(:, lineoffpol + l + 1)
                end do

                ! truncate
                ayprime(:, lineoffpol + EV%lmaxline) = -opacity*ay(:, lineoffpol + EV%lmaxline) + &
                    k*EV%poltruncfac*ay(:, lineoffpol + EV%lmaxline - 1) - &
                    (EV%lmaxline + 3)*cothxor*ay(:, lineoffpol + EV%lmaxline)
            else
                ayprime(:, lineoff:lineoffpol + EV%lmaxline) = 0
            end if
        end if

        ! Massive neutrino equations of motion.
        if (State%CP%Num_Nu_massive > 0 .and. .not. EV%nu_streaming_approx) then
            !DIR$ LOOP COUNT MIN(1), AVG(1)
            do nu_i = 1, State%CP%Nu_mass_eigenstates
                if (EV%MassiveNuApprox(nu_i)) then
                    ! Now EV%iq0 = clx, EV%iq0+1 = clxp, EV%iq0+2 = G_1, EV%iq0+3=G_2=pinu
                    ! ie. delta, delta_p/rho, q, pi: see astro-ph/0203507
                    G11_t = G11(:, nu_i)/a/a2
                    G30_t = G30(:, nu_i)/a/a2
                    off_ix = EV%nu_ix(nu_i)
                    wnu = wnu_arr(nu_i)
                    ayprime(:, off_ix) = -k*z*(wnu + 1) + 3*adotoa*(wnu*ay(:, off_ix) - ay(:, off_ix + 1)) &
                        - k*ay(:, off_ix + 2)
                    ayprime(:, off_ix + 1) = (3*wnu - 2)*adotoa*ay(:, off_ix + 1) - 5._dl/3*k*z*wnu - k/3*G11_t
                    ayprime(:, off_ix + 2) = (3*wnu - 1)*adotoa*ay(:, off_ix + 2) - &
                        k*(2._dl/3*Kf(:, 1)*ay(:, off_ix + 3) - ay(:, off_ix + 1))
                    ayprime(:, off_ix + 3) = (3*wnu - 2)*adotoa*ay(:, off_ix + 3) + 2*wnu*k*sigma &
                        - k/5*(3*Kf(:, 2)*G30_t - 2*G11_t)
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
                            do l = 3, EV%lmaxnu_tau(nu_i) - 1
                                ayprime(:, ind + l) = &
                                    v*(denlk(:, l)*ay(:, ind + l - 1) - denlk2(:, l)*ay(:, ind + l + 1))
                            end do
                            ! Truncate moment expansion.
                            ind = ind + EV%lmaxnu_tau(nu_i)
                            ayprime(:, ind) = k*v*ay(:, ind - 1) - (EV%lmaxnu_tau(nu_i) + 1)*cothxor*ay(:, ind)
                        end if
                        ind = ind + 1
                    end do
                end if
            end do

            if (EV%has_nu_relativistic) then
                ind = EV%nu_pert_ix
                ayprime(:, ind) = +k*a2*qr - k*ay(:, ind + 1)
                ind2 = EV%r_ix
                do l = 1, EV%lmaxnu_pert - 1
                    ind = ind + 1
                    ind2 = ind2 + 1
                    ayprime(:, ind) = -a2*(denlk(:, l)*ay(:, ind2 - 1) - denlk2(:, l)*ay(:, ind2 + 1)) &
                        + (denlk(:, l)*ay(:, ind - 1) - denlk2(:, l)*ay(:, ind + 1))
                end do
                ind = ind + 1
                ind2 = ind2 + 1
                ayprime(:, ind) = k*(ay(:, ind - 1) - a2*ay(:, ind2 - 1)) - (EV%lmaxnu_pert + 1)*cothxor*ay(:, ind)
            end if
        end if

        if (associated(OutputTransfer) .or. associated(OutputSources)) then
            if (TightCoupling .or. EV%no_phot_multpoles) then
                E = 0
                Edot = 0
            else
                E = ay(:, EV%polind + 2:EV%polind + 3)
                Edot = ayprime(:, EV%polind + 2:EV%polind + 3)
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
                if (.not. TightCoupling) then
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
                        pigdot_free = pigdot
                    end if
                    if (second_order_tightcoupling) then
                        octg = (3._dl/7._dl)*pig*(k/opacity)
                        E(:, 2) = pig/4 + pigdot*(1._dl/opacity)*(-5._dl/8._dl)
                        E(:, 3) = (3._dl/7._dl)*(k/opacity)*E(:, 2)
                        Edot(:, 2) = (pigdot/4._dl)*(1 + (5._dl/2._dl)*(dopacity/opacity**2))
                    else
                        pigdot = -dopacity/opacity*pig + 32._dl/45*k/opacity*(-2*adotoa*sigma &
                            + etak/Kf(:, 1) - dgpi/k + vbdot)
                        Edot(:, 2) = pigdot/4
                        E(:, 2) = pig/4
                        E(:, 3) = 0
                        octg = 0
                    end if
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
                        pigdot = merge(pigdot, pigdot_free, tight)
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
                    call MassiveNuVarsOut(EV, ay, ayprime, a, adotoa, clxnu_stream, dgpi, dgpi_diff, pidot_sum, clxnu)
                else
                    call MassiveNuVarsOut(EV, ay, ayprime, a, adotoa, clxnu_stream, dgpi, dgpi_diff, pidot_sum)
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

                    tau_eps = a*line21_const*State%Nnow/a**3/adotoa/Tspin/1000
                    do m = 1, W
                        Delta_source2(m) = Get21cm_source2(a, (clxb(m)), clxg(m)/4, (Delta_TM(m)), (Delta_xe(m)), &
                            Tmat, State%CP%TCMB/a, xe, k(m)*(z(m) + vb(m))/adotoa/3)
                    end do
                    tau_fac = tau_eps/(exp(tau_eps) - 1)
                    OutputTransfer(:, Transfer_monopole) = (clxb + Trad/(Tspin - Trad)*Delta_source2) &
                        + (tau_fac - 1)*(clxb - (Delta_source2 + clxg/4))

                    OutputTransfer(:, Transfer_vnewt) = tau_fac*k*(vb + sigma)/adotoa
                    OutputTransfer(:, Transfer_Tmat) = Delta_TM
                    if (State%CP%SourceTerms%use_21cm_mK) then
                        Tb = (1 - exp(-tau_eps))*a*(Tspin - Trad)*1000

                        OutputTransfer(:, Transfer_monopole) = OutputTransfer(:, Transfer_monopole)*Tb
                        OutputTransfer(:, Transfer_vnewt) = OutputTransfer(:, Transfer_vnewt)*Tb
                        OutputTransfer(:, Transfer_Tmat) = OutputTransfer(:, Transfer_Tmat)*Tb
                    end if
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
                if (flat) then
                    ang_dist = tau0 - tau ! f_K(x) = x
                else
                    ang_dist = f_K(tau0 - tau)
                end if
                if (tau < tau0) then
                    ! E polarization source
                    OutputSources(:, 2) = visibility*polter*(15._dl/8._dl)/(ang_dist**2*k2)
                    ! factor of four because no 1/16 later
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
                    call c_f_procpointer(CP%CustomSources%c_source_func, custom_sources_func)

                    call custom_sources_func(EV%CustomSources, tau, a, adotoa, grho, gpres, w_dark_energy_t, cs2_de, &
                        grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t, k(1), (etak(1)), ayprime(1, ix_etak), &
                        (phi(1)), (phidot(1)), (sigma(1)), (sigmadot(1)), (dgrho(1)), (clxg(1)), (clxb(1)), (clxc(1)), &
                        (clxr(1)), (clxnu(1)), dgrho_de(1)/grhov_t, (delta_p_b(1)), (dgq(1)), (qg(1)), (qr(1)), &
                        dgq_de(1)/grhov_t, (vb(1)), (qgdot(1)), (qrdot(1)), (vbdot(1)), (dgpi(1)), (pig(1)), (pir(1)), &
                        (pigdot(1)), (pirdot(1)), (diff_rhopi(1)), (polter(1)), (polterdot(1)), (polterddot(1)), &
                        (octg(1)), (octgdot(1)), (E(1, :)), (Edot(1, :)), opacity, dopacity, ddopacity, visibility, &
                        dvisibility, ddvisibility, exptau, tau0, State%tau_maxvis, Kf(1, :), f_K)
                end if
            end if
        end if
    end block
