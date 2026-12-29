    ! Equations module for background and perturbations
    ! To avoid circular module issues, some things are not part of module

    ! Background evolution, return d tau/ d a, where tau is the conformal time
    function dtauda(this, a)
    use results
    use DarkEnergyInterface
    implicit none
    class(CAMBdata) :: this
    real(dl), intent(in) :: a
    real(dl) :: dtauda, grhoa2, grhov_t

    call this%CP%DarkEnergy%BackgroundDensityAndPressure(this%grhov, a, grhov_t)

    ! 8*pi*G*rho*a**4.
    grhoa2 = this%grho_no_de(a) + grhov_t*a**2
    if (grhoa2 <= 0) then
        call GlobalError('Universe stops expanding before today (recollapse not supported)', error_unsupported_params)
        dtauda = 0
    else
        dtauda = sqrt(3/grhoa2)
    end if

    end function dtauda

    ! Gauge-dependent perturbation equations

    module GaugeInterface
    use precision
    use results
    use MassiveNu
    use DarkEnergyInterface
    use RungeKutta75Module, only: TRungeKutta75, rk75_nwork
    use Transfer
    implicit none
    public

    ! Equations and relation to synchronous gauge variables documented in the notes:
    ! https://cosmologist.info/notes/CAMB.pdf

    integer, parameter :: basic_num_eqns = 4
    integer, parameter :: ix_etak = 1, ix_clxc = 2, ix_clxb = 3, ix_vb = 4 ! Scalar array indices for each quantity
    integer, parameter :: ixt_H = 1, ixt_shear = 2 ! tensor indices

    logical :: DoTensorNeutrinos = .true.

    ! Truncation of the scalar photon, polarization and neutrino hierarchies: they are evolved to l = 3, with the effect of
    ! all higher multipoles on l = 3 being that of a few damped modes u_j (complex)
    !   F_4 = Re sum_j u_j,   u_j' = k*(p_j u_j + r_j F_3) - opacity*u_j   (k times velocity for massive neutrinos)
    ! Each row is Re p_j, Im p_j, Re r_j, Im r_j, fitted to exact free streaming by scripts/fit_hierarchy_modes.py.
    ! tail_modes_T is for intensity and neutrinos, tail_modes_E for polarization, with rows for 2 modes, then 3 modes, etc.
    ! See docs/changelog/2026-12-23-hierarchy-closure.md
    real(dl), parameter :: tail_modes_T(4, 27) = reshape([ &
        -0.74623729_dl, 0.81143103_dl, 0.31347689_dl, -1.00677610_dl, &
        -0.05789404_dl, 1.02087906_dl, -0.03529576_dl, -0.01366987_dl, &
        -0.89885080_dl, 0.69178095_dl, 0.49426011_dl, -0.87260372_dl, &
        -0.19869808_dl, 1.03000341_dl, -0.09458046_dl, -0.08590660_dl, &
        -0.02787362_dl, 1.00604320_dl, -0.00794699_dl, -0.00526473_dl, &
        -0.91214553_dl, 0.68753363_dl, 0.50351466_dl, -0.87101299_dl, &
        -0.21177688_dl, 1.03221520_dl, -0.09842230_dl, -0.09123452_dl, &
        -0.03867345_dl, 1.00798410_dl, -0.00939049_dl, -0.00589007_dl, &
        -0.00536960_dl, 1.00102921_dl, -0.00071696_dl, -0.00061384_dl, &
        -0.96754412_dl, 0.59925182_dl, 0.56087571_dl, -0.71339532_dl, &
        -0.32683098_dl, 1.01450315_dl, -0.10770875_dl, -0.16629215_dl, &
        -0.08653102_dl, 1.01416769_dl, -0.02211361_dl, -0.01642984_dl, &
        -0.02206402_dl, 1.00383067_dl, -0.00326618_dl, -0.00242078_dl, &
        -0.00381563_dl, 1.00068306_dl, -0.00040215_dl, -0.00037894_dl, &
        -0.96354818_dl, 0.47639265_dl, 0.55600330_dl, -0.46544791_dl, &
        -0.45229950_dl, 0.95977963_dl, -0.06488690_dl, -0.25205442_dl, &
        -0.15360537_dl, 1.01350803_dl, -0.03707374_dl, -0.03804811_dl, &
        -0.05107529_dl, 1.00674338_dl, -0.00814482_dl, -0.00661370_dl, &
        -0.01582593_dl, 1.00217098_dl, -0.00168731_dl, -0.00144946_dl, &
        -0.00306624_dl, 1.00046011_dl, -0.00027283_dl, -0.00028803_dl, &
        -0.89190774_dl, 0.26647998_dl, 0.37391009_dl, -0.15540724_dl, &
        -0.64715552_dl, 0.73121413_dl, 0.13667640_dl, -0.28529999_dl, &
        -0.32180973_dl, 0.96407090_dl, -0.03602883_dl, -0.12846924_dl, &
        -0.12563044_dl, 1.00551178_dl, -0.02247963_dl, -0.02705156_dl, &
        -0.04564537_dl, 1.00446967_dl, -0.00613550_dl, -0.00565773_dl, &
        -0.01476717_dl, 1.00164208_dl, -0.00142928_dl, -0.00134994_dl, &
        -0.00290641_dl, 1.00038258_dl, -0.00024397_dl, -0.00027376_dl], [4, 27])
    real(dl), parameter :: tail_modes_E(4, 14) = reshape([ &
        -0.86280981_dl, 0.67517279_dl, 0.49224289_dl, -1.07670685_dl, &
        -0.17770263_dl, 0.98396871_dl, -0.12426840_dl, -0.04417629_dl, &
        -0.94991887_dl, 0.57463679_dl, 0.61934623_dl, -0.86680173_dl, &
        -0.32318572_dl, 0.97323288_dl, -0.17225439_dl, -0.17055140_dl, &
        -0.08189490_dl, 0.98756056_dl, -0.02325924_dl, 0.00273515_dl, &
        -0.98413196_dl, 0.49384915_dl, 0.64472274_dl, -0.67536913_dl, &
        -0.44195573_dl, 0.93818519_dl, -0.14427017_dl, -0.27048844_dl, &
        -0.15181046_dl, 0.98387347_dl, -0.05689457_dl, -0.01824923_dl, &
        -0.04532622_dl, 0.99349049_dl, -0.00438632_dl, 0.00255554_dl, &
        -0.85443647_dl, 0.30562263_dl, 0.49357515_dl, -0.22558046_dl, &
        -0.57745125_dl, 0.78747630_dl, 0.05687536_dl, -0.34607605_dl, &
        -0.26347930_dl, 0.95886272_dl, -0.07943650_dl, -0.09146034_dl, &
        -0.10127014_dl, 0.98632752_dl, -0.02521465_dl, -0.00204491_dl, &
        -0.03150384_dl, 0.99640912_dl, -0.00128435_dl, 0.00128592_dl], [4, 14])
    integer, parameter :: tail_T_max = 7, tail_E_max = 5 ! largest n
    ! Number of modes used by default
    integer, parameter :: tail_g_default = 5, tail_pol_default = 3, tail_nu_default = 3
    ! The modes neglect curvature, which changes the equations by l^2/(k*curvature radius)^2, so they are not used for
    ! k*(curvature radius) less than this
    real(dl), parameter :: tail_min_kr = 400._dl

    ! Scalar modes with q below this use a smaller tolerance for high-precision transfer functions
    ! (HighPrecisionTolFactor), and short steps up to the end of recombination in some models (SetScalarRKSettings)
    real(dl), parameter :: small_step_max_q = 0.02_dl

    real(dl) :: Magnetic = 0._dl
    ! Vector mode anisotropic stress in units of rho_gamma
    real(dl) :: vec_sig0 = 1._dl
    ! Vector mode shear
    integer, parameter :: max_l_evolve = 256 ! Maximum l we are ever likely to propagate
    ! Note higher values increase size of Evolution vars, hence memory

    ! Supported scalar initial condition flags
    integer, parameter :: initial_adiabatic = 1, initial_iso_CDM = 2, &
        initial_iso_baryon = 3, initial_iso_neutrino = 4, initial_iso_neutrino_vel = 5, initial_vector = 0
    integer, parameter :: initial_nummodes = initial_iso_neutrino_vel

    ! The wavenumber, approximations and variables of a mode: everything about it except the long arrays, so that a
    ! change of variables only needs to copy this
    type TEvolutionLayout
        real(dl) q, q2
        ! If non-zero, scalar evolution steps may run past the requested output time, up to this time,
        ! with the output interpolated (dense output)
        real(dl) :: tau_dense_limit = 0._dl
        real(dl) k_buf, k2_buf ! set in initial
        logical :: is_cosmological_constant

        integer w_ix ! Index of two quintessence equations
        integer Tg_ix ! index of matter temperature perturbation
        integer reion_line_ix ! index of 21cm line multipoles, for line_reionization

        integer xe_ix ! index of x_e perturbation
        integer Ts_ix ! index of Delta_{T_s}

        integer r_ix ! Index of the massless neutrino hierarchy
        integer g_ix ! Index of the photon neutrino hierarchy

        integer q_ix ! index into q_evolve array that gives the value q
        logical TransferOnly
        ! True if output is wanted before the end of recombination, so the radiation is evolved until then on all scales
        logical EarlyOutput

        ! nvar  - number of scalar (tensor) equations for this k
        integer nvar, nvart, nvarv

        ! Maximum multipoles for the various hierarchies; if using modes for l > 3 (tail_* > 0), 3 + twice the number of (complex) modes
        integer lmaxg, lmaxnr, lmaxnu, lmaxgpol, MaxlNeeded
        integer :: tail_g = 0, tail_pol = 0, tail_nu = 0 ! number of modes for photons, polarization, neutrinos
        integer :: tail_nu_tau(max_nu) = 0 ! same for each massive neutrino eigenstate at time being integrated
        integer lmaxnrt, lmaxnut, lmaxt, lmaxpolt, MaxlNeededt
        logical EvolveTensorMassiveNu(max_nu)
        integer lmaxnrv, lmaxv, lmaxpolv
        integer lmaxline ! 21cm multipoles for getting reionization effect

        integer polind ! index into scalar array of polarization hierarchy

        ! Rayleigh scattering channels, with the hierarchies of the photon distribution minus the base one at the end of
        ! the variables. For scalars, variable l of channel c is at rayleigh_ix + (c - 1)*rayleigh_stride + l for the
        ! temperature, followed by the polarization multipoles l >= 2. In tight coupling there is only the monopole. For
        ! tensors, they are the photon variables in the same order.
        integer :: num_rayleigh = 0 ! number of channels evolved
        integer rayleigh_ix, rayleigh_stride

        ! array indices for massive neutrino equations
        integer nu_ix(max_nu), nu_pert_ix
        integer nq(max_nu), lmaxnu_pert
        logical has_nu_relativistic

        ! True for eigenstates evolved as a fluid instead of a momentum hierarchy, and the times to switch to it
        ! (see SwitchToNuFluid)
        logical nu_fluid(max_nu)
        real(dl) NuFluidTime(max_nu)
        ! Time when acoustic oscillations have been erased by diffusion, so the radiation is no longer evolved
        real(dl) DampedTime

        ! True when truncating at l=2,3 when k*tau>>1 (see arXiv:1104.2933)
        logical high_ktau_neutrino_approx

        ! True when using tight-coupling approximation (required for stability at early times)
        logical TightCoupling, TensTightCoupling
        real(dl) TightSwitchoffTime

        ! Number of scalar equations we are propagating
        integer ScalEqsToPropagate
        integer TensEqsToPropagate
        ! beta > l for closed models
        integer FirstZerolForBeta
        ! Tensor vars
        real(dl) aux_buf

        real(dl) pig, pigdot
        real(dl) poltruncfac

        logical no_nu_multpoles, no_phot_multpoles
        integer lmaxnu_tau(max_nu) ! lmax for massive neutinos at time being integrated
        logical nu_nonrelativistic(max_nu)

        integer E_ix, B_ix ! tensor polarizatisdon indices

        logical :: saha ! still high x_e
        logical :: evolve_TM ! \delta T_g evolved separately
        logical :: evolve_baryon_cs ! evolving sound speed rather than using background approx

        ! Workaround for ifort, gives class pointer to avoid creating temps and huge slow down
        class(TThermoData), pointer :: ThermoData => null()

        real, pointer :: OutputTransfer(:) => null()
        real(dl), pointer :: OutputSources(:) => null()
        real(dl), pointer :: CustomSources(:) => null()
        integer :: OutputStep = 0

    end type TEvolutionLayout

    type, extends(TEvolutionLayout) :: EvolutionVars
        ! Coefficients of the hierarchies, for scalars and tensors
        real(dl) denlk(max_l_evolve), denlk2(max_l_evolve), polfack(max_l_evolve)
        real(dl) Kf(max_l_evolve)
        real(dl) denlkt(4, max_l_evolve), Kft(max_l_evolve)
    end type EvolutionVars

    ! Times of the next switches between approximations in the scalar evolution (see GetScalarSwitchTimes)
    type TScalarSwitchTimes
        real(dl) :: next ! the earliest of them
        real(dl) :: noSwitch ! value for no switch before today
        real(dl) :: ktau, nu_massless, nu_nonrel, nu_fluid
        real(dl) :: no_nu_multpoles, no_phot_multpoles, saha, evolve_TM
    end type TScalarSwitchTimes

    abstract interface
    subroutine TSource_func(sources, tau, a, adotoa, grho, gpres, w_lam, cs2_lam, &
        grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t, &
        k, etak, etakdot, phi, phidot, sigma, sigmadot, &
        dgrho, clxg, clxb, clxc, clxr, clxnu, clxde, delta_p_b, &
        dgq, qg, qr, qde, vb, qgdot, qrdot, vbdot, &
        dgpi, pig, pir, pigdot, pirdot, diff_rhopi, &
        polter, polterdot, polterddot, octg, octgdot, E, Edot, &
        opacity, dopacity, ddopacity, visibility, dvisibility, ddvisibility, exptau, &
        tau0, tau_maxvis, Kf, f_K)
    use precision
    real(dl), intent(out) :: sources(:)
    real(dl), intent(in) :: tau, a, adotoa, grho, gpres, w_lam, cs2_lam, &
        grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, grhonu_t, &
        k, etak, etakdot, phi, phidot, sigma, sigmadot, &
        dgrho, clxg, clxb, clxc, clxr, clxnu, clxde, delta_p_b, &
        dgq, qg, qr, qde, vb, qgdot, qrdot, vbdot, &
        dgpi, pig, pir, pigdot, pirdot, diff_rhopi, &
        polter, polterdot, polterddot, octg, octgdot, E(2:3), Edot(2:3), &
        opacity, dopacity, ddopacity, visibility, dvisibility, ddvisibility, exptau, &
        tau0, tau_maxvis
    real(dl), intent(in) :: Kf(*)
    real(dl), external :: f_K
    end subroutine TSource_func
    end interface

    class(CAMBdata), pointer :: State ! Current state.
    ! (Due to ifort bug State needs to be class pointer to avoid making temp class pointers when calling functions)
    type(CAMBParams), pointer :: CP ! Current parameters (part of state)

    ! precalculated arrays
    real(dl) polfac(max_l_evolve), denl(max_l_evolve), vecfac(max_l_evolve), vecfacpol(max_l_evolve)

    real(dl), parameter :: ep0 = 1.0d-2
    ! k*tau after which massless neutrinos use the fluid approximation of arXiv:1104.2933
    real(dl), parameter :: nu_approx_ktau = 41._dl
    integer, parameter :: lmaxnu_high_ktau = 4 ! Jan2015, increased from 3 to fix mpk for mnu~6eV

    ! In CMB runs the photon hierarchies are only dropped after recombination above this k (in 1/Mpc, scaled by accuracy)
    real(dl), parameter :: late_phot_min_k = 0.03_dl

    ! After tight coupling the slip between the baryon and photon velocities, which relaxes at a rate
    ! opacity*(1 + 1/R) that would limit the step size, is still found by expansion while k/rate < slip_ep
    real(dl), parameter :: slip_ep = 0.05_dl
    ! Photons and massless neutrinos are not evolved once acoustic oscillations are damped by exp(-damped_exponent), if
    ! this is while the photons are still diffusing (opacity > k), and k*tau > damped_ktau
    real(dl), parameter :: damped_exponent = 10._dl, damped_ktau = 100._dl
    ! Baryons then follow their terminal velocity through the photons where the drag rate is above this limit, in units
    ! of the conformal Hubble rate
    real(dl), parameter :: baryon_drag_max_rate = 300._dl
    ! Values scaled by the accuracy settings (set in GaugeInterface_Init)
    real(dl) :: slip_ep_boosted, baryon_drag_max_rate_boosted, nu_fluid_max_rate_boosted

    ! Massive neutrino fluid (equations_scalar.f90; derivation in docs/changelog/perturbation_approximations.tex).
    ! Replaces the momentum hierarchy of an eigenstate at the first time when, for any element, a*mass > nu_fluid_am
    ! (mass in units of the neutrino temperature) and k*tau > nu_fluid_ktau + 0.15*max(0, mass - 600), all scaled by
    ! the accuracy settings. This is when the initial perturbation has streamed away: that needs a spread in velocities,
    ! so when nearly relativistic takes many more wavelengths. The first element is for relativistic neutrinos, whose
    ! initial perturbations are still oscillating (as 1/(k*tau)) but have negligible effect on later matter
    ! perturbations; it is not used if early output is wanted.
    ! Heavier states become non-relativistic before recombination and take longer to stream away from their initial
    ! perturbations, and errors in their density matter more.
    real(dl), parameter :: nu_fluid_am(3) = [0.01_dl, 2._dl, 6._dl], nu_fluid_ktau(3) = [200._dl, 90._dl, 30._dl]
    integer, parameter :: nu_fluid_neq = 4 ! density, pressure, heat flux and anisotropic stress
    ! Closure coefficients, fitted to the density response of free-streaming Fermi-Dirac neutrinos: relaxation rate
    ! k*nu_fluid_relax/sqrt(am**2 + nu_fluid_relax_am2) of the stresses, and flux of the pressure relative to that of
    ! a bulk flow
    real(dl), parameter :: nu_fluid_relax = 4.88474_dl, nu_fluid_relax_am2 = 70._dl, nu_fluid_compress = 1.25200_dl
    ! Lag of the fluid behind the static response, relative to the ratio of growth and relaxation rates
    ! (nu_fluid_compress*<q^2>*<q^-2> - 1, for fast relaxation). Divided by 1 + 10*c_s^2, which approximates the
    ! smaller lag of neutrinos that are still becoming non-relativistic
    real(dl), parameter :: nu_fluid_lag = 5.23_dl
    ! Relaxation rate, in units of the conformal Hubble rate, above which the response is imposed at this rate
    real(dl), parameter :: nu_fluid_max_rate = 50._dl
    ! Times when each eigenstate reaches a*mass = nu_fluid_am (set in GaugeInterface_Init)
    real(dl) :: nu_tau_fluid(size(nu_fluid_am), max_nu)
    ! High-precision transfer functions for non-negligible massive neutrinos need
    ! extra hierarchy depth only near the non-relativistic free-streaming turnover.
    ! Tuned (before the neutrino fluid approximation) for 1e-3 matter power: a mass gate of 700, a k*tau limit of 450
    ! or a factor of 2.1 each failed some test case.
    real(dl), parameter :: massive_nu_transfer_l_boost_mass = 600._dl
    real(dl), parameter :: massive_nu_transfer_l_boost_ktau = 500._dl
    real(dl), parameter :: massive_nu_transfer_l_extra_boost = 2.15_dl
    real(dl), parameter :: massive_nu_cmb_l_extra_boost = 2.0_dl
    real(dl), parameter :: massive_nu_transfer_switch_extra_boost = 2._dl

    real(dl), allocatable :: nu_tau_notmassless(:, :)
    real(dl) nu_tau_nonrelativistic_physical(max_nu), nu_tau_nonrelativistic(max_nu)

    procedure(state_function), private :: dtauda

    contains

    subroutine SetActiveState(P)
    class(CAMBdata), target :: P

    State => P
    CP => P%CP

    end subroutine SetActiveState

    subroutine SetScalarRKSettings(EV, tau, tauend, ind, rk, tau_limit)
    ! Step size and error settings for evolving the scalar equations (also for batches of modes, equations_batch.f90)
    type(EvolutionVars) EV
    real(dl), intent(in) :: tau, tauend
    integer, intent(in) :: ind
    type(TRungeKutta75), intent(inout) :: rk
    ! Time the integrator may step to beyond the output time tauend, which is then interpolated
    real(dl), intent(in), optional :: tau_limit
    ! Not using shorter steps than this to resolve the time variation of the dark energy
    real(dl), parameter :: min_dark_energy_step = 20._dl
    real(dl) relaxation_rate

    if (ind == 1) call rk%Restart()
    rk%max_relative_step = 0
    ! Perturbations are of order (k*tau)**2 outside the horizon, and are needed accurately relative to that
    rk%error_floor_k = EV%k_buf
    if (.not. CP%DarkEnergy%SmoothEvolution() .or. &
        (CP%Scalar_initial_condition /= initial_adiabatic .and. tau <= State%taurend)) then
        ! Long steps could miss oscillations of a dark energy field. With isocurvature initial conditions, the
        ! perturbations giving the large-scale C_l can be tiny compared to the initial ones
        rk%max_step_size = min_dark_energy_step/CP%Accuracy%IntTolBoost
        if (EV%q < small_step_max_q .and. tau <= State%taurend .and. CP%WantCls) &
            rk%max_step_size = min(2._dl, rk%max_step_size)
    else if (tau > State%taurend .or. (EV%no_phot_multpoles .and. EV%no_nu_multpoles)) then
        ! Long steps could also miss features in a tabulated w(a)
        rk%max_step_size = min(300._dl, max(min_dark_energy_step, State%dark_energy_time_step))/CP%Accuracy%IntTolBoost
        ! Relaxing dark energy and high-k massive neutrino perturbations can be too small for the error estimate to keep
        ! the steps stable, which needs step*rate*aH < 4.7 for any IntTolBoost, where aH is about 2/tau except at late
        ! times. The neutrino rate is at most 5/4 of its limit
        relaxation_rate = 0
        if (EV%w_ix > 0) relaxation_rate = CP%DarkEnergy%MaxRelaxationRate()
        if (CP%Num_Nu_massive > 0 .and. EV%no_phot_multpoles .and. EV%k_buf > 1) &
            relaxation_rate = max(relaxation_rate, 1.25_dl*nu_fluid_max_rate_boosted)
        if (relaxation_rate > 0) then
            rk%max_relative_step = 4/(2*relaxation_rate)/max(1._dl, CP%Accuracy%IntTolBoost)
            rk%max_step_size = min(rk%max_step_size, 4*dtauda(State, 1._dl)/relaxation_rate)
        end if
    else
        rk%max_step_size = 20._dl/CP%Accuracy%IntTolBoost
    end if
    rk%dense_limit = 0
    ! Tight coupling sets EV%pig, EV%pigdot in derivs for use at the switch, so must end on a derivs call
    if (present(tau_limit) .and. .not. EV%TightCoupling) then
        rk%dense_limit = tau_limit
        ! Do not step over the start of reionization, which can be narrower than the steps before it
        if (tau < State%reion_tau_start) then
            rk%dense_limit = min(tau_limit, State%reion_tau_start)
        else if (.not. EV%no_phot_multpoles .and. tau < State%reion_tau_complete) then
            ! The polarization generated is small compared to the tolerance, so limit steps using the output times,
            ! which resolve the reionization
            rk%dense_limit = min(tau_limit, tauend + 2*(tauend - tau))
        end if
    end if

    end subroutine SetScalarRKSettings

    subroutine ScalarEvolutionError
    call GlobalError('RungeKutta75 error -3: the subroutine was unable  to  satisfy  the  error ' &
        // 'requirement  with a particular step-size that is less than or * ' &
        // 'equal to hmin, which may mean that tol is too small' &
        // '--- but most likely you''ve messed up the y array indexing; ' &
        // 'compiling with bounds checking may (or may not) help find the problem.', error_evolution)
    end subroutine ScalarEvolutionError

    subroutine GaugeInterface_ScalEv(EV, y, tau, tauend, tol1, ind, rk, w, tau_limit)
    type(EvolutionVars) EV
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(EV%nvar, rk75_nwork), y(EV%nvar), tol1, tau, tauend
    integer ind
    ! Time the integrator may step to beyond tauend, the result at tauend then being interpolated
    real(dl), intent(in), optional :: tau_limit

    call SetScalarRKSettings(EV, tau, tauend, ind, rk, tau_limit)
    call RungeKutta75(EV, EV%ScalEqsToPropagate, derivs, tau, y, tauend, tol1, ind, rk, EV%nvar, w)
    if (ind == -3) call ScalarEvolutionError

    end subroutine GaugeInterface_ScalEv

    function f_K(x)
    real(dl) :: f_K
    real(dl), intent(in) :: x

    f_K = State%curvature_radius*State%rofChi(x/State%curvature_radius)

    end function f_K

    function next_nu_nq(nq) result(next_nq)
    integer, intent(in) :: nq
    integer q, next_nq

    if (nq == 0) then
        next_nq = 1
    else
        q = int(State%NuPerturbations%nu_q(nq))
        if (q >= 10) then
            next_nq = State%NuPerturbations%nqmax
        else
            next_nq = nq + 1
        end if
    end if

    end function next_nu_nq

    function GetLatePhotSwitchBoost() result(boost)
    ! Scaling for the late photon hierarchy truncation
    real(dl) boost

    boost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost
    ! High-precision transfer matter power is sensitive to late photon hierarchy truncation.
    if (AccuracyTarget > 0 .and. CP%WantTransfer .and. CP%Transfer%high_precision) boost = max(boost, 2._dl)

    end function GetLatePhotSwitchBoost

    function GetDampedTime(EV) result(tau)
    ! Time when acoustic oscillations have been erased by photon diffusion (after today if not while diffusing). The
    ! photons then follow the metric and baryons (the late-time radiation streaming approximation with opacity), and
    ! perturbations of the radiation density are negligible compared to those of the matter
    type(EvolutionVars), intent(in) :: EV
    real(dl) tau, boost, a, cs2, opacity

    tau = State%tau0 + 1
    ! Evolved gas temperature and ionization, and the 21cm multipoles, use the photon multipoles
    if (EV%EarlyOutput .or. .not. CP%DoLateRadTruncation .or. EV%evolve_baryon_cs) return
    boost = max(CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost, 1._dl)
    tau = max(EV%ThermoData%DiffusionToTime(damped_exponent*boost/EV%k2_buf), damped_ktau*boost/EV%k_buf)
    if (tau < State%tau0) then
        call EV%ThermoData%Values(tau, a, cs2, opacity)
        if (opacity > EV%k_buf .and. tau < State%taurend) return
    end if
    tau = State%tau0 + 1

    end function GetDampedTime

    subroutine GetScalarSwitchTimes(EV, sw)
    ! Times of the next changes of approximation or variables for the scalar equations (sw%next the first)
    type(EvolutionVars) EV
    type(TScalarSwitchTimes), intent(out) :: sw
    integer nu_i
    real(dl) switchBoost, latePhotSwitchBoost

    sw%noSwitch = State%tau0 + 1
    switchBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost

    sw%ktau = sw%noSwitch
    sw%no_nu_multpoles = sw%noSwitch
    sw%no_phot_multpoles = sw%noSwitch

    ! Massive neutrino switches
    sw%nu_massless = sw%noSwitch
    sw%nu_nonrel = sw%noSwitch
    sw%nu_fluid = sw%noSwitch

    ! Sources
    sw%saha = sw%noSwitch
    if (CP%Evolve_delta_xe .and. EV%saha) sw%saha = EV%ThermoData%recombination_saha_tau
    sw%evolve_TM = sw%noSwitch
    if (EV%evolve_baryon_cs .and. .not. EV%evolve_TM) sw%evolve_TM = EV%ThermoData%recombination_Tgas_tau

    if (.not. EV%high_ktau_neutrino_approx .and. .not. EV%no_nu_multpoles) then
        sw%ktau = nu_approx_ktau*max(CP%Accuracy%lAccuracyBoost, 0.5_dl)/EV%k_buf
    end if

    if (CP%Num_Nu_massive /= 0) then
        do nu_i = 1, CP%Nu_mass_eigenstates
            if (EV%nu_fluid(nu_i)) cycle
            sw%nu_fluid = min(sw%nu_fluid, EV%NuFluidTime(nu_i))
            if (EV%nq(nu_i) /= State%NuPerturbations%nqmax) then
                sw%nu_massless = min(sw%nu_massless, nu_tau_notmassless(next_nu_nq(EV%nq(nu_i)), nu_i))
            else if (.not. EV%nu_nonrelativistic(nu_i)) then
                sw%nu_nonrel = min(nu_tau_nonrelativistic(nu_i), sw%nu_nonrel)
            end if
        end do
    end if

    if (CP%DoLateRadTruncation) then
        if (.not. EV%no_nu_multpoles) then
            sw%no_nu_multpoles = max(45/EV%k_buf*switchBoost, min(State%taurend, EV%ThermoData%matter_verydom_tau))
            sw%no_nu_multpoles = min(sw%no_nu_multpoles, EV%DampedTime)
        end if

        ! The 21cm line multipole equations use the photon multipoles
        if (.not. EV%no_phot_multpoles .and. .not. (CP%Do21cm .and. CP%SourceTerms%line_reionization)) then
            latePhotSwitchBoost = GetLatePhotSwitchBoost()
            ! Not before the end of recombination (taurend) even if the boost is less than one, and unless damped only
            ! once tight coupling has ended (batched modes can have the variables without tight coupling before their
            ! own switch, see PromoteTight). If there is little matter the photons still matter for longer
            if (.not. CP%WantCls .or. EV%k_buf >= late_phot_min_k*latePhotSwitchBoost) &
                sw%no_phot_multpoles = max(15/EV%k_buf*latePhotSwitchBoost, &
                State%taurend*max(1._dl, switchBoost), 1.5_dl*EV%ThermoData%matter_verydom_tau)
            if (EV%TightSwitchoffTime < sw%noSwitch) &
                sw%no_phot_multpoles = max(sw%no_phot_multpoles, EV%TightSwitchoffTime)
            sw%no_phot_multpoles = min(sw%no_phot_multpoles, EV%DampedTime)
            ! The photon density sets the initial gas temperature perturbation
            if (EV%evolve_baryon_cs .and. .not. EV%evolve_TM) sw%no_phot_multpoles = sw%noSwitch
        end if
    end if

    sw%next = min(sw%ktau, sw%nu_massless, EV%TightSwitchoffTime, sw%nu_fluid, &
        sw%no_nu_multpoles, sw%no_phot_multpoles, sw%nu_nonrel, sw%noSwitch, &
        sw%saha, sw%evolve_TM)

    end subroutine GetScalarSwitchTimes

    subroutine ApplyScalarSwitch(EV, y, tau, sw, ind)
    ! Change the approximation or variables at tau = sw%next, as found by GetScalarSwitchTimes
    use Recombination, only: CB1
    type(EvolutionVars) EV
    real(dl) y(EV%nvar)
    real(dl), intent(in) :: tau
    type(TScalarSwitchTimes), intent(in) :: sw
    integer, intent(inout) :: ind
    type(TEvolutionLayout) EVout
    real(dl) yout(EV%nvar)
    integer nu_i
    real(dl) cs2, opacity, dopacity, k_tau_c, taupigdot, next_switch
    real(dl) Delta_TM, xe, a

    next_switch = sw%next
    EVout = EV%TEvolutionLayout

    if (next_switch == EV%TightSwitchoffTime) then
        ! TightCoupling
        EVout%TightCoupling = .false.
        EVout%TightSwitchoffTime = sw%noSwitch
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        EV%TEvolutionLayout = EVout
        y = yout
        ind = 1
        ! Set up variables with their tight coupling values
        y(EV%g_ix + 2) = EV%pig
        call EV%ThermoData%Values(tau, a, cs2, opacity, dopacity)

        ! Tight coupling expansion in tau_c = 1/opacity (docs/TightCoupling.ipynb), with pig and pigdot from derivs
        k_tau_c = EV%k_buf/opacity
        taupigdot = (EV%pigdot - dopacity/opacity*EV%pig)/opacity ! derivative of tau_c*pig
        y(EV%polind + 2) = EV%pig/4 - 5._dl/8*EV%pigdot/opacity
        ! In closed models the hierarchies can stop at l=2 (e.g. q*R=3), with no l=3 slots
        if (EV%lmaxg > 2) y(EV%g_ix + 3) = 3._dl/7*k_tau_c*(EV%pig - taupigdot)
        if (EV%lmaxgpol > 2) y(EV%polind + 3) = 3._dl/7*k_tau_c*(y(EV%polind + 2) - taupigdot/4)
        if (EV%num_rayleigh > 0) call SetRayleighAfterTightCoupling(EV, y, tau, opacity)
    else if (next_switch == sw%ktau) then
        ! k tau >> 1, evolve massless neutrino effective fluid up to l=2
        EVout%high_ktau_neutrino_approx = .true.
        EVout%nq(1:CP%Nu_mass_eigenstates) = State%NuPerturbations%nqmax
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        y = yout
        EV%TEvolutionLayout = EVout
    else if (next_switch == sw%nu_massless) then
        ! Mass starts to become important, start evolving next momentum mode
        do nu_i = 1, CP%Nu_mass_eigenstates
            if (EV%nq(nu_i) /= State%NuPerturbations%nqmax) then
                if (next_switch == nu_tau_notmassless(next_nu_nq(EV%nq(nu_i)), nu_i)) then
                    EVout%nq(nu_i) = next_nu_nq(EV%nq(nu_i))
                    call SetupScalarArrayIndices(EVout)
                    call CopyScalarVariableArray(y, yout, EV, EVout)
                    EV%TEvolutionLayout = EVout
                    y = yout
                    exit
                end if
            end if
        end do
    else if (next_switch == sw%nu_nonrel) then
        ! Neutrino becomes non-relativistic, don't need high L
        do nu_i = 1, CP%Nu_mass_eigenstates
            if (.not. EV%nu_nonrelativistic(nu_i) .and. .not. EV%nu_fluid(nu_i) .and. &
                next_switch == nu_tau_nonrelativistic(nu_i)) then
                EVout%nu_nonrelativistic(nu_i) = .true.
                call SetupScalarArrayIndices(EVout)
                call CopyScalarVariableArray(y, yout, EV, EVout)
                EV%TEvolutionLayout = EVout
                y = yout
                exit
            end if
        end do
    else if (next_switch == sw%nu_fluid) then
        ! Replace the momentum hierarchy of one or more eigenstates by a fluid
        call EV%ThermoData%Values(tau, a, cs2, opacity)
        call SwitchToNuFluid(EV, a, y, EV%NuFluidTime(1:CP%Nu_mass_eigenstates) == next_switch &
            .and. .not. EV%nu_fluid(1:CP%Nu_mass_eigenstates))
    else if (next_switch == sw%no_nu_multpoles) then
        ! Turn off neutrino hierarchies at late time where slow and not needed.
        ind = 1
        EVout%no_nu_multpoles = .true.
        EVout%nq(1:CP%Nu_mass_eigenstates) = State%NuPerturbations%nqmax
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        y = yout
        EV%TEvolutionLayout = EVout
    else if (next_switch == sw%no_phot_multpoles) then
        ! Turn off photon hierarchies at late time where slow and not needed.
        ind = 1
        EVout%no_phot_multpoles = .true.
        EVout%TightCoupling = .false.
        EVout%TightSwitchoffTime = sw%noSwitch
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        y = yout
        EV%TEvolutionLayout = EVout
    else if (next_switch == sw%saha) then
        ! Sources
        ind = 1
        EVout%saha = .false.
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        call EV%ThermoData%Values(tau, a, cs2, opacity)
        y = yout
        EV%TEvolutionLayout = EVout
        Delta_TM = y(EV%g_ix)/4 ! assume delta_TM = delta_T_gamma
        xe = CP%Recomb%x_e(a)
        y(EV%xe_ix) = (1 - xe)/(2 - xe)*(-y(ix_clxb) + (3./2 + CB1/(CP%TCMB/a))*Delta_TM)
    else if (next_switch == sw%evolve_TM) then
        ! Sources
        ind = 1
        EVout%evolve_TM = .true.
        call SetupScalarArrayIndices(EVout)
        call CopyScalarVariableArray(y, yout, EV, EVout)
        y = yout
        EV%TEvolutionLayout = EVout
        y(EV%Tg_ix) = y(EV%g_ix)/4 ! assume delta_TM = delta_T_gamma
    end if

    end subroutine ApplyScalarSwitch

    subroutine SetRayleighAfterTightCoupling(EV, y, tau, opacity)
    ! Set the differences of the photon perturbations for each Rayleigh scattering channel when tight coupling ends, to
    ! leading order: higher multipoles are inversely proportional to the opacity, and the dipole is as in
    ! equations_scalar.f90. All relax quickly to the solutions of the full equations.
    type(EvolutionVars), intent(in) :: EV
    real(dl), intent(inout) :: y(EV%nvar)
    real(dl), intent(in) :: tau, opacity
    real(dl) extra, channel_opacity, drag, fac
    integer i, ix, ixpol

    drag = 4._dl/3*y(ix_vb) - y(EV%g_ix + 1)
    do i = 1, EV%num_rayleigh
        ix = EV%rayleigh_ix + (i - 1)*EV%rayleigh_stride
        ixpol = ix + EV%lmaxg - 1
        extra = EV%ThermoData%RayleighOpacity(tau, i)
        channel_opacity = opacity + extra
        y(ix + 1) = (extra*drag + EV%denlk(1)*y(ix))/channel_opacity
        fac = -extra/channel_opacity
        y(ix + 2) = fac*y(EV%g_ix + 2)
        y(ixpol + 2) = fac*y(EV%polind + 2)
        if (EV%lmaxg > 2) y(ix + 3) = 2*fac*y(EV%g_ix + 3)
        if (EV%lmaxgpol > 2) y(ixpol + 3) = 2*fac*y(EV%polind + 3)
    end do

    end subroutine SetRayleighAfterTightCoupling

    recursive subroutine GaugeInterface_EvolveScal(EV, tau, y, tauend, tol1, ind, rk, w)
    type(EvolutionVars) EV
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(EV%nvar, rk75_nwork), y(EV%nvar), tol1, tau, tauend
    integer ind
    real(dl) next_switch, smallTime
    type(TScalarSwitchTimes) sw

    smallTime = min(tau, 1/EV%k_buf)/100

    ! Evolve equations from tau to tauend, performing switches in equations if necessary.
    call GetScalarSwitchTimes(EV, sw)
    next_switch = sw%next

    if (next_switch < tauend) then
        if (next_switch > tau + smallTime) then
            call GaugeInterface_ScalEv(EV, y, tau, next_switch, tol1, ind, rk, w)
            if (global_error_flag /= 0) return
        end if

        call ApplyScalarSwitch(EV, y, tau, sw, ind)

        ! Equations or variable layout changed, so any saved first-stage derivative is stale
        call rk%Restart()
        call GaugeInterface_EvolveScal(EV, tau, y, tauend, tol1, ind, rk, w)
        return
    end if

    if (EV%tau_dense_limit > tauend) then
        ! Output times are often much closer together than the steps the tolerance allows, so let a step run
        ! on past tauend (but not past the next switch) and interpolate the outputs that fall inside it
        call GaugeInterface_ScalEv(EV, y, tau, tauend, tol1, ind, rk, w, min(next_switch, EV%tau_dense_limit))
    else
        call GaugeInterface_ScalEv(EV, y, tau, tauend, tol1, ind, rk, w)
    end if

    end subroutine GaugeInterface_EvolveScal

    subroutine SetTensorVectorRKSettings(tau, tauend, tau_limit, rk)
    ! Set step limits for evolving tensors and vectors from tau to tauend. Steps can go past tauend as far as tau_limit,
    ! where the equations change, with the outputs interpolated.
    real(dl), intent(in) :: tau, tauend, tau_limit
    type(TRungeKutta75), intent(inout) :: rk

    ! The large-scale polarization is small compared to the tolerance, so also limit the steps by the time
    rk%max_step_size = 100._dl/CP%Accuracy%IntTolBoost
    rk%max_relative_step = 0.05_dl/CP%Accuracy%IntTolBoost
    rk%dense_limit = tau_limit
    ! As for scalars, do not step over the start of reionization, and resolve it using the output times
    if (tau < State%reion_tau_start) then
        rk%dense_limit = min(tau_limit, State%reion_tau_start)
    else if (tau < State%reion_tau_complete) then
        rk%dense_limit = min(tau_limit, tauend + 2*(tauend - tau))
    end if

    end subroutine SetTensorVectorRKSettings

    subroutine GaugeInterface_EvolveTens(EV, tau, y, tauend, tol1, ind, rk, w)
    type(EvolutionVars) EV, EVOut
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(EV%nvart, rk75_nwork), y(EV%nvart), yout(EV%nvart), tol1, tau, tauend
    integer ind, i, ix
    real(dl) opacity, cs2, a, extra

    if (EV%TensTightCoupling .and. tauend > EV%TightSwitchoffTime) then
        if (EV%TightSwitchoffTime > tau) then
            call SetTensorVectorRKSettings(tau, EV%TightSwitchoffTime, EV%TightSwitchoffTime, rk)
            call RungeKutta75(EV, EV%TensEqsToPropagate, derivst, tau, y, EV%TightSwitchoffTime, tol1, ind, &
                rk, EV%nvart, w)
            if (ind == -3) then
                call TensorEvolutionError
                return
            end if
        end if
        EVOut = EV
        EVOut%TensTightCoupling = .false.
        call SetupTensorArrayIndices(EVOut)
        call CopyTensorVariableArray(y, yout, EV, EVOut)
        EV = EVOut
        y = yout
        call EV%ThermoData%Values(tau, a, cs2, opacity)
        y(EV%g_ix + 2) = 32._dl/45._dl*EV%k_buf/opacity*y(ixt_shear)
        y(EV%E_ix + 2) = y(EV%g_ix + 2)/4
        if (EV%num_rayleigh > 0) then
            ! Quadrupoles inversely proportional to the opacity
            do i = 1, EV%num_rayleigh
                ix = EV%rayleigh_ix + (i - 1)*EV%rayleigh_stride
                extra = EV%ThermoData%RayleighOpacity(tau, i)
                y(ix) = -extra/(opacity + extra)*y(EV%g_ix + 2)
                y(ix + EV%lmaxt - 1) = y(ix)/4
            end do
        end if
        call rk%Restart()
    end if

    call SetTensorVectorRKSettings(tau, tauend, merge(EV%TightSwitchoffTime, State%tau0, EV%TensTightCoupling), rk)
    call RungeKutta75(EV, EV%TensEqsToPropagate, derivst, tau, y, tauend, tol1, ind, rk, EV%nvart, w)
    if (ind == -3) call TensorEvolutionError

    contains

    subroutine TensorEvolutionError
    call GlobalError('RungeKutta75 error -3 in tensor evolution: the subroutine was unable to satisfy the ' &
        // 'error requirement with a step-size less than or equal to hmin, which may mean that tol is too small', &
        error_evolution)
    end subroutine TensorEvolutionError

    end subroutine GaugeInterface_EvolveTens

    subroutine GaugeInterface_EvolveVec(EV, tau, y, tauend, tol, ind, rk, w)
    type(EvolutionVars) EV
    integer, intent(inout) :: ind
    real(dl) :: tau, y(EV%nvarv)
    real(dl), intent(in) :: tol, tauend
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(EV%nvarv, rk75_nwork)
    real(dl) opacity, cs2, a

    if (EV%TightCoupling .and. tauend > EV%TightSwitchoffTime) then
        if (EV%TightSwitchoffTime > tau) then
            call SetTensorVectorRKSettings(tau, EV%TightSwitchoffTime, EV%TightSwitchoffTime, rk)
            call RungeKutta75(EV, EV%nvarv, derivsv, tau, y, EV%TightSwitchoffTime, tol, ind, rk, EV%nvarv, w)
        end if
        ! Set the quadrupoles from the tight coupling expansion
        call EV%ThermoData%Values(tau, a, cs2, opacity)
        y(5) = 32._dl/45._dl*EV%k_buf/opacity*(y(3) + y(2))
        y(EV%lmaxv + 4) = y(5)/4
        EV%TightCoupling = .false.
        call rk%Restart()
    end if
    call SetTensorVectorRKSettings(tau, tauend, merge(EV%TightSwitchoffTime, State%tau0, EV%TightCoupling), rk)
    if (ind /= -3) call RungeKutta75(EV, EV%nvarv, derivsv, tau, y, tauend, tol, ind, rk, EV%nvarv, w)
    if (ind == -3) call GlobalError('RungeKutta75 error in vector evolution', error_evolution)

    end subroutine GaugeInterface_EvolveVec

    function DeltaTimeMaxed(a1, a2, tol) result(t)
    real(dl) a1, a2, t
    real(dl), optional :: tol
    if (a1 > 1._dl) then
        t = 0
    else if (a2 > 1._dl) then
        t = State%DeltaTime(a1, 1.01_dl, tol)
    else
        t = State%DeltaTime(a1, a2, tol)
    end if

    end function DeltaTimeMaxed

    function MassiveNuTransferLAccuracyBoost(nu_mass, q, tau_nonrelativistic_physical) result(boost)
    real(dl), intent(in) :: nu_mass
    real(dl), intent(in) :: q
    real(dl), intent(in) :: tau_nonrelativistic_physical
    real(dl) boost

    boost = CP%Accuracy%lAccuracyBoost
    if (AccuracyTarget > 0 .and. nu_mass > massive_nu_transfer_l_boost_mass &
        .and. q*tau_nonrelativistic_physical < massive_nu_transfer_l_boost_ktau) then
        if (CP%WantTransfer .and. CP%Transfer%high_precision) then
            boost = boost*massive_nu_transfer_l_extra_boost
        else
            boost = boost*massive_nu_cmb_l_extra_boost
        end if
    end if

    end function MassiveNuTransferLAccuracyBoost

    function MassiveNuTransferSwitchBoost(nu_mass) result(boost)
    real(dl), intent(in) :: nu_mass
    real(dl) boost

    boost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost
    if (AccuracyTarget > 0 .and. nu_mass > massive_nu_transfer_l_boost_mass &
        .and. ((CP%WantTransfer .and. CP%Transfer%high_precision) .or. CP%WantCls)) &
        boost = boost*massive_nu_transfer_switch_extra_boost

    end function MassiveNuTransferSwitchBoost

    subroutine GaugeInterface_Init
    ! Precompute various arrays and other things independent of wavenumber
    integer j, nu_i
    real(dl) a_nonrel, a_mass, a_fluid, time, nu_mass

    slip_ep_boosted = slip_ep/max(CP%Accuracy%AccuracyBoost, 1._dl)
    baryon_drag_max_rate_boosted = baryon_drag_max_rate*max(CP%Accuracy%AccuracyBoost, 1._dl)
    nu_fluid_max_rate_boosted = nu_fluid_max_rate*max(CP%Accuracy%AccuracyBoost, 1._dl)
    max_sound_k_aH = default_max_sound_k_aH*max(CP%Accuracy%AccuracyBoost, 1._dl)
    if (CP%CustomSources%num_custom_sources > 0) max_sound_k_aH = unlimited_sound_k_aH

    if (CP%WantScalars) then
        do j = 2, max_l_evolve
            polfac(j) = real((j + 3)*(j - 1), dl)/(j + 1)
        end do
    end if

    if (CP%WantVectors) then
        do j = 2, max_l_evolve
            vecfac(j) = real((j + 2), dl)/(j + 1)
            vecfacpol(j) = real((j + 3)*j, dl)*(j - 1)*vecfac(j)/(j + 1)**2
        end do
    end if

    do j = 1, max_l_evolve
        denl(j) = 1._dl/(2*j + 1)
    end do

    if (CP%Nu_mass_eigenstates > 0) then
        associate(nqmax => State%NuPerturbations%nqmax, nu_q => State%NuPerturbations%nu_q)
            if (allocated(nu_tau_notmassless)) deallocate(nu_tau_notmassless)
            allocate(nu_tau_notmassless(nqmax, max_nu))
            do nu_i = 1, CP%Nu_mass_eigenstates
                nu_mass = max(0.1_dl, State%nu_masses(nu_i))
                a_mass = 1.e-1_dl/nu_mass/CP%Accuracy%lAccuracyBoost
                time = State%DeltaTime(0._dl, State%NuPerturbations%nu_q(1)*a_mass)
                nu_tau_notmassless(1, nu_i) = time
                do j = 2, nqmax
                    ! times when each momentum mode becomes significantly nonrelativistic
                    time = time + DeltaTimeMaxed(nu_q(j - 1)*a_mass, nu_q(j)*a_mass, 0.01_dl)
                    nu_tau_notmassless(j, nu_i) = time
                end do

                a_nonrel = 2.5d0/nu_mass
                nu_tau_nonrelativistic_physical(nu_i) = DeltaTimeMaxed(0._dl, a_nonrel)
                a_nonrel = a_nonrel*MassiveNuTransferSwitchBoost(nu_mass)
                nu_tau_nonrelativistic(nu_i) = DeltaTimeMaxed(0._dl, a_nonrel)
                do j = 1, size(nu_fluid_am)
                    a_fluid = nu_fluid_am(j)*CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost/nu_mass
                    nu_tau_fluid(j, nu_i) = State%tau0 + 1
                    if (a_fluid < 1) nu_tau_fluid(j, nu_i) = State%DeltaTime(0._dl, a_fluid)
                end do
            end do
        end associate
    end if

    end subroutine GaugeInterface_Init

    pure subroutine NuFluidCoefficients(am, w, pdot, cs2)
    ! Thermal neutrino quantities for mass/T = am and equation of state w, used in the fluid equations.
    ! pdot = -(dP/dtau)/(adotoa*rho) (from a fit to 0.06%), and cs2 = delta P/delta rho in a static potential,
    ! int q^2 f [eps + q^2/(3 eps)] dq/int q eps^3 (-df/dq) dq with eps^2 = q^2 + am^2 (from a fit to 0.02%)
    real(dl), intent(in) :: am, w
    real(dl), intent(out) :: pdot, cs2
    real(dl), parameter :: inv_q2_mean = 0.384422833_dl ! <1/q^2> = ln(2)/(1.5*zeta(3))

    pdot = w*(5 - 1/(1 + 0.02702_dl*am**2*(am + 6.6609_dl)/(am + 0.95242_dl)))
    cs2 = 1/(3 + am**2*(inv_q2_mean - 2.80883_dl/(am*(am + 1.40060_dl) + 16.25777_dl)))

    end subroutine NuFluidCoefficients

    subroutine SetupScalarArrayIndices(EV, max_num_eqns)
    ! Set up array indices after the lmax have been decided
    use MassiveNu
    ! Set the numer of equations in each hierarchy, and get total number of equations for this k
    class(TEvolutionLayout) EV
    integer, intent(out), optional :: max_num_eqns
    integer neq, maxeq, nu_i
    real(dl) nu_l_accuracy_boost
    integer accurate_nu_factor ! more neutrino multipoles for accurate_massive_neutrinos

    neq = basic_num_eqns
    maxeq = neq
    if (.not. EV%no_phot_multpoles) then
        ! Photon multipoles
        EV%g_ix = basic_num_eqns + 1
        if (EV%TightCoupling) then
            neq = neq + 2
        else
            neq = neq + (EV%lmaxg + 1)
            ! Polarization multipoles
            EV%polind = neq - 1 ! polind+2 is L=2, for polarizationthe first calculated
            neq = neq + EV%lmaxgpol - 1
        end if
    end if
    if (.not. EV%no_nu_multpoles) then
        ! Massless neutrino multipoles
        EV%r_ix = neq + 1
        if (EV%high_ktau_neutrino_approx) then
            neq = neq + 3
        else
            neq = neq + (EV%lmaxnr + 1)
        end if
    end if
    maxeq = maxeq + (EV%lmaxg + 1) + (EV%lmaxnr + 1) + EV%lmaxgpol - 1

    ! Dark energy
    if (.not. CP%DarkEnergy%is_cosmological_constant) then
        EV%w_ix = neq + 1
        neq = neq + CP%DarkEnergy%num_perturb_equations
        maxeq = maxeq + CP%DarkEnergy%num_perturb_equations
    else
        EV%w_ix = 0
    end if

    ! Sources
    if (CP%Evolve_delta_xe) then
        if (.not. EV%saha) then
            EV%xe_ix = neq + 1
            neq = neq + 1
        end if
        maxeq = maxeq + 1
    end if

    if (EV%evolve_baryon_cs) then
        if (EV%evolve_TM) then
            EV%Tg_ix = neq + 1
            neq = neq + 1
        end if
        maxeq = maxeq + 1
        if (CP%Do21cm .and. CP%SourceTerms%line_reionization) then
            EV%reion_line_ix = neq + 1
            neq = neq + EV%lmaxline + 1 + EV%lmaxline - 1
            maxeq = maxeq + EV%lmaxline + 1 + EV%lmaxline - 1
        end if
    end if

    if (CP%Evolve_delta_Ts) then
        EV%Ts_ix = neq + 1
        neq = neq + 1
        maxeq = maxeq + 1
    end if

    ! Massive neutrinos
    if (CP%Num_Nu_massive /= 0) then
        EV%has_nu_relativistic = any(EV%nq(1:CP%Nu_mass_eigenstates) /= State%NuPerturbations%nqmax)
        if (EV%has_nu_relativistic) then
            EV%lmaxnu_pert = EV%lmaxnu
            EV%nu_pert_ix = neq + 1
            neq = neq + EV%lmaxnu_pert + 1
            maxeq = maxeq + EV%lmaxnu_pert + 1
        else
            EV%lmaxnu_pert = 0
            EV%nu_pert_ix = neq + 1 ! not used
        end if

        accurate_nu_factor = merge(3, 1, CP%Transfer%accurate_massive_neutrinos)
        do nu_i = 1, CP%Nu_mass_eigenstates
            EV%nu_ix(nu_i) = neq + 1
            maxeq = maxeq + State%NuPerturbations%nqmax*(EV%lmaxnu + 1)
            if (EV%nu_fluid(nu_i)) then
                EV%lmaxnu_tau(nu_i) = 0
                neq = neq + nu_fluid_neq
                cycle
            end if

            nu_l_accuracy_boost = MassiveNuTransferLAccuracyBoost(State%nu_masses(nu_i), EV%q, &
                nu_tau_nonrelativistic_physical(nu_i))
            EV%lmaxnu_tau(nu_i) = max(min(nint(0.8_dl*EV%q*nu_tau_nonrelativistic(nu_i) &
                *nu_l_accuracy_boost), EV%lmaxnu), 3)
            if (EV%high_ktau_neutrino_approx) then
                EV%lmaxnu_tau(nu_i) = min(EV%lmaxnu_tau(nu_i), &
                    int(lmaxnu_high_ktau*nu_l_accuracy_boost)*accurate_nu_factor)
            else if (EV%nu_nonrelativistic(nu_i)) then
                EV%lmaxnu_tau(nu_i) = min(EV%lmaxnu_tau(nu_i), &
                    nint(4*nu_l_accuracy_boost)*accurate_nu_factor)
            end if
            if (State%nu_masses(nu_i) > 5000 .and. CP%Transfer%high_precision) &
                EV%lmaxnu_tau(nu_i) = EV%lmaxnu_tau(nu_i)*2 ! megadamping
            EV%tail_nu_tau(nu_i) = merge(EV%tail_nu, 0, EV%lmaxnu_tau(nu_i) > 4)
            if (EV%tail_nu_tau(nu_i) > 0) then
                EV%lmaxnu_tau(nu_i) = EV%lmaxnu
            else
                ! The equations need at least the quadrupole
                EV%lmaxnu_tau(nu_i) = max(2, min(EV%lmaxnu, EV%lmaxnu_tau(nu_i)))
            end if

            neq = neq + EV%nq(nu_i)*(EV%lmaxnu_tau(nu_i) + 1)
        end do
    else
        EV%has_nu_relativistic = .false.
    end if

    ! Rayleigh scattering
    if (EV%num_rayleigh > 0) then
        if (.not. EV%no_phot_multpoles) then
            EV%rayleigh_ix = neq + 1
            EV%rayleigh_stride = merge(1, EV%lmaxg + EV%lmaxgpol, EV%TightCoupling)
            neq = neq + EV%num_rayleigh*EV%rayleigh_stride
        end if
        maxeq = maxeq + EV%num_rayleigh*(EV%lmaxg + EV%lmaxgpol)
    end if

    EV%ScalEqsToPropagate = neq
    if (present(max_num_eqns)) then
        max_num_eqns = maxeq
    end if

    end subroutine SetupScalarArrayIndices

    subroutine CopyScalarVariableArray(y, yout, EV, EVOut)
    class(TEvolutionLayout), intent(in) :: EV, EVOut
    real(dl), intent(in) :: y(EV%nvar)
    real(dl), intent(out) :: yout(EVOut%nvar)
    integer lmax, i, nq
    integer nu_i, ix_off, ix_off2, ind, ind2
    real(dl) q, pert_scale
    logical set_l4

    yout = 0
    yout(1:basic_num_eqns) = y(1:basic_num_eqns)

    ! DarkEnergy
    if (CP%DarkEnergy%num_perturb_equations > 0) &
        yout(EVOut%w_ix:EVOut%w_ix + CP%DarkEnergy%num_perturb_equations - 1) = &
        y(EV%w_ix:EV%w_ix + CP%DarkEnergy%num_perturb_equations - 1)

    if (.not. EV%no_phot_multpoles .and. .not. EVOut%no_phot_multpoles) then
        if (EV%TightCoupling .or. EVOut%TightCoupling) then
            lmax = 1
        else
            lmax = min(EV%lmaxg, EVOut%lmaxg)
        end if
        yout(EVOut%g_ix:EVOut%g_ix + lmax) = y(EV%g_ix:EV%g_ix + lmax)
        if (.not. EV%TightCoupling .and. .not. EVOut%TightCoupling) then
            lmax = min(EV%lmaxgpol, EVOut%lmaxgpol)
            yout(EVOut%polind + 2:EVOut%polind + lmax) = y(EV%polind + 2:EV%polind + lmax)
        end if
    end if

    if (.not. EV%no_nu_multpoles .and. .not. EVOut%no_nu_multpoles) then
        if (EV%high_ktau_neutrino_approx .or. EVOut%high_ktau_neutrino_approx) then
            lmax = 2
        else
            lmax = min(EV%lmaxnr, EVOut%lmaxnr)
        end if
        yout(EVOut%r_ix:EVOut%r_ix + lmax) = y(EV%r_ix:EV%r_ix + lmax)
    end if

    if (CP%Num_Nu_massive /= 0) then
        do nu_i = 1, CP%Nu_mass_eigenstates
            ix_off = EV%nu_ix(nu_i)
            ix_off2 = EVOut%nu_ix(nu_i)
            if (EV%nu_fluid(nu_i)) then
                yout(ix_off2:ix_off2 + nu_fluid_neq - 1) = y(ix_off:ix_off + nu_fluid_neq - 1)
            else if (.not. EVOut%nu_fluid(nu_i)) then
                lmax = min(EV%lmaxnu_tau(nu_i), EVOut%lmaxnu_tau(nu_i))
                if (EV%tail_nu_tau(nu_i) /= EVOut%tail_nu_tau(nu_i)) lmax = min(lmax, 3)
                ! If changing from modes to a truncated hierarchy, get l = 4 from the modes
                set_l4 = EVOut%tail_nu_tau(nu_i) == 0 .and. EVOut%lmaxnu_tau(nu_i) > 3
                nq = min(EV%nq(nu_i), EVOut%nq(nu_i))
                do i = 1, nq
                    ind = ix_off + (i - 1)*(EV%lmaxnu_tau(nu_i) + 1)
                    ind2 = ix_off2 + (i - 1)*(EVOut%lmaxnu_tau(nu_i) + 1)
                    yout(ind2:ind2 + lmax) = y(ind:ind + lmax)
                    if (set_l4 .and. EV%tail_nu_tau(nu_i) > 0) yout(ind2 + 4) = &
                        sum(y(ind + 4:ind + EV%lmaxnu_tau(nu_i):2))
                end do
                do i = nq + 1, EVOut%nq(nu_i)
                    lmax = min(EVOut%lmaxnu_tau(nu_i), EV%lmaxnr)
                    if (EV%tail_nu /= EVOut%tail_nu_tau(nu_i)) lmax = min(lmax, 3)
                    ind2 = ix_off2 + (i - 1)*(EVOut%lmaxnu_tau(nu_i) + 1)
                    yout(ind2:ind2 + lmax) = y(EV%r_ix:EV%r_ix + lmax)

                    ! Add leading correction for the mass
                    q = State%NuPerturbations%nu_q(i)
                    pert_scale = (State%nu_masses(nu_i)/q)**2/2
                    lmax = min(lmax, EV%lmaxnu_pert)
                    yout(ind2:ind2 + lmax) = yout(ind2:ind2 + lmax) &
                        + y(EV%nu_pert_ix:EV%nu_pert_ix + lmax)*pert_scale
                    if (set_l4 .and. EV%tail_nu > 0) yout(ind2 + 4) = sum(y(EV%r_ix + 4:EV%r_ix + EV%lmaxnr:2)) &
                        + sum(y(EV%nu_pert_ix + 4:EV%nu_pert_ix + EV%lmaxnu_pert:2))*pert_scale
                end do
            end if
        end do

        if (EVOut%has_nu_relativistic .and. EV%has_nu_relativistic) then
            lmax = min(EVOut%lmaxnu_pert, EV%lmaxnu_pert)
            yout(EVOut%nu_pert_ix:EVOut%nu_pert_ix + lmax) = y(EV%nu_pert_ix:EV%nu_pert_ix + lmax)
        end if
    end if
    ! Sources
    if (.not. EV%saha .and. .not. EVOut%saha) then
        yout(EVOut%xe_ix) = y(EV%xe_ix)
    end if
    if (EV%evolve_baryon_cs) then
        if (EV%evolve_TM .and. EVOut%evolve_TM) yout(EVOut%Tg_ix) = y(EV%Tg_ix)
        if (CP%Do21cm .and. CP%SourceTerms%line_reionization) then
            yout(EVOut%reion_line_ix:EVOut%reion_line_ix + EVOut%lmaxline + EVOut%lmaxline - 1) = &
                y(EV%reion_line_ix:EV%reion_line_ix + EV%lmaxline + EV%lmaxline - 1)
        end if
    end if
    if (CP%Evolve_delta_Ts) then
        yout(EVOut%Ts_ix) = y(EV%Ts_ix)
    end if
    ! Rayleigh scattering
    if (.not. EV%no_phot_multpoles .and. .not. EVOut%no_phot_multpoles) then
        do i = 1, EVOut%num_rayleigh
            ind = EV%rayleigh_ix + (i - 1)*EV%rayleigh_stride
            ind2 = EVOut%rayleigh_ix + (i - 1)*EVOut%rayleigh_stride
            ! (if only one is tightly coupled this is only the monopole, otherwise the lengths are equal)
            lmax = min(EV%rayleigh_stride, EVOut%rayleigh_stride) - 1
            yout(ind2:ind2 + lmax) = y(ind:ind + lmax)
        end do
    end if

    end subroutine CopyScalarVariableArray

    subroutine SetupTensorArrayIndices(EV, maxeq)
    type(EvolutionVars) EV
    integer nu_i, neq
    integer, intent(out), optional :: maxeq
    neq = 2
    EV%g_ix = neq - 1 ! EV%g_ix+2 is quadrupole
    if (.not. EV%TensTightCoupling) then
        EV%E_ix = EV%g_ix + (EV%lmaxt - 1)
        EV%B_ix = EV%E_ix + (EV%lmaxpolt - 1)
        neq = neq + (EV%lmaxt - 1) + (EV%lmaxpolt - 1)*2
    end if
    if (present(maxeq)) then
        maxeq = 2 + (EV%lmaxt - 1) + (EV%lmaxpolt - 1)*2
    end if
    EV%r_ix = neq - 1
    if (DoTensorNeutrinos) then
        neq = neq + EV%lmaxnrt - 1
        if (present(maxeq)) maxeq = maxeq + EV%lmaxnrt - 1
        if (CP%Num_Nu_massive /= 0) then
            do nu_i = 1, CP%Nu_mass_eigenstates
                EV%EvolveTensorMassiveNu(nu_i) = &
                    nu_tau_nonrelativistic(nu_i) < 0.8*State%tau_maxvis*CP%Accuracy%AccuracyBoost
                if (EV%EvolveTensorMassiveNu(nu_i)) then
                    EV%nu_ix(nu_i) = neq - 1
                    neq = neq + State%NuPerturbations%nqmax*(EV%lmaxnut - 1)
                    if (present(maxeq)) maxeq = maxeq + State%NuPerturbations%nqmax*(EV%lmaxnut - 1)
                end if
            end do
        end if
    end if

    ! Rayleigh scattering (nothing to evolve in tight coupling)
    if (EV%num_rayleigh > 0) then
        EV%rayleigh_stride = (EV%lmaxt - 1) + (EV%lmaxpolt - 1)*2
        EV%rayleigh_ix = neq + 1
        if (.not. EV%TensTightCoupling) neq = neq + EV%num_rayleigh*EV%rayleigh_stride
        if (present(maxeq)) maxeq = maxeq + EV%num_rayleigh*EV%rayleigh_stride
    end if

    EV%TensEqsToPropagate = neq

    end subroutine SetupTensorArrayIndices

    subroutine CopyTensorVariableArray(y, yout, EV, EVOut)
    type(EvolutionVars) EV, EVOut
    real(dl), intent(in) :: y(EV%nvart)
    real(dl), intent(out) :: yout(EVOut%nvart)
    integer lmaxpolt, lmaxt, nu_i, ind, ind2, i

    yout = 0
    yout(1:2) = y(1:2)
    if (.not. EVOut%TensTightCoupling .and. .not. EV%TensTightCoupling) then
        lmaxt = min(EVOut%lmaxt, EV%lmaxt)
        yout(EVOut%g_ix + 2:EVOut%g_ix + lmaxt) = y(EV%g_ix + 2:EV%g_ix + lmaxt)
        lmaxpolt = min(EV%lmaxpolt, EVOut%lmaxpolt)
        yout(EVOut%E_ix + 2:EVOut%E_ix + lmaxpolt) = y(EV%E_ix + 2:EV%E_ix + lmaxpolt)
        yout(EVOut%B_ix + 2:EVOut%B_ix + lmaxpolt) = y(EV%B_ix + 2:EV%B_ix + lmaxpolt)
        ! (the hierarchy lengths do not change)
        do i = 0, EV%num_rayleigh*EV%rayleigh_stride - 1
            yout(EVOut%rayleigh_ix + i) = y(EV%rayleigh_ix + i)
        end do
    end if
    if (DoTensorNeutrinos) then
        lmaxt = min(EV%lmaxnrt, EVOut%lmaxnrt)
        yout(EVOut%r_ix + 2:EVOut%r_ix + lmaxt) = y(EV%r_ix + 2:EV%r_ix + lmaxt)
        do nu_i = 1, CP%Nu_mass_eigenstates
            if (EV%EvolveTensorMassiveNu(nu_i)) then
                lmaxt = min(EV%lmaxnut, EVOut%lmaxnut)
                do i = 1, State%NuPerturbations%nqmax
                    ind = EV%nu_ix(nu_i) + (i - 1)*(EV%lmaxnut - 1)
                    ind2 = EVOut%nu_ix(nu_i) + (i - 1)*(EVOut%lmaxnut - 1)
                    yout(ind2 + 2:ind2 + lmaxt) = y(ind + 2:ind + lmaxt)
                end do
            end if
        end do
    end if

    end subroutine CopyTensorVariableArray

    subroutine GetNumEqns(EV)
    use MassiveNu
    ! Set the numer of equations in each hierarchy, and get total number of equations for this k
    type(EvolutionVars) EV
    real(dl) l_accuracy_boost
    integer nu_i, q_rel, j, extra_modes

    l_accuracy_boost = CP%Accuracy%lAccuracyBoost

    if (CP%Num_Nu_massive == 0) then
        EV%lmaxnu = 0
    else
        do nu_i = 1, CP%Nu_mass_eigenstates
            ! Start with momentum modes for which t_k ~ time at which mode becomes non-relativistic
            q_rel = 0
            do j = 1, State%NuPerturbations%nqmax
                ! two different q's here EV%q ~k
                if (State%NuPerturbations%nu_q(j) > State%nu_masses(nu_i)*State%adotrad/EV%q) exit
                q_rel = q_rel + 1
            end do

            if (q_rel >= State%NuPerturbations%nqmax - 2 .or. CP%WantTensors) then
                EV%nq(nu_i) = State%NuPerturbations%nqmax
            else
                EV%nq(nu_i) = q_rel
            end if
            ! q_rel = nint(nu_masses(nu_i)*adotrad/EV%q) !two dffierent q's here EV%q ~k
            ! EV%nq(nu_i) = max(0,min(nqmax0,q_rel)) !number of momentum modes to evolve initially
            EV%nu_nonrelativistic(nu_i) = .false.
        end do
    end if

    if (State%closed) then
        EV%FirstZerolForBeta = nint(EV%q*State%curvature_radius)
    else
        EV%FirstZerolForBeta = 100000 ! a large number
    end if

    EV%high_ktau_neutrino_approx = .false.
    EV%nu_fluid = .false.
    ! (matter transfer functions only depend on the average photon perturbations)
    EV%num_rayleigh = merge(0, State%ThermoData%num_rayleigh_channels, EV%TransferOnly)
    if (CP%WantScalars) then
        EV%TightCoupling = .true.
        EV%no_phot_multpoles = .false.
        EV%no_nu_multpoles = .false.
        ! Sources
        EV%saha = .true.
        EV%evolve_TM = .false.

        if (State%flat .or. EV%q*State%curvature_radius > tail_min_kr*max(l_accuracy_boost, 0.1_dl)) then
            extra_modes = nint(2*log(max(l_accuracy_boost, 0.1_dl))/log(2._dl))
            EV%tail_g = min(max(tail_g_default + extra_modes, 2), tail_T_max)
            EV%tail_pol = min(max(tail_pol_default + extra_modes, 2), tail_E_max)
            EV%tail_nu = min(max(tail_nu_default + extra_modes, 2), tail_T_max)
            ! Free-streaming neutrino perturbations are larger in early outputs
            if (EV%EarlyOutput) EV%tail_nu = tail_T_max
            EV%lmaxg = 3 + 2*EV%tail_g
            EV%lmaxgpol = 3 + 2*EV%tail_pol
            EV%lmaxnr = 3 + 2*EV%tail_nu
        else
            ! Hierarchies truncated assuming free streaming from a single time
            EV%tail_g = 0
            EV%tail_pol = 0
            EV%tail_nu = 0
            EV%lmaxg = min(max(nint(24*l_accuracy_boost), 3), max_l_evolve)
            EV%lmaxgpol = min(max(nint(14*l_accuracy_boost), 3), max_l_evolve)
            ! Long enough for reflections not to return before the neutrinos become a fluid, at nu_approx_ktau
            EV%lmaxnr = min(nint(26*max(l_accuracy_boost, 0.5_dl)), max_l_evolve)
        end if
        if (CP%Num_Nu_massive /= 0) EV%lmaxnu = EV%lmaxnr

        EV%evolve_baryon_cs = CP%Evolve_baryon_cs .or. CP%Do21cm .or. CP%Evolve_delta_xe .or. CP%Evolve_delta_Ts

        if (CP%Do21cm .and. CP%SourceTerms%line_reionization) then
            EV%lmaxline = EV%lmaxg
        end if

        if (State%closed) then
            EV%lmaxnu = min(EV%lmaxnu, EV%FirstZerolForBeta - 1)
            EV%lmaxnr = min(EV%lmaxnr, EV%FirstZerolForBeta - 1)
            EV%lmaxg = min(EV%lmaxg, EV%FirstZerolForBeta - 1)
            EV%lmaxgpol = min(EV%lmaxgpol, EV%FirstZerolForBeta - 1)
        end if

        EV%poltruncfac = real(EV%lmaxgpol, dl)/max(1, (EV%lmaxgpol - 2))
        EV%MaxlNeeded = max(EV%lmaxg, EV%lmaxnr, EV%lmaxgpol, EV%lmaxnu)
        if (EV%MaxlNeeded > max_l_evolve) call MpiStop('Need to increase max_l_evolve')
        call SetupScalarArrayIndices(EV, EV%nvar)
        if (State%closed) EV%nvar = EV%nvar + 1 ! so can reference lmax+1 with zero coefficient
        EV%lmaxt = 0
    else
        EV%nvar = 0
    end if

    if (CP%WantTensors) then
        EV%TensTightCoupling = .true.
        EV%lmaxt = max(3, nint(9*CP%Accuracy%lAccuracyBoost))
        EV%lmaxpolt = max(3, nint(5*CP%Accuracy%lAccuracyBoost))
        ! if (EV%q < 1e-3) EV%lmaxpolt=EV%lmaxpolt+1
        if (DoTensorNeutrinos) then
            EV%lmaxnrt = max(2, nint(10*CP%Accuracy%lAccuracyBoost))
            EV%lmaxnut = EV%lmaxnrt
        else
            EV%lmaxnut = 0
            EV%lmaxnrt = 0
        end if
        if (State%closed) then
            EV%lmaxt = min(EV%FirstZerolForBeta - 1, EV%lmaxt)
            EV%lmaxpolt = min(EV%FirstZerolForBeta - 1, EV%lmaxpolt)
            EV%lmaxnrt = min(EV%FirstZerolForBeta - 1, EV%lmaxnrt)
            EV%lmaxnut = min(EV%FirstZerolForBeta - 1, EV%lmaxnut)
        end if
        EV%MaxlNeededt = max(EV%lmaxpolt, EV%lmaxt, EV%lmaxnrt, EV%lmaxnut)
        if (EV%MaxlNeededt > max_l_evolve) call MpiStop('Need to increase max_l_evolve')
        call SetupTensorArrayIndices(EV, EV%nvart)
    else
        EV%nvart = 0
    end if

    if (CP%WantVectors) then
        EV%lmaxv = max(10, nint(8*CP%Accuracy%lAccuracyBoost))
        EV%lmaxpolv = max(5, nint(5*CP%Accuracy%lAccuracyBoost))

        EV%nvarv = (EV%lmaxv) + (EV%lmaxpolv - 1)*2 + 3

        EV%lmaxnrv = min(max_l_evolve, max(3, nint(12*CP%Accuracy%lAccuracyBoost)))

        EV%nvarv = EV%nvarv + EV%lmaxnrv
        if (CP%Num_Nu_massive /= 0) then
            call MpiStop('massive neutrinos not supported for vector modes')
        end if
    else
        EV%nvarv = 0
    end if

    end subroutine GetNumEqns

    subroutine SwitchToNuFluid(EV, a, y, change)
    ! Replace the momentum hierarchies of the eigenstates with change(nu_i) true by a fluid with four variables:
    ! perturbations of the density, pressure, heat flux and anisotropic stress, all divided by the mean density
    ! (equations in equations_scalar.f90, derivation in docs/changelog/perturbation_approximations.tex)
    integer, parameter :: W = 1
    type(EvolutionVars) EV
    type(TEvolutionLayout) EVout
    real(dl), intent(in) :: a
    real(dl), intent(inout) :: y(EV%nvar)
    logical, intent(in) :: change(CP%Nu_mass_eigenstates)
    real(dl) yout(EV%nvar), rhonu
    real(dl), dimension(W) :: clxnu, qnu, dpnu, pinu
    integer nu_i, ix

    EVout = EV%TEvolutionLayout
    where (change)
        EVout%nu_fluid(1:CP%Nu_mass_eigenstates) = .true.
        EVout%nq(1:CP%Nu_mass_eigenstates) = State%NuPerturbations%nqmax
    end where
    call SetupScalarArrayIndices(EVout)
    call CopyScalarVariableArray(y, yout, EV, EVout)

    do nu_i = 1, CP%Nu_mass_eigenstates
        if (.not. change(nu_i)) cycle
        call ThermalNuBackground%rho(a*State%nu_masses(nu_i), rhonu)
        call Nu_Integrate_L012(EV, y, a, nu_i, clxnu, qnu, dpnu, pinu)
        ix = EVout%nu_ix(nu_i)
        yout(ix:ix + nu_fluid_neq - 1) = [clxnu, dpnu, qnu, pinu]/rhonu
    end do

    EV%TEvolutionLayout = EVout
    y = yout

    contains

    include "equations_scalar_nu.f90"

    end subroutine SwitchToNuFluid

    function Nu_pi(EV, y, a, nu_i) result(pinu)
    type(EvolutionVars) EV
    integer, intent(in) :: nu_i
    real(dl), intent(in) :: a, y(*)
    real(dl) :: am
    real(dl) pinu, q, aq, v
    integer iq, ind

    if (EV%nq(nu_i) /= State%NuPerturbations%nqmax) call MpiStop('Nu_pi: nq/=nqmax')
    pinu = 0
    ind = EV%nu_ix(nu_i) + 2
    am = a*State%nu_masses(nu_i)
    do iq = 1, EV%nq(nu_i)
        q = State%NuPerturbations%nu_q(iq)
        aq = am/q
        v = 1._dl/sqrt(1._dl + aq*aq)
        pinu = pinu + State%NuPerturbations%nu_int_kernel(iq)*y(ind)*v
        ind = ind + EV%lmaxnut - 1 ! each momentum has l=2..lmaxnut, see SetupTensorArrayIndices
    end do

    end function Nu_pi

    function Get21cm_source2(a, Delta_source, Delta_TCMB, Delta_Tm, Delta_xe, Tmat, Trad, xe, vterm)
    ! Delta_Tspin - Delta_TCMB
    use constants
    use DarkAge21cm
    ! vterm = hdot/clh + k*n/3/clh
    real(dl), intent(in) :: a, Delta_source, Delta_TCMB, Delta_Tm, Tmat, Trad, xe, Delta_xe, vterm
    real(dl) :: Get21cm_source2
    real(dl) Rgamma, Rm
    real(dl) dC10, n_H, C10, C10_HH, C10_eH
    real(dl) kappa_HH, kappa_eH
    real(dl) tau_eps
    real(dl) H
    real(dl) TSpin
    n_H = State%Nnow/a**3
    kappa_HH = kappa_HH_21cm(Tmat, .false.)
    kappa_eH = kappa_eH_21cm(Tmat, .false.)
    C10_HH = n_H*kappa_HH*(1 - xe)
    C10_eH = n_H*kappa_eH*xe
    C10 = C10_HH + C10_eH ! only relevant when He ionization is negligible
    Rgamma = 1._dl/(C10 + A10*Trad/T_21cm)
    Rm = 1._dl/(C10 + A10*Tmat/T_21cm)

    !          TSpin = TsRecfast(a)
    !          write(*,'(9e15.5)') 1/a-1,Tmat,Tspin, Trad,C10_HH,C10_eH,A10*Trad/T_21cm,xe,&
    !                  n_H*kappa_pH_21cm(Tmat, .false.)*xe
    !          if (a>0.5) stop

    dC10 = (C10*Delta_source + (C10_HH*kappa_HH_21cm(Tmat, .true.) &
        + C10_eH*kappa_eH_21cm(Tmat, .true.))* &
        Delta_Tm + (kappa_eH - kappa_HH)*xe*n_H*Delta_xe)

    Get21cm_source2 = dC10*(Rgamma - Rm) + C10*(Rm*Delta_Tm - Delta_TCMB*Rgamma)

    TSpin = CP%Recomb%T_s(a)
    H = (1/(a*dtauda(State, a)))
    tau_eps = a*line21_const*State%Nnow/a**3/H/TSpin/1000

    ! tau_eps/2*A10*(1/(C10*T_21cm/Tmat + A10) - 1/(C10*T_21cm/Trad + A10))*(... + Trad/(Tmat - Trad)*(...)), with
    ! factor of Tmat - Trad cancelled since they are equal at high redshift
    Get21cm_source2 = Get21cm_source2 + &
        tau_eps/2*A10*C10*T_21cm/((C10*T_21cm + A10*Tmat)*(C10*T_21cm + A10*Trad))* &
        ((Tmat - Trad)*(Delta_source - vterm + dC10/C10 + 2*(-Rgamma*dC10 + Delta_TCMB*(C10*Rgamma - 1))) &
        + Trad*(Delta_Tm - Delta_TCMB))

    end function Get21cm_source2

    function Get21cm_dTs(a, Delta_n, Delta_Ts, Delta_TCMB, Delta_Tm, Tmat, Trad, xe)
    ! d Delta T_s / d eta dropping small \Delta_xe terms
    use constants
    use DarkAge21cm
    real(dl), intent(in) :: a, Delta_n, Delta_Ts, Delta_TCMB, Delta_Tm, Tmat, Trad, xe
    real(dl) :: Get21cm_dTs
    real(dl) n_H, C10, C10_HH, C10_eH, delta_C10
    real(dl) kappa_HH, kappa_eH, TSpin

    n_H = State%Nnow/a**3
    kappa_HH = kappa_HH_21cm(Tmat, .false.)
    kappa_eH = kappa_eH_21cm(Tmat, .false.)
    C10_HH = n_H*kappa_HH*(1 - xe)
    C10_eH = n_H*kappa_eH*xe
    C10 = C10_HH + C10_eH ! only relevant when He ionization is negligible
    TSpin = CP%Recomb%T_s(a)
    delta_C10 = C10*Delta_n + (C10_HH*kappa_HH_21cm(Tmat, .true.) &
        + C10_eH*kappa_eH_21cm(Tmat, .true.))*Delta_Tm

    !          write(*,'(9e15.5)') 1/a-1,Tmat,Tspin, Trad,C10_HH,C10_eH,A10*Trad/T_21cm,xe,&
    !                  n_H*kappa_pH_21cm(Tmat, .false.)*xe

    Get21cm_dTs = 4*a*(TSpin/Tmat*(Delta_Tm - Delta_Ts)*C10 + (1 - TSpin/Tmat)*delta_C10 + &
        (Trad*Delta_TCMB - TSpin*Delta_Ts)*A10/T_21cm)*MPC_in_sec
    ! Relaxation is very much faster than expansion, giving a stiff equation: limit the rate, which has the same equilibrium
    Get21cm_dTs = Get21cm_dTs*min(1._dl, 300/(a*dtauda(State, a))/ &
        (4*a*TSpin*(C10/Tmat + A10/T_21cm)*MPC_in_sec))

    end function Get21cm_dTs

    subroutine output_window_sources(EV, sources, y, yprime, &
        tau, a, adotoa, grho, gpres, &
        k, etak, z, etakdot, phi, phidot, sigma, sigmadot, &
        dgrho, clxg, clxb, clxc, clxnu, Delta_TM, Delta_xe, &
        dgq, qg, vb, qgdot, vbdot, &
        dgpi, pig, pigdot, diff_rhopi, &
        polter, polterdot, polterddot, octg, octgdot, E, Edot, &
        opacity, dopacity, ddopacity, visibility, dvisibility, ddvisibility, exptau, Kf1, Kf2)
    ! Line of sight sources for number counts, lensing and 21cm redshift windows
    type(EvolutionVars) EV
    real(dl), intent(in) :: y(:), yprime(:)
    real(dl), intent(inout) :: sources(:)
    real(dl), intent(in) :: tau, a, adotoa, grho, gpres, &
        k, etak, z, etakdot, phi, phidot, sigma, sigmadot, &
        dgrho, clxg, clxb, clxc, clxnu, &
        dgq, qg, vb, qgdot, vbdot, &
        dgpi, pig, pigdot, diff_rhopi, &
        polter, polterdot, polterddot, octg, octgdot, E(2:3), Edot(2:3), &
        opacity, dopacity, ddopacity, visibility, dvisibility, ddvisibility, exptau, Kf1, Kf2
    real(dl), intent(in) :: Delta_TM, Delta_xe
    real(dl) s(0:10), t(0:10)
    real(dl) counts_radial_source, counts_velocity_source, counts_density_source, counts_ISW_source, &
        counts_redshift_source, counts_timedelay_source, counts_potential_source
    integer w_ix, lineoff, lineoffpol, lix
    real(dl) Delta_TCMB
    integer j
    real(dl) Tmat, Trad, Delta_source, Delta_source2
    real(dl) xe, chi, polter_line
    real(dl) source_basic, source_distortions, wing, dwing, ddwing

    j = EV%OutputStep
    if (CP%SourceTerms%line_reionization) sources(2) = 0

    if (tau <= EV%ThermoData%tau_start_redshiftwindows) return

    ! There are line of sight contributions...
    if (CP%Do21cm) then
        Delta_TCMB = clxg/4
        Delta_source = clxb
        Trad = CP%TCMB/a

        xe = CP%Recomb%x_e(a)
        Tmat = CP%Recomb%T_m(a)

        Delta_source2 = Get21cm_source2(a, Delta_source, Delta_TCMB, Delta_TM, Delta_xe, Tmat, Trad, xe, &
            k*(z + vb)/adotoa/3)
    end if

    do w_ix = 1, State%num_redshiftwindows
        associate(w => State%Redshift_W(w_ix))

            if (w%kind == window_lensing) then
                sources(3 + w_ix) = -2*phi*w%win_lens(j)
            else if (w%kind == window_counts) then
                ! assume zero velocity bias and relevant tracer is CDM perturbation
                ! neglect anisotropic stress in some places

                ! Main density source
                if (CP%SourceTerms%counts_density) then
                    counts_density_source = w%wing(j)*(clxc*w%Window%GetBias(k, a) &
                        + (w%comoving_density_ev(j) - 3*adotoa)*sigma/k)
                    ! Newtonian gauge count density; bias assumed to be on synchronous gauge CDM density
                else
                    counts_density_source = 0
                end if

                if (CP%SourceTerms%counts_redshift) then
                    ! Main redshift distortion from kV_N/H j'' integrated by parts twice (V_N = sigma in synch gauge)
                    counts_redshift_source = ((4.d0*adotoa**2 + gpres + grho/3.d0)/k*w%wing2(j) + &
                        (-4.d0*w%dwing2(j)*adotoa + w%ddwing2(j))/k)*sigma + (-etak/adotoa*k/3.d0 - dgrho/ &
                        adotoa/6.d0 + (etak/adotoa*k/3.d0 + dgrho/adotoa/6.d0 + (dgq/2.d0 - 2.d0*etak*adotoa)/k) &
                        /Kf1)*w%wing2(j) + 2.d0*w%dwing2(j)*etak/k/Kf1
                else
                    counts_redshift_source = 0
                end if

                ! 2v j'/(H\chi) geometric term
                if (State%tau0 - tau > 0.1_dl .and. CP%SourceTerms%counts_radial) then
                    chi = State%tau0 - tau
                    counts_radial_source = (1 - 2.5*w%Window%dlog10Ndm)*((-4.d0*w%wing2(j)/chi*adotoa &
                        - 2.d0*(-w%dwing2(j)*chi - w%wing2(j))/chi**2)/ &
                        k*sigma + 2.d0*w%wing2(j)*etak/chi/k/Kf1)
                else
                    counts_radial_source = 0
                end if

                if (CP%SourceTerms%counts_timedelay) then
                    ! time delay; WinV is int g/chi
                    counts_timedelay_source = 2*(1 - 2.5*w%Window%dlog10Ndm)*w%winV(j)*2*phi
                else
                    counts_timedelay_source = 0
                end if

                if (CP%SourceTerms%counts_ISW) then
                    ! WinF is int wingtau
                    counts_ISW_source = w%winF(j)*2*phidot
                else
                    counts_ISW_source = 0
                end if

                if (CP%SourceTerms%counts_potential) then
                    ! approx phi = psi
                    counts_potential_source = (phidot/adotoa + phi + (5*w%Window%dlog10Ndm - 2)*phi)*w%wing(j) &
                        + phi*w%wingtau(j)
                else
                    counts_potential_source = 0
                end if

                if (CP%SourceTerms%counts_velocity) then
                    counts_velocity_source = (-2.d0*w%wingtau(j)*adotoa + w%dwingtau(j))/k*sigma &
                        + w%wingtau(j)*etak/k/Kf1 &
                        - counts_radial_source ! don't double count terms; counts_radial is part
                    ! of counts_velocity with 1/H/chi
                else
                    counts_velocity_source = 0
                end if

                sources(3 + w_ix) = counts_radial_source + counts_density_source + counts_redshift_source &
                    + counts_timedelay_source + counts_potential_source &
                    + counts_ISW_source + counts_velocity_source

                sources(3 + w_ix) = sources(3 + w_ix)/w%Fq

                if (w%limber_dens_index > 0) then
                    ! density source alone, for the next-order Limber correction (kept after all other sources)
                    lix = 3 + State%num_redshiftwindows + State%num_extra_redshiftwindows + &
                        CP%CustomSources%num_custom_sources + 2*CP%Rayleigh%NumFrequencies() + w%limber_dens_index
                    if (size(sources) >= lix) sources(lix) = counts_density_source/w%Fq
                end if

                if (CP%SourceTerms%counts_lensing) &
                    sources(3 + w%mag_index + State%num_redshiftwindows) = phi*w%win_lens(j)*(2 - 5*w%Window%dlog10Ndm)
            else if (w%kind == window_21cm) then
                source_basic = exptau*(w%wing(j)*Delta_source + w%wing2(j)*Delta_source2 &
                    - w%wingtau(j)*(clxb - (Delta_source2 + clxg/4)))

                ! Redshift distortions with baryon velocity, dropping small terms. As for the density, velocity
                ! gradients change the optical depth, so (as wingtau above) include tau*exp(-tau)/(1-exp(-tau))
                wing = w%wing(j) - w%wingtau(j)
                dwing = w%dwing(j) - w%dwingtau(j)
                ddwing = w%ddwing(j) - w%ddwingtau(j)
                source_distortions = (sigma/adotoa/3.d0 - etak/adotoa**2/3.d0)*wing*exptau*k &
                    - 1.d0/adotoa**2*exptau*wing*dgrho/6.d0 + ((((4.d0*sigma + &
                    vb)*adotoa + (-grho*sigma/2.d0 - vb*grho/3.d0)/adotoa + (sigma*grho**2/18.d0 + &
                    vb*grho**2/18.d0)/adotoa**3)*wing - 4.d0*dwing*sigma + (ddwing*sigma + &
                    ddwing*vb)/adotoa + (dwing*sigma*grho/3.d0 + dwing*vb*grho/3.d0)/ &
                    adotoa**2 - 2.d0*dwing*vb + ((-2.d0*etak + etak*grho/adotoa**2/3.d0)*wing &
                    + 2.d0*dwing*etak/adotoa)/Kf1)*exptau + &
                    (-4.d0*visibility*sigma - 2.d0*visibility*vb + &
                    (dvisibility*sigma + dvisibility*vb)/adotoa + (visibility*grho*sigma/3.d0 + &
                    visibility*vb*grho/3.d0)/adotoa**2)*wing + 2.d0*visibility*etak/adotoa*wing/ &
                    Kf1 + (2.d0*visibility*dwing*sigma + 2.d0*visibility*dwing*vb)/adotoa)/k

                if (CP%SourceTerms%line_extra) then
                    ! All sources except below, taking off any terms that are not wanted
                    sources(3 + w_ix) = (-2.d0/3.d0*sigma + 2.d0/3.d0*etak/adotoa)*w%winV(j)*exptau*k + &
                        source_basic + 1.d0/adotoa*w%winV(j)*dgrho/3.d0*exptau + ((-w%dwing(j)*vb + &
                        (-(3.d0*gpres + grho)*sigma/3.d0 - 4.d0*adotoa**2*sigma)*w%winV(j) + &
                        4.d0*adotoa*w%dwinV(j)*sigma + (-sigma - vb)*w%ddwinV(j) - vbdot*w%wing(j) - &
                        w%dwinV(j)*vbdot + (-2.d0*w%dwinV(j)*etak + 2.d0*etak*adotoa*w%winV(j))/Kf1)*exptau - &
                        2.d0*visibility*sigma*w%dwinV(j) + &
                        (4.d0*visibility*sigma*adotoa - dvisibility*sigma)*w%winV(j) - &
                        2.d0*visibility*w%winV(j)*etak/Kf1 - visibility*w%dwinV(j)*vb - &
                        visibility*w%wing(j)*vb)/k + &
                        ((2.d0*w%dwinV(j)*dgpi + diff_rhopi*w%winV(j))*exptau + 2.d0*visibility*w%winV(j)*dgpi)/k**2
                    if (.not. CP%SourceTerms%line_basic) sources(3 + w_ix) = sources(3 + w_ix) - source_basic
                    if (.not. CP%SourceTerms%line_distortions) &
                        sources(3 + w_ix) = sources(3 + w_ix) - source_distortions
                else
                    sources(3 + w_ix) = 0
                    if (CP%SourceTerms%line_basic) sources(3 + w_ix) = source_basic
                    if (CP%SourceTerms%line_distortions) sources(3 + w_ix) = sources(3 + w_ix) + source_distortions
                end if

                if (CP%SourceTerms%line_reionization) then
                    lineoff = EV%reion_line_ix
                    lineoffpol = lineoff + EV%lmaxline - 1

                    if (tau < State%tau0) then
                        polter_line = 0.1_dl*y(lineoff + 2) + 9._dl/15._dl*y(lineoffpol + 2)
                        sources(2) = visibility*polter_line*(15._dl/2._dl)/(f_K(State%tau0 - tau)*k)**2
                    else
                        sources(2) = 0
                    end if

                    if (.not. CP%SourceTerms%use_21cm_mK) sources(2) = sources(2)/w%Fq

                    s(1) = visibility*y(lineoff + 2)/4.d0 + visibility*y(lineoff)
                    s(2) = s(1)
                    s(4) = (-1.d0/Kf1*visibility*w%winV(j)*etak/10.d0 - visibility*sigma*w%dwinV(j)/10.d0 - &
                        9.d0/20.d0*visibility*yprime(lineoff + 3) - 27.d0/100.d0*visibility*opacity*y(lineoff + 1) - &
                        9.d0/10.d0*dvisibility*y(lineoff + 3) - &
                        3.d0/20.d0*visibility*opacity*Kf2*y(lineoffpol + 3) - visibility*w%dwinV(j)*vb + &
                        81.d0/200.d0*visibility*opacity*y(lineoff + 3) + 3.d0/5.d0*dvisibility*y(lineoff + 1) + &
                        3.d0/10.d0*visibility*yprime(lineoff + 1) + &
                        (visibility*adotoa*sigma/5.d0 + (36.d0*visibility*opacity - 80.d0*dvisibility)*sigma/400.d0 - &
                        dvisibility*vb - visibility*vbdot)*w%winV(j))/k
                    s(5) = (visibility*w%winV(j)*dgpi/10.d0 + 9.d0/20.d0*visibility*dopacity*y(lineoffpol + 2) + &
                        261.d0/400.d0*visibility*opacity**2.d0*y(lineoff + 2) - &
                        117.d0/200.d0*visibility*opacity**2.d0*y(lineoffpol + 2) + &
                        3.d0/4.d0*ddvisibility*y(lineoff + 2) - 27.d0/20.d0*dvisibility*opacity*y(lineoff + 2) + &
                        9.d0/10.d0*dvisibility*opacity*y(lineoffpol + 2) - &
                        27.d0/40.d0*visibility*dopacity*y(lineoff + 2))/k**2
                    s(3) = s(4) + s(5)
                    t(0) = s(2) + s(3)

                    sources(3 + w_ix) = sources(3 + w_ix) + t(0)
                end if

                if (CP%SourceTerms%line_phot_quadrupole) then
                    s(1) = (Kf1*w%wing2(j)*pig/2.d0 + (-clxg/4.d0 - 5.d0/8.d0*pig)*w%wing2(j))*exptau
                    s(3) = ((-1.d0/Kf1*w%wing2(j)*etak + (-sigma + 9.d0/8.d0*Kf2*octg &
                        - 3.d0/4.d0*qg)*w%dwing2(j) + (-opacity*vb + 2.d0*adotoa*sigma + 9.d0/8.d0*Kf2*octgdot &
                        + 3.d0/8.d0*opacity*Kf2*E(3) + 3.d0/4.d0*opacity*qg)*w%wing2(j))*exptau + &
                        (-3.d0/4.d0*visibility*qg - visibility*sigma + 9.d0/8.d0*visibility*Kf2*octg)*w%wing2(j))/k
                    s(4) = (((27.d0/16.d0*opacity*pig - 15.d0/8.d0*pigdot &
                        - 9.d0/8.d0*opacity*E(2))*w%dwing2(j) + (27.d0/16.d0*dopacity*pig &
                        + 9.d0/8.d0*opacity**2.d0*E(2) - 9.d0/8.d0*opacity**2.d0*polter &
                        + 27.d0/16.d0*opacity*pigdot + dgpi - 9.d0/8.d0*dopacity*E(2))*w%wing2(j) &
                        - 15.d0/8.d0*w%ddwing2(j)*pig)*exptau - 15.d0/4.d0*visibility*w%dwing2(j)*pig + (- &
                        (-27.d0*visibility*opacity + 30.d0*dvisibility)*pig/16.d0 - 9.d0/8.d0*visibility*opacity*E(2) &
                        - 15.d0/8.d0*visibility*pigdot)*w%wing2(j))/k**2
                    s(2) = s(3) + s(4)
                    t(0) = s(1) + s(2)

                    sources(3 + w_ix) = sources(3 + w_ix) + t(0)
                end if

                if (CP%SourceTerms%line_phot_dipole) then
                    sources(3 + w_ix) = sources(3 + w_ix) + &
                        (Kf1*w%wing2(j)*pig/2.d0 - w%wing2(j)*clxg/4.d0)*exptau + &
                        (((vbdot - opacity*vb + 3.d0/4.d0*opacity*qg)*w%wing2(j) + (vb - 3.d0/4.d0*qg)*w%dwing2(j))* &
                        exptau + (visibility*vb - 3.d0/4.d0*visibility*qg)*w%wing2(j))/k
                end if

                if (.not. CP%SourceTerms%use_21cm_mK) sources(3 + w_ix) = sources(3 + w_ix)/w%Fq
            end if
        end associate
    end do

    end subroutine output_window_sources

    subroutine output(EV, y, j, tau, sources, num_custom_sources)
    type(EvolutionVars) EV
    real(dl) y(EV%nvar), yprime(EV%nvar)
    integer, intent(in) :: j
    real(dl) tau
    real(dl), target :: sources(:)
    integer, intent(in) :: num_custom_sources

    yprime = 0
    EV%OutputSources => sources
    EV%OutputStep = j
    if (num_custom_sources > 0) &
        EV%CustomSources => sources(State%CLdata%CTransScal%NonRayleighSourceNum - num_custom_sources + 1: &
        State%CLdata%CTransScal%NonRayleighSourceNum)
    call derivs(EV, EV%ScalEqsToPropagate, tau, y, yprime)
    nullify(EV%OutputSources, EV%CustomSources)

    end subroutine output

    subroutine outputt(EV, yt, n, tau, sources)
    ! calculate the tensor sources for open and closed case: T, E and B, then for Rayleigh scattering the changes in
    ! these at each frequency
    implicit none
    integer n
    type(EvolutionVars) :: EV
    real(dl), target :: yt(n), ytprime(n)
    real(dl) tau, x, prefac
    real(dl), intent(out) :: sources(:)
    real(dl) shear, a
    real(dl) sinhxr, cothxor
    real(dl) k, k2
    real(dl) opacity, dopacity, ddopacity, &
        visibility, dvisibility, ddvisibility, exptau, lenswindow
    ! Photon l = 2 multipole and derivatives needed for the sources: T and E and their derivatives, and the derivatives of
    ! T3, E3 and B2
    integer, parameter :: iT = 1, iE = 2, iTdot = 3, iEdot = 4, iT3dot = 5, iE3dot = 6, iBdot = 7
    real(dl) photons(iBdot), source_0(3), source(3)
    integer channel, ix

    call derivst(EV, EV%nvart, tau, yt, ytprime)

    k2 = EV%k2_buf
    k = EV%k_buf
    shear = yt(ixt_shear)
    sources = 0

    x = (State%tau0 - tau)/State%curvature_radius
    call EV%ThermoData%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
        visibility, dvisibility, ddvisibility, exptau, lenswindow)

    sinhxr = State%rofChi(x)*State%curvature_radius
    if (EV%q*sinhxr <= 1.e-8_dl) return
    prefac = sqrt(EV%q2*State%curvature_radius*State%curvature_radius - State%Ksign)
    cothxor = State%cosfunc(x)/sinhxr

    ! (tight coupling has always ended by the first output)
    photons = GetPhotons(EV%g_ix, EV%E_ix, EV%B_ix)
    call TensorSources(photons, source_0)
    sources(1:3) = source_0

    ! (the channels are differences from the photons above)
    do channel = 1, EV%num_rayleigh
        ix = EV%rayleigh_ix + (channel - 1)*EV%rayleigh_stride - 2
        call EV%ThermoData%RayleighIonizationFunctions(channel, tau, opacity, dopacity, ddopacity, &
            visibility, dvisibility, ddvisibility, exptau)
        call TensorSources(photons + GetPhotons(ix, ix + EV%lmaxt - 1, ix + EV%lmaxt + EV%lmaxpolt - 2), source)
        if (.not. EV%ThermoData%rayleigh_baryon_effect) then
            sources(3*channel + 1:3*channel + 3) = source - source_0
        else if (channel == 1) then
            ! Only Thomson scattering
            source_0 = source
            sources(1:3) = source_0
        else
            sources(3*channel - 2:3*channel) = source - source_0
        end if
    end do

    contains

    function GetPhotons(g_ix, E_ix, B_ix) result(res)
    ! Indices are such that index + l is for multipole l
    integer, intent(in) :: g_ix, E_ix, B_ix
    real(dl) res(iBdot)

    res = [yt(g_ix + 2), yt(E_ix + 2), ytprime(g_ix + 2), ytprime(E_ix + 2), 0._dl, 0._dl, ytprime(B_ix + 2)]
    if (EV%lmaxt > 2) res(iT3dot) = ytprime(g_ix + 3)
    if (EV%lmaxpolt > 2) res(iE3dot) = ytprime(E_ix + 3)

    end function GetPhotons

    subroutine TensorSources(y, source)
    real(dl), intent(in) :: y(iBdot)
    real(dl), intent(out) :: source(3)
    real(dl) polter, polterdot, polterddot

    polter = 0.1_dl*y(iT) + 9._dl/15._dl*y(iE)
    polterdot = 9._dl/15._dl*y(iEdot) + 0.1_dl*y(iTdot)
    polterddot = 9._dl/15._dl*(-dopacity*(y(iE) - polter) - opacity*( &
        y(iEdot) - polterdot) + k*2._dl/3._dl*y(iBdot)*EV%aux_buf) &
        + 0.1_dl*(k*(-y(iT3dot)*EV%Kft(2)/3._dl + 8._dl/15._dl*ytprime(ixt_shear)) - &
        dopacity*(y(iT) - polter) - opacity*(y(iTdot) - polterdot))
    if (EV%lmaxpolt > 2) polterddot = polterddot - k*y(iE3dot)*EV%Kft(2)/9._dl

    source(CT_Temp) = (shear*exptau + (15._dl/8._dl)*polter*visibility/k)*State%curvature_radius/sinhxr**2/prefac

    source(CT_E) = State%curvature_radius*15._dl/8._dl/k/prefac* &
        ((ddvisibility*polter + 2._dl*dvisibility*polterdot + visibility*polterddot) &
        + 4._dl*cothxor*(dvisibility*polter + visibility*polterdot) - &
        visibility*polter*(k2 - 6*cothxor**2))

    source(CT_B) = 15._dl/4._dl*EV%q*State%curvature_radius/k/prefac &
        *(visibility*(2._dl*cothxor*polter + polterdot) + dvisibility*polter)

    end subroutine TensorSources

    end subroutine outputt

    subroutine outputv(EV, yv, n, tau, dt, dte, dtb)
    ! calculate the vector sources
    implicit none
    integer n
    type(EvolutionVars) :: EV
    real(dl), target :: yv(n), yvprime(n)
    real(dl) tau, dt, dte, dtb, x, polterdot
    real(dl) vb, qg, pig, polter, sigma
    real(dl) k, k2
    real(dl), dimension(:), pointer :: E, Eprime
    real(dl) a, opacity, dopacity, ddopacity, &
        visibility, dvisibility, ddvisibility, exptau, lenswindow

    call derivsv(EV, EV%nvarv, tau, yv, yvprime)

    k2 = EV%k2_buf
    k = EV%k_buf
    sigma = yv(2)
    vb = yv(3)
    qg = yv(4)
    pig = yv(5)

    x = (State%tau0 - tau)*k

    if (x > 1.e-8_dl) then
        E => yv(EV%lmaxv + 3:)
        Eprime => yvprime(EV%lmaxv + 3:)

        polter = 0.1_dl*pig + 9._dl/15._dl*E(2)
        polterdot = 9._dl/15._dl*Eprime(2) + 0.1_dl*yvprime(5)

        call EV%ThermoData%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
            visibility, dvisibility, ddvisibility, exptau, lenswindow)

        dt = (4*(vb + sigma)*visibility + 15._dl/2/k*(visibility*polterdot + dvisibility*polter) &
            + 4*(exptau*yvprime(2)))/x

        dte = 15._dl/2*2*polter/x**2*visibility + 15._dl/2/k*(dvisibility*polter + visibility*polterdot)/x

        dtb = -15._dl/2*polter/x*visibility
    else
        dt = 0
        dte = 0
        dtb = 0
    end if

    end subroutine outputv

    subroutine initial(EV, y, tau)
    ! Scalar initial conditions. See docs/InitialConditionsSeries.ipynb for derivation.
    implicit none

    type(EvolutionVars) EV
    real(dl) y(EV%nvar)
    real(dl) Rp15, tau, x, x2, x3, om, omtau, &
        Rc, Rb, Rv, Rg, grhonu, chi
    real(dl) k, k2
    real(dl) a, a2, iqg, rhomass, ep, fluid_times(size(nu_fluid_am))
    integer l, i, nu_i, j, ind
    integer, parameter :: i_clxg = 1, i_clxr = 2, i_clxc = 3, i_clxb = 4, &
        i_qg = 5, i_qr = 6, i_vb = 7, i_pir = 8, i_eta = 9, i_aj3r = 10, i_clxde = 11, i_vde = 12
    integer, parameter :: i_max = i_vde
    real(dl) initv(6, 1:i_max), initvec(1:i_max)

    nullify(EV%OutputTransfer) ! Should not be needed, but avoids issues in ifort 14
    nullify(EV%OutputSources)
    nullify(EV%CustomSources)

    EV%is_cosmological_constant = State%CP%DarkEnergy%is_cosmological_constant

    if (State%flat) then
        EV%k_buf = EV%q
        EV%k2_buf = EV%q2
        EV%Kf(1:EV%MaxlNeeded) = 1._dl
    else
        EV%k2_buf = EV%q2 - State%curv
        EV%k_buf = sqrt(EV%k2_buf)

        do l = 1, EV%MaxlNeeded
            EV%Kf(l) = 1._dl - State%curv*(l*(l + 2))/EV%k2_buf
        end do
    end if

    k = EV%k_buf
    k2 = EV%k2_buf

    do j = 1, EV%MaxlNeeded
        EV%denlk(j) = denl(j)*k*j
        EV%denlk2(j) = denl(j)*k*EV%Kf(j)*(j + 1)
        EV%polfack(j) = polfac(j)*k*EV%Kf(j)*denl(j)
    end do

    ! Get time to switch off tight coupling, when k/opacity > ep or 1/(tau*opacity) is too large (tight_tau, which
    ! matters at low k). Errors in the C_l are about 1e-4 for ep = 0.08 with standard parameters, and grow
    ! rapidly above (2e-4 for ep = 0.1). Photons that are damped before the end of recombination only affect the
    ! matter, very slightly, so then ep can be larger
    EV%DampedTime = GetDampedTime(EV)
    ep = merge(0.2_dl, 0.08_dl, EV%DampedTime < State%tau0)/max(CP%Accuracy%AccuracyBoost, 1._dl)
    EV%TightSwitchoffTime = min(EV%ThermoData%tight_tau, EV%ThermoData%OpacityToTime(EV%k_buf/ep))

    y = 0

    ! k*tau, (k*tau)**2, (k*tau)**3
    x = k*tau
    x2 = x*x
    x3 = x2*x
    rhomass = sum(State%grhormass(1:CP%Nu_mass_eigenstates))
    grhonu = rhomass + State%grhornomass

    om = (State%grhob + State%grhoc)/sqrt(3*(State%grhog + grhonu))
    omtau = om*tau
    Rv = grhonu/(grhonu + State%grhog)

    Rg = 1 - Rv
    Rc = CP%omch2/(CP%omch2 + CP%ombh2)
    Rb = 1 - Rc
    Rp15 = 4*Rv + 15

    if (CP%Scalar_initial_condition > initial_nummodes) &
        call MpiStop('Invalid initial condition for scalar modes')

    a = tau*State%adotrad*(1 + omtau/4)
    a2 = a*a

    initv = 0

    ! Set adiabatic initial conditions

    chi = 1 ! Get transfer function for chi
    initv(1, i_clxg) = -chi*EV%Kf(1)/3*x2*(1 - omtau/5)
    initv(1, i_clxr) = initv(1, i_clxg)
    initv(1, i_clxb) = 0.75_dl*initv(1, i_clxg)
    initv(1, i_clxc) = initv(1, i_clxb)
    initv(1, i_qg) = initv(1, i_clxg)*x/9._dl
    initv(1, i_qr) = -chi*EV%Kf(1)*(4*Rv + 23)/Rp15*x3/27
    initv(1, i_vb) = 0.75_dl*initv(1, i_qg)
    initv(1, i_pir) = chi*4._dl/3*x2/Rp15*(1 + omtau/4*(4*Rv - 5)/(2*Rv + 15))
    initv(1, i_aj3r) = chi*4/21._dl/Rp15*x3
    initv(1, i_eta) = -chi*2*EV%Kf(1)*(1 - x2/12*(-10._dl/Rp15 + EV%Kf(1)))

    if (CP%Scalar_initial_condition /= initial_adiabatic) then
        ! CDM and baryon isocurvature. These are the same except for the initial density and factors of Rc and Rb

        initv(2, i_clxg) = omtau*(-2._dl/3 + omtau/4)
        initv(2, i_clxr) = initv(2, i_clxg)
        initv(2, i_clxb) = initv(2, i_clxg)*0.75_dl
        initv(2, i_clxc) = initv(2, i_clxb)
        initv(2, i_qg) = -omtau*x/9
        initv(2, i_qr) = initv(2, i_qg)
        initv(2, i_vb) = 0.75_dl*initv(2, i_qg)
        initv(2, i_pir) = -omtau*x2/3/(2*Rv + 15._dl)
        initv(2, i_eta) = omtau*(1._dl/3 - omtau/8)*EV%Kf(1)
        initv(2, i_aj3r) = 0
        initv(3, :) = Rb*initv(2, :)
        initv(3, i_clxb) = initv(3, i_clxb) + 1
        initv(2, :) = Rc*initv(2, :)
        initv(2, i_clxc) = initv(2, i_clxc) + 1

        ! neutrino isocurvature density mode

        initv(4, i_clxg) = Rv/Rg*(-1 + x2/6)
        initv(4, i_clxr) = 1 - x2/6
        initv(4, i_clxc) = -omtau*x2/80*Rv*Rb/Rg
        initv(4, i_clxb) = Rv/Rg/8*x2
        iqg = -Rv/Rg*(x/3 - Rb/4/Rg*omtau*x)
        initv(4, i_qg) = iqg
        initv(4, i_qr) = x/3
        initv(4, i_vb) = 0.75_dl*iqg
        initv(4, i_pir) = x2/Rp15
        initv(4, i_eta) = EV%Kf(1)*Rv/Rp15/3*x2

        ! neutrino isocurvature velocity mode

        initv(5, i_clxg) = Rv/Rg*x - 3*x*omtau/16*Rv*Rb*(2 + Rg)/Rg**2
        initv(5, i_clxr) = -x - 3*x*omtau*Rv*Rb/16/Rg
        initv(5, i_clxc) = -9*omtau*x/64*Rv*Rb/Rg
        initv(5, i_clxb) = 3*Rv/4/Rg*x - 9*omtau*x/64*Rv*Rb*(2 + Rg)/Rg**2
        iqg = Rv/Rg*(-1 + 3*Rb/4/Rg*omtau + x2/6 + 3*omtau**2/16*Rb/Rg**2*(Rg - 3*Rb))
        initv(5, i_qg) = iqg
        initv(5, i_qr) = 1 - x2/6*(1 + 4*EV%Kf(1)/(4*Rv + 5))
        initv(5, i_vb) = 0.75_dl*iqg
        initv(5, i_pir) = 2*x/(4*Rv + 5) + omtau*x*6*Rv/Rp15/(4*Rv + 5)
        initv(5, i_eta) = 2*EV%Kf(1)*x*Rv/(4*Rv + 5) + omtau*x*3*EV%Kf(1)*Rv/32*(Rb/Rg - 80/Rp15/(4*Rv + 5))
        initv(5, i_aj3r) = 3._dl/7*x2/(4*Rv + 5)

        ! quintessence isocurvature mode
    end if

    if (CP%Scalar_initial_condition == initial_vector) then
        initvec = 0
        do i = 1, initial_nummodes
            initvec = initvec + initv(i, :)*CP%InitialConditionVector(i)
        end do
    else
        initvec = initv(CP%Scalar_initial_condition, :)
        if (CP%Scalar_initial_condition == initial_adiabatic) initvec = -initvec
        ! So we start with chi=-1 as before
    end if

    y(ix_etak) = -initvec(i_eta)*k/2
    ! get eta_s*k, where eta_s is synchronous gauge variable

    ! CDM
    y(ix_clxc) = initvec(i_clxc)

    ! Baryons
    y(ix_clxb) = initvec(i_clxb)
    y(ix_vb) = initvec(i_vb)

    ! Photons
    y(EV%g_ix) = initvec(i_clxg)
    y(EV%g_ix + 1) = initvec(i_qg)

    ! DarkEnergy: This initializes also i_vq, when num_perturb_equations is set
    !             to 2.
    if (CP%DarkEnergy%num_perturb_equations > 0) then
        call CP%DarkEnergy%PerturbationInitial(initvec(i_clxde:i_clxde + CP%DarkEnergy%num_perturb_equations - 1), &
            a, tau, k)
        y(EV%w_ix:EV%w_ix + CP%DarkEnergy%num_perturb_equations - 1) = &
            initvec(i_clxde:i_clxde + CP%DarkEnergy%num_perturb_equations - 1)
    end if

    if (CP%Evolve_delta_Ts) then
        y(EV%Ts_ix) = y(EV%g_ix)/4
    end if

    ! Neutrinos
    y(EV%r_ix) = initvec(i_clxr)
    y(EV%r_ix + 1) = initvec(i_qr)
    y(EV%r_ix + 2) = initvec(i_pir)

    if (EV%lmaxnr > 2) then
        y(EV%r_ix + 3) = initvec(i_aj3r)
    end if

    if (CP%Num_Nu_massive == 0) return

    ! Times to start evolving each eigenstate as a fluid (never if the hierarchy is explicitly asked for)
    EV%NuFluidTime = State%tau0 + 1
    if (CP%MassiveNuMethod /= Nu_int) then
        do nu_i = 1, CP%Nu_mass_eigenstates
            fluid_times = max(nu_tau_fluid(:, nu_i), &
                (nu_fluid_ktau + 0.15_dl*max(0._dl, State%nu_masses(nu_i) - 600)) &
                *CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost/k)
            if (EV%EarlyOutput) fluid_times(1) = State%tau0 + 1
            EV%NuFluidTime(nu_i) = minval(fluid_times)
        end do
    end if

    do nu_i = 1, CP%Nu_mass_eigenstates
        ind = EV%nu_ix(nu_i)
        do i = 1, EV%nq(nu_i)
            y(ind:ind + 2) = y(EV%r_ix:EV%r_ix + 2)
            if (EV%lmaxnu_tau(nu_i) > 2) y(ind + 3) = initvec(i_aj3r)
            ind = ind + EV%lmaxnu_tau(nu_i) + 1
        end do
    end do

    end subroutine initial

    function TensorVectorTightSwitchoffTime(EV) result(tau)
    ! Time to end tight coupling, when k/opacity > ep or 1/(tau*opacity) is too large (tight_tau). This is always before
    ! the sources are needed (from taurst), as the expansion for vectors assumes opacity is proportional to 1/a**2, and the
    ! leading-order quadrupole is not accurate enough for the sources
    type(EvolutionVars), intent(in) :: EV
    real(dl) tau, ep

    ep = ep0/max(CP%Accuracy%AccuracyBoost, 1._dl)
    tau = min(EV%ThermoData%tight_tau, State%taurst, EV%ThermoData%OpacityToTime(EV%k_buf/ep))

    end function TensorVectorTightSwitchoffTime

    subroutine initialt(eV, yt, tau)
    ! Initial conditions for tensors
    implicit none
    real(dl) bigR, tau, x, aj3r, elec, pir, rhomass
    integer l
    type(EvolutionVars) eV
    real(dl) k, k2, a, omtau
    real(dl) yt(eV%nvart)
    real(dl) tens0, tensfac

    if (State%flat) then
        eV%aux_buf = 1._dl
        eV%k2_buf = eV%q2
        eV%k_buf = eV%q
        eV%Kft(1:eV%MaxlNeededt) = 1._dl ! initialize for flat case
    else
        eV%k2_buf = eV%q2 - 3*State%curv
        eV%k_buf = sqrt(eV%k2_buf)
        eV%aux_buf = sqrt(1._dl + 3*State%curv/eV%k2_buf)
    end if

    k = eV%k_buf
    k2 = eV%k2_buf

    do l = 1, eV%MaxlNeededt
        if (.not. State%flat) eV%Kft(l) = 1._dl - State%curv*((l + 1)**2 - 3)/k2
        eV%denlkt(1, l) = k*denl(l)*l ! term for L-1
        tensfac = real((l + 3)*(l - 1), dl)/(l + 1)
        eV%denlkt(2, l) = k*denl(l)*tensfac*eV%Kft(l) ! term for L+1
        eV%denlkt(3, l) = k*denl(l)*tensfac**2/(l + 1)*eV%Kft(l) ! term for polarization
        eV%denlkt(4, l) = k*4._dl/(l*(l + 1))*eV%aux_buf ! other for polarization
    end do

    eV%TightSwitchoffTime = TensorVectorTightSwitchoffTime(eV)

    rhomass = sum(State%grhormass(1:CP%Nu_mass_eigenstates))
    omtau = tau*(State%grhob + State%grhoc)/sqrt(3*(State%grhog + rhomass + State%grhornomass))
    a = tau*State%adotrad*(1 + omtau/4)

    if (DoTensorNeutrinos) then
        bigR = (rhomass + State%grhornomass)/(rhomass + State%grhornomass + State%grhog)
    else
        bigR = 0._dl
    end if

    x = k*tau

    tens0 = 1

    yt(ixt_H) = tens0
    ! commented things are for the compensated mode with magnetic fields; can be neglected
    ! -15/28._dl*x**2*(bigR-1)/(15+4*bigR)*Magnetic*(1-5./2*omtau/(2*bigR+15))

    elec = -tens0*(1 + 2*State%curv/k2)*(2*bigR + 10)/(4*bigR + 15) ! elec, with H=1

    ! shear
    yt(ixt_shear) = -5._dl/2/(bigR + 5)*x*elec
    ! + 15._dl/14*x*(bigR-1)/(4*bigR+15)*Magnetic*(1 - 15./2*omtau/(2*bigR+15))

    yt(ixt_shear + 1:eV%nvart) = 0._dl

    ! Neutrinos
    if (DoTensorNeutrinos) then
        pir = -2._dl/3._dl/(bigR + 5)*x**2*elec
        ! + (bigR-1)/bigR*Magnetic*(1-15./14*x**2/(15+4*bigR))
        aj3r = -2._dl/21._dl/(bigR + 5)*x**3*elec ! &
        ! + 3._dl/7*x*(bigR-1)/bigR*Magnetic
        yt(eV%r_ix + 2) = pir
        if (eV%lmaxnrt > 2) yt(eV%r_ix + 3) = aj3r
        ! Should set up massive too, but small anyway..
    end if

    end subroutine initialt

    ! cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
    subroutine initialv(EV, yv, tau)
    ! Initial conditions for vectors

    implicit none
    real(dl) bigR, Rc, tau, x, pir
    type(EvolutionVars) EV
    real(dl) k, k2, a, omtau
    real(dl) yv(EV%nvarv)

    if (State%flat) then
        EV%k2_buf = EV%q2
        EV%k_buf = EV%q
    else
        call MpiStop('Vectors not supported in non-flat models')
    end if

    k = EV%k_buf
    k2 = EV%k2_buf

    EV%TightCoupling = .true.
    EV%TightSwitchoffTime = TensorVectorTightSwitchoffTime(EV)

    omtau = tau*(State%grhob + State%grhoc)/sqrt(3*(State%grhog + State%grhornomass))

    a = tau*State%adotrad*(1 + omtau/4)

    x = k*tau

    bigR = (State%grhornomass)/(State%grhornomass + State%grhog)
    Rc = CP%omch2/(CP%omch2 + CP%ombh2)

    yv(1) = a ! Could eliminate this, but rarely used anyway

    yv(2) = vec_sig0*(1 - 15._dl/2*omtau/(4*bigR + 15)) + 45._dl/14*x*Magnetic*(bigR - 1)/(4*bigR + 15)
    ! qg
    yv(4) = vec_sig0/3*(4*bigR + 5)/(1 - bigR)*(1 - 0.75_dl*omtau*(Rc - 1)/(bigR - 1)* &
        (1 - 0.25_dl*omtau*(3*Rc - 2 - bigR)/(bigR - 1))) &
        - x/2*Magnetic
    yv(3) = 3._dl/4*yv(4)

    yv(5:EV%nvarv) = 0

    !        if (.false.) then
    !         yv((EV%lmaxv-1 + 1) + (EV%lmaxpolv-1)*2 + 3 + 1) = vec_sig0/6/bigR*x**2*(1 + 2*bigR*omtau/(4*bigR + 15))
    !         yv((EV%lmaxv-1 + 1) + (EV%lmaxpolv-1)*2 + 3 + 2) = -2/3._dl*vec_sig0/bigR*x*(1 + 3*omtau*bigR/(4*bigR + 15))
    !         yv((EV%lmaxv-1 + 1) + (EV%lmaxpolv-1)*2 + 3 + 3) = 1/4._dl*vec_sig0/bigR*(5 + 4*BigR)
    !         yv((EV%lmaxv-1 + 1) + (EV%lmaxpolv-1)*2 + 3 + 4) = 1/9.*x*vec_sig0*(5 + 4*bigR)/bigR
    !         yv(4) = 0
    !         yv(3) = 3._dl/4*yv(4)
    !          return
    !        end if

    !  Neutrinos
    ! q_r
    yv((EV%lmaxv - 1 + 1) + (EV%lmaxpolv - 1)*2 + 3 + 1) = -1._dl/3*vec_sig0*(4*bigR + 5)/bigR &
        + x**2*vec_sig0/6/bigR + 0.5_dl*x*(1/bigR - 1)*Magnetic
    ! pi_r
    pir = -2._dl/3._dl*x*vec_sig0/bigR - (1/bigR - 1)*Magnetic
    yv((EV%lmaxv - 1 + 1) + (EV%lmaxpolv - 1)*2 + 3 + 1 + 1) = pir
    yv((EV%lmaxv - 1 + 1) + (EV%lmaxpolv - 1)*2 + 3 + 1 + 2) = 3._dl/7*x*Magnetic*(1 - 1/bigR)

    end subroutine initialv

    subroutine outtransf(EV, y, tau, Arr)
    ! write out clxc, clxb, clxg, clxn
    use Transfer
    implicit none
    type(EvolutionVars) EV
    real(dl), intent(in) :: tau
    real, target :: Arr(:)
    real(dl) y(EV%nvar), yprime(EV%nvar)

    yprime = 0
    EV%OutputTransfer => Arr
    call derivs(EV, EV%ScalEqsToPropagate, tau, y, yprime)
    nullify(EV%OutputTransfer)
    Arr(Transfer_kh + 1:Transfer_max) = Arr(Transfer_kh + 1:Transfer_max)/EV%k2_buf

    end subroutine outtransf

    subroutine derivs(EV, n, tau, ay, ayprime)
    ! Evaluate the time derivatives of the scalar perturbations of one mode (and the sources or transfer outputs if
    ! EV%OutputSources or EV%OutputTransfer are associated). The equations are in equations_scalar.f90, included
    ! here in derivs_modes with W = 1 (and in derivs_batch with W = batch_width).
    use constants, only: barssc0, Compton_CT, line21_const
    use MassiveNu
    use Recombination, only: CB1
    type(EvolutionVars) EV
    integer n
    real(dl) ay(n), ayprime(n)
    real(dl) tau
    integer, parameter :: W = 1
    real(dl) pig(W), pigdot(W)
    real(dl), pointer :: OutputSources(:, :), CustomSources(:, :)
    real, pointer :: OutputTransfer(:, :)

    nullify(OutputSources, CustomSources, OutputTransfer)
    if (associated(EV%OutputSources)) OutputSources(1:1, 1:size(EV%OutputSources)) => EV%OutputSources
    if (associated(EV%CustomSources)) CustomSources(1:1, 1:size(EV%CustomSources)) => EV%CustomSources
    if (associated(EV%OutputTransfer)) OutputTransfer(1:1, 1:size(EV%OutputTransfer)) => EV%OutputTransfer
    if (EV%ThermoData%num_rayleigh_channels > 0) then
        call derivs_rayleigh(EV, n, tau, ay, ayprime, [EV%k_buf], [EV%k2_buf], EV%denlk, EV%denlk2, EV%polfack, &
            EV%Kf, [EV%TightCoupling], pig, pigdot, OutputSources, CustomSources, OutputTransfer)
    else
        call derivs_modes(EV, n, tau, ay, ayprime, [EV%k_buf], [EV%k2_buf], EV%denlk, EV%denlk2, EV%polfack, EV%Kf, &
            [EV%TightCoupling], pig, pigdot, OutputSources, CustomSources, OutputTransfer)
    end if
    if (EV%TightCoupling) then
        EV%pig = pig(1)
        EV%pigdot = pigdot(1)
    end if

    contains

    subroutine derivs_modes(EV, n, tau, ay, ayprime, k, k2, denlk, denlk2, polfack, Kf, tight, &
        pig_tc, pigdot_tc, OutputSources, CustomSources, OutputTransfer)
    ! Evaluate the time derivatives of the scalar perturbations of W modes, ay(m, i) being variable i of mode m.
    ! If associated, also calculate the sources OutputSources(m, :) or transfer outputs OutputTransfer(m, :).
    ! The arguments supply the names used by the equations (see equations_scalar.f90).
    logical, parameter :: rayleigh = .false.
    include "equations_scalar_args.f90"
    include "equations_scalar.f90"

    end subroutine derivs_modes

    include "equations_scalar_nu.f90"

    end subroutine derivs

    subroutine derivs_rayleigh(EV, n, tau, ay, ayprime, k, k2, denlk, denlk2, polfack, Kf, tight, &
        pig_tc, pigdot_tc, OutputSources, CustomSources, OutputTransfer)
    ! As derivs_modes in derivs, but with Rayleigh scattering. This is a separate routine, with its own copies of the
    ! included procedures, as having that code in derivs_modes made it several percent slower even when not used.
    use constants, only: barssc0, Compton_CT, line21_const
    use MassiveNu
    use Recombination, only: CB1
    integer, parameter :: W = 1
    logical, parameter :: rayleigh = .true.
    include "equations_scalar_args.f90"
    include "equations_scalar.f90"

    contains

    include "equations_scalar_nu.f90"

    end subroutine derivs_rayleigh

    subroutine derivsv(EV, n, tau, yv, yvprime)
    ! Evaluate the time derivatives of the vector perturbations, flat case
    use MassiveNu
    implicit none
    type(EvolutionVars) EV
    integer n, l
    real(dl), target :: yv(n), yvprime(n)
    real(dl) tau, grho, rhopi, cs2, opacity, gpres
    real(dl), dimension(:), pointer :: neut, neutprime, E, B, Eprime, Bprime
    real(dl) grhob_t, grhor_t, grhoc_t, grhog_t, grhov_t, polter
    real(dl) sigma, qg, pig, qr, vb, rhoq, vbdot, photbar, pb43
    real(dl) k, k2, a, a2, adotdota
    real(dl) pir, adotoa
    real(dl) w_dark_energy_t

    k2 = EV%k2_buf
    k = EV%k_buf

    ! E and B start at l=2. Set up pointers accordingly to fill in y arrays
    E => yv(EV%lmaxv + 3:)
    Eprime => yvprime(EV%lmaxv + 3:)
    B => E(EV%lmaxpolv:)
    Bprime => Eprime(EV%lmaxpolv:)
    neutprime => Bprime(EV%lmaxpolv + 1:)
    neut => B(EV%lmaxpolv + 1:)

    sigma = yv(2)

    ! Get sound speed and opacity

    call EV%ThermoData%Values(tau, a, cs2, opacity)
    a2 = a*a

    ! Compute expansion rate from: grho=8*pi*rho*a**2
    ! Also calculate gpres: 8*pi*p*a**2
    grhob_t = State%grhob/a
    grhoc_t = State%grhoc/a
    grhor_t = State%grhornomass/a2
    grhog_t = State%grhog/a2
    call CP%DarkEnergy%BackgroundDensityAndPressure(State%grhov, a, grhov_t, w_dark_energy_t)

    grho = grhob_t + grhoc_t + grhor_t + grhog_t + grhov_t
    gpres = (grhog_t + grhor_t)/3._dl + grhov_t*w_dark_energy_t

    adotoa = sqrt(grho/3._dl)
    adotdota = (adotoa*adotoa - gpres)/2

    photbar = grhog_t/grhob_t
    pb43 = 4._dl/3*photbar

    yvprime(1) = adotoa*a

    vb = yv(3)
    qg = yv(4)
    qr = neut(1)

    ! 8*pi*a*a*SUM[(rho_i+p_i)*v_i]
    rhoq = grhob_t*vb + grhog_t*qg + grhor_t*qr
    !  sigma = 2*rhoq/k**2
    ! for non-large k this expression for sigma is unstable at early times
    ! so propagate sigma equation separately (near total cancellation in rhoq)

    if (.not. EV%TightCoupling) then
        ! Use explicit equations:

        pig = yv(5)

        polter = 0.1_dl*pig + 9._dl/15._dl*E(2)

        vbdot = -adotoa*vb - photbar*opacity*(4._dl/3*vb - qg) - 0.5_dl*k*photbar*Magnetic

        ! Equation for the photon heat flux stress

        yvprime(4) = -0.5_dl*k*pig + opacity*(4._dl/3*vb - qg)

        ! Equation for the photon anisotropic stress
        yvprime(5) = k*(2._dl/5*qg - 8/15._dl*yv(6)) + 8._dl/15._dl*k*sigma &
            - opacity*(pig - polter)
        ! And for the moments
        do l = 3, EV%lmaxv - 1
            yvprime(l + 3) = k*denl(l)*l*(yv(l + 2) - &
                vecfac(l)*yv(l + 4)) - opacity*yv(l + 3)
        end do
        ! Truncate the hierarchy
        yvprime(EV%lmaxv + 3) = k*EV%lmaxv/(EV%lmaxv - 1._dl)*yv(EV%lmaxv + 2) - &
            (EV%lmaxv + 2._dl)*yv(EV%lmaxv + 3)/tau - opacity*yv(EV%lmaxv + 3)

        ! E equations

        Eprime(2) = -opacity*(E(2) - polter) + k*(1/3._dl*B(2) - 8._dl/27._dl*E(3))
        do l = 3, EV%lmaxpolv - 1
            Eprime(l) = -opacity*E(l) + k*(denl(l)*(l*E(l - 1) - &
                vecfacpol(l)*E(l + 1)) + 2._dl/(l*(l + 1))*B(l))
        end do
        ! truncate
        Eprime(EV%lmaxpolv) = 0._dl

        ! B-bar equations

        do l = 2, EV%lmaxpolv - 1
            Bprime(l) = -opacity*B(l) + k*(denl(l)*(l*B(l - 1) - &
                vecfacpol(l)*B(l + 1)) - 2._dl/(l*(l + 1))*E(l))
        end do
        ! truncate
        Bprime(EV%lmaxpolv) = 0._dl
    else
        ! Tight coupling expansion results

        pig = 32._dl/45._dl*k/opacity*(vb + sigma)

        vbdot = (-adotoa*vb - 3._dl/8*pb43*k*Magnetic - 3._dl/8*k*pb43*pig &
            - pb43/(1 + pb43)/opacity*(0.75_dl*k*adotoa*pb43**2/(pb43 + 1)*Magnetic + vb* &
            (2*pb43*adotoa**2/(1 + pb43) + adotdota)) &
            )/(1 + pb43)

        !  Equation for the photon heat flux
        ! Get drag from vbdot expression
        yvprime(4) = -0.5_dl*k*pig - &
            (vbdot + adotoa*vb)/photbar - 0.5_dl*k*Magnetic

        ! Set the derivatives to zero
        yvprime(5:n) = 0._dl
    end if

    yvprime(3) = vbdot

    ! Neutrino equations:

    ! Massless neutrino anisotropic stress
    pir = neut(2)
    neutprime(1) = -0.5_dl*k*pir
    neutprime(2) = 2._dl/5*k*qr - 8._dl/15._dl*k*neut(3) + 8._dl/15._dl*k*sigma
    ! And for the moments
    do l = 3, EV%lmaxnrv - 1
        neutprime(l) = k*denl(l)*l*(neut(l - 1) - vecfac(l)*neut(l + 1))
    end do

    ! Truncate the hierarchy
    neutprime(EV%lmaxnrv) = k*EV%lmaxnrv/(EV%lmaxnrv - 1._dl)*neut(EV%lmaxnrv - 1) - &
        (EV%lmaxnrv + 2._dl)*neut(EV%lmaxnrv)/tau

    ! Get the propagation equation for the shear

    rhopi = grhog_t*pig + grhor_t*pir + grhog_t*Magnetic

    yvprime(2) = -2*adotoa*sigma - rhopi/k

    end subroutine derivsv

    subroutine derivst(EV, n, tau, ayt, aytprime)
    ! Evaluate the time derivatives of the tensor perturbations.
    use MassiveNu
    implicit none
    type(EvolutionVars) EV
    integer n, l, i, ind, nu_i
    real(dl), target :: ayt(n), aytprime(n)
    real(dl) tau, rhopi, opacity, pirdt
    real(dl), dimension(:), pointer :: neut, neutprime, E, B, Eprime, Bprime
    real(dl) q, aq, v
    real(dl) Hchi, pinu, pig, polter
    real(dl) k, k2, a, a2, grhog_t, grhor_t
    real(dl) pir, adot, adotoa, shear
    real(dl) cothxor

    k2 = EV%k2_buf
    k = EV%k_buf

    call EV%ThermoData%ExpansionValues(tau, a, adot, opacity)

    Hchi = ayt(ixt_H)

    shear = ayt(ixt_shear)

    a2 = a*a
    adotoa = adot/a

    if (State%flat) then
        cothxor = 1._dl/tau
    else
        cothxor = 1._dl/State%tanfunc(tau/State%curvature_radius)/State%curvature_radius
    end if

    if (.not. EV%TensTightCoupling) then
        !  Don't use tight coupling approx - use explicit equations:
        !  Equation for the photon anisotropic stress

        ! E and B start at l=2. Set up pointers accordingly to fill in ayt arrays
        E => ayt(EV%E_ix + 1:)
        B => ayt(EV%B_ix + 1:)
        Eprime => aytprime(EV%E_ix + 1:)
        Bprime => aytprime(EV%B_ix + 1:)

        ind = EV%g_ix + 2

        ! Photon anisotropic stress
        pig = ayt(ind)
        polter = 0.1_dl*pig + 9._dl/15._dl*E(2)

        if (EV%lmaxt > 2) then
            aytprime(ind) = -EV%denlkt(2, 2)*ayt(ind + 1) + k*8._dl/15._dl*shear &
                - opacity*(pig - polter)

            do l = 3, EV%lmaxt - 1
                ind = ind + 1
                aytprime(ind) = EV%denlkt(1, l)*ayt(ind - 1) - EV%denlkt(2, l)*ayt(ind + 1) - opacity*ayt(ind)
            end do

            ! Truncate the hierarchy
            ind = ind + 1
            if (State%closed .and. abs(EV%Kft(EV%lmaxt)) < 1e-6_dl) then
                aytprime(ind) = EV%denlkt(1, EV%lmaxt)*ayt(ind - 1) - opacity*ayt(ind)
            else
                aytprime(ind) = k*EV%lmaxt/(EV%lmaxt - 2._dl)*ayt(ind - 1) - &
                    (EV%lmaxt + 3._dl)*cothxor*ayt(ind) - opacity*ayt(ind)
            end if

            ! E and B-bar equations

            Eprime(2) = -opacity*(E(2) - polter) + EV%denlkt(4, 2)*B(2) - &
                EV%denlkt(3, 2)*E(3)

            do l = 3, EV%lmaxpolt - 1
                Eprime(l) = (EV%denlkt(1, l)*E(l - 1) - EV%denlkt(3, l)*E(l + 1) + EV%denlkt(4, l)*B(l)) &
                    - opacity*E(l)
            end do
            l = EV%lmaxpolt
            ! truncate: difficult, but setting l+1 to zero seems to work OK
            Eprime(l) = (EV%denlkt(1, l)*E(l - 1) + EV%denlkt(4, l)*B(l)) - opacity*E(l)

            Bprime(2) = -EV%denlkt(3, 2)*B(3) - EV%denlkt(4, 2)*E(2) - opacity*B(2)
            do l = 3, EV%lmaxpolt - 1
                Bprime(l) = (EV%denlkt(1, l)*B(l - 1) - EV%denlkt(3, l)*B(l + 1) - EV%denlkt(4, l)*E(l)) &
                    - opacity*B(l)
            end do
            l = EV%lmaxpolt
            ! truncate
            Bprime(l) = (EV%denlkt(1, l)*B(l - 1) - EV%denlkt(4, l)*E(l)) - opacity*B(l)

        else ! lmax = 2
            aytprime(ind) = k*8._dl/15._dl*shear - opacity*(pig - polter)
            Eprime(2) = -opacity*(E(2) - polter) + EV%denlkt(4, 2)*B(2)
            Bprime(2) = -EV%denlkt(4, 2)*E(2) - opacity*B(2)
        end if

        if (EV%num_rayleigh > 0) call RayleighDerivs

    else ! Tight coupling
        pig = 32._dl/45._dl*k/opacity*shear
    end if
    grhor_t = State%grhornomass/a2
    grhog_t = State%grhog/a2

    rhopi = grhog_t*pig

    !  Neutrino equations:
    !  Anisotropic stress
    if (DoTensorNeutrinos) then
        neutprime => aytprime(EV%r_ix + 1:)
        neut => ayt(EV%r_ix + 1:)

        ! Massless neutrino anisotropic stress
        pir = neut(2)

        rhopi = rhopi + grhor_t*pir

        if (EV%lmaxnrt > 2) then
            pirdt = -EV%denlkt(2, 2)*neut(3) + 8._dl/15._dl*k*shear
            neutprime(2) = pirdt
            ! And for the moments
            do l = 3, EV%lmaxnrt - 1
                neutprime(l) = EV%denlkt(1, l)*neut(l - 1) - EV%denlkt(2, l)*neut(l + 1)
            end do

            ! Truncate the hierarchy
            if (State%closed .and. abs(EV%Kft(EV%lmaxnrt)) < 1e-6_dl) then
                neutprime(EV%lmaxnrt) = EV%denlkt(1, EV%lmaxnrt)*neut(EV%lmaxnrt - 1)
            else
                neutprime(EV%lmaxnrt) = k*EV%lmaxnrt/(EV%lmaxnrt - 2._dl)*neut(EV%lmaxnrt - 1) - &
                    (EV%lmaxnrt + 3._dl)*cothxor*neut(EV%lmaxnrt)
            end if
        else
            pirdt = 8._dl/15._dl*k*shear
            neutprime(2) = pirdt
        end if

        ! Massive neutrino equations of motion and contributions to anisotropic stress.
        if (State%CP%Num_Nu_massive > 0) then
            do nu_i = 1, State%CP%Nu_mass_eigenstates
                if (.not. EV%EvolveTensorMassiveNu(nu_i)) then
                    rhopi = rhopi + State%grhormass(nu_i)/a2*pir ! - good approx, note no rhonu weighting
                else
                    ind = EV%nu_ix(nu_i) + 2

                    pinu = Nu_pi(EV, ayt, a, nu_i)
                    rhopi = rhopi + State%grhormass(nu_i)/a2*pinu

                    do i = 1, State%NuPerturbations%nqmax
                        q = State%NuPerturbations%nu_q(i)
                        aq = a*State%nu_masses(nu_i)/q
                        v = 1._dl/sqrt(1._dl + aq*aq)
                        if (EV%lmaxnut > 2) then
                            aytprime(ind) = -v*EV%denlkt(2, 2)*ayt(ind + 1) + 8._dl/15._dl*k*shear
                            do l = 3, EV%lmaxnut - 1
                                ind = ind + 1
                                aytprime(ind) = v*(EV%denlkt(1, l)*ayt(ind - 1) - EV%denlkt(2, l)*ayt(ind + 1))
                            end do
                            ind = ind + 1
                            ! Truncate moment expansion.
                            if (State%closed .and. abs(EV%Kft(EV%lmaxnut)) < 1e-6_dl) then
                                aytprime(ind) = v*EV%denlkt(1, EV%lmaxnut)*ayt(ind - 1)
                            else
                                aytprime(ind) = &
                                    k*v*EV%lmaxnut/(EV%lmaxnut - 2._dl)*ayt(ind - 1) - (EV%lmaxnut + 3)*cothxor*ayt(ind)
                            end if
                        else
                            aytprime(ind) = 8._dl/15._dl*k*shear
                        end if
                        ind = ind + 1
                    end do
                end if
            end do
        end if
    end if

    ! Get the propagation equation for the shear

    if (State%flat) then
        aytprime(ixt_shear) = -2*adotoa*shear + k*Hchi - rhopi/k
    else
        aytprime(ixt_shear) = -2*adotoa*shear + k*Hchi*(1 + 2*State%curv/k2) - rhopi/k
    end if

    aytprime(ixt_H) = -k*shear

    contains

    subroutine RayleighDerivs
    ! Differences of the photon perturbations for each Rayleigh scattering channel from those above, as for scalars
    integer channel, ix
    real(dl) channel_opacity, extra, polter_D
    real(dl), dimension(:), pointer :: T, dT, dE, dB, dTprime, dEprime, dBprime

    T => ayt(EV%g_ix + 1:)
    do channel = 1, EV%num_rayleigh
        extra = EV%ThermoData%RayleighOpacity(tau, channel)
        channel_opacity = opacity + extra
        ix = EV%rayleigh_ix + (channel - 1)*EV%rayleigh_stride - 1 ! index of l = 1
        dT => ayt(ix:)
        dTprime => aytprime(ix:)
        ix = ix + EV%lmaxt - 1
        dE => ayt(ix:)
        dEprime => aytprime(ix:)
        ix = ix + EV%lmaxpolt - 1
        dB => ayt(ix:)
        dBprime => aytprime(ix:)

        polter_D = 0.1_dl*dT(2) + 9._dl/15._dl*dE(2)
        dTprime(2) = -channel_opacity*(dT(2) - polter_D) - extra*(pig - polter)
        dEprime(2) = -channel_opacity*(dE(2) - polter_D) - extra*(E(2) - polter) + EV%denlkt(4, 2)*dB(2)
        dBprime(2) = -EV%denlkt(4, 2)*dE(2) - channel_opacity*dB(2) - extra*B(2)
        if (EV%lmaxt > 2) dTprime(2) = dTprime(2) - EV%denlkt(2, 2)*dT(3)
        if (EV%lmaxpolt > 2) then
            dEprime(2) = dEprime(2) - EV%denlkt(3, 2)*dE(3)
            dBprime(2) = dBprime(2) - EV%denlkt(3, 2)*dB(3)
        end if

        do l = 3, EV%lmaxt
            if (l < EV%lmaxt) then
                dTprime(l) = EV%denlkt(1, l)*dT(l - 1) - EV%denlkt(2, l)*dT(l + 1)
            else if (State%closed .and. abs(EV%Kft(l)) < 1e-6_dl) then
                dTprime(l) = EV%denlkt(1, l)*dT(l - 1)
            else
                dTprime(l) = k*l/(l - 2._dl)*dT(l - 1) - (l + 3._dl)*cothxor*dT(l)
            end if
            dTprime(l) = dTprime(l) - channel_opacity*dT(l) - extra*T(l)
        end do
        do l = 3, EV%lmaxpolt
            dEprime(l) = EV%denlkt(1, l)*dE(l - 1) + EV%denlkt(4, l)*dB(l) - channel_opacity*dE(l) - extra*E(l)
            dBprime(l) = EV%denlkt(1, l)*dB(l - 1) - EV%denlkt(4, l)*dE(l) - channel_opacity*dB(l) - extra*B(l)
            if (l < EV%lmaxpolt) then
                dEprime(l) = dEprime(l) - EV%denlkt(3, l)*dE(l + 1)
                dBprime(l) = dBprime(l) - EV%denlkt(3, l)*dB(l + 1)
            end if
        end do
    end do

    end subroutine RayleighDerivs

    end subroutine derivst

    end module GaugeInterface
