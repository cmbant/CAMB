    module GaugeInterfaceBatch
    ! Scalar perturbation evolution for batches of batch_width neighbouring k modes at once.
    !
    ! The modes of a batch are evolved in lockstep by the standard RungeKuttaDP45 integrator acting on the
    ! combined state y(batch_width, nvar) (mode index first), so steps and error control are shared (the error
    ! norm is the maximum over all modes). derivs_batch evaluates the derivatives of all modes together: background
    ! and thermal history quantities depend only on tau and are computed once, and the per-mode arithmetic is on
    ! arrays over the batch that the compiler vectorizes.
    !
    ! Each mode keeps the variables, approximations and switch times it has when evolved alone: switches are
    ! made mode by mode with the scalar code (GetScalarSwitchTimes, ApplyScalarSwitch) at each mode's own time
    ! (results are sensitive at the 1e-4 level to e.g. the tight coupling and k*tau switch times). Between
    ! the first and last mode of a batch making a switch the modes have different variables, and derivatives
    ! are calculated mode by mode by derivs (as single-mode evolution, but in lockstep). ScalarBatchKey groups
    ! modes with the same equations at the start, so the modes are usually uniform and derivs_batch is used.
    !
    ! derivs_batch duplicates the physics of derivs (equations.f90), which remains the reference: it covers only
    ! the standard case (flat, cosmological constant, no extra source equations; see BatchedEvolutionSupported),
    ! other models use the scalar code. Any change to derivs for this case must be made here too:
    ! camb/tests/batched_evolution_test.py checks the two agree on states from real evolutions in each regime.
    use precision
    use config
    use results
    use MassiveNu
    use GaugeInterface
    use RungeKuttaDP45Module, only: RungeKuttaDP45Settings
    implicit none
    private

    ! Number of modes in a batch. 4 fills a 256-bit SIMD register with double precision.
    integer, parameter, public :: batch_width = 4
    ! Largest ratio of k values in a batch (steps are shared, so are limited by the largest k)
    real(dl), parameter, public :: batch_max_k_ratio = 1.3_dl
    ! A mode is not batched if a batch of modes like it would be more than this fraction of the total
    ! estimated work, to keep load balance between threads (the result must not depend on thread number)
    real(dl), parameter, public :: batch_max_work_fraction = 0.16_dl
    ! Number of integers in the key returned by ScalarBatchKey
    integer, parameter, public :: batch_key_size = 10 + 5*max_nu
    ! Number of regime flags returned by TestBatchedDerivs
    integer, parameter, public :: test_num_regimes = 10

    type, public :: TEvolutionBatch
        ! Number of distinct modes; lanes nmodes+1:batch_width repeat the last mode (results discarded)
        integer :: nmodes = 0
        ! Full state of each mode, as when evolved alone
        type(EvolutionVars) :: lane(batch_width)
        ! Whether all modes have the same variables and equations, so derivs_batch can be used
        logical :: uniform = .false.
        ! Next switch times of each mode (GetScalarSwitchTimes)
        type(TScalarSwitchTimes) :: sw(batch_width)
        ! Modes using the tight coupling equations. While only some modes have ended tight coupling, the others
        ! are given the variables without tight coupling (EV%TightCoupling false, see PromoteTight) so
        ! derivs_batch can still be used
        logical :: tight(batch_width) = .true.
        real(dl) :: k(batch_width), k2(batch_width), k_min, k_max
        ! Hierarchy coefficients EV%denlk etc. of each mode, mode index first
        real(dl) :: denlk(batch_width, max_l_evolve), denlk2(batch_width, max_l_evolve), &
            polfack(batch_width, max_l_evolve)
        ! Massive neutrino approximation coefficients of each mode
        real(dl) :: G11(batch_width, max_nu), G30(batch_width, max_nu)
        ! Massive neutrino streaming approximation density and heat flux, set by derivs_batch
        real(dl) :: clxnu_stream(batch_width, max_nu), qnu_stream(batch_width, max_nu)
        ! If associated, derivs_batch also calculates the CMB sources (mode index first)
        real(dl), pointer :: OutputSources(:, :) => null()
        ! Workspace for derivatives when calculating sources
        real(dl), allocatable :: yprime(:)
    end type TEvolutionBatch

    public BatchedEvolutionSupported, ScalarBatchKey, MakeScalarBatches, InitialBatch, &
        GaugeInterface_EvolveScalBatch, OutputBatch, OutTransfBatch, derivs_batch, TestBatchedDerivs, &
        TestBatchedEvolution

    contains

    function BatchedEvolutionSupported() result(OK)
    ! Whether the current model can use batched evolution: derivs_batch only implements the equations for
    ! flat models with a cosmological constant and no evolved recombination or 21cm perturbations.
    ! (Tensor and vector Cls are computed in separate passes with WantScalars false, so they are never batched; the
    ! scalar pass of a run with tensors is batched like any other scalar run.)
    logical OK

    OK = batched_k_evolution .and. CP%WantScalars .and. &
        State%flat .and. &
        CP%DarkEnergy%is_cosmological_constant .and. CP%DarkEnergy%num_perturb_equations == 0 .and. &
        .not. (CP%Do21cm .or. CP%Evolve_delta_xe .or. CP%Evolve_delta_Ts)

    end function BatchedEvolutionSupported

    subroutine ScalarBatchKey(EV, tau, key, cost)
    ! Integers that determine the equations and approximation choices of a mode: modes are only batched if their
    ! keys are equal. Calls GetNumEqns and initial (EV%q, q2, TransferOnly and ThermoData must be set).
    ! The key must include everything shared by the batch (the array size nvar, step size settings).
    ! Other choices that depend on k discontinuously are included so that the modes of a batch usually have
    ! the same variables and equations, as needed by derivs_batch (otherwise evolution is correct but slow).
    ! cost is a rough estimate of the work to evolve the mode.
    type(EvolutionVars) EV
    real(dl), intent(in) :: tau
    integer, intent(out) :: key(batch_key_size)
    real(dl), intent(out) :: cost
    type(EvolutionVars) EVs
    type(TScalarSwitchTimes) sw
    real(dl), allocatable :: y(:)
    integer nu_i, ix
    logical supported

    call GetNumEqns(EV)
    allocate(y(EV%nvar))
    call initial(EV, y, tau)
    key = 0
    ! Layout. derivs_batch has no closed-model cases with hierarchies stopping at l=2
    supported = EV%lmaxg > 2 .and. EV%lmaxgpol > 2 .and. EV%lmaxnr > 2
    key(1) = merge(1, 0, supported)
    key(2) = EV%lmaxg
    key(3) = EV%lmaxgpol
    key(4) = EV%lmaxnr
    key(5) = EV%lmaxnu
    key(6) = EV%nvar
    ! Step size limit in SetScalarRKSettings
    key(7) = merge(1, 0, EV%q < 2e-3_dl)
    ! Tight coupling switch parameter in initial
    key(8) = merge(1, 0, EV%k_buf > epsw*5)
    ! Late photon hierarchy truncation only above some k
    call GetScalarSwitchTimes(EV, sw)
    key(9) = merge(1, 0, sw%no_phot_multpoles < sw%noSwitch)
    if (CP%Num_Nu_massive /= 0) then
        ! Massive neutrino streaming and non-relativistic approximations only above some k
        key(10) = merge(1, 0, EV%NuStreamingTime < State%tau0 + 1)
        ix = 10
        do nu_i = 1, CP%Nu_mass_eigenstates
            key(ix + 1) = EV%nq(nu_i)
            key(ix + 2) = merge(1, 0, EV%MassiveNuApproxTime(nu_i) < State%tau0 + 1)
            ! massive neutrino hierarchy lmax in each regime
            key(ix + 3) = EV%lmaxnu_tau(nu_i)
            EVs = EV
            EVs%nu_nonrelativistic(nu_i) = .true.
            call SetupScalarArrayIndices(EVs)
            key(ix + 4) = EVs%lmaxnu_tau(nu_i)
            EVs = EV
            EVs%high_ktau_neutrino_approx = .true.
            call SetupScalarArrayIndices(EVs)
            key(ix + 5) = EVs%lmaxnu_tau(nu_i)
            ix = ix + 5
        end do
    end if
    ! Oscillation-limited steps make high k more expensive
    cost = EV%nvar*(1 + EV%q/merge(0.06_dl, 0.25_dl, EV%TransferOnly))

    end subroutine ScalarBatchKey

    subroutine MakeScalarBatches(keys, costs, q, batch_first, batch_n, nbatch)
    ! Divide modes into batches. Modes are taken in decreasing order (the order of the q arrays, from the end),
    ! with neighbouring modes batched if their keys are equal and k values close; modes that would make a
    ! batch too expensive are left on their own. Depends only on the modes, not on the number of threads.
    integer, intent(in) :: keys(:, :)
    real(dl), intent(in) :: costs(:), q(:)
    integer, intent(out) :: batch_first(:), batch_n(:), nbatch
    integer n, cur, lo
    logical heavy(size(costs))
    n = size(costs)
    heavy = batch_width*costs > batch_max_work_fraction*sum(costs)
    nbatch = 0
    cur = n
    do while (cur >= 1)
        lo = cur
        if (keys(1, cur) == 1 .and. .not. heavy(cur)) then
            do while (lo > 1 .and. cur - lo + 1 < batch_width)
                if (heavy(lo - 1) .or. any(keys(:, lo - 1) /= keys(:, cur)) .or. &
                    q(cur) > batch_max_k_ratio*q(lo - 1)) exit
                lo = lo - 1
            end do
        end if
        nbatch = nbatch + 1
        batch_first(nbatch) = lo
        batch_n(nbatch) = cur - lo + 1
        cur = lo - 1
    end do

    end subroutine MakeScalarBatches

    subroutine InitialBatch(B, y, tau)
    ! Initial conditions for the modes in B%lane (which must have had GetNumEqns called), and batch set up
    type(TEvolutionBatch) B
    real(dl), intent(in) :: tau
    real(dl) y(batch_width, B%lane(1)%nvar)
    real(dl) ylane(B%lane(1)%nvar)
    integer m, lmax

    do m = 1, batch_width
        if (B%lane(m)%nvar /= B%lane(1)%nvar) call MpiStop('InitialBatch: modes must have the same nvar')
        call initial(B%lane(m), ylane, tau)
        y(m, :) = ylane
    end do
    lmax = B%lane(1)%MaxlNeeded
    do m = 1, batch_width
        B%k(m) = B%lane(m)%k_buf
        B%k2(m) = B%lane(m)%k2_buf
        B%denlk(m, 1:lmax) = B%lane(m)%denlk(1:lmax)
        B%denlk2(m, 1:lmax) = B%lane(m)%denlk2(1:lmax)
        B%polfack(m, 1:lmax) = B%lane(m)%polfack(1:lmax)
    end do
    B%k_min = minval(B%k)
    B%k_max = maxval(B%k)
    call UpdateBatch(B, y)

    end subroutine InitialBatch

    subroutine UpdateBatch(B, y)
    ! After a change of variables or approximation: whether the modes are uniform, next switch times, and
    ! batch copies of massive neutrino approximation values
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar)
    integer m, neig
    logical same

    neig = CP%Nu_mass_eigenstates
    B%tight = B%lane(:)%TightSwitchoffTime < State%tau0 + 1
    if (any(B%lane(:)%TightCoupling) .and. .not. all(B%lane(:)%TightCoupling)) call PromoteTight(B, y)
    B%uniform = .true.
    associate(EV => B%lane(1))
        do m = 2, batch_width
            associate(EV2 => B%lane(m))
                ! Variables used by derivs_batch, and flags determining the equations
                same = EV2%ScalEqsToPropagate == EV%ScalEqsToPropagate .and. &
                    (EV2%TightCoupling .eqv. EV%TightCoupling) .and. &
                    (EV2%no_phot_multpoles .eqv. EV%no_phot_multpoles) .and. &
                    (EV2%no_nu_multpoles .eqv. EV%no_nu_multpoles) .and. &
                    (EV2%high_ktau_neutrino_approx .eqv. EV%high_ktau_neutrino_approx) .and. &
                    (EV2%nu_streaming_approx .eqv. EV%nu_streaming_approx)
                if (same .and. .not. EV%no_phot_multpoles) then
                    same = EV2%g_ix == EV%g_ix
                    if (.not. EV%TightCoupling) same = same .and. EV2%polind == EV%polind
                end if
                if (same .and. .not. EV%no_nu_multpoles) same = EV2%r_ix == EV%r_ix
                if (same .and. CP%Num_Nu_massive /= 0 .and. .not. EV%nu_streaming_approx) then
                    same = (EV2%has_nu_relativistic .eqv. EV%has_nu_relativistic) .and. &
                        all(EV2%nq(1:neig) == EV%nq(1:neig)) .and. &
                        all(EV2%lmaxnu_tau(1:neig) == EV%lmaxnu_tau(1:neig)) .and. &
                        all(EV2%MassiveNuApprox(1:neig) .eqv. EV%MassiveNuApprox(1:neig)) .and. &
                        all(EV2%nu_ix(1:neig) == EV%nu_ix(1:neig))
                    if (same .and. EV%has_nu_relativistic) same = EV2%nu_pert_ix == EV%nu_pert_ix .and. &
                        EV2%lmaxnu_pert == EV%lmaxnu_pert
                end if
                B%uniform = B%uniform .and. same
            end associate
        end do
    end associate
    do m = 1, batch_width
        B%G11(m, :) = B%lane(m)%G11
        B%G30(m, :) = B%lane(m)%G30
        call GetScalarSwitchTimes(B%lane(m), B%sw(m))
    end do

    end subroutine UpdateBatch

    subroutine PromoteTight(B, y)
    ! Give modes still tightly coupled the variables without tight coupling (zero above the photon dipole), as
    ! used by the modes that have ended tight coupling. They keep using the tight coupling equations (B%tight)
    ! until their own switch time, when ApplyScalarSwitch sets the higher photon moments as usual.
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar)
    real(dl) ylane(B%lane(1)%nvar), yout(B%lane(1)%nvar)
    type(EvolutionVars) EVout
    integer m

    do m = 1, batch_width
        if (B%lane(m)%TightCoupling) then
            EVout = B%lane(m)
            EVout%TightCoupling = .false.
            call SetupScalarArrayIndices(EVout)
            ylane = y(m, :)
            call CopyScalarVariableArray(ylane, yout, B%lane(m), EVout)
            y(m, :) = yout
            B%lane(m) = EVout
        end if
    end do

    end subroutine PromoteTight

    subroutine LaneView(B, y, m, EV, ylane)
    ! The state of mode m with the variables used when evolved alone (see PromoteTight)
    type(TEvolutionBatch) B
    real(dl), intent(in) :: y(batch_width, B%lane(1)%nvar)
    integer, intent(in) :: m
    type(EvolutionVars), intent(out) :: EV
    real(dl), intent(out) :: ylane(B%lane(1)%nvar)
    real(dl) yfull(B%lane(1)%nvar)

    EV = B%lane(m)
    yfull = y(m, :)
    if (B%tight(m) .and. .not. EV%TightCoupling) then
        EV%TightCoupling = .true.
        call SetupScalarArrayIndices(EV)
        call CopyScalarVariableArray(yfull, ylane, B%lane(m), EV)
    else
        ylane = yfull
    end if

    end subroutine LaneView

    subroutine ScalEvBatch(B, y, tau, tauend, tol1, ind, rk_settings, w, tau_limit)
    type(TEvolutionBatch) B
    type(RungeKuttaDP45Settings), intent(inout) :: rk_settings
    real(dl) w(batch_width*B%lane(1)%nvar, 9), y(batch_width*B%lane(1)%nvar), tol1, tau, tauend
    integer ind
    real(dl), intent(in), optional :: tau_limit

    ! Settings depend on the mode only through the key, and tight coupling (no dense output if any mode is
    ! tightly coupled)
    if (any(B%tight)) then
        call SetScalarRKSettings(B%lane(1), tau, ind, rk_settings)
    else
        call SetScalarRKSettings(B%lane(1), tau, ind, rk_settings, tau_limit)
    end if
    call RungeKuttaDP45(B, batch_width*maxval(B%lane(:)%ScalEqsToPropagate), derivs_batch, tau, y, tauend, tol1, &
        ind, rk_settings, batch_width*B%lane(1)%nvar, w)
    if (ind == -3) call ScalarEvolutionError

    end subroutine ScalEvBatch

    subroutine GaugeInterface_EvolveScalBatch(B, tau, y, tauend, tol1, ind, rk_settings, w)
    ! Batched GaugeInterface_EvolveScal: evolve from tau to tauend, making each mode's switches at its own time
    type(TEvolutionBatch) B
    type(RungeKuttaDP45Settings), intent(inout) :: rk_settings
    real(dl) w(batch_width*B%lane(1)%nvar, 9), y(batch_width, B%lane(1)%nvar), tol1, tau, tauend
    integer ind
    real(dl) smallTime, next_switch
    real(dl), allocatable :: ylane(:)
    integer m, ind_lane

    do
        next_switch = minval(B%sw(:)%next)
        if (next_switch >= tauend) exit
        smallTime = min(tau, 1/B%k_max)/100
        if (next_switch > tau + smallTime) then
            call ScalEvBatch(B, y, tau, next_switch, tol1, ind, rk_settings, w)
            if (global_error_flag /= 0) return
        end if
        allocate(ylane(B%lane(1)%nvar))
        do m = 1, batch_width
            if (B%sw(m)%next == next_switch) then
                ylane = y(m, :)
                ind_lane = ind
                call ApplyScalarSwitch(B%lane(m), ylane, tau, B%sw(m), ind_lane)
                if (ind_lane == 1) ind = 1
                y(m, :) = ylane
            end if
        end do
        deallocate(ylane)
        call UpdateBatch(B, y)
        ! Equations or variables changed, so any saved first-stage derivative is stale
        rk_settings%first_derivative_valid = .false.
        rk_settings%dense_valid = .false.
    end do

    if (B%lane(1)%tau_dense_limit > tauend) then
        call ScalEvBatch(B, y, tau, tauend, tol1, ind, rk_settings, w, &
            min(next_switch, B%lane(1)%tau_dense_limit, tauend + dense_output_intervals*(tauend - tau)))
    else
        call ScalEvBatch(B, y, tau, tauend, tol1, ind, rk_settings, w)
    end if

    end subroutine GaugeInterface_EvolveScalBatch

    subroutine derivs_lanes(B, neq, tau, ay, ayprime)
    ! Derivatives mode by mode with the scalar code, used when the modes have different variables
    type(TEvolutionBatch) B
    integer, intent(in) :: neq
    real(dl), intent(in) :: tau, ay(batch_width, neq)
    real(dl), intent(out) :: ayprime(batch_width, neq)
    real(dl) yfull(batch_width, B%lane(1)%nvar), ylane(B%lane(1)%nvar), yprime(B%lane(1)%nvar), &
        yprime_full(B%lane(1)%nvar)
    type(EvolutionVars) EV
    integer m, n

    yfull = 0
    yfull(:, 1:neq) = ay
    yprime = 0
    do m = 1, batch_width
        if (B%tight(m) .and. .not. B%lane(m)%TightCoupling) then
            call LaneView(B, yfull, m, EV, ylane)
            call derivs(EV, EV%ScalEqsToPropagate, tau, ylane, yprime)
            B%lane(m)%pig = EV%pig
            B%lane(m)%pigdot = EV%pigdot
            call CopyScalarVariableArray(yprime, yprime_full, EV, B%lane(m))
        else
            n = B%lane(m)%ScalEqsToPropagate
            call derivs(B%lane(m), n, tau, yfull(m, :), yprime_full)
            yprime_full(n + 1:) = 0
        end if
        ayprime(m, :) = yprime_full(1:neq)
    end do

    end subroutine derivs_lanes

    subroutine OutputBatch(B, y, j, tau, sources, num_custom_sources)
    ! Sources for the line of sight integration at time step j for each mode, sources(mode, source index)
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar)
    integer, intent(in) :: j, num_custom_sources
    real(dl), intent(in) :: tau
    real(dl), target :: sources(:, :)
    real(dl), allocatable :: ylane(:)
    type(EvolutionVars) EV
    integer m

    if (B%uniform .and. size(sources, 2) <= 3 .and. num_custom_sources == 0) then
        ! Standard CMB and lensing sources
        if (.not. allocated(B%yprime)) allocate(B%yprime(batch_width*B%lane(1)%nvar))
        B%OutputSources => sources
        call derivs_batch(B, batch_width*B%lane(1)%ScalEqsToPropagate, tau, y, B%yprime)
        nullify(B%OutputSources)
    else
        ! Anything else (redshift windows, custom sources, modes with different variables) mode by mode
        allocate(ylane(B%lane(1)%nvar))
        do m = 1, B%nmodes
            call LaneView(B, y, m, EV, ylane)
            call output(EV, ylane, j, tau, sources(m, :), num_custom_sources)
        end do
    end if

    end subroutine OutputBatch

    subroutine OutTransfBatch(B, y, tau, TransferData, itf)
    ! Matter transfer function outputs at redshift index itf (done for each mode with the scalar code)
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar)
    real(dl), intent(in) :: tau
    real, intent(inout) :: TransferData(:, :, :)
    integer, intent(in) :: itf
    real(dl) ylane(B%lane(1)%nvar)
    type(EvolutionVars) EV
    integer m

    do m = 1, B%nmodes
        call LaneView(B, y, m, EV, ylane)
        call outtransf(EV, ylane, tau, TransferData(:, B%lane(m)%q_ix, itf))
    end do

    end subroutine OutTransfBatch

    subroutine derivs_batch(B, n, tau, ay, ayprime)
    ! Time derivatives of the scalar perturbations for all modes of the batch: ay(m, i) is variable i of mode m.
    ! This follows derivs line by line for the supported case (flat, cosmological constant, no evolved
    ! recombination or 21cm variables). Quantities named as in derivs are arrays over the modes when they
    ! depend on k, scalars when they only depend on tau. The variable layout is that of B%lane(1).
    use constants, only: barssc0
    type(TEvolutionBatch) B
    integer n
    real(dl) tau
    real(dl) ay(batch_width, n/batch_width), ayprime(batch_width, n/batch_width)
    integer, parameter :: W = batch_width
    integer nu_i, l, i, ind, ind2, off_ix, ix
    ! Background, depending only on tau
    real(dl) a, a2, cs2, opacity, dopacity, grhob_t, grhoc_t, grhor_t, grhog_t, grhov_t, grhonu_t, gpres_nu
    real(dl) w_dark_energy_t, grho_matter, grho, gpres_noDE, gpres, adotoa, cothxor, photbar, pb43, adotdota
    real(dl) grhormass_t, rhonu, pnu, grhonu_i, gpnu_i, wnu_arr(max_nu), am, aq, q, v, pert_scale, wnu
    real(dl) G11_t(W), G30_t(W), resp, rhonu_t, pnu_t, rhonudot, aqdot, vdot
    ! Per mode
    real(dl), dimension(W) :: k, k2, etak, clxc, clxb, vb, dgrho_matter, dgq, clxnu, qnu, drhonu, fnu, tmp
    real(dl), dimension(W) :: z, dz, clxr, qr, pir, pig, clxg, qg, dgrho, sigma, clxcdot, clxbdot, clxgdot
    real(dl), dimension(W) :: delta_p_b, slip, dgs, sigmadot, qgdot, pigdot, vbdot, polter, E2, clxrdot, qrdot
    real(dl), dimension(W) :: pirdot, dgrho_nu_stream, octg, octgdot, dgpi, dgpi_diff, pidot_sum, pinu, pinudot
    real(dl), dimension(W) :: diff_rhopi, phi, phidot, polterdot, polterddot, ISW, monopole_source, doppler
    real(dl), dimension(W) :: quadrupole_source, psi2, psi2dot, pig_tc, pigdot_tc, vbdot_tc
    logical tight(W), any_tight, mixed
    real(dl) E(W, 2:3), Edot(W, 2:3)
    real(dl) ddopacity, visibility, dvisibility, ddvisibility, exptau, lenswindow, tau0, ang_dist

    if (.not. B%uniform) then
        call derivs_lanes(B, n/batch_width, tau, ay, ayprime)
        return
    end if

    associate(EV => B%lane(1), nu_q => State%NuPerturbations%nu_q, &
        nu_int_kernel => State%NuPerturbations%nu_int_kernel, nqmax => State%NuPerturbations%nqmax)

        k = B%k
        k2 = B%k2
        ! Modes using the tight coupling equations. If mixed, all have the variables without tight coupling,
        ! those of tight modes above the photon dipole being unused (see PromoteTight).
        tight = B%tight
        any_tight = any(tight)
        mixed = any_tight .and. .not. EV%TightCoupling

        ! Get background scale factor, sound speed and ionisation fraction.
        if (any_tight) then
            call EV%ThermoData%Values(tau, a, cs2, opacity, dopacity)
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
        grhov_t = State%grhov*a2
        w_dark_energy_t = -1_dl

        dgrho_matter = grhob_t*clxb + grhoc_t*clxc
        dgq = grhob_t*vb

        gpres_nu = 0
        grhonu_t = 0

        if (State%CP%Num_Nu_massive > 0) then
            ! as MassiveNuVars
            do nu_i = 1, CP%Nu_mass_eigenstates
                grhormass_t = State%grhormass(nu_i)/a**2
                call ThermalNuBackground%rho_P(a*State%nu_masses(nu_i), rhonu, pnu)
                if (EV%nu_streaming_approx) then
                    clxnu = 0
                    qnu = 0
                else if (EV%MassiveNuApprox(nu_i)) then
                    clxnu = ay(:, EV%nu_ix(nu_i))
                    qnu = ay(:, EV%nu_ix(nu_i) + 2)
                else
                    ! as Nu_Integrate_L01
                    drhonu = 0
                    fnu = 0
                    am = a*State%nu_masses(nu_i)
                    ind = EV%nu_ix(nu_i)
                    do i = 1, EV%nq(nu_i)
                        aq = am/nu_q(i)
                        drhonu = drhonu + nu_int_kernel(i)*ay(:, ind)*sqrt(1._dl + aq*aq)
                        fnu = fnu + nu_int_kernel(i)*ay(:, ind + 1)
                        ind = ind + EV%lmaxnu_tau(nu_i) + 1
                    end do
                    ind = EV%nu_pert_ix
                    do i = EV%nq(nu_i) + 1, nqmax
                        aq = am/nu_q(i)
                        pert_scale = (State%nu_masses(nu_i)/nu_q(i))**2/2
                        tmp = nu_int_kernel(i)*(ay(:, EV%r_ix) + pert_scale*ay(:, ind))
                        drhonu = drhonu + tmp*sqrt(1._dl + aq*aq)
                        fnu = fnu + nu_int_kernel(i)*(ay(:, EV%r_ix + 1) + pert_scale*ay(:, ind + 1))
                    end do
                    qnu = fnu/rhonu
                    clxnu = drhonu/rhonu
                end if
                grhonu_i = grhormass_t*rhonu
                gpnu_i = grhormass_t*pnu
                grhonu_t = grhonu_t + grhonu_i
                gpres_nu = gpres_nu + gpnu_i
                dgrho_matter = dgrho_matter + grhonu_i*clxnu
                dgq = dgq + grhonu_i*qnu
                wnu_arr(nu_i) = pnu/rhonu
            end do
        end if

        grho_matter = grhonu_t + grhob_t + grhoc_t
        grho = grho_matter + grhor_t + grhog_t + grhov_t
        gpres_noDE = gpres_nu + (grhor_t + grhog_t)/3

        adotoa = sqrt(grho/3)
        cothxor = 1._dl/tau

        if (EV%nu_streaming_approx) then
            z = (0.5_dl*dgrho_matter/k + etak)/adotoa
            dgrho_nu_stream = 0
            do nu_i = 1, CP%Nu_mass_eigenstates
                call ThermalNuBackground%rho_P(a*State%nu_masses(nu_i), rhonu_t, pnu_t)
                resp = nu_stream_response(a*State%nu_masses(nu_i), rhonu_t)
                tmp = resp/(1 + nu_stream_lag*sqrt(resp*(grhob_t + grhoc_t)/(2*k2)))**2
                B%clxnu_stream(:, nu_i) = tmp*dgrho_matter/(2*k2) + 3*adotoa*(1 + wnu_arr(nu_i))*z/k
                B%qnu_stream(:, nu_i) = -(1 + wnu_arr(nu_i))*z
                grhonu_i = State%grhormass(nu_i)/a2*rhonu_t
                dgrho_nu_stream = dgrho_nu_stream + grhonu_i*B%clxnu_stream(:, nu_i)
                dgq = dgq + grhonu_i*B%qnu_stream(:, nu_i)
            end do
            dgrho_matter = dgrho_matter + dgrho_nu_stream
        end if

        dgrho = dgrho_matter

        if (EV%no_nu_multpoles) then
            z = (0.5_dl*dgrho/k + etak)/adotoa
            dz = -adotoa*z - 0.5_dl*dgrho/k
            clxr = -4*dz/k
            qr = -4._dl/3*z
            pir = 0
        else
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
            clxg = ay(:, EV%g_ix)
            qg = ay(:, EV%g_ix + 1)
            if (.not. EV%TightCoupling) pig = ay(:, EV%g_ix + 2)
        end if

        dgrho = dgrho + grhog_t*clxg + grhor_t*clxr
        dgq = dgq + grhog_t*qg + grhor_t*qr

        photbar = grhog_t/grhob_t
        pb43 = 4._dl/3*photbar

        z = (0.5_dl*dgrho/k + etak)/adotoa
        sigma = (z + 1.5_dl*dgq/k2)
        ayprime(:, ix_etak) = 0.5_dl*dgq

        clxcdot = -k*z
        ayprime(:, ix_clxc) = clxcdot
        clxbdot = -k*(z + vb)
        ayprime(:, ix_clxb) = clxbdot
        clxgdot = -k*(4._dl/3._dl*z + qg)

        delta_p_b = cs2*clxb

        if (any_tight) then
            gpres = gpres_noDE + w_dark_energy_t*grhov_t
            adotdota = (adotoa*adotoa - gpres)/2

            pig_tc = 32._dl/45/opacity*k*(sigma + vb)

            slip = -(2*adotoa/(1 + pb43) + dopacity/opacity)*(vb - 3._dl/4*qg) &
                + (-adotdota*vb - k/2*adotoa*clxg + k*(cs2*clxbdot - clxgdot/4))/(opacity*(1 + pb43))

            pigdot_tc = 0
            if (second_order_tightcoupling) then
                dgs = grhog_t*pig_tc + grhor_t*pir
                sigmadot = -2*adotoa*sigma - dgs/k + etak
                qgdot = k*(clxg/4._dl - pig_tc/2._dl) + opacity*slip
                pig_tc = 32._dl/45/opacity*k*(sigma + 3._dl*qg/4._dl)*(1 + (dopacity*11._dl/6._dl/opacity**2)) &
                    + (32._dl/45._dl/opacity**2)*k*(sigmadot + 3._dl*qgdot/4._dl)*(-11._dl/6._dl)
                pigdot_tc = -(32._dl/45._dl)*(dopacity/opacity**2)*k*(sigma + 3._dl*qg/4._dl)*(1 + &
                    dopacity*11._dl/6._dl/opacity**2) &
                    + (32._dl/45._dl/opacity)*k*(sigmadot + 3._dl*qgdot/4._dl)*(1 + (11._dl/6._dl) &
                    *(dopacity/opacity**2))
                B%lane(:)%pigdot = pigdot_tc
            end if

            vbdot_tc = (-adotoa*vb + cs2*k*clxb + k/4*pb43*(clxg - 2*EV%Kf(1)*pig_tc))/(1 + pb43)
            vbdot_tc = vbdot_tc + pb43/(1 + pb43)*slip
            B%lane(:)%pig = pig_tc
        end if
        if (EV%TightCoupling) then
            pig = pig_tc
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
                + B%denlk(:, 1)*clxg - B%denlk2(:, 1)*pig
            ayprime(:, EV%g_ix + 1) = qgdot

            if (.not. EV%TightCoupling) then
                E2 = ay(:, EV%polind + 2)
                polter = pig/10 + 9._dl/15*E2
                ix = EV%g_ix + 2
                pigdot = B%denlk(:, 2)*qg - B%denlk2(:, 2)*ay(:, ix + 1) - opacity*(pig - polter) &
                    + 8._dl/15._dl*k*sigma
                ayprime(:, ix) = pigdot
                ix = EV%g_ix
                do l = 3, EV%lmaxg - 1
                    ayprime(:, ix + l) = (B%denlk(:, l)*ay(:, ix + l - 1) - B%denlk2(:, l)*ay(:, ix + l + 1)) &
                        - opacity*ay(:, ix + l)
                end do
                ix = EV%g_ix + EV%lmaxg
                ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxg + 1)*cothxor*ay(:, ix) - opacity*ay(:, ix)
                ! Polarization
                ix = EV%polind + 2
                ayprime(:, ix) = -opacity*(ay(:, ix) - polter) - k/3._dl*EV%Kf(2)*ay(:, ix + 1)
                ix = EV%polind
                do l = 3, EV%lmaxgpol - 1
                    ayprime(:, ix + l) = -opacity*ay(:, ix + l) &
                        + (B%denlk(:, l)*ay(:, ix + l - 1) - B%polfack(:, l)*ay(:, ix + l + 1))
                end do
                ix = EV%polind + EV%lmaxgpol
                ayprime(:, ix) = -opacity*ay(:, ix) + &
                    k*EV%poltruncfac*ay(:, ix - 1) - (EV%lmaxgpol + 3)*cothxor*ay(:, ix)
                if (mixed) then
                    ! tightly coupled modes: photon variables above the dipole unused
                    do ix = EV%g_ix + 2, EV%g_ix + EV%lmaxg
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                    do ix = EV%polind + 2, EV%polind + EV%lmaxgpol
                        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)
                    end do
                    pigdot = merge(pigdot_tc, pigdot, tight)
                end if
            else
                pigdot = pigdot_tc
            end if
        end if

        if (.not. EV%no_nu_multpoles) then
            ! Massless neutrino equations of motion.
            clxrdot = -k*(4._dl/3._dl*z + qr)
            ayprime(:, EV%r_ix) = clxrdot
            qrdot = B%denlk(:, 1)*clxr - B%denlk2(:, 1)*pir
            ayprime(:, EV%r_ix + 1) = qrdot
            if (EV%high_ktau_neutrino_approx) then
                pirdot = -3*pir*cothxor - clxrdot
                ayprime(:, EV%r_ix + 2) = pirdot
            else
                ix = EV%r_ix + 2
                pirdot = B%denlk(:, 2)*qr - B%denlk2(:, 2)*ay(:, ix + 1) + 8._dl/15._dl*k*sigma
                ayprime(:, ix) = pirdot
                ix = EV%r_ix
                do l = 3, EV%lmaxnr - 1
                    ayprime(:, ix + l) = (B%denlk(:, l)*ay(:, ix + l - 1) - B%denlk2(:, l)*ay(:, ix + l + 1))
                end do
                ix = EV%r_ix + EV%lmaxnr
                ayprime(:, ix) = k*ay(:, ix - 1) - (EV%lmaxnr + 1)*cothxor*ay(:, ix)
            end if
        end if

        ! Massive neutrino equations of motion.
        if (State%CP%Num_Nu_massive > 0 .and. .not. EV%nu_streaming_approx) then
            do nu_i = 1, CP%Nu_mass_eigenstates
                if (EV%MassiveNuApprox(nu_i)) then
                    G11_t = B%G11(:, nu_i)/a/a2
                    G30_t = B%G30(:, nu_i)/a/a2
                    off_ix = EV%nu_ix(nu_i)
                    wnu = wnu_arr(nu_i)
                    ayprime(:, off_ix) = -k*z*(wnu + 1) + 3*adotoa*(wnu*ay(:, off_ix) - ay(:, off_ix + 1)) &
                        - k*ay(:, off_ix + 2)
                    ayprime(:, off_ix + 1) = (3*wnu - 2)*adotoa*ay(:, off_ix + 1) - 5._dl/3*k*z*wnu - k/3*G11_t
                    ayprime(:, off_ix + 2) = (3*wnu - 1)*adotoa*ay(:, off_ix + 2) - &
                        k*(2._dl/3*EV%Kf(1)*ay(:, off_ix + 3) - ay(:, off_ix + 1))
                    ayprime(:, off_ix + 3) = (3*wnu - 2)*adotoa*ay(:, off_ix + 3) + 2*wnu*k*sigma &
                        - k/5*(3*EV%Kf(2)*G30_t - 2*G11_t)
                else
                    ind = EV%nu_ix(nu_i)
                    do i = 1, EV%nq(nu_i)
                        q = nu_q(i)
                        aq = a*State%nu_masses(nu_i)/q
                        v = 1._dl/sqrt(1._dl + aq*aq)

                        ayprime(:, ind) = -k*(4._dl/3._dl*z + v*ay(:, ind + 1))
                        ind = ind + 1
                        ayprime(:, ind) = v*(B%denlk(:, 1)*ay(:, ind - 1) - B%denlk2(:, 1)*ay(:, ind + 1))
                        ind = ind + 1
                        if (EV%lmaxnu_tau(nu_i) == 2) then
                            ayprime(:, ind) = -ayprime(:, ind - 2) - 3*cothxor*ay(:, ind)
                        else
                            ayprime(:, ind) = v*(B%denlk(:, 2)*ay(:, ind - 1) - B%denlk2(:, 2)*ay(:, ind + 1)) &
                                + k*8._dl/15._dl*sigma
                            ind = ind - 2
                            do l = 3, EV%lmaxnu_tau(nu_i) - 1
                                ayprime(:, ind + l) = &
                                    v*(B%denlk(:, l)*ay(:, ind + l - 1) - B%denlk2(:, l)*ay(:, ind + l + 1))
                            end do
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
                    ayprime(:, ind) = -a2*(B%denlk(:, l)*ay(:, ind2 - 1) - B%denlk2(:, l)*ay(:, ind2 + 1)) &
                        + (B%denlk(:, l)*ay(:, ind - 1) - B%denlk2(:, l)*ay(:, ind + 1))
                end do
                ind = ind + 1
                ind2 = ind2 + 1
                ayprime(:, ind) = k*(ay(:, ind - 1) - a2*ay(:, ind2 - 1)) - (EV%lmaxnu_pert + 1)*cothxor*ay(:, ind)
            end if
        end if

        if (associated(B%OutputSources)) then
            if (EV%TightCoupling .or. EV%no_phot_multpoles) then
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
                if (EV%TightCoupling) then
                    octg = (3._dl/7._dl)*pig*(k/opacity)
                    E(:, 2) = pig/4 + pigdot*(1._dl/opacity)*(-5._dl/8._dl)
                    E(:, 3) = (3._dl/7._dl)*(k/opacity)*E(:, 2)
                    Edot(:, 2) = (pigdot/4._dl)*(1 + (5._dl/2._dl)*(dopacity/opacity**2))
                    octgdot = 0
                else
                    octg = ay(:, EV%g_ix + 3)
                    octgdot = ayprime(:, EV%g_ix + 3)
                    if (mixed) then
                        octg = merge((3._dl/7._dl)*pig*(k/opacity), octg, tight)
                        E(:, 2) = merge(pig/4 + pigdot*(1._dl/opacity)*(-5._dl/8._dl), E(:, 2), tight)
                        E(:, 3) = merge((3._dl/7._dl)*(k/opacity)*E(:, 2), E(:, 3), tight)
                        Edot(:, 2) = merge((pigdot/4._dl)*(1 + (5._dl/2._dl)*(dopacity/opacity**2)), &
                            Edot(:, 2), tight)
                        Edot(:, 3) = merge(0._dl, Edot(:, 3), tight)
                    end if
                end if
            end if

            dgpi = grhor_t*pir + grhog_t*pig
            dgpi_diff = 0
            pidot_sum = grhog_t*pigdot + grhor_t*pirdot
            if (State%CP%Num_Nu_massive /= 0) then
                ! as MassiveNuVarsOut
                do nu_i = 1, CP%Nu_mass_eigenstates
                    grhormass_t = State%grhormass(nu_i)/a**2
                    call ThermalNuBackground%rho_P(a*State%nu_masses(nu_i), rhonu, pnu)
                    if (EV%nu_streaming_approx) then
                        pinu = 0
                        pinudot = 0
                    else if (EV%MassiveNuApprox(nu_i)) then
                        pinu = ay(:, EV%nu_ix(nu_i) + 3)
                        pinudot = ayprime(:, EV%nu_ix(nu_i) + 3)
                    else
                        ! as Nu_Integrate_L012 for pinu and Nu_pinudot
                        am = a*State%nu_masses(nu_i)
                        pinu = 0
                        pinudot = 0
                        ind = EV%nu_ix(nu_i) + 2
                        do i = 1, EV%nq(nu_i)
                            q = nu_q(i)
                            aq = am/q
                            aqdot = aq*adotoa
                            v = 1._dl/sqrt(1._dl + aq*aq)
                            vdot = -aq*aqdot/(1._dl + aq*aq)**1.5d0
                            pinu = pinu + nu_int_kernel(i)*ay(:, ind)*v
                            pinudot = pinudot + nu_int_kernel(i)*(ayprime(:, ind)*v + ay(:, ind)*vdot)
                            ind = ind + EV%lmaxnu_tau(nu_i) + 1
                        end do
                        ind = EV%nu_pert_ix + 2
                        do i = EV%nq(nu_i) + 1, nqmax
                            q = nu_q(i)
                            aq = am/q
                            aqdot = aq*adotoa
                            pert_scale = (State%nu_masses(nu_i)/q)**2/2
                            v = 1._dl/sqrt(1._dl + aq*aq)
                            vdot = -aq*aqdot/(1._dl + aq*aq)**1.5d0
                            psi2dot = ayprime(:, EV%r_ix + 2) + pert_scale*ayprime(:, ind)
                            psi2 = ay(:, EV%r_ix + 2) + pert_scale*ay(:, ind)
                            pinu = pinu + nu_int_kernel(i)*psi2*v
                            pinudot = pinudot + nu_int_kernel(i)*(psi2dot*v + psi2*vdot)
                        end do
                        pinu = pinu/rhonu
                        rhonudot = ThermalNuBackground%drho(a*State%nu_masses(nu_i), adotoa)
                        pinudot = pinudot/rhonu - rhonudot/rhonu*pinu
                    end if
                    grhonu_i = grhormass_t*rhonu
                    gpnu_i = grhormass_t*pnu
                    dgpi = dgpi + grhonu_i*pinu
                    dgpi_diff = dgpi_diff + pinu*(3*gpnu_i - grhonu_i)
                    pidot_sum = pidot_sum + grhonu_i*pinudot
                end do
            end if
            gpres = gpres_noDE + w_dark_energy_t*grhov_t
            ! (no dark energy term for a cosmological constant)
            diff_rhopi = pidot_sum - (4*dgpi + dgpi_diff)*adotoa
            phi = -((dgrho + 3*dgq*adotoa/k)/EV%Kf(1) + dgpi)/(2*k2)

            B%OutputSources = 0
            call EV%ThermoData%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
                visibility, dvisibility, ddvisibility, exptau, lenswindow)

            tau0 = State%tau0
            phidot = (1.0d0/2.0d0)*(adotoa*(-dgpi - 2*k2*phi) + dgq*k - &
                diff_rhopi + k*sigma*(gpres + grho))/k2
            sigmadot = -adotoa*sigma - 1.0d0/2.0d0*dgpi/k + k*phi
            polter = pig/10 + 9._dl/15*E(:, 2)
            polterdot = (1.0d0/10.0d0)*pigdot + (3.0d0/5.0d0)*Edot(:, 2)
            polterddot = -2.0d0/25.0d0*adotoa*dgq/(k*EV%Kf(1)) - 4.0d0/75.0d0*adotoa* &
                k*sigma - 4.0d0/75.0d0*dgpi - 2.0d0/75.0d0*dgrho/EV%Kf(1) - 3.0d0/ &
                50.0d0*k*octgdot*EV%Kf(2) + (1.0d0/25.0d0)*k*qgdot - 1.0d0/5.0d0 &
                *k*EV%Kf(2)*Edot(:, 3) + (-1.0d0/10.0d0*pig + (7.0d0/10.0d0)* &
                polter - 3.0d0/5.0d0*E(:, 2))*dopacity + (-1.0d0/10.0d0*pigdot &
                + (7.0d0/10.0d0)*polterdot - 3.0d0/5.0d0*Edot(:, 2))*opacity

            ISW = 2*phidot*exptau
            monopole_source = (-etak/(k*EV%Kf(1)) + 2*phi + clxg/4)*visibility
            doppler = ((sigma + vb)*dvisibility + (sigmadot + vbdot)*visibility)/k
            quadrupole_source = (5.0d0/8.0d0)*(3*polter*ddvisibility + 6*polterdot*dvisibility &
                + (k**2*polter + 3*polterddot)*visibility)/k**2

            B%OutputSources(:, 1) = ISW + doppler + monopole_source + quadrupole_source
            ang_dist = f_K(tau0 - tau)
            if (tau < tau0) then
                B%OutputSources(:, 2) = visibility*polter*(15._dl/8._dl)/(ang_dist**2*k2)
            end if
            if (size(B%OutputSources, 2) > 2) then
                if (tau > State%tau_maxvis .and. tau0 - tau > 0.1_dl) then
                    B%OutputSources(:, 3) = -2*phi*f_K(tau - State%tau_maxvis)/(f_K(tau0 - State%tau_maxvis)*ang_dist)
                end if
            end if
        end if
    end associate

    end subroutine derivs_batch

    subroutine TestBatchedEvolution(q, taus, ntau, src_batch, src_scalar)
    ! Testing: evolve the modes q(1:batch_width) (increasing, with equal ScalarBatchKey keys) as a batch and one
    ! by one as in CalcScalarSources, returning the CMB sources at each of taus.
    real(dl), intent(in) :: q(batch_width)
    integer, intent(in) :: ntau
    real(dl), intent(in) :: taus(ntau)
    real(dl), intent(out) :: src_batch(batch_width, 3, ntau), src_scalar(batch_width, 3, ntau)
    type(TEvolutionBatch), allocatable :: B
    type(EvolutionVars) EV
    type(RungeKuttaDP45Settings) :: rk_settings
    real(dl), allocatable :: y(:, :), w(:, :), ylane(:), wlane(:, :)
    real(dl) tau, tol1, taustart
    real(dl), target :: src(batch_width, 3)
    integer m, it, ind

    allocate(B)
    call TestBatchSetup(B, q, taus, y, w, taustart)
    if (global_error_flag /= 0) return
    tol1 = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
    B%lane(:)%tau_dense_limit = taus(ntau)
    tau = taustart
    ind = 1
    do it = 1, ntau
        call GaugeInterface_EvolveScalBatch(B, tau, y, taus(it), tol1, ind, rk_settings, w)
        if (global_error_flag /= 0) return
        call OutputBatch(B, y, 1, tau, src, 0)
        src_batch(:, :, it) = src
    end do

    do m = 1, batch_width
        call TestModeEV(EV, q(m), m)
        call GetNumEqns(EV)
        allocate(ylane(EV%nvar), wlane(EV%nvar, 9))
        ylane = 0
        wlane = 0
        tau = TestTauStart(q(m))
        call initial(EV, ylane, tau)
        EV%tau_dense_limit = taus(ntau)
        ind = 1
        do it = 1, ntau
            call GaugeInterface_EvolveScal(EV, tau, ylane, taus(it), tol1, ind, rk_settings, wlane)
            if (global_error_flag /= 0) return
            call output(EV, ylane, 1, tau, src_scalar(m, :, it), 0)
        end do
        deallocate(ylane, wlane)
    end do

    end subroutine TestBatchedEvolution

    subroutine TestBatchedDerivs(q, taus, ntau, err_derivs, err_sources, regimes)
    ! Testing: check derivs_batch against derivs (and the batched sources against output) for the modes
    ! q(1:batch_width) (increasing, with equal ScalarBatchKey keys), on the states found by batched evolution to
    ! each of taus. err_derivs, err_sources: max over modes of max_i |batched - scalar| / max_i |scalar|.
    ! regimes(:, i) records which approximations were in use at taus(i) (regimes(1,i)=0 if not uniform)
    real(dl), intent(in) :: q(batch_width)
    integer, intent(in) :: ntau
    real(dl), intent(in) :: taus(ntau)
    real(dl), intent(out) :: err_derivs(ntau), err_sources(ntau)
    integer, intent(out) :: regimes(test_num_regimes, ntau)
    type(TEvolutionBatch), allocatable :: B
    type(RungeKuttaDP45Settings) :: rk_settings
    real(dl), allocatable :: y(:, :), w(:, :), yprime(:, :), ylane(:), yprime_lane(:), yprime_full(:), &
        yprime_view(:)
    real(dl) tau, src_lane(3)
    real(dl), target :: src(batch_width, 3)
    type(EvolutionVars) EV
    integer m, it, ind, neq

    allocate(B)
    call TestBatchSetup(B, q, taus, y, w, tau)
    if (global_error_flag /= 0) return
    allocate(ylane(B%lane(1)%nvar), yprime_lane(B%lane(1)%nvar), yprime(batch_width, B%lane(1)%nvar), &
        yprime_full(B%lane(1)%nvar), yprime_view(B%lane(1)%nvar))
    B%lane(:)%tau_dense_limit = 0
    ind = 1
    do it = 1, ntau
        call GaugeInterface_EvolveScalBatch(B, tau, y, taus(it), base_tol, ind, rk_settings, w)
        if (global_error_flag /= 0) return
        neq = maxval(B%lane(:)%ScalEqsToPropagate)
        yprime = 0
        src = 0
        B%OutputSources => src
        call derivs_batch(B, batch_width*neq, tau, y, yprime)
        nullify(B%OutputSources)
        if (.not. B%uniform) call OutputBatch(B, y, 1, tau, src, 0)
        err_derivs(it) = 0
        err_sources(it) = 0
        do m = 1, batch_width
            ! derivatives of the mode evolved alone, and the batched ones in its variables
            call LaneView(B, y, m, EV, ylane)
            yprime_lane = 0
            neq = EV%ScalEqsToPropagate
            call derivs(EV, neq, tau, ylane, yprime_lane)
            yprime_full = yprime(m, :)
            call CopyScalarVariableArray(yprime_full, yprime_view, B%lane(m), EV)
            err_derivs(it) = max(err_derivs(it), &
                maxval(abs(yprime_view(1:neq) - yprime_lane(1:neq)))/maxval(abs(yprime_lane(1:neq))))
            call output(EV, ylane, 1, tau, src_lane, 0)
            err_sources(it) = max(err_sources(it), maxval(abs(src(m, :) - src_lane))/maxval(abs(src_lane)))
        end do
        associate(EV1 => B%lane(1))
            regimes(:, it) = merge(1, 0, [B%uniform, any(B%tight), any(B%tight) .and. .not. EV1%TightCoupling, &
                EV1%high_ktau_neutrino_approx, EV1%no_nu_multpoles, EV1%no_phot_multpoles, &
                EV1%nu_streaming_approx, any(EV1%MassiveNuApprox(1:CP%Nu_mass_eigenstates)), &
                EV1%has_nu_relativistic, all(EV1%nu_nonrelativistic(1:CP%Nu_mass_eigenstates))])
        end associate
    end do

    end subroutine TestBatchedDerivs

    subroutine TestBatchSetup(B, q, taus, y, w, taustart)
    type(TEvolutionBatch) B
    real(dl), intent(in) :: q(batch_width), taus(:)
    real(dl), allocatable, intent(out) :: y(:, :), w(:, :)
    real(dl), intent(out) :: taustart
    integer m, key(batch_key_size), key1(batch_key_size)
    real(dl) cost

    if (any(taus(2:) <= taus(:size(taus) - 1)) .or. taus(size(taus)) >= State%tau0) then
        call GlobalError('Batched evolution test: taus must increase and be < tau0', error_unsupported_params)
        return
    end if
    taustart = huge(1._dl)
    do m = 1, batch_width
        call TestModeEV(B%lane(m), q(m), m)
        call ScalarBatchKey(B%lane(m), TestTauStart(q(m)), key, cost)
        if (m == 1) key1 = key
        if (any(key /= key1) .or. key(1) /= 1 .or. q(m) < q(max(1, m - 1))) then
            call GlobalError('Batched evolution test: modes cannot be batched', error_unsupported_params)
            return
        end if
        call GetNumEqns(B%lane(m))
        taustart = min(taustart, TestTauStart(q(m)))
    end do
    B%nmodes = batch_width
    allocate(y(batch_width, B%lane(1)%nvar), w(batch_width*B%lane(1)%nvar, 9))
    y = 0
    w = 0
    call InitialBatch(B, y, taustart)

    end subroutine TestBatchSetup

    subroutine TestModeEV(EV, q, q_ix)
    type(EvolutionVars) EV
    real(dl), intent(in) :: q
    integer, intent(in) :: q_ix

    EV%q = q
    EV%q2 = q**2
    EV%q_ix = q_ix
    EV%TransferOnly = .false.
    EV%ThermoData => State%ThermoData

    end subroutine TestModeEV

    real(dl) function TestTauStart(q)
    ! As GetTauStart in cmbmain, flat case, but not before the start of the thermal history tables
    real(dl), intent(in) :: q

    TestTauStart = min(0.001_dl/q, 0.1_dl)
    if (CP%Num_Nu_massive > 0) TestTauStart = min(TestTauStart, &
        1.d-3/maxval(State%nu_masses(1:CP%Nu_mass_eigenstates))/State%adotrad)
    TestTauStart = max(TestTauStart, State%ThermoData%tauminn*1.1_dl)

    end function TestTauStart

    end module GaugeInterfaceBatch
