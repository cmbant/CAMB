    module GaugeInterfaceBatch
    ! Scalar perturbation evolution for batches of batch_width neighbouring k modes at once.
    !
    ! The modes of a batch are evolved in lockstep by the RungeKutta75 integrator acting on the
    ! combined state y(batch_width, nvar) (mode index first), so steps and error control are shared (the error
    ! norm is the maximum over all modes). derivs_batch evaluates the derivatives of all modes together: background
    ! and thermal history quantities depend only on tau and are computed once, and the per-mode arithmetic is on
    ! arrays over the batch that the compiler vectorizes.
    !
    ! Each mode keeps the variables, approximations and switch times it has when evolved alone (except for two switches
    ! that have little effect and are made together, see InitialBatch): switches are made mode by mode with the
    ! scalar code (GetScalarSwitchTimes, ApplyScalarSwitch) at each mode's own time (results are sensitive at the
    ! 1e-4 level to e.g. the tight coupling and k*tau switch times). Between the first and last mode of a batch
    ! making a switch the modes have different variables, and derivatives
    ! are calculated mode by mode by derivs (as single-mode evolution, but in lockstep). ScalarBatchKey groups
    ! modes with the same equations at the start, so the modes are usually uniform and derivs_batch is used.
    !
    ! derivs_batch and the single-mode derivs (equations.f90) use the same source for the equations,
    ! equations_scalar.f90, included with the number of modes W = batch_width and W = 1 respectively. Batches are
    ! used for all models with a cosmological constant or a dark energy class that supports them
    ! (SupportsBatchedEvolution), including evolved recombination and 21cm perturbations.
    ! camb/tests/batched_evolution_test.py checks the two agree on states from real evolutions in each regime.
    use precision
    use config
    use results
    use MassiveNu
    use GaugeInterface
    use RungeKutta75Module, only: TRungeKutta75, rk75_nwork
    implicit none
    private

    ! Number of modes in a batch. 4 fills a 256-bit SIMD register with double precision.
    integer, parameter, public :: batch_width = 4
    ! Largest ratio of k values in a batch (steps are shared, so are limited by the largest k)
    real(dl), parameter, public :: batch_max_k_ratio = 1.3_dl
    ! A mode is not batched if a batch of modes like it would be more than this fraction of the total
    ! estimated work, to keep load balance between threads (the result must not depend on thread number)
    real(dl), parameter, public :: batch_max_work_fraction = 0.16_dl
    ! Modes in a batch change to the massive neutrino fluid at the same time if all k (in 1/Mpc) are greater than this
    real(dl), parameter :: shared_nu_fluid_min_k = 0.2_dl
    ! Number of integers in the key returned by ScalarBatchKey
    integer, parameter, public :: batch_key_size = 8 + 5*max_nu
    ! Number of regime flags returned by TestBatchedDerivs
    integer, parameter, public :: test_num_regimes = 10

    type, public :: TEvolutionBatch
        ! Number of distinct modes; lanes nmodes+1:batch_width repeat the last mode (results discarded).
        ! If 1, lane(1) is evolved on its own by the single-mode routines, with y(1:nvar) its variables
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
        real(dl) :: k(batch_width), k2(batch_width)
        ! Hierarchy coefficients EV%denlk etc. of each mode, mode index first
        real(dl) :: denlk(batch_width, max_l_evolve), denlk2(batch_width, max_l_evolve), &
            polfack(batch_width, max_l_evolve), Kf(batch_width, max_l_evolve)
        ! Tight coupling photon anisotropic stress and derivative from the last derivatives (EV%pig, EV%pigdot
        ! of each mode, copied to the mode at its switches)
        real(dl) :: pig(batch_width), pigdot(batch_width)
        ! If associated, derivs_batch also calculates the CMB sources (mode index first)
        real(dl), pointer :: OutputSources(:, :) => null()
        real(dl), pointer :: CustomSources(:, :) => null()
        ! Workspace for derivatives when calculating sources
        real(dl), allocatable :: yprime(:)

        ! Lockstep evolution of displaced models (equations_derivs.f90). The state is then
        ! y(batch_width, nvar, 0:np), y(:, :, 0) being that of the base model. The base batch determines the steps
        ! and approximations; displaced(p) evaluates the equations for displaced model p, with the same
        ! variables, approximations and switches. It has lockstep set and np = 0.
        integer :: np = 0
        logical :: lockstep = .false. ! also for nmodes = 1, evaluate all lanes with derivs_batch
        type(TEvolutionBatch), pointer :: displaced(:) => null()
        class(CAMBdata), pointer :: model => null() ! of a displaced(p) batch
        ! Displaced model batches are evolved at this multiple of the base wavenumbers
        real(dl) :: k_scale = 1
        ! Time up to which the perturbations of a displaced model evolve exactly as the base's
        real(dl) :: same_until = 0
        logical :: ExpandSlip(batch_width) = .false. ! the base model's choices, see EvolutionVars
    end type TEvolutionBatch

    public BatchedEvolutionSupported, ScalarBatchKey, MakeScalarBatches, InitialBatch, &
        GaugeInterface_EvolveScalBatch, OutputBatch, OutTransfBatch, derivs_batch, derivs_batch_shared, &
        TestBatchedDerivs, LaneView

    contains

    function BatchedEvolutionSupported() result(OK)
    ! Whether the current model can use batched evolution: derivs_batch has the equations for flat and non-flat
    ! models, evolved recombination and 21cm perturbations, and dark energy classes that support it
    ! (SupportsBatchedEvolution, true for CAMB's classes; their perturbations are evaluated by
    ! PerturbedStressEnergyModes and PerturbationEvolveModes).
    ! In closed models, modes with hierarchies stopping at l=2 are not batched (ScalarBatchKey).
    ! (Tensor and vector Cls are computed in separate passes with WantScalars false, so they are never batched; the
    ! scalar pass of a run with tensors is batched like any other scalar run.)
    logical OK

    OK = batched_k_evolution .and. CP%WantScalars .and. &
        (CP%DarkEnergy%is_cosmological_constant .or. CP%DarkEnergy%SupportsBatchedEvolution())

    end function BatchedEvolutionSupported

    subroutine ScalarBatchKey(EV, tau, key, cost)
    ! Integers that determine the equations and approximation choices of a mode: modes are only batched if their
    ! keys are equal. Calls GetNumEqns and initial (EV%q, q2, TransferOnly and ThermoData must be set).
    ! The key must include everything shared by the batch (the array size nvar, step size settings; the hierarchy
    ! lengths, which also fix the dark energy variable index w_ix, and in closed models depend on nu = q R).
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
    ! Layout. Closed-model hierarchies stopping at l=2 (the lowest few modes) are left to the single-mode code
    supported = BatchedEvolutionSupported() .and. EV%lmaxg > 2 .and. EV%lmaxgpol > 2 .and. EV%lmaxnr > 2
    key(1) = merge(1, 0, supported)
    key(2) = EV%lmaxg
    key(3) = EV%lmaxgpol
    key(4) = merge(1, -1, EV%tail_nu > 0)*EV%lmaxnr
    key(5) = EV%lmaxnu
    key(6) = EV%nvar
    ! Step size limit in SetScalarRKSettings
    key(7) = merge(1, 0, EV%q < small_step_max_q)
    ! Late photon hierarchy truncation only above some k, and radiation not evolved after damping
    call GetScalarSwitchTimes(EV, sw)
    key(8) = merge(1, 0, sw%no_phot_multpoles < sw%noSwitch) + merge(2, 0, EV%DampedTime < State%tau0)
    if (CP%Num_Nu_massive /= 0) then
        ix = 8
        do nu_i = 1, CP%Nu_mass_eigenstates
            key(ix + 1) = EV%nq(nu_i)
            ! light eigenstates become a fluid only above some k
            key(ix + 2) = merge(1, 0, EV%NuFluidTime(nu_i) < State%tau0)
            ! massive neutrino hierarchy lmax in each regime
            key(ix + 3) = merge(1, -1, EV%tail_nu_tau(nu_i) > 0)*EV%lmaxnu_tau(nu_i)
            EVs = EV
            EVs%nu_nonrelativistic(nu_i) = .true.
            call SetupScalarArrayIndices(EVs)
            key(ix + 4) = merge(1, -1, EVs%tail_nu_tau(nu_i) > 0)*EVs%lmaxnu_tau(nu_i)
            EVs = EV
            EVs%high_ktau_neutrino_approx = .true.
            call SetupScalarArrayIndices(EVs)
            key(ix + 5) = merge(1, -1, EVs%tail_nu_tau(nu_i) > 0)*EVs%lmaxnu_tau(nu_i)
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
    type(TEvolutionBatch), target :: B
    real(dl), intent(in) :: tau
    real(dl) y(batch_width, B%lane(1)%nvar, 0:B%np)
    real(dl) ylane(B%lane(1)%nvar)
    type(EvolutionVars) EV
    integer m, p, lmax, nu_i

    if (B%nmodes == 1 .and. .not. B%lockstep) then
        call initial(B%lane(1), y, tau)
        return
    end if
    do m = 1, batch_width
        if (B%lane(m)%nvar /= B%lane(1)%nvar) call MpiStop('InitialBatch: modes must have the same nvar')
        call initial(B%lane(m), ylane, tau)
        y(m, :, 0) = ylane
        do p = 1, B%np
            call DisplacedMode(B, m, p, EV)
            call initial(EV, ylane, tau)
            y(m, :, p) = ylane
        end do
        if (B%np > 0) then
            B%lane(m)%ExpandSlip => B%ExpandSlip
            B%lane(m)%ExpandSlipLane = m
        end if
    end do
    ! Stop evolving damped radiation, and at high k change to the massive neutrino fluid, when valid for all modes, so
    ! that they keep the same variables. This changes the matter transfer functions by about 2e-5 (up to 1e-4 for heavy neutrinos
    ! or neutrino isocurvature). The other switches have larger effects so are made mode by mode, as is changing to the
    ! fluid at lower k, where it would change the neutrino perturbations by up to 1e-3
    B%lane(:)%DampedTime = maxval(B%lane(:)%DampedTime)
    if (all(B%lane(:)%k_buf > shared_nu_fluid_min_k)) then
        do nu_i = 1, CP%Nu_mass_eigenstates
            B%lane(:)%NuFluidTime(nu_i) = maxval(B%lane(:)%NuFluidTime(nu_i))
        end do
    end if
    lmax = B%lane(1)%MaxlNeeded
    do m = 1, batch_width
        B%k(m) = B%lane(m)%k_buf
        B%k2(m) = B%lane(m)%k2_buf
        B%denlk(m, 1:lmax) = B%lane(m)%denlk(1:lmax)
        B%denlk2(m, 1:lmax) = B%lane(m)%denlk2(1:lmax)
        B%polfack(m, 1:lmax) = B%lane(m)%polfack(1:lmax)
        B%Kf(m, 1:lmax) = B%lane(m)%Kf(1:lmax)
    end do
    ! These do not change during the evolution
    do p = 1, B%np
        associate(D => B%displaced(p))
            D%denlk(:, 1:lmax) = D%k_scale*B%denlk(:, 1:lmax)
            D%denlk2(:, 1:lmax) = D%k_scale*B%denlk2(:, 1:lmax)
            D%polfack(:, 1:lmax) = D%k_scale*B%polfack(:, 1:lmax)
            D%Kf(:, 1:lmax) = B%Kf(:, 1:lmax)
        end associate
    end do
    call UpdateBatch(B, y)

    end subroutine InitialBatch

    subroutine DisplacedMode(B, m, p, EV)
    ! The mode of lane m with its variables and approximations, for displaced model p
    type(TEvolutionBatch), intent(in) :: B
    integer, intent(in) :: m, p
    type(EvolutionVars), intent(inout) :: EV ! not intent(out), which would initialize it first

    EV = B%lane(m)
    EV%State => B%displaced(p)%model
    EV%ThermoData => B%displaced(p)%model%ThermoData
    EV%pig = B%displaced(p)%pig(m)
    EV%pigdot = B%displaced(p)%pigdot(m)
    call ScaleWavenumber(EV, B%displaced(p)%k_scale)

    end subroutine DisplacedMode

    subroutine ScaleWavenumber(EV, scale)
    ! Change the wavenumber of a mode (of a flat model, after initial), keeping its variables, approximations and
    ! switch times
    type(EvolutionVars), intent(inout) :: EV
    real(dl), intent(in) :: scale

    EV%q = scale*EV%q
    EV%q2 = EV%q**2
    EV%k_buf = EV%q
    EV%k2_buf = EV%q2
    associate(lmax => EV%MaxlNeeded)
        EV%denlk(1:lmax) = scale*EV%denlk(1:lmax)
        EV%denlk2(1:lmax) = scale*EV%denlk2(1:lmax)
        EV%polfack(1:lmax) = scale*EV%polfack(1:lmax)
    end associate

    end subroutine ScaleWavenumber

    subroutine SyncDisplaced(B)
    ! Copy the layout and approximations of the base batch to the displaced model batches
    type(TEvolutionBatch) B
    integer m, p

    do p = 1, B%np
        associate(D => B%displaced(p))
            do m = 1, batch_width
                D%lane(m) = B%lane(m)
                D%lane(m)%State => D%model
                D%lane(m)%ThermoData => D%model%ThermoData
                D%lane(m)%UseBaseExpandSlip = .true.
                call ScaleWavenumber(D%lane(m), D%k_scale)
                D%k(m) = D%lane(m)%k_buf
                D%k2(m) = D%lane(m)%k2_buf
            end do
            D%nmodes = B%nmodes
            D%lockstep = .true.
            D%uniform = B%uniform
            D%sw = B%sw
            D%tight = B%tight
        end associate
    end do

    end subroutine SyncDisplaced

    subroutine UpdateBatch(B, y)
    ! After a change of variables or approximation: whether the modes are uniform, and next switch times
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar, 0:B%np)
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
                    (EV2%high_ktau_neutrino_approx .eqv. EV%high_ktau_neutrino_approx)
                if (same .and. .not. EV%no_phot_multpoles) then
                    same = EV2%g_ix == EV%g_ix
                    if (.not. EV%TightCoupling) same = same .and. EV2%polind == EV%polind
                end if
                if (same .and. .not. EV%no_nu_multpoles) same = EV2%r_ix == EV%r_ix
                same = same .and. EV2%w_ix == EV%w_ix
                if (same .and. EV%evolve_baryon_cs) then
                    ! Matter temperature, ionization fraction, spin temperature and 21cm multipoles
                    same = (EV2%evolve_TM .eqv. EV%evolve_TM) .and. (EV2%saha .eqv. EV%saha)
                    if (same .and. EV%evolve_TM) same = EV2%Tg_ix == EV%Tg_ix
                    if (same .and. CP%Evolve_delta_xe .and. .not. EV%saha) same = EV2%xe_ix == EV%xe_ix
                    if (same .and. CP%Evolve_delta_Ts) same = EV2%Ts_ix == EV%Ts_ix
                    if (same .and. CP%Do21cm .and. CP%SourceTerms%line_reionization) &
                        same = EV2%reion_line_ix == EV%reion_line_ix .and. EV2%lmaxline == EV%lmaxline
                end if
                if (same .and. CP%Num_Nu_massive /= 0) then
                    same = all(EV2%nu_ix(1:neig) == EV%nu_ix(1:neig)) .and. &
                        (EV2%has_nu_relativistic .eqv. EV%has_nu_relativistic) .and. &
                        all(EV2%nq(1:neig) == EV%nq(1:neig)) .and. &
                        all(EV2%lmaxnu_tau(1:neig) == EV%lmaxnu_tau(1:neig)) .and. &
                        all(EV2%nu_fluid(1:neig) .eqv. EV%nu_fluid(1:neig))
                    if (same .and. EV%has_nu_relativistic) same = EV2%nu_pert_ix == EV%nu_pert_ix .and. &
                        EV2%lmaxnu_pert == EV%lmaxnu_pert
                end if
                B%uniform = B%uniform .and. same
            end associate
        end do
    end associate
    do m = 1, batch_width
        call GetScalarSwitchTimes(B%lane(m), B%sw(m))
    end do
    if (B%np > 0) call SyncDisplaced(B)

    end subroutine UpdateBatch

    subroutine PromoteTight(B, y)
    ! Give modes still tightly coupled the variables without tight coupling (zero above the photon dipole), as
    ! used by the modes that have ended tight coupling. They keep using the tight coupling equations (B%tight)
    ! until their own switch time, when ApplyScalarSwitch sets the higher photon moments as usual.
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar, 0:B%np)
    type(EvolutionVars) EVout
    type(EvolutionVars), allocatable :: EV ! for displaced models
    integer m, p

    if (B%np > 0) allocate(EV)
    do m = 1, batch_width
        if (B%lane(m)%TightCoupling) then
            EVout = B%lane(m)
            EVout%TightCoupling = .false.
            call SetupScalarArrayIndices(EVout)
            do p = 1, B%np
                call DisplacedMode(B, m, p, EV)
                call PromoteMode(EV, EVout, y(:, :, p), m)
            end do
            call PromoteMode(B%lane(m), EVout, y(:, :, 0), m)
            B%lane(m) = EVout
        end if
    end do

    end subroutine PromoteTight

    subroutine PromoteMode(EV, EVout, y, m)
    ! Change the variables of the mode in lane m from those of EV to those of EVout
    type(EvolutionVars) EV, EVout
    real(dl) y(batch_width, EV%nvar)
    integer, intent(in) :: m
    real(dl) ylane(EV%nvar), yout(EV%nvar)

    ylane = y(m, :)
    call CopyScalarVariableArray(ylane, yout, EV, EVout)
    y(m, :) = yout

    end subroutine PromoteMode

    subroutine LaneView(B, y, m, EV, ylane)
    ! The state of mode m with the variables used when evolved alone (see PromoteTight)
    type(TEvolutionBatch) B
    real(dl), intent(in) :: y(batch_width, B%lane(1)%nvar)
    integer, intent(in) :: m
    type(EvolutionVars), intent(inout) :: EV ! not intent(out), which would initialize it first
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

    subroutine ScalEvBatch(B, y, tau, tauend, tol1, ind, rk, w, tau_limit)
    type(TEvolutionBatch) B
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(batch_width*B%lane(1)%nvar*(B%np + 1), rk75_nwork), y(batch_width*B%lane(1)%nvar, 0:B%np), &
        tol1, tau, tauend
    integer ind, m, n, p
    real(dl), intent(in), optional :: tau_limit
    real(dl), allocatable :: z(:)

    ! Settings depend on the mode only through the key, and tight coupling (no dense output if any mode is
    ! tightly coupled), whether radiation is evolved (so using the mode with most equations), and k for the error floor
    m = maxloc(B%lane(:)%ScalEqsToPropagate, 1)
    if (any(B%tight)) then
        call SetScalarRKSettings(B%lane(m), tau, tauend, ind, rk)
    else
        call SetScalarRKSettings(B%lane(m), tau, tauend, ind, rk, tau_limit)
    end if
    rk%error_floor_k = minval(B%lane(:)%k_buf)
    n = batch_width*maxval(B%lane(:)%ScalEqsToPropagate)
    if (B%np == 0) then
        call RungeKutta75(B, n, derivs_batch, tau, y, tauend, tol1, ind, rk, batch_width*B%lane(1)%nvar, w)
    else
        ! The propagated variables of the base and displaced models in one array, with the steps set by the base
        allocate(z(n*(B%np + 1)))
        do p = 0, B%np
            z(p*n + 1:(p + 1)*n) = y(1:n, p)
        end do
        rk%n_error = n
        call RungeKutta75(B, size(z), derivs_lockstep, tau, z, tauend, tol1, ind, rk, size(w, 1), w)
        do p = 0, B%np
            y(1:n, p) = z(p*n + 1:(p + 1)*n)
        end do
    end if
    if (ind == -3) call ScalarEvolutionError

    end subroutine ScalEvBatch

    subroutine derivs_lockstep(B, n, tau, ay, ayprime)
    ! derivs_batch for the base model and then the displaced models, which use choices made by the base
    type(TEvolutionBatch) B
    integer n
    real(dl) tau
    real(dl) ay(n/(B%np + 1), 0:B%np), ayprime(n/(B%np + 1), 0:B%np)
    integer p

    call derivs_batch_shared(B, n/(B%np + 1), tau, ay(:, 0), ayprime(:, 0))
    do p = 1, B%np
        associate(D => B%displaced(p))
            if (tau < D%same_until) then
                ayprime(:, p) = ayprime(:, 0)
                D%pig = B%pig
                D%pigdot = B%pigdot
            else
                call derivs_batch_shared(D, n/(B%np + 1), tau, ay(:, p), ayprime(:, p))
            end if
        end associate
    end do

    end subroutine derivs_lockstep

    subroutine GaugeInterface_EvolveScalBatch(B, tau, y, tauend, tol1, ind, rk, w)
    ! Batched GaugeInterface_EvolveScal: evolve from tau to tauend, making each mode's switches at its own time
    type(TEvolutionBatch) B
    type(TRungeKutta75), intent(inout) :: rk
    real(dl) w(batch_width*B%lane(1)%nvar*(B%np + 1), rk75_nwork), y(batch_width, B%lane(1)%nvar, 0:B%np), &
        tol1, tau, tauend
    integer ind
    real(dl) next_switch, tau_lane(batch_width)
    type(EvolutionVars), allocatable :: EV ! for displaced models; large, so not set up at every call
    integer m, p, ind_lane

    if (B%nmodes == 1 .and. .not. B%lockstep) then
        call GaugeInterface_EvolveScal(B%lane(1), tau, y, tauend, tol1, ind, rk, w)
        return
    end if
    tau_lane = tau
    do
        next_switch = minval(B%sw(:)%next)
        if (next_switch >= tauend) exit
        ! As in GaugeInterface_EvolveScal, a switch very soon after the mode's own last stop (tau_lane) is made
        ! there without evolving; stopping for another mode's switch must not move it earlier
        ! (a single mode in lockstep evolution is treated as by GaugeInterface_EvolveScal)
        if (any(B%sw(:)%next == next_switch .and. &
            ((B%nmodes > 1 .and. tau /= tau_lane) .or. next_switch > tau + min(tau, 1/B%k)/100)) .and. &
            next_switch > tau + 1.e-12_dl*max(1._dl, tau)) then
            call ScalEvBatch(B, y, tau, next_switch, tol1, ind, rk, w)
            if (global_error_flag /= 0) return
        end if
        if (B%np > 0 .and. .not. allocated(EV)) allocate(EV)
        do m = 1, batch_width
            if (B%sw(m)%next == next_switch) then
                ! Displaced models first, as the base's switch changes B%lane(m)
                do p = 1, B%np
                    call DisplacedMode(B, m, p, EV)
                    ind_lane = ind
                    call ApplyModeSwitch(EV, y(:, :, p), m, tau, B%sw(m), ind_lane)
                end do
                ! tight coupling values from the last derivatives, used when tight coupling ends
                B%lane(m)%pig = B%pig(m)
                B%lane(m)%pigdot = B%pigdot(m)
                ind_lane = ind
                call ApplyModeSwitch(B%lane(m), y(:, :, 0), m, tau, B%sw(m), ind_lane)
                if (ind_lane == 1) ind = 1
                tau_lane(m) = tau
            end if
        end do
        call UpdateBatch(B, y)
        ! Equations or variables changed, so any saved first-stage derivative is stale
        call rk%Restart()
    end do

    if (B%lane(1)%tau_dense_limit > tauend) then
        call ScalEvBatch(B, y, tau, tauend, tol1, ind, rk, w, min(next_switch, B%lane(1)%tau_dense_limit))
    else
        call ScalEvBatch(B, y, tau, tauend, tol1, ind, rk, w)
    end if

    end subroutine GaugeInterface_EvolveScalBatch

    subroutine ApplyModeSwitch(EV, y, m, tau, sw, ind)
    ! ApplyScalarSwitch for the mode in lane m, with state y(m, :)
    type(EvolutionVars) EV
    real(dl) y(batch_width, EV%nvar)
    integer, intent(in) :: m
    real(dl), intent(in) :: tau
    type(TScalarSwitchTimes), intent(in) :: sw
    integer, intent(inout) :: ind
    real(dl) ylane(EV%nvar)

    ylane = y(m, :)
    call ApplyScalarSwitch(EV, ylane, tau, sw, ind)
    y(m, :) = ylane

    end subroutine ApplyModeSwitch

    subroutine derivs_lanes(B, neq, tau, ay, ayprime)
    ! Derivatives mode by mode with the scalar code, used when the modes have different variables. Lanes beyond
    ! B%nmodes repeat the last mode, so are copied rather than evaluated again.
    type(TEvolutionBatch) B
    integer, intent(in) :: neq
    real(dl), intent(in) :: tau, ay(batch_width, neq)
    real(dl), intent(out) :: ayprime(batch_width, neq)
    real(dl) yfull(batch_width, B%lane(1)%nvar), ylane(B%lane(1)%nvar), yprime(B%lane(1)%nvar), &
        yprime_full(B%lane(1)%nvar)
    type(EvolutionVars) EV
    integer m, n

    yfull(:, 1:neq) = ay
    yfull(:, neq + 1:) = 0
    yprime = 0
    do m = 1, B%nmodes
        if (B%tight(m) .and. .not. B%lane(m)%TightCoupling) then
            call LaneView(B, yfull, m, EV, ylane)
            call derivs(EV, EV%ScalEqsToPropagate, tau, ylane, yprime)
            B%pig(m) = EV%pig
            B%pigdot(m) = EV%pigdot
            call CopyScalarVariableArray(yprime, yprime_full, EV, B%lane(m))
        else
            n = B%lane(m)%ScalEqsToPropagate
            call derivs(B%lane(m), n, tau, yfull(m, :), yprime_full)
            yprime_full(n + 1:) = 0
            B%pig(m) = B%lane(m)%pig
            B%pigdot(m) = B%lane(m)%pigdot
        end if
        ayprime(m, :) = yprime_full(1:neq)
    end do
    do m = B%nmodes + 1, batch_width
        ayprime(m, :) = ayprime(B%nmodes, :)
        B%pig(m) = B%pig(B%nmodes)
        B%pigdot(m) = B%pigdot(B%nmodes)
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

    if (B%nmodes == 1 .and. .not. B%lockstep) then
        call output(B%lane(1), y, j, tau, sources(1, :), num_custom_sources)
    else if (B%uniform) then
        if (.not. allocated(B%yprime)) allocate(B%yprime(batch_width*B%lane(1)%nvar))
        B%lane(1)%OutputStep = j
        B%OutputSources => sources
        if (num_custom_sources > 0) &
            B%CustomSources => sources(:, State%CLdata%CTransScal%NumSources - num_custom_sources + 1: &
            State%CLdata%CTransScal%NumSources)
        if (B%lockstep) then
            call derivs_batch_shared(B, batch_width*B%lane(1)%ScalEqsToPropagate, tau, y, B%yprime)
        else
            call derivs_batch(B, batch_width*B%lane(1)%ScalEqsToPropagate, tau, y, B%yprime)
        end if
        nullify(B%OutputSources, B%CustomSources)
    else
        ! Modes with different variables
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

    if (B%nmodes == 1) then
        call outtransf(B%lane(1), y, tau, TransferData(:, B%lane(1)%q_ix, itf))
        return
    end if
    do m = 1, B%nmodes
        call LaneView(B, y, m, EV, ylane)
        call outtransf(EV, ylane, tau, TransferData(:, B%lane(m)%q_ix, itf))
    end do

    end subroutine OutTransfBatch

    subroutine derivs_batch(B, n, tau, ay, ayprime)
    ! Time derivatives of the scalar perturbations for all modes of the batch: ay(m, i) is variable i of mode m.
    ! If B%OutputSources is associated, also the sources of each mode.
    ! The equations are those of derivs, in equations_scalar.f90, here included with W = batch_width.
    use constants, only: barssc0, Compton_CT, line21_const
    use Recombination, only: CB1
    type(TEvolutionBatch) B
    integer n
    real(dl) tau
    real(dl) ay(batch_width, n/batch_width), ayprime(batch_width, n/batch_width)
    integer, parameter :: W = batch_width
    logical, parameter :: share_slip = .false.
    real(dl), pointer :: OutputSources(:, :), CustomSources(:, :)
    real, pointer :: OutputTransfer(:, :)
    procedure(TSource_func), pointer :: custom_sources_func

    if (.not. B%uniform) then
        call derivs_lanes(B, n/batch_width, tau, ay, ayprime)
        return
    end if
    OutputSources => B%OutputSources
    CustomSources => B%CustomSources
    nullify(OutputTransfer)
    ! The names used by the equations
    associate(EV => B%lane(1), k => B%k, k2 => B%k2, denlk => B%denlk, denlk2 => B%denlk2, polfack => B%polfack, &
        Kf => B%Kf, tight => B%tight, pig_tc => B%pig, pigdot_tc => B%pigdot)

        include "equations_scalar.f90"

    end associate

    contains

    include "equations_scalar_nu.f90"

    end subroutine derivs_batch

    subroutine derivs_batch_shared(B, n, tau, ay, ayprime)
    ! derivs_batch for the base and displaced models in lockstep evolution, with the choices they share. A separate
    ! compilation of the equations, so that the sharing costs ordinary runs nothing
    use constants, only: barssc0, Compton_CT, line21_const
    use Recombination, only: CB1
    type(TEvolutionBatch) B
    integer n
    real(dl) tau
    real(dl) ay(batch_width, n/batch_width), ayprime(batch_width, n/batch_width)
    integer, parameter :: W = batch_width
    logical, parameter :: share_slip = .true.
    real(dl), pointer :: OutputSources(:, :), CustomSources(:, :)
    real, pointer :: OutputTransfer(:, :)
    procedure(TSource_func), pointer :: custom_sources_func

    if (.not. B%uniform) then
        call derivs_lanes(B, n/batch_width, tau, ay, ayprime)
        return
    end if
    OutputSources => B%OutputSources
    CustomSources => B%CustomSources
    nullify(OutputTransfer)
    ! The names used by the equations
    associate(EV => B%lane(1), k => B%k, k2 => B%k2, denlk => B%denlk, denlk2 => B%denlk2, polfack => B%polfack, &
        Kf => B%Kf, tight => B%tight, pig_tc => B%pig, pigdot_tc => B%pigdot)

        include "equations_scalar.f90"

    end associate

    contains

    include "equations_scalar_nu.f90"

    end subroutine derivs_batch_shared

    subroutine TestBatchedDerivs(q, taus, ntau, err_derivs, err_sources, regimes, batchable)
    ! Testing: consistency of the W = batch_width and W = 1 compilations of equations_scalar.f90. Checks
    ! derivs_batch against derivs (and the batched sources against output) for the modes
    ! q(1:batch_width) (increasing, with equal ScalarBatchKey keys), on the states found by batched evolution to
    ! each of taus. err_derivs, err_sources: max over modes of max_i |batched - scalar| / max_i |scalar|.
    ! regimes(:, i) records which approximations were in use at taus(i) (regimes(1,i)=0 if not uniform).
    ! batchable is false (and nothing is compared) if the modes do not have equal keys, so would not be evolved
    ! as one batch; invalid input and evolution failures are reported as errors (global_error_flag).
    real(dl), intent(in) :: q(batch_width)
    integer, intent(in) :: ntau
    real(dl), intent(in) :: taus(ntau)
    real(dl), intent(out) :: err_derivs(ntau), err_sources(ntau)
    integer, intent(out) :: regimes(test_num_regimes, ntau)
    logical, intent(out) :: batchable
    type(TEvolutionBatch), allocatable :: B
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: y(:, :), w(:, :), yprime(:, :), ylane(:), yprime_lane(:), yprime_full(:), &
        yprime_view(:)
    real(dl) tau, src_lane(3)
    real(dl), target :: src(batch_width, 3)
    type(EvolutionVars) EV
    integer m, it, ind, neq

    err_derivs = 0
    err_sources = 0
    regimes = 0
    allocate(B)
    call TestBatchSetup(B, q, taus, y, w, tau, batchable)
    if (global_error_flag /= 0 .or. .not. batchable) return
    allocate(ylane(B%lane(1)%nvar), yprime_lane(B%lane(1)%nvar), yprime(batch_width, B%lane(1)%nvar), &
        yprime_full(B%lane(1)%nvar), yprime_view(B%lane(1)%nvar))
    B%lane(:)%tau_dense_limit = 0
    ind = 1
    do it = 1, ntau
        call GaugeInterface_EvolveScalBatch(B, tau, y, taus(it), base_tol, ind, rk, w)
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
            err_derivs(it) = max(err_derivs(it), maxval(abs(yprime_view(1:neq) - yprime_lane(1:neq))) &
                /max(maxval(abs(yprime_lane(1:neq))), tiny(1._dl)))
            call output(EV, ylane, 1, tau, src_lane, 0)
            err_sources(it) = max(err_sources(it), maxval(abs(src(m, :) - src_lane)) &
                /max(maxval(abs(src_lane)), tiny(1._dl)))
        end do
        associate(EV1 => B%lane(1))
            regimes(:, it) = merge(1, 0, [B%uniform, any(B%tight), any(B%tight) .and. .not. EV1%TightCoupling, &
                EV1%high_ktau_neutrino_approx, EV1%no_nu_multpoles, EV1%no_phot_multpoles, &
                any(EV1%nu_fluid(1:CP%Nu_mass_eigenstates)), any(EV1%nu_fluid(1:CP%Nu_mass_eigenstates)) .and. &
                .not. all(EV1%nu_fluid(1:CP%Nu_mass_eigenstates)), &
                EV1%has_nu_relativistic, all(EV1%nu_nonrelativistic(1:CP%Nu_mass_eigenstates))])
        end associate
    end do

    end subroutine TestBatchedDerivs

    subroutine TestBatchSetup(B, q, taus, y, w, taustart, batchable)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(TEvolutionBatch) B
    real(dl), intent(in) :: q(batch_width), taus(:)
    real(dl), allocatable, intent(out) :: y(:, :), w(:, :)
    real(dl), intent(out) :: taustart
    logical, intent(out) :: batchable
    integer m, key(batch_key_size), key1(batch_key_size)
    real(dl) cost

    batchable = .false.
    taustart = 0
    if (.not. BatchedEvolutionSupported()) then
        call GlobalError('Batched evolution test: model is not supported by batched evolution', &
            error_unsupported_params)
        return
    end if
    if (size(taus) < 1) then
        call GlobalError('Batched evolution test: no times', error_unsupported_params)
        return
    end if
    if (.not. all(ieee_is_finite(taus)) .or. .not. all(ieee_is_finite(q))) then
        call GlobalError('Batched evolution test: q and taus must be finite', error_unsupported_params)
        return
    end if
    if (any(taus(2:) <= taus(:size(taus) - 1)) .or. taus(size(taus)) >= State%tau0) then
        call GlobalError('Batched evolution test: taus must increase and be < tau0', error_unsupported_params)
        return
    end if
    if (any(q <= 0) .or. any(q(2:) < q(:batch_width - 1))) then
        call GlobalError('Batched evolution test: q must be positive and not decreasing', error_unsupported_params)
        return
    end if
    if (State%closed) then
        ! scalar modes of closed models have nu = q R >= 3 (also needed for k^2 = q^2 - curv > 0)
        if (any(nint(q*State%curvature_radius) < 3)) then
            call GlobalError('Batched evolution test: closed model requires q*R >= 3', error_unsupported_params)
            return
        end if
    end if
    if (taus(1) < minval([(TestTauStart(q(m)), m=1, batch_width)])) then
        call GlobalError('Batched evolution test: taus must not be before the start of the evolution', &
            error_unsupported_params)
        return
    end if
    taustart = huge(1._dl)
    do m = 1, batch_width
        call TestModeEV(B%lane(m), q(m), m)
        call ScalarBatchKey(B%lane(m), TestTauStart(q(m)), key, cost)
        if (m == 1) key1 = key
        ! Modes with different (or unsupported) keys are not evolved together
        if (any(key /= key1) .or. key(1) /= 1) return
        call GetNumEqns(B%lane(m))
        taustart = min(taustart, TestTauStart(q(m)))
    end do
    B%nmodes = batch_width
    allocate(y(batch_width, B%lane(1)%nvar), w(batch_width*B%lane(1)%nvar, rk75_nwork))
    y = 0
    w = 0
    call InitialBatch(B, y, taustart)
    batchable = .true.

    end subroutine TestBatchSetup

    subroutine TestModeEV(EV, q, q_ix)
    type(EvolutionVars) EV
    real(dl), intent(in) :: q
    integer, intent(in) :: q_ix

    EV%q = q
    EV%q2 = q**2
    EV%q_ix = q_ix
    EV%TransferOnly = .false.
    EV%EarlyOutput = .false.
    EV%ThermoData => State%ThermoData

    end subroutine TestModeEV

    real(dl) function TestTauStart(q)
    ! As GetTauStart in cmbmain (without transfer outputs), but not before the start of the thermal history tables
    real(dl), intent(in) :: q

    if (State%flat) then
        TestTauStart = min(0.001_dl/q, 0.1_dl)
    else
        TestTauStart = min(0.001_dl/sqrt(q**2 - State%curv), 0.1_dl)
    end if
    if (CP%Num_Nu_massive > 0 .and. any(State%nu_masses(1:CP%Nu_mass_eigenstates) /= 0)) &
        TestTauStart = min(TestTauStart, 1.d-3/maxval(State%nu_masses(1:CP%Nu_mass_eigenstates))/State%adotrad)
    TestTauStart = max(TestTauStart, State%ThermoData%tauminn*1.1_dl)

    end function TestTauStart

    end module GaugeInterfaceBatch
