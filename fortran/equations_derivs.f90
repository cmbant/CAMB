    ! Parameter derivatives of the scalar sources and matter transfer functions.
    !
    ! The base model and np models displaced from it in one parameter each are evolved in lockstep with the ordinary
    ! equations (derivs_batch, equations_batch.f90). The displaced models take the steps, switch times, approximations
    ! and hierarchy layouts of the base model, so their differences from it have no step-size or switching noise, and
    ! (displaced - base)/eps is the derivative up to O(eps).
    !
    ! Model p is displaced by eps(p) in parameter p, using two neighbouring models Plus(p) and Minus(p) at +-h(p):
    ! every background number and thermal table of the displaced model is base + eps(p)*(Plus - Minus)/(2 h(p)).
    ! Nothing is solved at eps(p), so the neighbours' numerical noise (of order h(p) apart) is divided by h(p) only.
    !
    ! The distance to last scattering D = tau0 - tau_maxvis changes with the parameters, so model p is evolved at
    ! wavenumber k*(1 - eps(p)*dlnD/dp) for base wavenumber k: the derivatives are at fixed k*D, at which the phases of
    ! the line of sight integral do not change (with layouts and approximations still those of wavenumber k).
    ! Sources are differentiated at fixed conformal time, transfer functions at fixed redshift.
    !
    ! A parameter like the reionization optical depth only changes the equations of motion at late times: until then
    ! the displaced model's perturbations are those of the base, and its equations are not evaluated (the sources are,
    ! as they depend on the optical depth to today).
    module GaugeInterfaceDerivs
    use precision
    use results
    use model
    use Transfer
    use GaugeInterface
    use GaugeInterfaceBatch
    use DarkEnergyInterface
    use DarkEnergyFluid
    use DarkEnergyPPF
    use RungeKutta75Module
    use CAMBmain, only: SetActiveModes, GetBatches, SetupBatch, SkipLateSources, HighPrecisionTolFactor
    use config, only: global_error_flag, error_unsupported_params, base_tol, ThreadNum, GlobalError
    implicit none
    private

    ! Default displacement eps in units of the neighbour step h
    real(dl), parameter, public :: derivs_default_eps = 1.e-5_dl
    ! Relative differences of the neighbouring models' numbers that are taken to be rounding
    real(dl), parameter :: same_tol = 1.e-12_dl

    type, public :: TModelPointer
        class(CAMBdata), pointer :: Data => null()
    end type TModelPointer

    ! What is shared by all batches of one call
    type TDerivsRun
        integer :: np
        class(CAMBdata), pointer :: Base => null()
        type(CAMBdata), allocatable :: displaced(:)
        real(dl), allocatable :: eps(:)
        real(dl), allocatable :: k_scale(:) ! wavenumber of the displaced models relative to the base
        real(dl), allocatable :: same_until(:) ! see TEvolutionBatch
        real(dl), allocatable :: tau_shift(:, :) ! eps*d tau/dp of each transfer redshift (redshift, parameter)
        real(dl), pointer :: S(:, :, :) => null(), dS(:, :, :, :) => null()
        real(dl), pointer :: T(:, :, :) => null(), dT(:, :, :, :) => null()
    end type TDerivsRun

    public ScalarDerivatives, ScalarDerivativesUnsupportedReason

    contains

    function ScalarDerivativesUnsupportedReason(Base, Plus, Minus) result(reason)
    ! Why ScalarDerivatives cannot be used for these models, or blank if it can
    class(CAMBdata), intent(in) :: Base
    type(TModelPointer), intent(in) :: Plus(:), Minus(:)
    character(len=128) :: reason
    integer p

    reason = ''
    associate(CP => Base%CP)
        if (.not. CP%WantScalars .or. CP%WantTensors .or. CP%WantVectors) then
            reason = 'only scalar modes are supported'
        else if (.not. allocated(Base%ScalarTimeSources)) then
            reason = 'the base model must have scalar time sources'
        else if (.not. Base%flat) then
            reason = 'only flat models are supported'
        else if (CP%Scalar_initial_condition /= initial_adiabatic) then
            reason = 'only adiabatic initial conditions are supported'
        else if (CP%Evolve_baryon_cs .or. CP%Evolve_delta_xe .or. CP%Evolve_delta_Ts .or. CP%Do21cm) then
            reason = 'evolved recombination and 21cm perturbations are not supported'
        else if (Base%num_redshiftwindows > 0) then
            reason = 'redshift windows are not supported'
        else if (.not. SupportedDarkEnergy(CP%DarkEnergy)) then
            reason = 'only the fluid and PPF dark energy classes are supported'
        end if
    end associate
    if (reason /= '') return

    do p = 1, size(Plus)
        call CheckNeighbour(Plus(p)%Data)
        call CheckNeighbour(Minus(p)%Data)
    end do

    contains

    subroutine CheckNeighbour(Data)
    ! The displaced model must have the same variables and equations as the base
    class(CAMBdata), intent(in) :: Data

    if (.not. Data%flat) then
        reason = 'curvature derivatives are not supported'
    else if (Data%CP%Num_Nu_massive /= Base%CP%Num_Nu_massive .or. &
        Data%CP%Nu_mass_eigenstates /= Base%CP%Nu_mass_eigenstates) then
        reason = 'the neighbouring models have a different number of massive neutrinos'
    else if (any((Data%nu_masses == 0) .neqv. (Base%nu_masses == 0))) then
        reason = 'derivatives from massless to massive neutrinos are not supported'
    else if (.not. same_type_as(Data%CP%DarkEnergy, Base%CP%DarkEnergy)) then
        reason = 'the neighbouring models have a different dark energy class'
    else if (Base%CP%DarkEnergy%is_cosmological_constant .and. &
        .not. Data%CP%DarkEnergy%is_cosmological_constant) then
        reason = 'dark energy derivatives at a cosmological constant are not supported'
    end if

    end subroutine CheckNeighbour

    end function ScalarDerivativesUnsupportedReason

    logical function SupportedDarkEnergy(DE)
    class(TDarkEnergyModel), intent(in) :: DE

    select type (DE)
    type is (TDarkEnergyFluid)
        SupportedDarkEnergy = .true.
    type is (TDarkEnergyPPF)
        SupportedDarkEnergy = .true.
    class default
        SupportedDarkEnergy = .false.
    end select

    end function SupportedDarkEnergy

    subroutine ScalarDerivatives(Base, Plus, Minus, h, S, dS, T, dT, dtau0, dtau_maxvis, dlnD, eps_frac)
    ! Base: model with scalar time sources calculated (get_transfer_functions with only_time_sources), whose k and
    ! time grids are used. Plus(p), Minus(p): models at +-h(p) in parameter p, with background and thermal history.
    ! Output:
    !   S(q, source, time), dS(q, source, time, p): sources of the base model and derivatives at fixed conformal time
    !       and fixed k' = q (that is at k = q*D_base/D(p), D = tau0 - tau_maxvis), for the wavenumbers Base%ScalarTimeSources%Evolve_q and times Base%TimeSteps
    !   T(entry, q, z), dT(entry, q, z, p): matter transfer outputs as Base%MT%TransferData and their derivatives at
    !       fixed redshift and fixed k', for the wavenumbers Base%MT%q_trans (empty if Base has no transfer data)
    !   dtau0(p), dtau_maxvis(p): derivatives of the conformal time today and at maximum visibility
    !   dlnD(p): derivative of log(tau0 - tau_maxvis)
    class(CAMBdata), target :: Base
    type(TModelPointer), intent(in) :: Plus(:), Minus(:)
    real(dl), intent(in) :: h(:)
    real(dl), allocatable, target, intent(out) :: S(:, :, :), dS(:, :, :, :), T(:, :, :), dT(:, :, :, :)
    real(dl), allocatable, intent(out) :: dtau0(:), dtau_maxvis(:), dlnD(:)
    real(dl), intent(in), optional :: eps_frac
    type(TDerivsRun), target :: Run
    integer, allocatable :: batch_first(:), batch_n(:), tbatch_first(:), tbatch_n(:)
    integer nbatch, ntbatch, ib, p, i, nq, nsrc, ntau, nqt, nz
    real(dl) fac
    real(dl), allocatable :: tau_plus(:), tau_minus(:)
    logical want_transfer, same_background
    character(len=128) reason

    global_error_flag = 0
    reason = ScalarDerivativesUnsupportedReason(Base, Plus, Minus)
    if (reason /= '') then
        call GlobalError('Parameter derivatives: ' // trim(reason), error_unsupported_params)
        return
    end if

    Run%np = size(Plus)
    Run%Base => Base
    ! fac*(Plus - Minus) is the displacement
    fac = derivs_default_eps/2
    if (present(eps_frac)) fac = eps_frac/2
    allocate(Run%eps(Run%np), Run%k_scale(Run%np), Run%same_until(Run%np), Run%displaced(Run%np), dtau0(Run%np), &
        dtau_maxvis(Run%np), dlnD(Run%np))
    nq = Base%ScalarTimeSources%Evolve_q%npoints
    nsrc = size(Base%ScalarTimeSources%LinearSrc, 2)
    ntau = Base%TimeSteps%npoints
    nqt = 0
    nz = 0
    if (allocated(Base%MT%TransferData)) then
        nqt = Base%MT%num_q_trans
        nz = Base%num_transfer_redshifts
    end if
    ! As in the calculation of Base, which can have needed the transfer functions only for non-linear lensing
    want_transfer = Base%CP%WantTransfer
    Base%CP%WantTransfer = nz > 0
    allocate(S(nq, nsrc, ntau), dS(nq, nsrc, ntau, Run%np), T(Transfer_max, nqt, nz), &
        dT(Transfer_max, nqt, nz, Run%np), Run%tau_shift(nz, Run%np))
    Run%S => S
    Run%dS => dS
    Run%T => T
    Run%dT => dT

    do p = 1, Run%np
        Run%eps(p) = 2*fac*h(p)
        dtau0(p) = (Plus(p)%Data%tau0 - Minus(p)%Data%tau0)/(2*h(p))
        dtau_maxvis(p) = (Plus(p)%Data%tau_maxvis - Minus(p)%Data%tau_maxvis)/(2*h(p))
        dlnD(p) = (dtau0(p) - dtau_maxvis(p))/(Base%tau0 - Base%tau_maxvis)
        Run%k_scale(p) = 1 - Run%eps(p)*dlnD(p)
        if (nz > 0) then
            allocate(tau_plus(nz), tau_minus(nz))
            call Plus(p)%Data%TimeOfzArr(tau_plus, Base%transfer_redshifts, nz)
            call Minus(p)%Data%TimeOfzArr(tau_minus, Base%transfer_redshifts, nz)
            Run%tau_shift(:, p) = fac*(tau_plus - tau_minus)
            deallocate(tau_plus, tau_minus)
        end if
        call SetDisplaced(Run%displaced(p), Base, Plus(p)%Data, Minus(p)%Data, fac, same_background)
        Run%same_until(p) = 0
        if (same_background .and. abs(Run%eps(p)*dlnD(p)) < same_tol) then
            Run%k_scale(p) = 1
            Run%same_until(p) = SameThermoUntil(Base, Plus(p)%Data, Minus(p)%Data)
        end if
    end do

    ! Module variables may have been set for the neighbouring models
    select type (Base)
    type is (CAMBdata)
        call SetActiveModes(Base)
    end select
    !$ if (ThreadNum /= 0) call omp_set_num_threads(ThreadNum)

    call GetBatches(Base%ScalarTimeSources%Evolve_q%points(1:nq), .false., batch_first, batch_n, nbatch)
    ntbatch = 0
    if (nqt > 0) call GetBatches(Base%MT%q_trans(nq + 1:nqt), .true., tbatch_first, tbatch_n, ntbatch)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(ib)
    do ib = 1, ntbatch + nbatch
        if (global_error_flag /= 0) cycle
        if (ib <= ntbatch) then
            call TransferBatch(Run, nq + tbatch_first(ib), tbatch_n(ib))
        else
            call SourceBatch(Run, batch_first(ib - ntbatch), batch_n(ib - ntbatch))
        end if
    end do
    !$OMP END PARALLEL DO
    Base%CP%WantTransfer = want_transfer

    end subroutine ScalarDerivatives

    real(dl) function SameThermoUntil(Base, Plus, Minus) result(tau)
    ! Time up to which the thermal history entering the equations of motion is that of both neighbouring models,
    ! with a margin
    class(CAMBdata), intent(in) :: Base, Plus, Minus
    integer, parameter :: n = 4000
    real(dl), parameter :: margin = 0.9_dl
    real(dl) t, a1, a2, cs1, cs2, opacity1, opacity2
    integer i

    associate(tau_start => max(Base%ThermoData%tauminn, Plus%ThermoData%tauminn, Minus%ThermoData%tauminn), &
        tau0 => min(Base%tau0, Plus%tau0, Minus%tau0))
        do i = 0, n - 1
            t = tau_start*(tau0/tau_start)**(real(i, dl)/n)
            call Plus%ThermoData%Values(t, a1, cs1, opacity1)
            call Minus%ThermoData%Values(t, a2, cs2, opacity2)
            if (abs(a1 - a2) > same_tol*a1 .or. abs(cs1 - cs2) > same_tol*cs1 .or. &
                abs(opacity1 - opacity2) > same_tol*opacity1) exit
        end do
    end associate
    tau = margin*t

    end function SameThermoUntil

    subroutine SetDisplaced(D, Base, Plus, Minus, fac, same_background)
    ! D = Base + fac*(Plus - Minus), for the background numbers and thermal history. same_background: whether the
    ! neighbouring models have the same background numbers
    type(CAMBdata), target :: D
    class(CAMBdata), intent(in) :: Base, Plus, Minus
    real(dl), intent(in) :: fac
    logical, intent(out) :: same_background

    same_background = .true.
    select type (Base)
    type is (CAMBdata)
        D = Base
    end select
    deallocate(D%ScalarTimeSources)

    call Add(D%grhocrit, Plus%grhocrit, Minus%grhocrit)
    call Add(D%grhog, Plus%grhog, Minus%grhog)
    call Add(D%grhor, Plus%grhor, Minus%grhor)
    call Add(D%grhob, Plus%grhob, Minus%grhob)
    call Add(D%grhoc, Plus%grhoc, Minus%grhoc)
    call Add(D%grhov, Plus%grhov, Minus%grhov)
    call Add(D%grhornomass, Plus%grhornomass, Minus%grhornomass)
    D%grhormass = D%grhormass + fac*(Plus%grhormass - Minus%grhormass)
    D%nu_masses = D%nu_masses + fac*(Plus%nu_masses - Minus%nu_masses)
    same_background = all(abs(Plus%grhormass - Minus%grhormass) <= same_tol*abs(D%grhormass)) .and. &
        all(abs(Plus%nu_masses - Minus%nu_masses) <= same_tol*abs(D%nu_masses))
    call Add(D%Omega_de, Plus%Omega_de, Minus%Omega_de)
    call Add(D%adotrad, Plus%adotrad, Minus%adotrad)
    call Add(D%akthom, Plus%akthom, Minus%akthom)
    call Add(D%z_eq, Plus%z_eq, Minus%z_eq)
    call Add(D%grhom_early, Plus%grhom_early, Minus%grhom_early)
    call Add(D%tau0, Plus%tau0, Minus%tau0)
    call Add(D%CP%H0, Plus%CP%H0, Minus%CP%H0)
    call Add(D%CP%ombh2, Plus%CP%ombh2, Minus%CP%ombh2)
    call Add(D%CP%omch2, Plus%CP%omch2, Minus%CP%omch2)
    call Add(D%CP%omnuh2, Plus%CP%omnuh2, Minus%CP%omnuh2)
    call Add(D%CP%TCMB, Plus%CP%TCMB, Minus%CP%TCMB)
    call Add(D%CP%Yhe, Plus%CP%Yhe, Minus%CP%Yhe)

    select type (DE => D%CP%DarkEnergy)
    class is (TDarkEnergyEqnOfState)
        select type (DEp => Plus%CP%DarkEnergy)
        class is (TDarkEnergyEqnOfState)
            select type (DEm => Minus%CP%DarkEnergy)
            class is (TDarkEnergyEqnOfState)
                call Add(DE%w_lam, DEp%w_lam, DEm%w_lam)
                call Add(DE%wa, DEp%wa, DEm%wa)
                call Add(DE%cs2_lam, DEp%cs2_lam, DEm%cs2_lam)
            end select
        end select
    end select

    ! Does not enter the equations of motion, so does not count for same_background
    D%tau_maxvis = D%tau_maxvis + fac*(Plus%tau_maxvis - Minus%tau_maxvis)

    call D%ThermoData%Displace(D, Base, Plus, Minus, fac)

    contains

    subroutine Add(x, xp, xm)
    real(dl), intent(inout) :: x
    real(dl), intent(in) :: xp, xm

    x = x + fac*(xp - xm)
    if (abs(xp - xm) > same_tol*abs(x)) same_background = .false.

    end subroutine Add

    end subroutine SetDisplaced

    subroutine SetupLockstep(Run, B, q, q_first, nmodes, TransferOnly, y, w, tau)
    ! Batch of the modes q(q_first:q_first+nmodes-1) with its displaced models, and initial conditions
    type(TDerivsRun), target, intent(in) :: Run
    type(TEvolutionBatch), target :: B
    real(dl), intent(in) :: q(:)
    integer, intent(in) :: q_first, nmodes
    logical, intent(in) :: TransferOnly
    real(dl), allocatable, intent(out) :: y(:, :, :), w(:, :)
    real(dl), intent(out) :: tau
    integer p

    call SetupBatch(B, q, q_first, nmodes, TransferOnly, tau)
    B%np = Run%np
    B%lockstep = .true.
    allocate(B%displaced(Run%np))
    do p = 1, Run%np
        B%displaced(p)%model => Run%displaced(p)
        B%displaced(p)%k_scale = Run%k_scale(p)
        B%displaced(p)%same_until = Run%same_until(p)
    end do
    allocate(y(batch_width, B%lane(1)%nvar, 0:Run%np), w(batch_width*B%lane(1)%nvar*(Run%np + 1), rk75_nwork))
    y = 0
    w = 0
    call InitialBatch(B, y, tau)

    end subroutine SetupLockstep

    subroutine OutputTransfers(Run, B, y, tau, itf)
    ! Transfer outputs at redshift index itf and their derivatives at fixed redshift
    type(TDerivsRun), intent(in) :: Run
    type(TEvolutionBatch) B
    real(dl) y(batch_width, B%lane(1)%nvar, 0:B%np)
    real(dl), intent(in) :: tau
    integer, intent(in) :: itf
    real(dl) base_out(batch_width, Transfer_max), out(batch_width, Transfer_max)
    real(dl) ylane(B%lane(1)%nvar)
    type(EvolutionVars) EV
    integer m, p, neq

    if (B%uniform) then
        neq = B%lane(1)%ScalEqsToPropagate
        call TransferOutputs(B%lane(1), neq, y(:, 1:neq, 0), tau, B%k, B%k2, B%denlk, B%denlk2, B%polfack, B%Kf, &
            B%tight, base_out)
        do m = 1, B%nmodes
            call StoreBase(B%lane(m)%q_ix, base_out(m, :))
        end do
        do p = 1, Run%np
            associate(D => B%displaced(p))
                call ShiftedOutputs(D, p, D%lane(1), neq, y(:, 1:neq, p), D%k, D%k2, D%denlk, D%denlk2, &
                    D%polfack, D%Kf, D%tight)
            end associate
            do m = 1, B%nmodes
                Run%dT(:, B%lane(m)%q_ix, itf, p) = (out(m, :) - base_out(m, :))/Run%eps(p)
            end do
        end do
    else
        ! Modes with different variables: one at a time, in all the lanes
        do m = 1, B%nmodes
            call LaneView(B, y(:, :, 0), m, EV, ylane)
            call ModeOutputs(EV, ylane, tau, base_out)
            call StoreBase(EV%q_ix, base_out(1, :))
            do p = 1, Run%np
                call LaneView(B%displaced(p), y(:, :, p), m, EV, ylane)
                call ModeOutputs(EV, ylane, tau, out, p)
                Run%dT(:, B%lane(m)%q_ix, itf, p) = (out(1, :) - base_out(1, :))/Run%eps(p)
            end do
        end do
    end if

    contains

    subroutine StoreBase(q_ix, outputs)
    integer, intent(in) :: q_ix
    real(dl), intent(in) :: outputs(Transfer_max)

    Run%T(:, q_ix, itf) = outputs
    Run%Base%MT%TransferData(:, q_ix, itf) = real(outputs)

    end subroutine StoreBase

    subroutine ShiftedOutputs(D, p, EV, neq, state, k, k2, denlk, denlk2, polfack, Kf, tight)
    ! out for displaced model p. The redshift's time differs from the base's: first move the state there
    type(TEvolutionBatch) D
    integer, intent(in) :: p, neq
    type(EvolutionVars) EV
    real(dl), intent(in) :: state(batch_width, neq), k(batch_width), k2(batch_width)
    real(dl), intent(in), dimension(batch_width, max_l_evolve) :: denlk, denlk2, polfack, Kf
    logical, intent(in) :: tight(batch_width)
    real(dl) shifted(batch_width, neq), yprime(batch_width, neq), pig(batch_width), pigdot(batch_width), shift

    shift = Run%tau_shift(itf, p)
    ! the tight coupling values used at switches must stay those of the evolution
    pig = D%pig
    pigdot = D%pigdot
    yprime = 0
    call derivs_batch(D, batch_width*neq, tau, state, yprime)
    D%pig = pig
    D%pigdot = pigdot
    shifted = state + shift*yprime
    call TransferOutputs(EV, neq, shifted, tau + shift, k, k2, denlk, denlk2, polfack, Kf, tight, out)

    end subroutine ShiftedOutputs

    subroutine ModeOutputs(EV, state, time, outputs, p)
    ! Outputs of one mode (in the first lane), shifted in time as ShiftedOutputs if p is present
    type(EvolutionVars) EV
    real(dl), intent(in) :: state(EV%nvar), time
    real(dl), intent(out) :: outputs(batch_width, Transfer_max)
    integer, intent(in), optional :: p
    real(dl) ylane(EV%nvar), yprime(EV%nvar), shift
    real(dl) ay(batch_width, EV%ScalEqsToPropagate), k(batch_width), k2(batch_width)
    real(dl), dimension(batch_width, max_l_evolve) :: denlk, denlk2, polfack, Kf
    logical tight(batch_width)
    logical, pointer :: recorded(:)
    logical, target :: slip(batch_width)
    integer lane

    ylane = state
    shift = 0
    if (present(p)) then
        shift = Run%tau_shift(itf, p)
        yprime = 0
        call derivs(EV, EV%ScalEqsToPropagate, time, ylane, yprime)
        ylane = ylane + shift*yprime
    end if
    ay = spread(ylane(1:EV%ScalEqsToPropagate), 1, batch_width)
    k = EV%k_buf
    k2 = EV%k2_buf
    denlk = spread(EV%denlk, 1, batch_width)
    denlk2 = spread(EV%denlk2, 1, batch_width)
    polfack = spread(EV%polfack, 1, batch_width)
    Kf = spread(EV%Kf, 1, batch_width)
    tight = EV%TightCoupling
    ! EV%ExpandSlip has an entry for each mode of the batch, but here all lanes are one mode
    recorded => EV%ExpandSlip
    lane = EV%ExpandSlipLane
    if (associated(recorded)) then
        slip = recorded(lane)
        EV%ExpandSlip => slip
        EV%ExpandSlipLane = 1
    end if
    call TransferOutputs(EV, EV%ScalEqsToPropagate, ay, time + shift, k, k2, denlk, denlk2, polfack, Kf, tight, &
        outputs)
    if (associated(recorded)) then
        if (.not. EV%UseBaseExpandSlip) recorded(lane) = slip(1)
    end if

    end subroutine ModeOutputs

    end subroutine OutputTransfers

    subroutine TransferOutputs(EV, neq, ay, tau, k, k2, denlk, denlk2, polfack, Kf, tight, outputs)
    ! The transfer outputs of batch_width modes with the variables of EV, as outtransf but in double precision, as
    ! needed to difference the models: the same equations, compiled here with OutputTransfer in double precision
    use constants, only: barssc0, Compton_CT, line21_const
    use MassiveNu
    use Recombination, only: CB1
    type(EvolutionVars) :: EV
    integer, intent(in) :: neq
    integer, parameter :: W = batch_width
    real(dl), intent(in) :: ay(W, neq), tau, k(W), k2(W)
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, polfack, Kf
    logical, intent(in) :: tight(W)
    real(dl), target, intent(out) :: outputs(W, Transfer_max)
    real(dl) ayprime(W, neq), pig_tc(W), pigdot_tc(W)
    real(dl), pointer :: OutputSources(:, :), CustomSources(:, :), OutputTransfer(:, :)
    procedure(TSource_func), pointer :: custom_sources_func
    integer m, n

    n = neq
    ayprime = 0
    outputs = 0
    nullify(OutputSources, CustomSources)
    OutputTransfer => outputs

    include "equations_scalar.f90"

    do m = 1, W
        outputs(m, Transfer_kh + 1:Transfer_max) = outputs(m, Transfer_kh + 1:Transfer_max)/k2(m)
    end do

    contains

    include "equations_scalar_nu.f90"

    end subroutine TransferOutputs

    subroutine SourceBatch(Run, q_first, nmodes)
    ! As CalcScalarSources (cmbmain.f90), with the displaced models
    type(TDerivsRun), target, intent(in) :: Run
    integer, intent(in) :: q_first, nmodes
    type(TEvolutionBatch), allocatable, target :: B
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: y(:, :, :), w(:, :)
    real(dl) sources(batch_width, size(Run%S, 2)), displaced_sources(batch_width, size(Run%S, 2))
    real(dl) tau, tauend, tol1
    integer j, ind, itf, m, p, q_ix, ncustom
    logical skip(batch_width)

    allocate(B)
    associate(State => Run%Base, CP => Run%Base%CP, times => Run%Base%TimeSteps%points)
        call SetupLockstep(Run, B, State%ScalarTimeSources%Evolve_q%points, q_first, nmodes, .false., y, w, tau)
        if (global_error_flag /= 0) return
        ind = 1
        B%lane(:)%tau_dense_limit = times(State%TimeSteps%npoints)
        ncustom = CP%CustomSources%num_custom_sources
        ! the first time is before the evolution starts
        do m = 1, B%nmodes
            q_ix = B%lane(m)%q_ix
            Run%S(q_ix, :, 1) = 0
            Run%dS(q_ix, :, 1, :) = 0
        end do

        itf = 1
        tol1 = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
        if (CP%WantTransfer) then
            if (CP%Transfer%high_precision) tol1 = tol1/HighPrecisionTolFactor(B%lane(1)%q)
            do while (itf <= State%num_transfer_redshifts .and. times(2) > State%transfer_times(itf))
                call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(itf), tol1, ind, rk, w)
                if (global_error_flag /= 0) return
                call OutputTransfers(Run, B, y, tau, itf)
                itf = itf + 1
            end do
        end if

        do j = 2, State%TimeSteps%npoints
            tauend = times(j)
            do m = 1, batch_width
                skip(m) = SkipLateSources(B%lane(m)%q, tau, tauend)
            end do
            if (all(skip)) then
                do m = 1, B%nmodes
                    q_ix = B%lane(m)%q_ix
                    Run%S(q_ix, :, j) = 0
                    Run%dS(q_ix, :, j, :) = 0
                end do
                cycle
            end if
            call GaugeInterface_EvolveScalBatch(B, tau, y, tauend, tol1, ind, rk, w)
            if (global_error_flag /= 0) return

            call OutputBatch(B, y(:, :, 0), j, tau, sources, ncustom)
            do m = 1, B%nmodes
                if (skip(m)) sources(m, :) = 0
                Run%S(B%lane(m)%q_ix, :, j) = sources(m, :)
            end do
            do p = 1, Run%np
                call OutputBatch(B%displaced(p), y(:, :, p), j, tau, displaced_sources, ncustom)
                do m = 1, B%nmodes
                    q_ix = B%lane(m)%q_ix
                    Run%dS(q_ix, :, j, p) = (displaced_sources(m, :) - sources(m, :))/Run%eps(p)
                    if (skip(m)) Run%dS(q_ix, :, j, p) = 0
                    ! The E and lensing sources are set to zero (near) today, by conditions on the base time
                    if (tauend >= State%tau0) Run%dS(q_ix, 2, j, p) = 0
                    if (size(Run%S, 2) > 2 .and. State%tau0 - tauend <= 0.1_dl) Run%dS(q_ix, 3, j, p) = 0
                end do
            end do

            if (CP%WantTransfer .and. itf <= State%num_transfer_redshifts) then
                do
                    if (j < State%TimeSteps%npoints) then
                        if (tauend < State%transfer_times(itf) .and. times(j + 1) > State%transfer_times(itf)) then
                            call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(itf), tol1, ind, &
                                rk, w)
                            if (global_error_flag /= 0) return
                        end if
                    end if
                    if (abs(tau - State%transfer_times(itf)) < 1.e-5_dl .or. j == State%TimeSteps%npoints) then
                        call OutputTransfers(Run, B, y, tau, itf)
                        itf = itf + 1
                        if (j < State%TimeSteps%npoints) then
                            if (itf <= State%num_transfer_redshifts) then
                                if (times(j + 1) > State%transfer_times(itf)) cycle
                            end if
                        end if
                    end if
                    exit
                end do
            end if
        end do
    end associate
    deallocate(B%displaced)

    end subroutine SourceBatch

    subroutine TransferBatch(Run, q_first, nmodes)
    ! As GetTransfer (cmbmain.f90), with the displaced models
    type(TDerivsRun), target, intent(in) :: Run
    integer, intent(in) :: q_first, nmodes
    type(TEvolutionBatch), allocatable, target :: B
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: y(:, :, :), w(:, :)
    real(dl) tau, atol
    integer ind, i

    allocate(B)
    associate(State => Run%Base, CP => Run%Base%CP)
        call SetupLockstep(Run, B, State%MT%q_trans, q_first, nmodes, .true., y, w, tau)
        if (global_error_flag /= 0) return
        atol = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
        if (CP%Transfer%high_precision) atol = atol/HighPrecisionTolFactor(B%lane(1)%q)
        ind = 1
        B%lane(:)%tau_dense_limit = State%transfer_times(State%num_transfer_redshifts)

        do i = 1, State%num_transfer_redshifts
            call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(i), atol, ind, rk, w)
            if (global_error_flag /= 0) return
            call OutputTransfers(Run, B, y, tau, i)
        end do
    end associate
    deallocate(B%displaced)

    end subroutine TransferBatch

    end module GaugeInterfaceDerivs
