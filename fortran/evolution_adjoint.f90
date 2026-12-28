    ! Adjoint of the evolution of the scalar perturbations, for gradients of functions of the CMB power spectra.
    !
    ! The calculation of the time sources is an ordinary one, with EvolutionStore%active set so that the accepted
    ! integrator steps and the changes of variables of each batch of modes are kept. ScalarEvolutionSweep then goes
    ! backwards through them with the cotangents dL/dS of the sources, re-evaluating the stages of each step, giving
    !   - dL/dk for each source wavenumber, at fixed times and background
    !   - dL/dB for the time-only quantities B used by the equations (TScalarBackground), at fixed times, deposited on
    !     a grid in log(tau) with cubic weights
    !   - the cotangents of the initial variables and of the variables after each switch, which also depend on the
    !     parameters.
    ! ScalarEvolutionContraction evaluates all the parameter-dependent terms, weighted by these cotangents, for a
    ! neighbouring model, so that differences between neighbouring models give dL/dp. Time steps, switch times and
    ! the start time are those of the base model.
    !
    ! The transposed equations are generated from equations/scalar.eqs (equations_adjoint.f90). The initial conditions
    ! and switches are linear in the variables and use the same routines as the forward calculation.
    module ScalarEvolutionAdjoint
    use precision
    use config
    use results
    use GaugeInterface
    use GaugeInterfaceBatch
    use ScalarAdjointKernels
    use RungeKutta75Module, only: rk75_a, rk75_b, rk75_c, rk75_interp
    implicit none
    private

    integer, parameter :: W = batch_width
    integer, parameter :: num_stages = 9, end_stage = num_stages + 1
    integer, parameter :: num_sources_max = 3

    ! Results of the backward sweep of a batch needed to evaluate the terms of neighbouring models
    type TBatchAdjoint
        type(EvolutionVars) :: start(W) ! modes before the first step
        real(dl), allocatable :: ybar0(:, :) ! cotangent of the initial variables (mode, variable)
    end type TBatchAdjoint

    ! The state of the backward evolution of a batch
    type TSweep
        type(TEvolutionBatch), allocatable :: B
        type(TScalarBackground) :: background
        integer :: nv = 0 ! array size of the variables of a mode
        ! Cotangent of the background from one evaluation, before it is added to the grid
        real(dl), allocatable :: background_bar(:)
        ! Cotangents of k, k2 and the hierarchy coefficients
        real(dl) :: kbar(W) = 0, k2bar(W) = 0
        real(dl), dimension(W, max_l_evolve) :: denlkbar = 0, denlk2bar = 0, polfackbar = 0, Kfbar = 0
        ! Cotangent of the background on the grid (quantity, node)
        real(dl), allocatable :: grid(:, :)
    end type TSweep

    type(TBatchAdjoint), allocatable :: Adjoints(:)
    ! Set by SetBackgroundGrid: conformal age of the base model, and the background grid. The nodes are spaced in
    ! u = ln(tau): uniform intervals of width grid_du, each divided further where the thermal history needs it
    real(dl) :: base_tau0 = 0, grid_tau_min = 0, grid_du = 0
    real(dl), allocatable :: node_u(:) ! u of the nodes
    real(dl), allocatable :: node_weights(:, :) ! inverse denominators of the cubic through nodes i to i+3
    integer, allocatable :: interval_node(:) ! the first node of each uniform interval
    ! Largest error of the linear interpolation of ln(opacity) between nodes, and largest division of an interval
    real(dl), parameter :: grid_tolerance = 1e-5_dl
    integer, parameter :: max_division = 128
    integer :: num_nu = 0, num_q = 0

    public GetEvolutionSizes, SetBackgroundGrid, SetEvolutionRecording, FreeEvolutionRecord, ScalarEvolutionSweep, &
        ScalarEvolutionContraction

    contains

    subroutine SetEvolutionRecording(active)
    ! Keep the evolution of the source modes in the following calculations of the time sources
    integer, intent(in) :: active

    EvolutionStore%active = active /= 0

    end subroutine SetEvolutionRecording

    subroutine FreeEvolutionRecord

    EvolutionStore%active = .false.
    if (allocated(EvolutionStore%batch)) deallocate(EvolutionStore%batch)
    if (allocated(Adjoints)) deallocate(Adjoints)

    end subroutine FreeEvolutionRecord

    subroutine CheckSupported(State)
    type(CAMBdata), target :: State
    character(len=:), allocatable :: message

    call SetActiveState(State)
    if (.not. State%flat) then
        call GlobalError('Adjoint: the evolution adjoint only supports flat models', error_unsupported_params)
        return
    end if
    message = ScalarAdjointUnsupported()
    if (message /= '') then
        call GlobalError('Adjoint: ' // message, error_unsupported_params)
    else if (.not. allocated(EvolutionStore%batch) .or. .not. allocated(State%ScalarTimeSources)) then
        call GlobalError('Adjoint: the evolution was not recorded', error_unsupported_params)
    end if

    end subroutine CheckSupported

    subroutine GetEvolutionSizes(State, sizes)
    ! Number of background quantities, batches, accepted steps, and the size of the record in MB
    type(CAMBdata), target :: State
    integer, intent(out) :: sizes(4)
    integer ib
    real(dl) bytes

    sizes = 0
    call CheckSupported(State)
    if (global_error_flag /= 0) return
    sizes(1) = ScalarBackgroundSize(CP%Nu_mass_eigenstates, State%NuPerturbations%nqmax)
    sizes(2) = size(EvolutionStore%batch)
    bytes = 0
    do ib = 1, size(EvolutionStore%batch)
        associate(R => EvolutionStore%batch(ib)%modes)
            sizes(3) = sizes(3) + R%steps%nstep
            bytes = bytes + 4._dl*size(R%steps%y) + 36._dl*size(R%steps%x) &
                + real(R%nswitch, dl)*(storage_size(R%switches(1))/8 + 16*EvolutionStore%batch(ib)%final%lane(1)%nvar)
        end associate
    end do
    sizes(4) = nint(bytes/1e6_dl)

    end subroutine GetEvolutionSizes

    subroutine SetBackgroundGrid(State, nbase, ngrid)
    ! Make the grid of times of the background quantities for the sweep of the recorded evolution, returning its
    ! number of nodes. It has nbase nodes uniform in ln(tau), with more where the ionization changes too fast for
    ! them (e.g. sharp reionization)
    type(CAMBdata), target :: State
    integer, intent(in) :: nbase
    integer, intent(out) :: ngrid
    integer, allocatable :: division(:)
    real(dl) u, v(4)
    integer i, j, m, ib

    ngrid = 0
    call CheckSupported(State)
    if (global_error_flag /= 0) return
    if (nbase < 4) then
        call GlobalError('Adjoint: the background grid needs at least four nodes', error_unsupported_params)
        return
    end if
    base_tau0 = State%tau0
    grid_tau_min = huge(1._dl)
    do ib = 1, size(EvolutionStore%batch)
        grid_tau_min = min(grid_tau_min, 0.97_dl*EvolutionStore%batch(ib)%taustart)
    end do
    grid_du = log(base_tau0/grid_tau_min)/(nbase - 1)
    allocate(division(nbase - 1), source=2)
    do j = 1, nbase - 1
        u = log(grid_tau_min) + (j - 1)*grid_du
        do while (division(j) < max_division)
            if (all([(InterpolationError(u + (m - 1)*grid_du/division(j), grid_du/division(j)), &
                m=1, division(j))] <= grid_tolerance)) exit
            division(j) = 2*division(j)
        end do
        ! (two is only used to test the midpoint)
        if (division(j) == 2) then
            if (InterpolationError(u, grid_du) <= grid_tolerance) division(j) = 1
        end if
    end do
    ! Neighbouring intervals differ by at most a factor of two, to keep the cubic interpolation well behaved
    do j = 2, nbase - 1
        division(j) = max(division(j), division(j - 1)/2)
    end do
    do j = nbase - 2, 1, -1
        division(j) = max(division(j), division(j + 1)/2)
    end do

    ngrid = sum(division) + 1
    if (allocated(node_u)) deallocate(node_u, node_weights, interval_node)
    allocate(node_u(ngrid), node_weights(4, ngrid - 3), interval_node(nbase - 1))
    i = 0
    do j = 1, nbase - 1
        interval_node(j) = i + 1
        do m = 1, division(j)
            i = i + 1
            node_u(i) = log(grid_tau_min) + (j - 1 + real(m - 1, dl)/division(j))*grid_du
        end do
    end do
    node_u(ngrid) = log(base_tau0)
    do i = 1, ngrid - 3
        v = node_u(i:i + 3)
        do m = 1, 4
            node_weights(m, i) = 1/product(v(m) - v, mask=v /= v(m))
        end do
    end do

    contains

    real(dl) function InterpolationError(u1, du) result(error)
    ! of the linear interpolation of ln(opacity) from u1 to u1 + du, at the middle
    real(dl), intent(in) :: u1, du

    error = abs(LogOpacity(u1 + du/2) - (LogOpacity(u1) + LogOpacity(u1 + du))/2)

    end function InterpolationError

    real(dl) function LogOpacity(u1)
    real(dl), intent(in) :: u1
    real(dl) tau, a, cs2, opacity

    tau = min(base_tau0, max(State%ThermoData%tauminn, exp(u1)))
    call State%ThermoData%Values(tau, a, cs2, opacity)
    LogOpacity = log(max(opacity, tiny(1._dl)))

    end function LogOpacity

    end subroutine SetBackgroundGrid

    subroutine ScalarEvolutionSweep(State, nk, nsrc, nt, S_bar, ngrid, nb, B_grid, k_bar)
    ! From S_bar = dL/dS for the time sources to B_grid = dL/dB and k_bar = dL/dk
    type(CAMBdata), target :: State
    integer, intent(in) :: nk, nsrc, nt, ngrid, nb
    real(dl), intent(in) :: S_bar(nk, nsrc, nt)
    real(dl), intent(out) :: B_grid(nb, ngrid), k_bar(nk)
    type(TSweep), allocatable :: Sweep
    integer ib

    B_grid = 0
    k_bar = 0
    call CheckSupported(State)
    if (global_error_flag /= 0) return
    ! Neutrino switch times etc. are module variables, so may be from a different calculation done since
    call GaugeInterface_Init
    num_nu = CP%Nu_mass_eigenstates
    num_q = State%NuPerturbations%nqmax
    if (any(shape(State%ScalarTimeSources%LinearSrc) /= [nk, nsrc, nt]) .or. &
        nb /= ScalarBackgroundSize(num_nu, num_q) .or. nsrc > num_sources_max) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    if (.not. allocated(node_u)) then
        call GlobalError('Adjoint: the background grid has not been set', error_unsupported_params)
        return
    else if (ngrid /= size(node_u) .or. base_tau0 /= State%tau0) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    if (allocated(Adjoints)) deallocate(Adjoints)
    allocate(Adjoints(size(EvolutionStore%batch)))

    !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Sweep, ib)
    allocate(Sweep)
    allocate(Sweep%grid(nb, ngrid), source=0._dl)
    allocate(Sweep%background_bar(nb), source=0._dl)
    !$OMP DO SCHEDULE(DYNAMIC)
    do ib = 1, size(EvolutionStore%batch)
        call BatchSweep(Sweep, ib, nk, nsrc, nt, S_bar, k_bar)
    end do
    !$OMP END DO
    !$OMP CRITICAL
    B_grid = B_grid + Sweep%grid
    !$OMP END CRITICAL
    !$OMP END PARALLEL

    end subroutine ScalarEvolutionSweep

    subroutine BatchSweep(Sweep, ib, nk, nsrc, nt, S_bar, k_bar)
    type(TSweep), intent(inout) :: Sweep
    integer, intent(in) :: ib, nk, nsrc, nt
    real(dl), intent(in) :: S_bar(nk, nsrc, nt)
    real(dl), intent(inout) :: k_bar(nk)
    ! Variables of all modes are arrays of length W*nv, with the mode index first.
    ! ybar: cotangent of the variables at the current time
    ! y, f: the variables and derivatives for the stages of a step, and at its end (index end_stage)
    ! g: cotangents of the variables from the derivative of each stage; g(:, end_stage) that of the end of the step
    ! fbar: cotangents of the derivatives from outputs interpolated within the step
    ! endbar: cotangent of the derivative at the end of the step from it being the first stage of the next one
    real(dl), allocatable :: ybar(:), endbar(:), y(:, :), f(:, :), g(:, :), fbar(:, :), apbar(:), yt(:), gt(:)
    real(dl) x, h, xend, t_boundary, weights(end_stage), c(end_stage), sbar(W, 3), k, eps
    integer m, s, i, isw, it, n, ny, lmax, q
    ! chain: the next step starts with the end of this one. active: something later depends on the current variables.
    ! dense: fbar is not zero
    logical chain, active, dense

    associate(rec => EvolutionStore%batch(ib), R => EvolutionStore%batch(ib)%modes)
        call StartBatch(Sweep, rec)
        ny = W*Sweep%nv
        allocate(ybar(ny), endbar(ny), source=0._dl)
        allocate(y(ny, end_stage), f(ny, end_stage), g(ny, end_stage), fbar(ny, end_stage), apbar(ny), yt(ny), gt(ny))
        isw = R%nswitch
        it = nt
        chain = .false.
        active = .false.
        do s = R%steps%nstep, 1, -1
            x = R%steps%x(s)
            h = R%steps%h(s)
            xend = R%steps%xend(s)
            ! Changes of variables made after this step, at time t_boundary
            t_boundary = xend
            do while (isw > 0)
                if (R%switches(isw)%step < s) exit
                if (R%switches(isw)%tau > 0) t_boundary = min(t_boundary, R%switches(isw)%tau)
                call UndoChange(Sweep, rec%nmodes, R%switches(isw), ybar)
                isw = isw - 1
            end do
            if (.not. active) then
                ! (some sources are zero at late times)
                do while (it >= 2)
                    if (State%TimeSteps%points(it) <= x) exit
                    call SourceCotangents(rec, nsrc, it, nk, S_bar, sbar)
                    active = any(sbar /= 0)
                    if (active) exit
                    it = it - 1
                end do
                if (.not. active) cycle
            end if

            n = R%steps%n(s)
            if (rec%nmodes == 1) n = W*n
            dense = t_boundary < xend
            if (it >= 2) dense = dense .or. (State%TimeSteps%points(it) > x)

            ! Repeat the step
            if (chain) then
                y(1:n, end_stage) = y(1:n, 1)
                f(1:n, end_stage) = f(1:n, 1)
            end if
            associate(ys => R%steps%y(R%steps%first(s) + 1:R%steps%first(s) + R%steps%n(s)))
                if (rec%nmodes == 1) then
                    do i = 1, size(ys)
                        y(W*(i - 1) + 1:W*i, 1) = ys(i)
                    end do
                else
                    y(1:n, 1) = ys
                end if
            end associate
            call Evaluate(Sweep, n, x, y(:, 1), f(:, 1))
            do i = 2, num_stages
                y(1:n, i) = y(1:n, 1)
                call AddColumns(n, ny, i - 1, h*rk75_a(i, 1:i - 1), f, y(:, i))
                ! The last one is only needed for the solution at the end and to interpolate
                if (i < num_stages .or. dense .or. .not. chain) &
                    call Evaluate(Sweep, n, StageTime(x, h, xend, i), y(:, i), f(:, i))
            end do
            if (.not. chain) then
                y(1:n, end_stage) = y(1:n, 1)
                call AddColumns(n, ny, num_stages, h*rk75_b, f, y(:, end_stage))
                if (dense) call Evaluate(Sweep, n, xend, y(:, end_stage), f(:, end_stage))
            end if

            ! Changes of variables part way through the step, at the interpolated solution
            if (dense) fbar(1:n, :) = 0
            if (t_boundary < xend) then
                call DenseWeights(x, xend, t_boundary, weights)
                call AddToColumns(n, ny, weights, ybar, fbar)
                g(1:n, end_stage) = 0
            else
                g(1:n, end_stage) = ybar(1:n)
                ybar = 0
            end if
            ! Sources
            do while (it >= 2)
                if (State%TimeSteps%points(it) <= x) exit
                associate(tau => State%TimeSteps%points(it))
                    call SourceCotangents(rec, nsrc, it, nk, S_bar, sbar)
                    if (any(sbar /= 0)) then
                        apbar(1:n) = 0
                        if (tau < xend) then
                            call DenseWeights(x, xend, tau, weights)
                            yt(1:n) = y(1:n, 1)
                            call AddColumns(n, ny, end_stage, weights, f, yt)
                            gt(1:n) = 0
                            call Transpose(Sweep, tau, n, yt, apbar, gt, sbar=sbar)
                            ybar(1:n) = ybar(1:n) + gt(1:n)
                            call AddToColumns(n, ny, weights, gt, fbar)
                        else
                            call Transpose(Sweep, tau, n, y(:, end_stage), apbar, g(:, end_stage), sbar=sbar)
                        end if
                    end if
                end associate
                it = it - 1
            end do
            ! The derivative at the end, then the stages in reverse order
            if (chain .or. dense) then
                apbar(1:n) = 0
                if (chain) apbar(1:n) = endbar(1:n)
                if (dense) apbar(1:n) = apbar(1:n) + fbar(1:n, end_stage)
                call Transpose(Sweep, xend, n, y(:, end_stage), apbar, g(:, end_stage))
            end if
            ! The first stage is the derivative at the end of the previous step if nothing changed in between
            chain = .false.
            if (s > 1) then
                chain = R%steps%xend(s - 1) == x .and. R%steps%n(s - 1) == R%steps%n(s)
                if (chain .and. isw > 0) chain = R%switches(isw)%step < s - 1
            end if
            do i = num_stages, 1, -1
                if (dense) then
                    apbar(1:n) = fbar(1:n, i)
                else
                    apbar(1:n) = 0
                end if
                c = 0
                c(i + 1:num_stages) = h*rk75_a(i + 1:num_stages, i)
                c(end_stage) = h*rk75_b(i)
                call AddColumns(n, ny, end_stage, c, g, apbar)
                if (i == 1 .and. chain) then
                    endbar(1:n) = apbar(1:n)
                else
                    g(1:n, i) = 0
                    call Transpose(Sweep, StageTime(x, h, xend, i), n, y(:, i), apbar, g(:, i))
                end if
            end do
            c = 1
            if (chain) c(1) = 0
            call AddColumns(n, ny, end_stage, c, g, ybar)
        end do
        do while (isw > 0)
            call UndoChange(Sweep, rec%nmodes, R%switches(isw), ybar)
            isw = isw - 1
        end do

        ! Initial conditions, and their dependence on k
        Adjoints(ib)%start = Sweep%B%lane
        allocate(Adjoints(ib)%ybar0, source=reshape(ybar, [W, Sweep%nv]))
        do m = 1, rec%nmodes
            q = rec%q_first + m - 1
            associate(B => Sweep%B)
                k = B%lane(m)%k_buf
                eps = 1e-5_dl
                k_bar(q) = Sweep%kbar(m) + 2*k*Sweep%k2bar(m)
                lmax = B%lane(m)%MaxlNeeded
                k_bar(q) = k_bar(q) + sum(Sweep%denlkbar(m, 1:lmax)*B%denlk(m, 1:lmax) &
                    + Sweep%denlk2bar(m, 1:lmax)*B%denlk2(m, 1:lmax) &
                    + Sweep%polfackbar(m, 1:lmax)*B%polfack(m, 1:lmax))/k
                k_bar(q) = k_bar(q) + (InitialTerm(B%lane(m), Adjoints(ib)%ybar0(m, :), rec%taustart, 1 + eps) &
                    - InitialTerm(B%lane(m), Adjoints(ib)%ybar0(m, :), rec%taustart, 1 - eps))/(2*eps*k)
            end associate
        end do
    end associate

    end subroutine BatchSweep

    subroutine StartBatch(Sweep, rec)
    ! The batch as it was at the end of the evolution. A mode evolved alone is copied to every lane
    type(TSweep), intent(inout) :: Sweep
    type(TBatchRecord), intent(in) :: rec
    integer m, lmax

    if (allocated(Sweep%B)) deallocate(Sweep%B)
    allocate(Sweep%B, source=rec%final)
    associate(B => Sweep%B)
        B%nmodes = merge(W, rec%nmodes, rec%nmodes == 1)
        if (rec%nmodes == 1) B%lane(2:W) = B%lane(1)
        nullify(B%OutputSources, B%CustomSources)
        lmax = B%lane(1)%MaxlNeeded
        do m = 1, W
            B%k(m) = B%lane(m)%k_buf
            B%k2(m) = B%lane(m)%k2_buf
            B%denlk(m, 1:lmax) = B%lane(m)%denlk(1:lmax)
            B%denlk2(m, 1:lmax) = B%lane(m)%denlk2(1:lmax)
            B%polfack(m, 1:lmax) = B%lane(m)%polfack(1:lmax)
            B%Kf(m, 1:lmax) = B%lane(m)%Kf(1:lmax)
        end do
        Sweep%nv = B%lane(1)%nvar
        call SetLayout(B)
    end associate
    Sweep%kbar = 0
    Sweep%k2bar = 0
    Sweep%denlkbar = 0
    Sweep%denlk2bar = 0
    Sweep%polfackbar = 0
    Sweep%Kfbar = 0

    end subroutine StartBatch

    subroutine SetLayout(B)
    ! Which modes use the tight coupling equations, and whether all have the same variables
    type(TEvolutionBatch), intent(inout) :: B
    integer m

    B%tight = B%lane(:)%TightSwitchoffTime < base_tau0 + 1
    B%uniform = .true.
    do m = 2, W
        B%uniform = B%uniform .and. SameScalarVariables(B%lane(1), B%lane(m))
    end do

    end subroutine SetLayout

    real(dl) function StageTime(x, h, xend, i) result(t)
    real(dl), intent(in) :: x, h, xend
    integer, intent(in) :: i

    t = merge(xend, x + rk75_c(i)*h, i == num_stages)

    end function StageTime

    subroutine AddColumns(n, ny, ncol, c, f, y)
    ! y = y + sum_j c(j)*f(:, j)
    integer, intent(in) :: n, ny, ncol
    real(dl), intent(in) :: c(ncol), f(ny, ncol)
    real(dl), intent(inout) :: y(n)
    integer j, m, col(end_stage)

    m = 0
    do j = 1, ncol
        if (c(j) /= 0) then
            m = m + 1
            col(m) = j
        end if
    end do
    ! Several at a time, to need fewer passes through y
    do j = 1, m - 3, 4
        associate(j1 => col(j), j2 => col(j + 1), j3 => col(j + 2), j4 => col(j + 3))
            y = y + (c(j1)*f(1:n, j1) + c(j2)*f(1:n, j2) + c(j3)*f(1:n, j3) + c(j4)*f(1:n, j4))
        end associate
    end do
    select case (mod(m, 4))
    case (1)
        y = y + c(col(m))*f(1:n, col(m))
    case (2)
        y = y + (c(col(m - 1))*f(1:n, col(m - 1)) + c(col(m))*f(1:n, col(m)))
    case (3)
        y = y + (c(col(m - 2))*f(1:n, col(m - 2)) + c(col(m - 1))*f(1:n, col(m - 1)) + c(col(m))*f(1:n, col(m)))
    end select

    end subroutine AddColumns

    subroutine AddToColumns(n, ny, c, ybar, fbar)
    ! Transpose of AddColumns for f
    integer, intent(in) :: n, ny
    real(dl), intent(in) :: c(end_stage), ybar(n)
    real(dl), intent(inout) :: fbar(ny, end_stage)
    integer j

    do j = 1, end_stage
        if (c(j) /= 0) fbar(1:n, j) = fbar(1:n, j) + c(j)*ybar
    end do

    end subroutine AddToColumns

    subroutine Evaluate(Sweep, n, t, y, yprime)
    type(TSweep), intent(inout) :: Sweep
    integer, intent(in) :: n
    real(dl), intent(in) :: t, y(n)
    real(dl), intent(out) :: yprime(n)

    yprime = 0
    call derivs_batch(Sweep%B, n, t, y, yprime)

    end subroutine Evaluate

    subroutine DenseWeights(x, xend, t, weights)
    ! The solution at t interpolated in a step is y(x) + sum_i weights(i) f_i (see RungeKutta75)
    real(dl), intent(in) :: x, xend, t
    real(dl), intent(out) :: weights(end_stage)
    integer, parameter :: stages(8) = [1, 4, 5, 6, 7, 8, 9, end_stage]
    real(dl) theta
    integer j

    theta = (t - x)/(xend - x)
    weights = 0
    do j = 1, 8
        weights(stages(j)) = (xend - x)*theta*(rk75_interp(1, j) + theta*(rk75_interp(2, j) &
            + theta*(rk75_interp(3, j) + theta*(rk75_interp(4, j) + theta*(rk75_interp(5, j) &
            + theta*rk75_interp(6, j))))))
    end do

    end subroutine DenseWeights

    subroutine SourceCotangents(rec, nsrc, it, nk, S_bar, sbar)
    ! dL/d(source) of each mode at time step it
    type(TBatchRecord), intent(in) :: rec
    integer, intent(in) :: nsrc, it, nk
    real(dl), intent(in) :: S_bar(nk, nsrc, *)
    real(dl), intent(out) :: sbar(W, 3)
    integer m, q

    sbar = 0
    do m = 1, rec%nmodes
        q = rec%q_first + m - 1
        ! (sources not calculated, see CalcScalarSources, are zero whatever the parameters)
        if (any(State%ScalarTimeSources%LinearSrc(q, :, it) /= 0)) sbar(m, 1:nsrc) = S_bar(q, :, it)
    end do

    end subroutine SourceCotangents

    subroutine Transpose(Sweep, t, n, y, apbar, aybar, sbar, pig_bar, pigdot_bar)
    ! Transposed equations (and sources, if sbar is present) of all modes at (t, y), accumulating into aybar and the
    ! cotangents of the inputs. apbar is destroyed. Modes with different variables are evaluated in groups.
    type(TSweep), intent(inout) :: Sweep
    real(dl), intent(in) :: t
    integer, intent(in) :: n
    real(dl), intent(in) :: y(W, n/W)
    real(dl), intent(inout) :: apbar(W, n/W), aybar(W, n/W)
    real(dl), intent(in), optional :: sbar(W, 3), pig_bar(W), pigdot_bar(W)
    logical done(W), group(W)
    integer m, r, neq
    real(dl) sb(W, 3), pig(W), pigdot(W)
    real(dl), allocatable :: ap(:, :)

    sb = 0
    pig = 0
    pigdot = 0
    if (present(sbar)) sb = sbar
    if (present(pig_bar)) pig = pig_bar
    if (present(pigdot_bar)) pigdot = pigdot_bar
    associate(B => Sweep%B)
        if (B%uniform) then
            call Kernel(1, apbar, sb, pig, pigdot)
        else
            ! Modes without cotangents are not needed (and can have more than n/W variables)
            done = [(all(apbar(m, :) == 0) .and. all(sb(m, :) == 0) .and. pig(m) == 0 .and. pigdot(m) == 0, m=1, W)]
            do r = 1, W
                if (done(r)) cycle
                do m = 1, W
                    group(m) = SameScalarVariables(B%lane(r), B%lane(m))
                end do
                done = done .or. group
                neq = B%lane(r)%ScalEqsToPropagate
                if (allocated(ap)) deallocate(ap)
                allocate(ap(W, n/W), source=0._dl)
                do m = 1, neq
                    ap(:, m) = merge(apbar(:, m), 0._dl, group)
                end do
                call Kernel(r, ap, merge(sb, 0._dl, spread(group, 2, 3)), merge(pig, 0._dl, group), &
                    merge(pigdot, 0._dl, group))
            end do
        end if
    end associate
    call Deposit(Sweep, size(Sweep%background_bar), t)

    contains

    subroutine Kernel(r, ap, sb, pig, pigdot)
    ! for the modes with the variables of mode r, with the cotangents of the others zero
    integer, intent(in) :: r
    real(dl), intent(inout) :: ap(W, n/W)
    real(dl), intent(in) :: sb(W, 3), pig(W), pigdot(W)

    associate(B => Sweep%B)
        call ScalarBackground(B%lane(r), t, present(sbar), Sweep%background)
        call ScalarAdjointKernel(B%lane(r), W*B%lane(r)%ScalEqsToPropagate, t, Sweep%background, B%k, B%k2, &
            B%denlk, B%denlk2, B%polfack, B%Kf, B%tight, present(sbar), y, ap, sb, pig, pigdot, aybar, &
            Sweep%background_bar, Sweep%kbar, Sweep%k2bar, Sweep%denlkbar, Sweep%denlk2bar, Sweep%polfackbar, &
            Sweep%Kfbar)
    end associate

    end subroutine Kernel

    end subroutine Transpose

    subroutine Deposit(Sweep, nb, t)
    ! Move the background cotangent at time t to the grid, with cubic interpolation weights
    type(TSweep), intent(inout) :: Sweep
    integer, intent(in) :: nb
    real(dl), intent(in) :: t
    real(dl) u, d(4), weights(4)
    integer i, n

    n = size(node_u)
    u = log(t)
    i = interval_node(max(1, min(size(interval_node), int((u - node_u(1))/grid_du) + 1)))
    do while (i < n - 1)
        if (node_u(i + 1) >= u) exit
        i = i + 1
    end do
    ! the cubic through nodes i to i+3, with t between the middle two where possible
    i = max(1, min(n - 3, i - 1))
    d = u - node_u(i:i + 3)
    weights = node_weights(:, i)*[d(2)*d(3)*d(4), d(1)*d(3)*d(4), d(1)*d(2)*d(4), d(1)*d(2)*d(3)]
    call AddNodes(Sweep%background_bar, Sweep%grid(:, i:i + 3))

    contains

    subroutine AddNodes(values, grid)
    real(dl), intent(inout) :: values(nb), grid(nb, 4)
    integer j

    do j = 1, nb
        grid(j, 1) = grid(j, 1) + weights(1)*values(j)
        grid(j, 2) = grid(j, 2) + weights(2)*values(j)
        grid(j, 3) = grid(j, 3) + weights(3)*values(j)
        grid(j, 4) = grid(j, 4) + weights(4)*values(j)
        values(j) = 0
    end do

    end subroutine AddNodes

    end subroutine Deposit

    subroutine UndoChange(Sweep, nmodes, S, ybar)
    ! Transpose of the change of variables S of one mode: from the cotangent of the variables after it to that before.
    ! The changes are linear, so the matrix is found by applying them to unit vectors
    type(TSweep), intent(inout) :: Sweep
    integer, intent(in) :: nmodes
    type(TScalarSwitchRecord), intent(inout) :: S
    real(dl), intent(inout) :: ybar(W, Sweep%nv)
    type(TEvolutionLayout) EV, EVout
    real(dl) after(Sweep%nv), column(Sweep%nv), before(Sweep%nv), pig_bar(W), pigdot_bar(W)
    logical active
    real(dl), allocatable :: y(:, :), apbar(:, :), g(:, :)
    integer i, m, neq

    m = S%lane
    after = ybar(m, :)
    S%ybar = after
    neq = S%EV%ScalEqsToPropagate
    before = 0
    active = any(after /= 0)
    column = 0
    EV = S%EV
    if (S%kind == record_promote) then
        EVout = EV
        EVout%TightCoupling = .false.
        call SetupScalarArrayIndices(EVout)
    else
        call SetScalarSwitchLayout(EV, EVout, S%sw)
    end if
    EV%pig = 0
    EV%pigdot = 0
    do i = 1, merge(neq, 0, active)
        column(i) = 1
        before(i) = Changed(column)
        column(i) = 0
    end do
    pig_bar = 0
    pigdot_bar = 0
    if (active .and. S%kind == record_switch .and. S%sw%next == S%EV%TightSwitchoffTime) then
        ! The variables after tight coupling also depend on the photon anisotropic stress and its derivative
        ! (and on the wavenumber, through k/opacity multiplying them for l=3)
        EV%pig = 1
        pig_bar(m) = Changed(column)
        EV%pig = 0
        EV%pigdot = 1
        pigdot_bar(m) = Changed(column)
        EV%pig = S%EV%pig
        EV%pigdot = S%EV%pigdot
        EV%k_buf = 1
        Sweep%kbar(m) = Sweep%kbar(m) + Changed(column)
        EV%k_buf = 0
        Sweep%kbar(m) = Sweep%kbar(m) - Changed(column)
    end if

    if (nmodes == 1) then
        do i = 1, W
            Sweep%B%lane(i)%TEvolutionLayout = S%EV
        end do
    else
        Sweep%B%lane(m)%TEvolutionLayout = S%EV
    end if
    call SetLayout(Sweep%B)
    ybar(m, :) = before
    if (pig_bar(m) /= 0 .or. pigdot_bar(m) /= 0) then
        allocate(y(W, neq))
        do i = 1, W
            y(i, :) = S%y(1:neq)
        end do
        allocate(apbar(W, neq), g(W, neq), source=0._dl)
        call Transpose(Sweep, S%tau, W*neq, y, apbar, g, pig_bar=pig_bar, pigdot_bar=pigdot_bar)
        ybar(m, 1:neq) = ybar(m, 1:neq) + g(m, :)
    end if

    contains

    real(dl) function Changed(y)
    ! after . (the variables y before the change, of the mode EV, as changed)
    real(dl), intent(in) :: y(Sweep%nv)
    real(dl) yout(Sweep%nv)

    if (S%kind == record_promote) then
        call CopyScalarVariableArray(y, yout, EV, EVout)
    else
        call SwitchScalarVariables(EV, EVout, y, yout, S%tau, S%sw)
    end if
    Changed = dot_product(after, yout)

    end function Changed

    end subroutine UndoChange

    real(dl) function InitialTerm(EV0, ybar, taustart, kfactor) result(term)
    ! ybar . (initial variables) for the current model, with the wavenumber of the mode EV0 multiplied by kfactor
    type(EvolutionVars), intent(in) :: EV0
    real(dl), intent(in) :: ybar(:), taustart, kfactor
    type(EvolutionVars) EV
    real(dl) y(EV0%nvar)

    EV = EV0
    EV%q = EV0%q*kfactor
    EV%q2 = EV%q**2
    EV%ThermoData => State%ThermoData
    call initial(EV, y, taustart)
    term = dot_product(ybar, y)

    end function InitialTerm

    subroutine SetNeighbourState(Base, Model)
    ! Make the neighbouring model the active one, set up so that the recorded evolution of Base can be used with it
    type(CAMBdata), target :: Base, Model

    call SetBaseSwitchTimes(Base)
    call SetActiveState(Model)
    ! The number of neutrino momenta depends on thresholds in the masses: use that of the recorded evolution
    if (State%NuPerturbations%nqmax /= num_q) State%NuPerturbations = Base%NuPerturbations
    ! The thermal history of a model without transfer functions may start later than the evolution does
    if (grid_tau_min < State%ThermoData%tauminn) call State%ThermoData%Init(State, grid_tau_min)

    end subroutine SetNeighbourState

    subroutine SetBaseSwitchTimes(Base)
    ! The neutrino switch times etc. of Base, which identify the recorded switches. They are module variables, so may
    ! be from another model (e.g. a neighbouring one whose background was calculated since)
    type(CAMBdata), target :: Base

    call SetActiveState(Base)
    call GaugeInterface_Init

    end subroutine SetBaseSwitchTimes

    subroutine ScalarEvolutionContraction(Base, Model, ngrid, nb, B_grid, value)
    ! The terms of the backward sweep that depend on the parameters, sum(cotangent*quantity), evaluated for Model (a
    ! neighbouring model of Base, with its background and thermal history): the time-only quantities on the grid,
    ! the initial conditions and the changes of variables
    type(CAMBdata), target :: Base, Model
    integer, intent(in) :: ngrid, nb
    real(dl), intent(in) :: B_grid(nb, ngrid)
    real(dl), intent(out) :: value
    type(EvolutionVars) EVfull, EVfree
    type(TEvolutionLayout) EV, EVout
    type(TScalarBackground) background
    real(dl) values(nb), tau, grid_sum
    real(dl), allocatable :: y(:)
    integer i, ib, m, isw

    value = 0
    if (.not. allocated(Adjoints) .or. nb /= ScalarBackgroundSize(num_nu, num_q)) then
        call GlobalError('Adjoint: the backward sweep has not been run', error_unsupported_params)
        return
    end if
    call SetNeighbourState(Base, Model)
    if (global_error_flag /= 0) return
    if (.not. State%flat .or. CP%Nu_mass_eigenstates /= num_nu) then
        call GlobalError('Adjoint: neighbouring model with different structure', error_unsupported_params)
    else
        ! Modes with all the variables and with the approximations that replace them, so that together all the
        ! quantities are calculated
        EVfull = Adjoints(1)%start(1)
        EVfull%ThermoData => State%ThermoData
        EVfull%no_phot_multpoles = .false.
        EVfull%nu_fluid = .false.
        EVfull%nq(1:num_nu) = num_q
        EVfull%evolve_TM = EVfull%evolve_baryon_cs
        EVfree = EVfull
        EVfree%no_phot_multpoles = .true.
        EVfree%nu_fluid = .true.
        grid_sum = 0
        !$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(i, tau, values), FIRSTPRIVATE(background), &
        !$OMP REDUCTION(+:grid_sum), &
        !$OMP SCHEDULE(STATIC, 16)
        do i = 1, ngrid
            if (all(B_grid(:, i) == 0)) cycle
            tau = exp(node_u(i))
            call ScalarBackground(EVfull, tau, .true., background)
            call ScalarBackground(EVfree, tau, .true., background)
            ! Constants only set at times that use them, needed for the neighbouring nodes too
            background%tau0 = State%tau0
            background%tau_maxvis = State%tau_maxvis
            call ScalarBackgroundToArray(background, num_nu, num_q, values)
            grid_sum = grid_sum + dot_product(B_grid(:, i), values)
        end do
        !$OMP END PARALLEL DO
        value = grid_sum

        do ib = 1, size(Adjoints)
            associate(rec => EvolutionStore%batch(ib), R => EvolutionStore%batch(ib)%modes)
                do m = 1, rec%nmodes
                    value = value + InitialTerm(Adjoints(ib)%start(m), Adjoints(ib)%ybar0(m, :), rec%taustart, 1._dl)
                end do
                do isw = 1, R%nswitch
                    associate(S => R%switches(isw))
                        if (S%kind /= record_switch) cycle
                        if (all(S%ybar == 0)) cycle
                        EV = S%EV
                        EV%ThermoData => State%ThermoData
                        call SetScalarSwitchLayout(EV, EVout, S%sw)
                        if (allocated(y)) deallocate(y)
                        allocate(y(EV%nvar))
                        call SwitchScalarVariables(EV, EVout, S%y, y, S%tau, S%sw)
                        value = value + dot_product(S%ybar, y)
                    end associate
                end do
            end associate
        end do
    end if
    call SetActiveState(Base)

    end subroutine ScalarEvolutionContraction

    end module ScalarEvolutionAdjoint
