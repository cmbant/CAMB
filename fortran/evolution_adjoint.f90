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

    ! The state of the backward (or replayed) evolution of a batch
    type TSweep
        type(TEvolutionBatch), allocatable :: B
        type(TScalarBackground) :: background, background_bar
        integer :: nv = 0 ! array size of the variables of a mode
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
    real(dl), parameter :: grid_tolerance = 3e-6_dl
    integer, parameter :: max_division = 128
    integer :: num_nu = 0, num_q = 0

    public GetEvolutionSizes, SetBackgroundGrid, SetEvolutionRecording, FreeEvolutionRecord, ScalarEvolutionSweep, &
        ScalarEvolutionContraction, ScalarEvolutionReplay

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
    ! ybar: cotangent of the variables at the current time; chain: cotangent of the derivative at the end of a step
    real(dl), allocatable :: ybar(:, :), endbar(:, :), y1(:, :), yn(:, :), yi(:, :), f(:, :, :), fbar(:, :, :), &
        ynbar(:, :), g(:, :)
    real(dl) x, h, xend, t_boundary, weights(8), sbar(W, 3), zero(W), k, eps
    integer m, s, i, j, isw, it, n, ne, lmax, q
    logical chain, has_out

    associate(rec => EvolutionStore%batch(ib), R => EvolutionStore%batch(ib)%modes)
        call StartBatch(Sweep, rec)
        allocate(ybar(W, Sweep%nv), endbar(W, Sweep%nv), source=0._dl)
        zero = 0
        isw = R%nswitch
        it = nt
        chain = .false.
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

            n = R%steps%n(s)
            ne = merge(n, n/W, rec%nmodes == 1)
            if (allocated(y1)) then
                if (size(y1, 2) /= ne) deallocate(y1, yn, yi, f, fbar, ynbar, g)
            end if
            if (.not. allocated(y1)) allocate(y1(W, ne), yn(W, ne), yi(W, ne), f(W, ne, end_stage), &
                fbar(W, ne, end_stage), ynbar(W, ne), g(W, ne))
            if (rec%nmodes == 1) then
                do m = 1, W
                    y1(m, :) = R%steps%y(R%steps%first(s) + 1:R%steps%first(s) + n)
                end do
            else
                y1 = reshape(real(R%steps%y(R%steps%first(s) + 1:R%steps%first(s) + n), dl), [W, ne])
            end if
            call Stages(Sweep, x, h, xend, ne, y1, f, yn)
            has_out = .false.
            if (it >= 2) has_out = State%TimeSteps%points(it) > x
            if (chain .or. has_out .or. t_boundary < xend) call Evaluate(Sweep, xend, yn, f(:, :, end_stage))

            fbar = 0
            if (chain) fbar(:, :, end_stage) = endbar(:, 1:ne)
            ynbar = 0
            ! Cotangent of y1, accumulated in ybar below
            g = ybar(:, 1:ne)
            ybar = 0
            if (t_boundary < xend) then
                ! the changes were made part way through the step, at the interpolated solution
                call DenseWeights(x, h, xend, t_boundary, weights)
                ybar(:, 1:ne) = g
                call AddDense(weights, g, fbar)
            else
                ynbar = g
            end if
            do while (it >= 2)
                if (State%TimeSteps%points(it) <= x) exit
                associate(tau => State%TimeSteps%points(it))
                    call SourceCotangents(rec, nsrc, it, nk, S_bar, sbar)
                    if (any(sbar /= 0)) then
                        g = 0
                        if (tau < xend) then
                            call DenseWeights(x, h, xend, tau, weights)
                            call DenseState(weights, y1, f, yi)
                            call Transpose(Sweep, tau, ne, yi, sbar=sbar, aybar=g)
                            ybar(:, 1:ne) = ybar(:, 1:ne) + g
                            call AddDense(weights, g, fbar)
                        else
                            call Transpose(Sweep, tau, ne, yn, sbar=sbar, aybar=g)
                            ynbar = ynbar + g
                        end if
                    end if
                end associate
                it = it - 1
            end do
            if (any(fbar(:, :, end_stage) /= 0)) &
                call Transpose(Sweep, xend, ne, yn, apbar=fbar(:, :, end_stage), aybar=ynbar)
            ybar(:, 1:ne) = ybar(:, 1:ne) + ynbar
            do j = 1, num_stages
                if (rk75_b(j) /= 0) fbar(:, :, j) = fbar(:, :, j) + h*rk75_b(j)*ynbar
            end do
            do i = num_stages, 2, -1
                if (all(fbar(:, :, i) == 0)) cycle
                call StageState(h, i, y1, f, yi)
                g = 0
                call Transpose(Sweep, StageTime(x, h, xend, i), ne, yi, apbar=fbar(:, :, i), aybar=g)
                ybar(:, 1:ne) = ybar(:, 1:ne) + g
                do j = 1, i - 1
                    if (rk75_a(i, j) /= 0) fbar(:, :, j) = fbar(:, :, j) + h*rk75_a(i, j)*g
                end do
            end do
            ! The first stage is the derivative at the end of the previous step if nothing changed in between
            chain = .false.
            if (s > 1) then
                chain = R%steps%xend(s - 1) == x .and. R%steps%n(s - 1) == n
                if (chain .and. isw > 0) chain = R%switches(isw)%step < s - 1
            end if
            if (chain) then
                endbar = 0
                endbar(:, 1:ne) = fbar(:, :, 1)
            else if (any(fbar(:, :, 1) /= 0)) then
                g = 0
                call Transpose(Sweep, x, ne, y1, apbar=fbar(:, :, 1), aybar=g)
                ybar(:, 1:ne) = ybar(:, 1:ne) + g
            end if
        end do
        do while (isw > 0)
            call UndoChange(Sweep, rec%nmodes, R%switches(isw), ybar)
            isw = isw - 1
        end do

        ! Initial conditions, and their dependence on k
        Adjoints(ib)%start = Sweep%B%lane
        allocate(Adjoints(ib)%ybar0, source=ybar)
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
                k_bar(q) = k_bar(q) + (InitialTerm(B%lane(m), ybar(m, :), rec%taustart, 1 + eps) &
                    - InitialTerm(B%lane(m), ybar(m, :), rec%taustart, 1 - eps))/(2*eps*k)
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

    B%tight = B%lane(:)%TightSwitchoffTime < base_tau0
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

    subroutine StageState(h, i, y1, f, yi)
    real(dl), intent(in) :: h
    integer, intent(in) :: i
    real(dl), intent(in) :: y1(:, :), f(:, :, :)
    real(dl), intent(out) :: yi(:, :)
    integer j

    yi = y1
    do j = 1, i - 1
        if (rk75_a(i, j) /= 0) yi = yi + h*rk75_a(i, j)*f(:, :, j)
    end do

    end subroutine StageState

    subroutine Stages(Sweep, x, h, xend, ne, y1, f, yn)
    ! The stage derivatives f and the result yn of a step
    type(TSweep), intent(inout) :: Sweep
    real(dl), intent(in) :: x, h, xend
    integer, intent(in) :: ne
    real(dl), intent(in) :: y1(W, ne)
    real(dl), intent(out) :: f(W, ne, end_stage), yn(W, ne)
    real(dl) yi(W, ne)
    integer i

    call Evaluate(Sweep, x, y1, f(:, :, 1))
    do i = 2, num_stages
        call StageState(h, i, y1, f, yi)
        call Evaluate(Sweep, StageTime(x, h, xend, i), yi, f(:, :, i))
    end do
    yn = y1
    do i = 1, num_stages
        if (rk75_b(i) /= 0) yn = yn + h*rk75_b(i)*f(:, :, i)
    end do

    end subroutine Stages

    subroutine Evaluate(Sweep, t, y, yprime)
    type(TSweep), intent(inout) :: Sweep
    real(dl), intent(in) :: t
    real(dl), intent(in), contiguous :: y(:, :)
    real(dl), intent(out), contiguous :: yprime(:, :)

    yprime = 0
    call derivs_batch(Sweep%B, size(y), t, y, yprime)

    end subroutine Evaluate

    subroutine DenseWeights(x, h, xend, t, weights)
    ! y(t) = y1 + sum_i weights(i) f_i, with f_i for stages 1, 4-9 and the end of the step (see RungeKutta75)
    real(dl), intent(in) :: x, h, xend, t
    real(dl), intent(out) :: weights(8)
    real(dl) theta
    integer j

    theta = (t - x)/(xend - x)
    do j = 1, 8
        weights(j) = (xend - x)*theta*(rk75_interp(1, j) + theta*(rk75_interp(2, j) + theta*(rk75_interp(3, j) &
            + theta*(rk75_interp(4, j) + theta*(rk75_interp(5, j) + theta*rk75_interp(6, j))))))
    end do

    end subroutine DenseWeights

    subroutine DenseState(weights, y1, f, y)
    real(dl), intent(in) :: weights(8), y1(:, :), f(:, :, :)
    real(dl), intent(out) :: y(:, :)

    y = y1 + weights(1)*f(:, :, 1) + weights(2)*f(:, :, 4) + weights(3)*f(:, :, 5) + weights(4)*f(:, :, 6) &
        + weights(5)*f(:, :, 7) + weights(6)*f(:, :, 8) + weights(7)*f(:, :, 9) + weights(8)*f(:, :, end_stage)

    end subroutine DenseState

    subroutine AddDense(weights, ybar, fbar)
    ! Transpose of DenseState for the stage derivatives (the cotangent of y1 is ybar itself)
    real(dl), intent(in) :: weights(8), ybar(:, :)
    real(dl), intent(inout) :: fbar(:, :, :)
    integer j

    fbar(:, :, 1) = fbar(:, :, 1) + weights(1)*ybar
    do j = 2, 7
        fbar(:, :, j + 2) = fbar(:, :, j + 2) + weights(j)*ybar
    end do
    fbar(:, :, end_stage) = fbar(:, :, end_stage) + weights(8)*ybar

    end subroutine AddDense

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

    subroutine Transpose(Sweep, t, ne, y, apbar, sbar, pig_bar, pigdot_bar, aybar)
    ! Transposed equations (and sources, if sbar is present) of all modes at (t, y), accumulating into aybar and the
    ! cotangents of the inputs. Modes with different variables are evaluated in groups.
    type(TSweep), intent(inout) :: Sweep
    real(dl), intent(in) :: t
    integer, intent(in) :: ne
    real(dl), intent(in) :: y(W, ne)
    real(dl), intent(in), optional :: apbar(W, ne), sbar(W, 3), pig_bar(W), pigdot_bar(W)
    real(dl), intent(inout) :: aybar(W, ne)
    logical done(W), group(W), active(W)
    integer m, r, neq
    real(dl) ap(W, ne), sb(W, 3), pig(W), pigdot(W)

    active = .false.
    do m = 1, W
        if (present(apbar)) active(m) = any(apbar(m, :) /= 0)
        if (present(sbar)) active(m) = active(m) .or. any(sbar(m, :) /= 0)
        if (present(pig_bar)) active(m) = active(m) .or. pig_bar(m) /= 0 .or. pigdot_bar(m) /= 0
    end do
    done = .false.
    associate(B => Sweep%B)
        do r = 1, W
            if (done(r) .or. .not. active(r)) cycle
            if (B%uniform) then
                group = .true.
            else
                do m = 1, W
                    group(m) = SameScalarVariables(B%lane(r), B%lane(m))
                end do
            end if
            done = done .or. group
            neq = B%lane(r)%ScalEqsToPropagate
            ap = 0
            sb = 0
            pig = 0
            pigdot = 0
            do m = 1, W
                if (.not. group(m)) cycle
                if (present(apbar)) ap(m, :) = apbar(m, :)
                if (present(sbar)) sb(m, :) = sbar(m, :)
                if (present(pig_bar)) then
                    pig(m) = pig_bar(m)
                    pigdot(m) = pigdot_bar(m)
                end if
            end do
            call ScalarBackground(B%lane(r), t, present(sbar), Sweep%background)
            call ScalarAdjointKernel(B%lane(r), W*neq, t, Sweep%background, B%k, B%k2, B%denlk, B%denlk2, &
                B%polfack, B%Kf, B%tight, present(sbar), y(:, 1:neq), ap(:, 1:neq), sb, pig, pigdot, &
                aybar(:, 1:neq), Sweep%background_bar, Sweep%kbar, Sweep%k2bar, Sweep%denlkbar, Sweep%denlk2bar, &
                Sweep%polfackbar, Sweep%Kfbar)
            call Deposit(Sweep, t)
        end do
    end associate

    end subroutine Transpose

    subroutine Deposit(Sweep, t)
    ! Move the background cotangent at time t to the grid, with cubic interpolation weights
    type(TSweep), intent(inout) :: Sweep
    real(dl), intent(in) :: t
    real(dl) values(size(Sweep%grid, 1)), u, d(4), weights(4)
    integer i, j, n

    call ScalarBackgroundToArray(Sweep%background_bar, num_nu, num_q, values)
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
    do j = 1, 4
        Sweep%grid(:, i + j - 1) = Sweep%grid(:, i + j - 1) + weights(j)*values
    end do
    values = 0
    call ArrayToScalarBackground(Sweep%background_bar, num_nu, num_q, values)

    end subroutine Deposit

    subroutine UndoChange(Sweep, nmodes, S, ybar)
    ! Transpose of the change of variables S of one mode: from the cotangent of the variables after it to that before.
    ! The changes are linear, so the matrix is found by applying them to unit vectors
    type(TSweep), intent(inout) :: Sweep
    integer, intent(in) :: nmodes
    type(TScalarSwitchRecord), intent(inout) :: S
    real(dl), intent(inout) :: ybar(W, Sweep%nv)
    type(EvolutionVars) EV, EVout
    real(dl) after(Sweep%nv), column(Sweep%nv), shifted(Sweep%nv), before(Sweep%nv), pig_bar(W), pigdot_bar(W)
    real(dl), allocatable :: y(:, :), g(:, :)
    integer i, m, ind, neq

    m = S%lane
    after = ybar(m, :)
    S%ybar = after
    neq = S%EV%ScalEqsToPropagate
    before = 0
    pig_bar = 0
    pigdot_bar = 0
    if (S%kind == record_promote) then
        EVout = S%EV
        EVout%TightCoupling = .false.
        call SetupScalarArrayIndices(EVout)
    end if
    do i = 1, neq
        column = 0
        column(i) = 1
        if (S%kind == record_promote) then
            call CopyScalarVariableArray(column, shifted, S%EV, EVout)
            before(i) = dot_product(after, shifted)
        else
            EV = S%EV
            EV%pig = 0
            EV%pigdot = 0
            ind = 1
            call ApplyScalarSwitch(EV, column, S%tau, S%sw, ind)
            before(i) = dot_product(after, column)
        end if
    end do
    if (S%kind == record_switch .and. S%sw%next == S%EV%TightSwitchoffTime) then
        ! The variables after tight coupling also depend on the photon anisotropic stress and its derivative
        do i = 1, 2
            EV = S%EV
            EV%pig = merge(1, 0, i == 1)
            EV%pigdot = merge(1, 0, i == 2)
            column = 0
            ind = 1
            call ApplyScalarSwitch(EV, column, S%tau, S%sw, ind)
            if (i == 1) then
                pig_bar(m) = dot_product(after, column)
            else
                pigdot_bar(m) = dot_product(after, column)
            end if
        end do
    end if

    Sweep%B%lane(m) = S%EV
    if (nmodes == 1) Sweep%B%lane(:) = S%EV
    call SetLayout(Sweep%B)
    ybar(m, :) = before
    if (pig_bar(m) /= 0 .or. pigdot_bar(m) /= 0) then
        allocate(y(W, neq), g(W, neq))
        do i = 1, W
            y(i, :) = S%y(1:neq)
        end do
        g = 0
        call Transpose(Sweep, S%tau, neq, y, pig_bar=pig_bar, pigdot_bar=pigdot_bar, aybar=g)
        ybar(m, 1:neq) = ybar(m, 1:neq) + g(m, :)
    end if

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
    type(EvolutionVars) EV, EVfull, EVfree
    type(TScalarBackground) background
    real(dl) values(nb), tau, grid_sum
    real(dl), allocatable :: y(:)
    integer i, ib, m, isw, ind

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
                        y = S%y
                        ind = 1
                        call ApplyScalarSwitch(EV, y, S%tau, S%sw, ind)
                        value = value + dot_product(S%ybar, y)
                    end associate
                end do
            end associate
        end do
    end if
    call SetActiveState(Base)

    end subroutine ScalarEvolutionContraction

    subroutine ScalarEvolutionReplay(Base, Model, kfactor, nk, nsrc, nt, S)
    ! Testing: the time sources of the recorded evolution (the same steps, switch times and start times), with the
    ! equations, initial conditions and switches of Model and the wavenumbers multiplied by kfactor. Requires a
    ! backward sweep to have been made. With Model = Base and kfactor = 1 gives the sources of Base.
    ! Only for small changes of the parameters: with the steps held fixed, larger ones can be numerically unstable.
    type(CAMBdata), target :: Base, Model
    real(dl), intent(in) :: kfactor
    integer, intent(in) :: nk, nsrc, nt
    real(dl), intent(out) :: S(nk, nsrc, nt)
    type(TSweep), allocatable :: Sweep
    type(EvolutionVars) EV, EVi
    real(dl), allocatable :: y(:, :), y1(:, :), yn(:, :), f(:, :, :), ylane(:), shifted(:)
    real(dl) x, h, xend, t_boundary, t_next, weights(8), sources(W, 3)
    integer ib, m, istep, it, isw, n, ne, nlanes

    S = 0
    if (.not. allocated(Adjoints)) then
        call GlobalError('Adjoint: the backward sweep has not been run', error_unsupported_params)
        return
    end if
    call SetNeighbourState(Base, Model)
    if (global_error_flag /= 0) return
    allocate(Sweep)
    do ib = 1, size(Adjoints)
        associate(rec => EvolutionStore%batch(ib), R => EvolutionStore%batch(ib)%modes)
            call StartBatch(Sweep, rec)
            associate(B => Sweep%B)
                allocate(y(W, Sweep%nv), source=0._dl)
                nlanes = merge(1, W, rec%nmodes == 1)
                do m = 1, W
                    EV = Adjoints(ib)%start(m)
                    EV%ThermoData => State%ThermoData
                    EVi = EV
                    EVi%q = EV%q*kfactor
                    EVi%q2 = EVi%q**2
                    ylane = y(m, :)
                    call initial(EVi, ylane, rec%taustart)
                    y(m, :) = ylane
                    EV%q = EVi%q
                    EV%q2 = EVi%q2
                    EV%k_buf = EVi%k_buf
                    EV%k2_buf = EVi%k2_buf
                    EV%denlk = EVi%denlk
                    EV%denlk2 = EVi%denlk2
                    EV%polfack = EVi%polfack
                    EV%Kf = EVi%Kf
                    B%lane(m) = EV
                    B%k(m) = EV%k_buf
                    B%k2(m) = EV%k2_buf
                    B%denlk(m, 1:EV%MaxlNeeded) = EV%denlk(1:EV%MaxlNeeded)
                    B%denlk2(m, 1:EV%MaxlNeeded) = EV%denlk2(1:EV%MaxlNeeded)
                    B%polfack(m, 1:EV%MaxlNeeded) = EV%polfack(1:EV%MaxlNeeded)
                    B%Kf(m, 1:EV%MaxlNeeded) = EV%Kf(1:EV%MaxlNeeded)
                end do
                call SetLayout(B)
                isw = 1
                it = 2
                do istep = 0, R%steps%nstep
                    if (istep > 0) then
                        x = R%steps%x(istep)
                        h = R%steps%h(istep)
                        xend = R%steps%xend(istep)
                        n = R%steps%n(istep)
                        ne = merge(n, n/W, rec%nmodes == 1)
                        if (allocated(y1)) deallocate(y1, yn, f)
                        allocate(y1(W, ne), yn(W, ne), f(W, ne, end_stage))
                        y1 = y(:, 1:ne)
                        call Stages(Sweep, x, h, xend, ne, y1, f, yn)
                        ! (also sets the photon anisotropic stress used at the end of tight coupling)
                        call Evaluate(Sweep, xend, yn, f(:, :, end_stage))
                        t_next = xend
                        if (istep < R%steps%nstep) t_next = min(xend, R%steps%x(istep + 1))
                        do while (it <= nt)
                            if (Base%TimeSteps%points(it) > t_next) exit
                            call ReplayOutput()
                            it = it + 1
                        end do
                        t_boundary = xend
                        if (isw <= R%nswitch) then
                            if (R%switches(isw)%step == istep .and. R%switches(isw)%tau > 0) &
                                t_boundary = min(xend, R%switches(isw)%tau)
                        end if
                        y = 0
                        if (t_boundary < xend) then
                            call DenseWeights(x, h, xend, t_boundary, weights)
                            call DenseState(weights, y1, f, y(:, 1:ne))
                        else
                            y(:, 1:ne) = yn
                        end if
                    end if
                    do while (isw <= R%nswitch)
                        associate(C => R%switches(isw))
                            if (C%step /= istep) exit
                            m = C%lane
                            EV = B%lane(m)
                            ylane = y(m, :)
                            if (C%kind == record_promote) then
                                EVi = EV
                                EVi%TightCoupling = .false.
                                call SetupScalarArrayIndices(EVi)
                                shifted = ylane
                                call CopyScalarVariableArray(ylane, shifted, EV, EVi)
                                ylane = shifted
                                EV = EVi
                            else
                                EV%pig = B%pig(m)
                                EV%pigdot = B%pigdot(m)
                                n = 1
                                call ApplyScalarSwitch(EV, ylane, C%tau, C%sw, n)
                            end if
                            y(m, :) = ylane
                            B%lane(m) = EV
                            if (nlanes == 1) then
                                B%lane(:) = EV
                                do n = 2, W
                                    y(n, :) = ylane
                                end do
                            end if
                        end associate
                        isw = isw + 1
                    end do
                    call SetLayout(B)
                end do
                deallocate(y)
            end associate
        end associate
    end do
    call SetActiveState(Base)

    contains

    subroutine ReplayOutput
    real(dl) tau
    real(dl), allocatable :: state_at(:, :)
    integer m, q

    tau = Base%TimeSteps%points(it)
    allocate(state_at(W, Sweep%nv), source=0._dl)
    if (tau < xend) then
        call DenseWeights(x, h, xend, tau, weights)
        call DenseState(weights, y1, f, state_at(:, 1:ne))
    else
        state_at(:, 1:ne) = yn
    end if
    sources = 0
    associate(rec => EvolutionStore%batch(ib))
        if (rec%nmodes == 1) then
            ylane = state_at(1, :)
            call output(Sweep%B%lane(1), ylane, it, tau, sources(1, :), 0)
        else
            Sweep%B%nmodes = rec%nmodes
            call OutputBatch(Sweep%B, state_at, it, tau, sources, 0)
        end if
        do m = 1, rec%nmodes
            q = rec%q_first + m - 1
            if (any(Base%ScalarTimeSources%LinearSrc(q, :, it) /= 0)) S(q, :, it) = sources(m, 1:nsrc)
        end do
    end associate

    end subroutine ReplayOutput

    end subroutine ScalarEvolutionReplay

    end module ScalarEvolutionAdjoint
