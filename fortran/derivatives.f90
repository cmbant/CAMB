    ! Virtual neighbouring models for parameter derivatives (see camb/derivatives.py).
    ! The results for parameters p +- h are the background of each neighbouring model, with the base transfer functions
    ! +- h times their derivatives. Each neighbouring model is sampled at fixed angle rather than fixed wavenumber: at
    ! wavenumbers k = k'/lambda and distances chi = tau0 - tau = lambda chi', where lambda = D(p)/D(base), with
    ! D = tau0 - tau_maxvis, and k', chi' are on the grids of the base model. Then k chi = k' chi' and
    !   Delta_l(k'/lambda; p) = lambda int dchi' S(k'/lambda, tau0(p) - lambda chi'; p) j_l(k' chi'),
    ! so the derivative at fixed k' is the line of sight integral of the derivative of the sources at fixed angle,
    ! and the large shifts of the phases of the Bessel functions with the parameters cancel.
    module DerivativeResponse
    use precision
    use results
    use Transfer, only: Transfer_CacheNonLinRatios, Transfer_kh
    use CAMB, only: CAMB_TransfersToPowers
    use CAMBmain, only: TimeSourcesToCl, NonlinearSourceScaling
    use GaugeInterface, only: SetActiveState
    use Interpolation, only: cubic_spline_derivatives
    use RangeUtils
    use config, only: global_error_flag, GlobalError, error_unsupported_params
    implicit none
    private

    ! number of points from neighbouring TimeSteps ranges included in the spline of each range
    integer, parameter :: overlap = 3

    public DerivativeNeighbours, TimeSourceArrays

    contains

    subroutine TimeSourceArrays(Base, nq, nsrc, nt, S, k, tau)
    ! The saved time sources S(k, source, tau) and their grids, for checking. If nq = 0, only return the sizes.
    type(CAMBdata) :: Base
    integer, intent(inout) :: nq, nsrc, nt
    real(dl), intent(inout) :: S(*), k(*), tau(*)

    associate(Sources => Base%ScalarTimeSources)
        if (nq == 0) then
            nq = size(Sources%LinearSrc, 1)
            nsrc = size(Sources%LinearSrc, 2)
            nt = size(Sources%LinearSrc, 3)
        else
            S(1:nq*nsrc*nt) = reshape(Sources%LinearSrc, [nq*nsrc*nt])
            k(1:nq) = Sources%Evolve_q%points(1:nq)
            tau(1:nt) = Base%TimeSteps%points(1:nt)
        end if
    end associate

    end subroutine TimeSourceArrays

    subroutine DerivativeNeighbours(Base, Plus, Minus, RatioPlus, RatioMinus, h, h_ratio, nq, nsrc, nt, ntrans, &
        nk_transfer, nz, evolved, dS, dT, dtau0, dlnD)
    ! Base must have the saved time sources and transfer functions. Plus and Minus must have the background of the
    ! models at p +- h (with their initial power and non-linear model), and are filled with results from the base
    ! transfer functions +- h times the derivatives.
    ! RatioPlus and RatioMinus are models at p +- h_ratio (the background without thermal history is enough), used
    ! for the derivative of the non-linear correction to the lensing sources. They are changed, and not otherwise used.
    ! dS and dT are derivatives, at fixed k', of the sources at fixed conformal time and of the transfer functions at
    ! fixed redshift; dtau0 is the derivative of tau0 and dlnD of ln(tau0 - tau_maxvis). If not evolved, they are zero
    ! (parameters that only change the initial power spectrum or non-linear model, when dS, dT and their dimensions
    ! are not used).
    type(CAMBdata), target :: Base, Plus, Minus, RatioPlus, RatioMinus
    real(dl), intent(in) :: h, h_ratio, dtau0, dlnD
    integer, intent(in) :: nq, nsrc, nt, ntrans, nk_transfer, nz
    logical, intent(in) :: evolved
    real(dl), intent(in) :: dS(nq, nsrc, nt), dT(ntrans, nk_transfer, nz)
    type(ClTransferData) :: dCT
    real(dl), allocatable :: DSources(:, :, :)
    logical cmb, nonlinear_sources, have_response

    global_error_flag = 0
    cmb = Base%CP%WantCls .and. Base%CP%WantScalars
    have_response = .false.
    if (cmb) then
        if (.not. allocated(Base%ScalarTimeSources)) then
            call GlobalError('Derivatives need the base time sources', error_unsupported_params)
            return
        end if
        if (evolved) then
            if (any(shape(Base%ScalarTimeSources%LinearSrc) /= [nq, nsrc, nt])) then
                call GlobalError('Source derivatives do not match the base sources', error_unsupported_params)
                return
            end if
        end if
        if (evolved .and. allocated(Base%MT%TransferData)) then
            if (any(shape(Base%MT%TransferData) /= [ntrans, nk_transfer, nz])) then
                call GlobalError('Transfer derivatives do not match the base', error_unsupported_params)
                return
            end if
        end if
        nonlinear_sources = (Base%CP%NonLinear == NonLinear_Lens .or. Base%CP%NonLinear == NonLinear_both) &
            .and. Base%CP%WantLateTimeSources() &
            .and. size(Base%ScalarTimeSources%LinearSrc, 2) >= 3
        if (evolved .or. nonlinear_sources) then
            allocate(DSources, mold=Base%ScalarTimeSources%LinearSrc)
            DSources = 0
            if (evolved) call FixedAngleSources(Base, Base%ScalarTimeSources%LinearSrc, dS, dtau0, dlnD, &
                DSources)
            if (nonlinear_sources) call NonlinearResponse(Base, RatioPlus, RatioMinus, h_ratio, evolved, dT, dlnD, &
                DSources)
            if (global_error_flag /= 0) return
            call SetActiveState(Base)
            dCT%NumSources = Base%CLdata%CTransScal%NumSources
            dCT%ls = Base%CLdata%CTransScal%ls
            call TimeSourcesToCl(dCT, DSources)
            if (global_error_flag /= 0) return
            if (dCT%q%npoints /= Base%CLdata%CTransScal%q%npoints) then
                call GlobalError('Derivative wavenumbers differ from the base', error_unsupported_params)
                return
            end if
            have_response = .true.
        end if
    end if

    call SetNeighbour(Plus, h)
    if (global_error_flag == 0) call SetNeighbour(Minus, -h)

    contains

    subroutine SetNeighbour(D, step)
    type(CAMBdata) :: D
    real(dl), intent(in) :: step
    integer s_ix, l_ix, q_ix

    call CopyBaseSampling(Base, D)
    if (Base%CP%WantTransfer) then
        D%MT = Base%MT
        if (evolved) then
            if (any(shape(D%MT%TransferData) /= [ntrans, nk_transfer, nz])) then
                call GlobalError('Transfer derivatives do not match the base', error_unsupported_params)
                return
            end if
            D%MT%TransferData = real(Base%MT%TransferData + step*dT, kind(D%MT%TransferData))
        end if
    end if
    if (cmb) then
        call CopyTransfers(Base%CLdata%CTransScal, D%CLdata%CTransScal)
        ! As for a full calculation, the template used to interpolate the C_l in L is shifted to the peaks of this model
        associate(ls => D%CLdata%CTransScal%ls)
            if (ls%use_spline_template) ls%template_l_scale = D%lensing_template_l_scale()
        end associate
        if (have_response) then
            associate(CT => D%CLdata%CTransScal)
                !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
                do q_ix = 1, size(CT%Delta_p_l_k, 3)
                    CT%Delta_p_l_k(:, :, q_ix) = CT%Delta_p_l_k(:, :, q_ix) + step*dCT%Delta_p_l_k(:, :, q_ix)
                    if (allocated(CT%Delta_lens_cmb)) CT%Delta_lens_cmb(:, q_ix) = &
                        CT%Delta_lens_cmb(:, q_ix) + step*dCT%Delta_lens_cmb(:, q_ix)
                end do
                !$OMP END PARALLEL DO
                if (allocated(CT%Limber_windows)) then
                    do l_ix = 1, size(CT%Limber_windows, 2)
                        do s_ix = lbound(CT%Limber_windows, 1), ubound(CT%Limber_windows, 1)
                            if (allocated(CT%Limber_windows(s_ix, l_ix)%Source)) then
                                CT%Limber_windows(s_ix, l_ix)%Source = CT%Limber_windows(s_ix, l_ix)%Source + &
                                    step*dCT%Limber_windows(s_ix, l_ix)%Source
                            end if
                        end do
                    end do
                end if
            end associate
        end if
    end if
    if (evolved) call ScaleWavenumbers(Base, D, 1 + step*dlnD)
    call CAMB_TransfersToPowers(D)

    end subroutine SetNeighbour

    end subroutine DerivativeNeighbours

    subroutine ScaleWavenumbers(Base, D, lambda)
    ! The transfer functions of D, a copy of those of Base, are at wavenumbers k'/lambda, where k' are the base ones
    type(CAMBdata), intent(in) :: Base
    type(CAMBdata) :: D
    real(dl), intent(in) :: lambda
    integer i, j

    if (allocated(D%MT%TransferData)) then
        D%MT%q_trans = Base%MT%q_trans/lambda
        D%MT%TransferData(Transfer_kh, :, :) = real(Base%MT%TransferData(Transfer_kh, :, :)* &
            (Base%CP%H0/(lambda*D%CP%H0)), kind(D%MT%TransferData))
    end if
    associate(CT => D%CLdata%CTransScal)
        if (allocated(CT%Delta_p_l_k)) then
            CT%q%points = CT%q%points/lambda
            CT%q%dpoints = CT%q%dpoints/lambda
        end if
        if (allocated(CT%Limber_windows)) then
            do j = 1, size(CT%Limber_windows, 2)
                do i = lbound(CT%Limber_windows, 1), ubound(CT%Limber_windows, 1)
                    if (allocated(CT%Limber_windows(i, j)%k)) &
                        CT%Limber_windows(i, j)%k = CT%Limber_windows(i, j)%k/lambda
                end do
            end do
        end if
    end associate

    end subroutine ScaleWavenumbers

    subroutine CopyTransfers(CT, Out)
    ! Copy the transfer functions CT to Out, filling the large arrays in parallel (most of the time is for the
    ! first write to the new memory)
    type(ClTransferData), intent(inout) :: CT ! unchanged on output
    type(ClTransferData), intent(inout) :: Out
    real(dl), allocatable :: Delta(:, :, :), Delta_lens(:, :)
    integer q_ix

    ! (move the large arrays out of the way so that the assignment does not copy them)
    call move_alloc(CT%Delta_p_l_k, Delta)
    if (allocated(CT%Delta_lens_cmb)) call move_alloc(CT%Delta_lens_cmb, Delta_lens)
    Out = CT
    allocate(Out%Delta_p_l_k, mold=Delta)
    if (allocated(Delta_lens)) allocate(Out%Delta_lens_cmb, mold=Delta_lens)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do q_ix = 1, size(Delta, 3)
        Out%Delta_p_l_k(:, :, q_ix) = Delta(:, :, q_ix)
        if (allocated(Delta_lens)) Out%Delta_lens_cmb(:, q_ix) = Delta_lens(:, q_ix)
    end do
    !$OMP END PARALLEL DO
    call move_alloc(Delta, CT%Delta_p_l_k)
    if (allocated(Delta_lens)) call move_alloc(Delta_lens, CT%Delta_lens_cmb)

    end subroutine CopyTransfers

    subroutine CopyBaseSampling(Base, D)
    ! The transfer functions of a neighbouring model are at the wavenumbers and redshifts of the base model
    type(CAMBdata), intent(in) :: Base
    type(CAMBdata) :: D

    D%CP%Max_eta_k = Base%CP%Max_eta_k
    D%CP%Transfer%kmax = Base%CP%Transfer%kmax
    D%num_transfer_redshifts = Base%num_transfer_redshifts
    D%PK_redshifts_index = Base%PK_redshifts_index
    if (allocated(Base%transfer_redshifts)) D%transfer_redshifts = Base%transfer_redshifts

    end subroutine CopyBaseSampling

    subroutine FixedAngleSources(State, S, dS, dtau0, dlnD, DSources)
    ! Derivative of lambda S at fixed angle, chi = lambda chi' with lambda = D(p)/D(base):
    !   dS|_tau + (dtau0 - chi dlnD) dS/dtau + dlnD S,
    ! with dS/dtau from splines in tau. (At last scattering dtau0 - chi dlnD is the small change of tau_maxvis.)
    ! The E polarization and lensing sources have factors 1/chi**2 and 1/chi, so S*chi**2 and S*chi are splined.
    ! The last time step (chi = 0) is not used by the line of sight integration.
    type(CAMBdata), intent(in) :: State
    real(dl), intent(in) :: S(:, :, :), dS(:, :, :), dtau0, dlnD
    real(dl), intent(out) :: DSources(:, :, :)
    real(dl), allocatable :: tau(:), F(:), dF(:), chi(:)
    integer, allocatable :: starts(:)
    integer i, q_ix, s_ix, first, n, npower, nsrc, nt

    nsrc = size(S, 2)
    nt = size(S, 3)
    DSources = dS
    associate(TimeSteps => State%TimeSteps)
        do s_ix = 1, nsrc
            npower = 0
            if (s_ix == 2) npower = 2
            first = 1
            if (s_ix == 3 .and. State%ScalarTimeSources%NonCustomSourceNum >= 3) then
                ! The lensing source starts from zero at the time of peak visibility
                npower = 1
                do while (TimeSteps%points(first) <= State%tau_maxvis)
                    first = first + 1
                end do
                tau = [State%tau_maxvis, TimeSteps%points(first:nt - 1)]
                ! index in tau of the first point of each range of time steps
                starts = [(TimeSteps%R(i)%start_index - first + 2, i=1, TimeSteps%count)]
            else
                tau = TimeSteps%points(1:nt - 1)
                starts = [(TimeSteps%R(i)%start_index, i=1, TimeSteps%count)]
            end if
            n = size(tau)
            starts = [1, pack(starts, starts > 1 .and. starts < n), n + 1]
            chi = State%tau0 - TimeSteps%points(first:nt - 1)
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(q_ix, F, dF)
            do q_ix = 1, size(S, 1)
                allocate(F(n), dF(n))
                F = 0
                F(n - size(chi) + 1:) = S(q_ix, s_ix, first:nt - 1)*chi**npower
                call RangeDerivative(tau, F, starts, dF)
                DSources(q_ix, s_ix, first:nt - 1) = dS(q_ix, s_ix, first:nt - 1) + dlnD*S(q_ix, s_ix, first:nt - 1) + &
                    (dtau0 - chi*dlnD)*(dF(n - size(chi) + 1:) + npower*F(n - size(chi) + 1:)/chi)/chi**npower
                deallocate(F, dF)
            end do
            !$OMP END PARALLEL DO
        end do
    end associate
    DSources(:, :, nt) = 0

    end subroutine FixedAngleSources

    subroutine RangeDerivative(x, y, starts, dy)
    ! First derivative of y at the points x, from a separate cubic spline for each range starts(i):starts(i+1)-1,
    ! including a few points either side of it
    real(dl), intent(in) :: x(:), y(:)
    integer, intent(in) :: starts(:)
    real(dl), intent(out) :: dy(:)
    real(dl) d2(size(x)), deriv(size(x))
    integer i, lo, hi

    do i = 1, size(starts) - 1
        lo = max(1, starts(i) - overlap)
        hi = min(size(x), starts(i + 1) - 1 + overlap)
        call cubic_spline_derivatives(x(lo:hi), y(lo:hi), hi - lo + 1, d2(lo:hi), deriv(lo:hi))
        dy(starts(i):starts(i + 1) - 1) = deriv(starts(i):starts(i + 1) - 1)
    end do

    end subroutine RangeDerivative

    subroutine NonlinearResponse(Base, Plus, Minus, h, evolved, dT, dlnD, DSources)
    ! The lensing and later sources are scaled by the non-linear ratio r(k, z), so their derivative at fixed angle is
    ! r dS/dp + S dr/dp. The ratios of the neighbouring models are evaluated at wavenumbers k'/lambda and times
    ! tau0(p +- h) - lambda chi', from their transfer functions on their backgrounds. The choice of where to scale is
    ! that of the base model. DSources on input is the derivative of the linear sources (zero if not evolved).
    type(CAMBdata), target :: Base, Plus, Minus
    real(dl), intent(in) :: h, dlnD
    logical, intent(in) :: evolved
    real(dl), intent(inout) :: DSources(:, :, :)
    real(dl), intent(in) :: dT(:, :, :)
    real(dl), allocatable :: ratio(:, :), ratio_plus(:, :), ratio_minus(:, :)
    logical, allocatable :: use_k(:)
    integer q_ix, s_ix, i, start_step, nq, nt

    nq = size(DSources, 1)
    nt = size(DSources, 3)
    associate(Sources => Base%ScalarTimeSources)
        call Transfer_CacheNonLinRatios(Base)
        if (global_error_flag /= 0) return
        allocate(use_k(nq), ratio(nq, nt), ratio_plus(nq, nt), ratio_minus(nq, nt))
        do q_ix = 1, nq
            use_k(q_ix) = Sources%Evolve_q%points(q_ix)/(Base%CP%H0/100) > Base%CP%NonLinearModel%Min_kh_nonlinear
            if (use_k(q_ix)) use_k(q_ix) = .not. &
                all(abs(Base%CAMB_PK%nonlin_ratio(q_ix, 1:Base%num_transfer_redshifts) - 1) < 5e-4)
        end do
        start_step = 1
        do while (Base%TimeSteps%points(start_step) < Base%transfer_times(1))
            start_step = start_step + 1
        end do
        ! the base ratio only multiplies the derivative of the linear sources
        if (evolved) call NonlinearSourceScaling(Base, Sources%Evolve_q, use_k, start_step, ratio)
        if (global_error_flag /= 0) return
        call SetRatios(Plus, h, ratio_plus)
        if (global_error_flag /= 0) return
        call SetRatios(Minus, -h, ratio_minus)
        if (global_error_flag /= 0) return
        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(i, s_ix)
        do i = 1, nt
            do s_ix = 3, size(DSources, 2)
                if (evolved) DSources(:, s_ix, i) = ratio(:, i)*DSources(:, s_ix, i)
                DSources(:, s_ix, i) = DSources(:, s_ix, i) + &
                    Sources%LinearSrc(:, s_ix, i)*(ratio_plus(:, i) - ratio_minus(:, i))/(2*h)
            end do
        end do
        !$OMP END PARALLEL DO
    end associate

    contains

    subroutine SetRatios(D, step, D_ratio)
    type(CAMBdata) :: D
    real(dl), intent(in) :: step
    real(dl), intent(out) :: D_ratio(:, :)
    real(dl) lambda

    call CopyBaseSampling(Base, D)
    lambda = 1 + step*dlnD
    D%MT = Base%MT
    if (evolved) then
        D%MT%TransferData = real(Base%MT%TransferData + step*dT, kind(D%MT%TransferData))
        call ScaleWavenumbers(Base, D, lambda)
    end if
    D%TimeSteps = Base%TimeSteps
    D%TimeSteps%points = D%tau0 - lambda*(Base%tau0 - Base%TimeSteps%points)
    if (allocated(D%transfer_times)) deallocate(D%transfer_times)
    allocate(D%transfer_times(0:D%num_transfer_redshifts + 1), source=huge(1._dl))
    call D%TimeOfzArr(D%transfer_times(1:), D%transfer_redshifts, D%num_transfer_redshifts)
    call D%CP%InitPower%Init(D%CP)
    call D%CP%NonLinearModel%Init(D)
    if (global_error_flag /= 0) return
    call NonlinearSourceScaling(D, Base%ScalarTimeSources%Evolve_q, use_k, start_step, D_ratio)

    end subroutine SetRatios

    end subroutine NonlinearResponse

    end module DerivativeResponse
