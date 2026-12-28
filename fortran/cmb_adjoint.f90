    ! Transposes (vector-Jacobian products) of the parts of the CMB power spectrum calculation that do not involve
    ! the perturbation equations, for flat scalar models without redshift windows or custom sources. Given the
    ! cotangent of a result, sum(cotangent*result) = L, each routine returns dL/d(input):
    !
    !   LensClsAdjoint (module lensing)   lensed C_l  ->  unlensed C_l and lensing potential
    !   ScalarClAdjoint                   unlensed C_l and lensing potential  ->  transfer functions, primordial power
    !   ScalarSourceAdjoint               transfer functions  ->  time sources at the evolved wavenumbers
    !
    ! All are applied at the state of a completed calculation that kept its time sources, with C_l in the internal
    ! units of CLdata%Cl_scalar, for l up to the internal Max_l. The dependence of the line of sight on the distances and
    ! of the C_l template shift (returned as a separate cotangent) on the parameters are contracted with the neighbouring
    ! models by the caller (camb/gradient.py), using SourceAngleContraction for the former.
    module cmb_adjoint
    use precision
    use results
    use Transfer
    use CAMBmain, only: TimeSourcesToCl, TSourceAdjoint, ScaleScalarCl, ClTransferToCl, NonlinearScalarSources
    use lensing, only: lens_Cls
    use GaugeInterface, only: SetActiveState
    use Interpolation, only: cubic_spline_derivatives, TCubicSpline
    use model
    implicit none
    private

    ! number of points from neighbouring TimeSteps ranges included in the spline of each range
    integer, parameter :: overlap = 3

    public ScalarClAdjoint, ScalarSourceAdjoint, SourceAngleContraction, ScalarPrimordialPower, GetAdjointSizes, &
        GetScalarSourceGrids, GetScalarTimeSources, SetScalarTimeSources, GetScalarCls, SetScalarCls, &
        RecalculateWithTemplateScales, GetNonlinearTimeSources, SetNonlinearNeighbourParams, &
        GetNeighbourNonlinearSources

    contains

    subroutine CheckAdjointSupported(State)
    class(CAMBdata), intent(in) :: State

    if (.not. State%flat .or. .not. State%CP%WantScalars .or. .not. State%CP%WantCls) then
        call GlobalError('Adjoint: only flat models with scalar C_l', error_unsupported_params)
    else if (State%num_redshiftwindows > 0 .or. State%CP%CustomSources%num_custom_sources > 0) then
        call GlobalError('Adjoint: redshift windows and custom sources are not supported', error_unsupported_params)
    else if (State%CP%OutputNormalization >= 2) then
        call GlobalError('Adjoint: C_l output normalization is not supported', error_unsupported_params)
    else if (.not. allocated(State%ScalarTimeSources) .or. .not. allocated(State%CLdata%Cl_scalar) &
        .or. .not. allocated(State%CLdata%CTransScal%Delta_p_l_k)) then
        call GlobalError('Adjoint: needs transfer functions, C_l and saved time sources', error_unsupported_params)
    end if

    end subroutine CheckAdjointSupported

    subroutine GetAdjointSizes(State, sizes)
    ! Array sizes: evolved k, sources, times, l samples, integration k, lmin, lmax of the unlensed C_l, their number,
    ! and lmax of the lensed C_l
    type(CAMBdata) :: State
    integer, intent(out) :: sizes(9)

    sizes = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    associate(CT => State%CLdata%CTransScal, Src => State%ScalarTimeSources)
        sizes = [size(Src%LinearSrc, 1), size(Src%LinearSrc, 2), size(Src%LinearSrc, 3), size(CT%Delta_p_l_k, 2), &
            size(CT%Delta_p_l_k, 3), CT%ls%lmin, CT%ls%l(CT%ls%nl), State%Scalar_C_last, 0]
        if (allocated(State%CLdata%Cl_lensed)) sizes(9) = State%CLdata%lmax_lensed
    end associate

    end subroutine GetAdjointSizes

    subroutine ScalarPrimordialPower(Params, n, k, P)
    ! The scalar primordial power of the model at the wavenumbers k
    type(CAMBParams) :: Params
    integer, intent(in) :: n
    real(dl), intent(in) :: k(n)
    real(dl), intent(out) :: P(n)
    integer :: i

    P = 0
    call Params%InitPower%Init(Params)
    if (global_error_flag /= 0) return
    do i = 1, n
        P(i) = Params%InitPower%ScalarPower(k(i))
    end do

    end subroutine ScalarPrimordialPower

    subroutine GetNonlinearTimeSources(State, Params, nk, nsrc, ntime, S)
    ! The saved time sources with the non-linear lensing ratio for the primordial power of the model Params.
    ! State%CAMB_Pk is left for that model, so call for State's own parameters last.
    type(CAMBdata), target :: State
    type(CAMBParams) :: Params
    integer, intent(in) :: nk, nsrc, ntime
    real(dl), intent(out) :: S(nk, nsrc, ntime)
    class(TInitialPower), allocatable :: Power, Other

    S = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    if (any(shape(State%ScalarTimeSources%LinearSrc) /= [nk, nsrc, ntime])) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    call SetActiveState(State)
    ! (Params may be State%CP itself)
    allocate(Other, source=Params%InitPower)
    call move_alloc(State%CP%InitPower, Power)
    call move_alloc(Other, State%CP%InitPower)
    call State%CP%InitPower%Init(State%CP)
    if (global_error_flag == 0) call NonlinearScalarSources(S)
    call move_alloc(Power, State%CP%InitPower)

    end subroutine GetNonlinearTimeSources

    subroutine SetNonlinearNeighbourParams(State, Params)
    ! Change the parameters Params of a neighbouring model of State to calculate only the matter transfer functions,
    ! at the redshifts of State, as needed by GetNeighbourNonlinearSources
    type(CAMBdata) :: State
    type(CAMBParams) :: Params
    integer n

    n = State%num_transfer_redshifts
    if (n > size(Params%Transfer%PK_redshifts)) then
        call GlobalError('Adjoint: too many transfer redshifts', error_unsupported_params)
        return
    end if
    Params%Transfer%PK_num_redshifts = n
    Params%Transfer%PK_redshifts(1:n) = State%transfer_redshifts(1:n)
    ! smaller scales have little effect on the lensing, and GetNeighbourNonlinearSources extrapolates to them
    Params%Transfer%kmax = min(1._dl, State%CP%Transfer%kmax)
    ! the usual sampling, which resolves the baryon oscillations of the change of the matter power
    Params%Transfer%k_per_logint = 0
    Params%WantCls = .false.
    Params%WantTransfer = .true.
    Params%NonLinear = NonLinear_none

    end subroutine SetNonlinearNeighbourParams

    subroutine GetNeighbourNonlinearSources(State, Neighbour, nk, nsrc, ntime, S)
    ! The saved time sources with the non-linear lensing ratio of a model with slightly different parameters, at the
    ! wavenumbers and redshifts of the times of State. Its linear matter power is that of State times the squared ratio
    ! of the transfer functions of Neighbour (made with SetNonlinearNeighbourParams) to those of State, and the
    ! non-linear model is applied with the background of Neighbour, which must have the primordial power of State.
    type(CAMBdata), target :: State, Neighbour
    integer, intent(in) :: nk, nsrc, ntime
    real(dl), intent(out) :: S(nk, nsrc, ntime)
    type(TCubicSpline) :: base_spline, ratio
    real(dl), allocatable :: x(:), xn(:), yn(:)
    real(dl) h, hn, dy
    integer var, itf, ik, n, nbase, i

    S = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    if (any(shape(State%ScalarTimeSources%LinearSrc) /= [nk, nsrc, ntime]) &
        .or. size(Neighbour%MT%TransferData, 3) /= State%num_transfer_redshifts) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    call SetActiveState(State)
    if (allocated(State%CAMB_PK)) deallocate(State%CAMB_PK)
    allocate(State%CAMB_PK)
    var = Transfer_nonlinear_var()
    State%CAMB_PK%var = var
    call Transfer_GetMatterPowerData(State, State%MT, State%CAMB_PK, var1=var, var2=var)
    if (global_error_flag /= 0) return

    h = State%CP%H0/100
    hn = Neighbour%CP%H0/100
    ! wavenumbers in 1/Mpc
    nbase = State%MT%num_q_trans
    x = log(State%MT%TransferData(Transfer_kh, 1:nbase, 1)*h)
    xn = log(Neighbour%MT%TransferData(Transfer_kh, 1:Neighbour%MT%num_q_trans, 1)*hn)
    ! only the neighbouring wavenumbers within the range of State
    ik = count(xn < x(1))
    n = count(xn <= x(nbase)) - ik
    xn = xn(ik + 1:ik + n)
    allocate(yn(n))
    do itf = 1, State%num_transfer_redshifts
        call base_spline%Init(x, log(abs(real(State%MT%TransferData(var, 1:nbase, itf), dl))))
        call base_spline%Array(xn, yn)
        yn = log(abs(real(Neighbour%MT%TransferData(var, ik + 1:ik + n, itf), dl))) - yn
        call ratio%Init(xn, yn)
        do i = 1, nbase
            if (x(i) > xn(n)) then
                ! nearly a power law on small scales
                dy = yn(n) + (yn(n) - yn(n - 1))/(xn(n) - xn(n - 1))*(x(i) - xn(n))
            else
                dy = ratio%Value(max(xn(1), x(i)))
            end if
            State%CAMB_PK%matpower(i, itf) = State%CAMB_PK%matpower(i, itf) + 2*dy
        end do
    end do
    ! in the h units of the neighbouring model
    State%CAMB_PK%matpower = State%CAMB_PK%matpower + 3*log(hn/h)
    State%CAMB_PK%log_kh = State%CAMB_PK%log_kh + log(h/hn)
    call MatterPowerdata_getsplines(State%CAMB_PK)
    deallocate(State%CAMB_PK%tail)
    call MatterPowerData_SetTail(State%CAMB_PK, State%CP%InitPower, hn)

    call SetActiveState(Neighbour)
    call State%CP%NonLinearModel%GetNonLinRatios(Neighbour, State%CAMB_PK)
    call SetActiveState(State)
    if (global_error_flag == 0) call NonlinearScalarSources(S, keep_ratios=.true.)
    ! the cached ratios are those of the neighbouring model
    deallocate(State%CAMB_PK)

    end subroutine GetNeighbourNonlinearSources

    subroutine SourceAngleContraction(State, nk, nsrc, ntime, Source_bar, X)
    ! Sum of Source_bar times the change of the sources at fixed angle for the change of the distances: X(1) is for unit
    ! d(tau0) and X(2) for unit d(ln D), where D = tau0 - tau_maxvis. At fixed angle wavenumbers k = k'/lambda and
    ! distances chi = tau0 - tau = lambda chi', where lambda = D(p)/D(base), so that
    !   Delta_l(k'/lambda; p) = lambda int dchi' S(k'/lambda, tau0(p) - lambda chi'; p) j_l(k' chi')
    ! and the change of lambda S at fixed k', chi' is
    !   dS|_{k, tau} - k dlnD dS/dk + (d(tau0) - chi dlnD) dS/dtau + dlnD S.
    ! The first two terms are the responsibility of the evolution (which gives the cotangents at fixed tau of the
    ! background and of k).
    type(CAMBdata) :: State
    integer, intent(in) :: nk, nsrc, ntime
    real(dl), intent(in) :: Source_bar(nk, nsrc, ntime)
    real(dl), intent(out) :: X(2)
    real(dl), allocatable :: tau(:), F(:), d2(:), dF(:), chi(:), change(:)
    integer, allocatable :: starts(:)
    integer :: i, q, s, first, n, npower, lo, hi
    real(dl) :: X1, X2

    X = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    if (any(shape(State%ScalarTimeSources%LinearSrc) /= [nk, nsrc, ntime])) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    X1 = 0
    X2 = 0
    associate(S0 => State%ScalarTimeSources%LinearSrc, TimeSteps => State%TimeSteps)
        do s = 1, nsrc
            ! The E polarization and lensing sources have factors 1/chi**2 and 1/chi, so S*chi**2 and S*chi are splined
            ! (these powers must match the ang_dist factors of the sources in equations/scalar.eqs)
            ! The last time step (chi = 0) is not used by the line of sight integration.
            npower = 0
            if (s == 2) npower = 2
            first = 1
            if (s == 3 .and. State%ScalarTimeSources%NonCustomSourceNum >= 3) then
                ! The lensing source starts from zero at the time of peak visibility
                npower = 1
                do while (TimeSteps%points(first) <= State%tau_maxvis)
                    first = first + 1
                end do
                tau = [State%tau_maxvis, TimeSteps%points(first:ntime - 1)]
                ! index in tau of the first point of each range of time steps
                starts = [(TimeSteps%R(i)%start_index - first + 2, i=1, TimeSteps%count)]
            else
                tau = TimeSteps%points(1:ntime - 1)
                starts = [(TimeSteps%R(i)%start_index, i=1, TimeSteps%count)]
            end if
            n = size(tau)
            starts = [1, pack(starts, starts > 1 .and. starts < n), n + 1]
            chi = State%tau0 - TimeSteps%points(first:ntime - 1)
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(q, i, lo, hi, F, d2, dF, change), &
            !$OMP REDUCTION(+:X1, X2)
            do q = 1, nk
                allocate(F(n), d2(size(tau)), dF(n), change(size(chi)))
                F = 0
                F(n - size(chi) + 1:) = S0(q, s, first:ntime - 1)*chi**npower
                ! a separate spline for each range of time steps, including a few points either side of it
                do i = 1, size(starts) - 1
                    lo = max(1, starts(i) - overlap)
                    hi = min(n, starts(i + 1) - 1 + overlap)
                    block
                        real(dl) :: deriv(n)

                        call cubic_spline_derivatives(tau(lo:hi), F(lo:hi), hi - lo + 1, d2(lo:hi), deriv(lo:hi))
                        dF(starts(i):starts(i + 1) - 1) = deriv(starts(i):starts(i + 1) - 1)
                    end block
                end do
                ! dS/dtau
                change = (dF(n - size(chi) + 1:) + npower*F(n - size(chi) + 1:)/chi)/chi**npower
                X1 = X1 + sum(Source_bar(q, s, first:ntime - 1)*change)
                X2 = X2 + sum(Source_bar(q, s, first:ntime - 1)*(S0(q, s, first:ntime - 1) - chi*change))
                deallocate(F, d2, dF, change)
            end do
            !$OMP END PARALLEL DO
        end do
    end associate
    X = [X1, X2]

    end subroutine SourceAngleContraction

    subroutine GetScalarSourceGrids(State, nk, ntime, k, tau)
    ! The evolved wavenumbers and times of the saved time sources
    type(CAMBdata) :: State
    integer, intent(in) :: nk, ntime
    real(dl), intent(out) :: k(nk), tau(ntime)

    k = State%ScalarTimeSources%Evolve_q%points(1:nk)
    tau = State%TimeSteps%points(1:ntime)

    end subroutine GetScalarSourceGrids

    subroutine RecalculateWithTemplateScales(State, cl_scale, lens_scale)
    ! For testing the template shift cotangents: recalculate the C_l from the stored transfer functions, using the
    ! given l shifts of the template in the interpolation and in the lensing
    type(CAMBdata) :: State
    real(dl), intent(in) :: cl_scale, lens_scale
    real(dl) :: z_star, scale

    call SetActiveState(State)
    State%CLdata%CTransScal%ls%template_l_scale = cl_scale
    call ClTransferToCl(State)
    if (State%CP%DoLensing .and. global_error_flag == 0) then
        ! (lensing_template_l_scale returns State%scale when there is no z_star)
        z_star = State%ThermoData%z_star
        scale = State%scale
        State%ThermoData%z_star = 0
        State%scale = lens_scale
        call lens_Cls(State)
        State%ThermoData%z_star = z_star
        State%scale = scale
    end if

    end subroutine RecalculateWithTemplateScales

    subroutine GetScalarTimeSources(State, S)
    type(CAMBdata) :: State
    real(dl), intent(out) :: S(size(State%ScalarTimeSources%LinearSrc, 1), &
        size(State%ScalarTimeSources%LinearSrc, 2), size(State%ScalarTimeSources%LinearSrc, 3))

    S = State%ScalarTimeSources%LinearSrc

    end subroutine GetScalarTimeSources

    subroutine SetScalarTimeSources(State, S)
    ! For testing: replace the saved time sources, for use with CAMB_TransfersToPowers
    type(CAMBdata) :: State
    real(dl), intent(in) :: S(size(State%ScalarTimeSources%LinearSrc, 1), &
        size(State%ScalarTimeSources%LinearSrc, 2), size(State%ScalarTimeSources%LinearSrc, 3))

    State%ScalarTimeSources%LinearSrc = S

    end subroutine SetScalarTimeSources

    subroutine GetScalarCls(State, lmin, lmax, ncl, Cl)
    ! The internal CLdata%Cl_scalar for l = lmin to lmax
    type(CAMBdata) :: State
    integer, intent(in) :: lmin, lmax, ncl
    real(dl), intent(out) :: Cl(lmin:lmax, ncl)

    Cl = State%CLdata%Cl_scalar(lmin:lmax, 1:ncl)

    end subroutine GetScalarCls

    subroutine SetScalarCls(State, lmin, lmax, ncl, Cl)
    ! Replace the internal CLdata%Cl_scalar for l = lmin to lmax, e.g. to lens a modified spectrum
    type(CAMBdata) :: State
    integer, intent(in) :: lmin, lmax, ncl
    real(dl), intent(in) :: Cl(lmin:lmax, ncl)

    State%CLdata%Cl_scalar(lmin:lmax, 1:ncl) = Cl

    end subroutine SetScalarCls

    subroutine ScalarClAdjoint(State, lmin, lmax, ncl, Cl_bar, nsrc, nl, nq, Delta_bar, P_bar, scale_bar)
    ! Transpose of the calculation of CLdata%Cl_scalar from the transfer functions (CalcScalCls and InterpolateCls).
    ! P_bar is the cotangent of the primordial power at the integration wavenumbers, and scale_bar that of the l shift
    ! of the template used for interpolating the C_l (lSamples%template_l_scale).
    type(CAMBdata), target :: State
    integer, intent(in) :: lmin, lmax, ncl, nsrc, nl, nq
    real(dl), intent(in) :: Cl_bar(lmin:lmax, ncl)
    real(dl), intent(out) :: Delta_bar(nsrc, nl, nq), P_bar(nq), scale_bar
    real(dl), parameter :: dscale = 1e-5_dl
    type(ClTransferData), pointer :: CT
    type(lSamples) :: shifted
    real(dl), allocatable :: iCl(:), iCl_bar(:, :), G(:, :), all_Cl(:)
    real(dl) :: ell, ctnorm, dbletmp, dlnk, weight, power, D(3), total, scale
    integer :: i, j, q, sgn

    Delta_bar = 0
    P_bar = 0
    scale_bar = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    call SetActiveState(State)
    CT => State%CLdata%CTransScal
    if (lmin /= CT%ls%lmin .or. lmax /= CT%ls%l(CT%ls%nl) .or. ncl /= State%Scalar_C_last &
        .or. nsrc /= size(CT%Delta_p_l_k, 1) .or. nl /= size(CT%Delta_p_l_k, 2) .or. nq /= CT%q%npoints) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if

    ! interpolation in l
    allocate(iCl(CT%ls%nl), iCl_bar(CT%ls%nl, C_Temp:ncl), all_Cl(lmin:lmax))
    iCl_bar = 0
    do i = C_Temp, ncl
        iCl = State%CLdata%Cl_scalar(CT%ls%l(1:CT%ls%nl), i)
        call CT%ls%InterpolateClArrTemplatedAdjoint(iCl, Cl_bar(:, i), iCl_bar(:, i), CT%ls%nl, i)
        if (CT%ls%use_spline_template .and. i <= C_Cross) then
            ! the shifted template is differentiated by central differences
            shifted = CT%ls
            scale = CT%ls%template_l_scale
            do sgn = -1, 1, 2
                shifted%template_l_scale = scale + sgn*dscale
                call shifted%InterpolateClArrTemplated(iCl, all_Cl, shifted%nl, i)
                total = sum(Cl_bar(:, i)*all_Cl)
                scale_bar = scale_bar + sgn*total/(2*dscale)
            end do
        end if
    end do

    ! normalization
    allocate(G(C_Temp:ncl, nl))
    do j = 1, nl
        ell = real(CT%ls%l(j), dl)
        G(:, j) = iCl_bar(j, :)
        call ScaleScalarCl(G(:, j), ell, nsrc > 2, ctnorm, dbletmp)
    end do

    ! integration over k
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(j, dlnk, power, weight, D, total)
    do q = 1, nq
        dlnk = CT%q%dpoints(q)/CT%q%points(q)
        power = State%CP%InitPower%ScalarPower(CT%q%points(q))
        weight = dlnk*power
        total = 0
        do j = 1, nl
            D = 0
            D(1:nsrc) = CT%Delta_p_l_k(:, j, q)
            Delta_bar(1, j, q) = weight*(2*G(C_Temp, j)*D(1) + G(C_Cross, j)*D(2))
            Delta_bar(2, j, q) = weight*(2*G(C_E, j)*D(2) + G(C_Cross, j)*D(1))
            total = total + G(C_Temp, j)*D(1)**2 + G(C_E, j)*D(2)**2 + G(C_Cross, j)*D(1)*D(2)
            if (nsrc > 2) then
                Delta_bar(1, j, q) = Delta_bar(1, j, q) + weight*G(C_PhiTemp, j)*D(3)
                Delta_bar(2, j, q) = Delta_bar(2, j, q) + weight*G(C_PhiE, j)*D(3)
                Delta_bar(3, j, q) = weight*(2*G(C_Phi, j)*D(3) + G(C_PhiTemp, j)*D(1) + G(C_PhiE, j)*D(2))
                total = total + D(3)*(G(C_Phi, j)*D(3) + G(C_PhiTemp, j)*D(1) + G(C_PhiE, j)*D(2))
            end if
        end do
        P_bar(q) = dlnk*total
    end do
    !$OMP END PARALLEL DO

    end subroutine ScalarClAdjoint

    subroutine ScalarSourceAdjoint(State, nsrc, nl, nq, Delta_bar, nk, ntime, Source_bar)
    ! Transpose of the calculation of the transfer functions from the saved time sources (interpolation in k and the
    ! line of sight integration). With non-linear lensing the non-linear ratio is applied as a fixed factor.
    type(CAMBdata), target :: State
    integer, intent(in) :: nsrc, nl, nq, nk, ntime
    real(dl), intent(in), target :: Delta_bar(nsrc, nl, nq)
    real(dl), intent(out) :: Source_bar(nk, nsrc, ntime)
    type(ClTransferData) :: CT
    type(TSourceAdjoint) :: adj

    Source_bar = 0
    call CheckAdjointSupported(State)
    if (global_error_flag /= 0) return
    if (any(shape(State%ScalarTimeSources%LinearSrc) /= [nk, nsrc, ntime])) then
        call GlobalError('Adjoint: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    call SetActiveState(State)
    ! (the integration wavenumbers are set up again, so leave the stored transfer functions alone)
    CT%ls = State%CLdata%CTransScal%ls
    CT%NumSources = nsrc
    adj%Delta => Delta_bar
    call TimeSourcesToCl(CT, adj)
    if (global_error_flag == 0) Source_bar = adj%Sources

    end subroutine ScalarSourceAdjoint

    end module cmb_adjoint
