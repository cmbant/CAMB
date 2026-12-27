    ! Transposes (vector-Jacobian products) of the parts of the CMB power spectrum calculation that do not involve
    ! the perturbation equations, for flat scalar models without redshift windows or custom sources. Given the
    ! cotangent of a result, sum(cotangent*result) = L, each routine returns dL/d(input):
    !
    !   LensClsAdjoint (module lensing)   lensed C_l  ->  unlensed C_l and lensing potential
    !   ScalarClAdjoint                   unlensed C_l and lensing potential  ->  transfer functions, primordial power
    !   ScalarSourceAdjoint               transfer functions  ->  time sources at the evolved wavenumbers
    !
    ! All are applied at the state of a completed calculation that kept its time sources, with C_l in the internal
    ! units of CLdata%Cl_scalar, for l up to the internal Max_l. Dependence of the line of sight on the background
    ! (distances, time sampling), and of the C_l template shift (returned as a separate cotangent), is not included.
    module cmb_adjoint
    use precision
    use results
    use CAMBmain, only: TimeSourcesToCl, TSourceAdjoint, ScaleScalarCl
    use GaugeInterface, only: SetActiveState
    implicit none
    private

    public ScalarClAdjoint, ScalarSourceAdjoint, GetAdjointSizes, GetScalarTimeSources, SetScalarTimeSources, &
        GetScalarCls, SetScalarCls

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

    subroutine GetScalarTimeSources(State, S)
    type(CAMBdata) :: State
    real(dl), intent(out) :: S(size(State%ScalarTimeSources%LinearSrc, 1), &
        size(State%ScalarTimeSources%LinearSrc, 2), size(State%ScalarTimeSources%LinearSrc, 3))

    S = State%ScalarTimeSources%LinearSrc

    end subroutine GetScalarTimeSources

    subroutine SetScalarTimeSources(State, S)
    ! Replace the saved time sources, for use with CAMB_TransfersToPowers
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
    real(dl), intent(in) :: Delta_bar(nsrc, nl, nq)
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
    allocate(adj%Delta(nsrc, nl, nq))
    adj%Delta = Delta_bar
    call TimeSourcesToCl(CT, adj)
    if (global_error_flag == 0) Source_bar = adj%Sources

    end subroutine ScalarSourceAdjoint

    end module cmb_adjoint
