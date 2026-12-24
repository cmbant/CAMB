
    module PTHalofit
    ! Non-linear matter power spectrum using one-loop perturbation theory on quasi-linear scales, and a base model
    ! (by default HMcode-2020) on smaller scales.
    !
    ! The perturbation theory model has infrared resummation of the BAO wiggles and a counterterm as in effective
    ! field theory (but calibrated rather than a free parameter), following arXiv:1605.02149 and arXiv:2004.10607:
    !   P_PT = {P_nw + e^{-k^2 Sigma^2}(1 + k^2 Sigma^2) P_w + P_loop[P_LO]} e^{-2 c_s^2 k^2 T(k)},
    !   P_LO = P_nw + e^{-k^2 Sigma^2} P_w
    ! where P_w and P_nw are the linear power spectrum with and without BAO wiggles. Using an exponential for the
    ! counterterm is the same as the usual -2 c_s^2 k^2 P_LO at one-loop order, but fits better at low redshift.
    ! The taper T(k) = exp(-(k/PT_cs2_kcut)^4) approximates the effect of higher-order terms, which cancel the
    ! counterterm for k of around 1 h/Mpc at all redshifts. It is only important for z > 2, where k_pt is larger.
    !
    ! The counterterm c_s^2 and the scale k_pt up to which perturbation theory is used are functions of
    ! sigma_g(z), the rms linear density smoothed with a Gaussian of width 5 Mpc/h:
    !   c_s^2 = PT_cs2_amp sigma_g^PT_cs2_pow (Mpc/h)^2,    k_pt = PT_kpt_amp sigma_g^PT_kpt_pow h/Mpc
    ! These forms, and those of T(k) and of W(k) below, are empirical, not from a reference. The default parameters are
    ! a fit to EuclidEmulator1, EuclidEmulator2 and BACCO (arXiv:1809.04695, arXiv:2010.11288, arXiv:2004.06245) for
    ! z <= 2, 10 and 1.45 respectively, so c_s^2 also absorbs higher-order effects. These are all for gravity only:
    ! baryonic feedback is only from the base model. EuclidEmulator2 is less accurate for z > 3.
    ! The combined result is
    !   P = P_base (P_PT/P_base,dm)^W,     W = exp(-(k/k_pt)^4)
    ! where P_base,dm is the base model without baryonic feedback, so any feedback in the base model is retained.
    ! For SP(k) feedback, use this model as the base model of SPkNonLinear.
    !
    ! Results depend only on the linear total matter power spectrum at each redshift, so assume the kernels are close
    ! to those for Einstein-de Sitter, and that massive neutrinos are light.
    use results
    use Transfer
    use NonLinear, only: THalofit
    use SecondOrderPK, only: TOneLoopGrid, term_dd, loop_dlnk
    implicit none
    private

    real(dl), parameter :: sigma_g_R = 5._dl ! smoothing scale for sigma_g, Mpc/h

    type, extends(TNonLinearModel) :: TPTHalofit
        class(THalofit), allocatable :: BaseModel ! only use perturbation theory if not allocated
        real(dl) :: PT_cs2_amp = 4._dl
        real(dl) :: PT_cs2_pow = 2.6_dl
        real(dl) :: PT_cs2_kcut = 0.55_dl ! h/Mpc
        real(dl) :: PT_kpt_amp = 0.12_dl
        real(dl) :: PT_kpt_pow = -1.5_dl
    contains
    procedure :: Init => TPTHalofit_Init
    procedure :: ReadParams => TPTHalofit_ReadParams
    procedure :: GetNonLinRatios => TPTHalofit_GetNonLinRatios
    procedure, nopass :: SelfPointer => TPTHalofit_SelfPointer
    end type TPTHalofit

    public TPTHalofit

    contains

    subroutine TPTHalofit_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TPTHalofit), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TPTHalofit_SelfPointer

    subroutine TPTHalofit_Init(this, State)
    class(TPTHalofit) :: this
    class(TCAMBdata), target :: State

    this%Min_kh_nonlinear = 0.001_dl
    if (allocated(this%BaseModel)) call this%BaseModel%Init(State)

    end subroutine TPTHalofit_Init

    subroutine TPTHalofit_ReadParams(this, Ini)
    use IniObjects
    class(TPTHalofit) :: this
    class(TIniFile), intent(in) :: Ini

    if (allocated(this%BaseModel)) deallocate(this%BaseModel)
    if (Ini%Read_Logical('PT_use_base_model', .true.)) then
        allocate(THalofit :: this%BaseModel)
        call this%BaseModel%ReadParams(Ini)
    end if
    call Ini%Read('PT_cs2_amp', this%PT_cs2_amp)
    call Ini%Read('PT_cs2_pow', this%PT_cs2_pow)
    call Ini%Read('PT_cs2_kcut', this%PT_cs2_kcut)
    call Ini%Read('PT_kpt_amp', this%PT_kpt_amp)
    call Ini%Read('PT_kpt_pow', this%PT_kpt_pow)

    end subroutine TPTHalofit_ReadParams

    subroutine TPTHalofit_GetNonLinRatios(this, State, CAMB_Pk)
    ! Fill the CAMB_Pk%nonlin_ratio array with sqrt(non-linear power/linear power)
    !$ use omp_lib, only: omp_set_num_threads
    class(TPTHalofit) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    real(dl), parameter :: k_over_kpt_max = 1.75_dl ! largest k/k_pt where W is not negligible (> 1e-4)
    real(dl), parameter :: min_ratio2 = 1e-4_dl ! smallest P_PT/P_linear, if perturbation theory breaks down
    type(TOneLoopGrid) grid
    type(THalofit) dark_matter_model
    real(dl), allocatable :: base_ratio(:, :), P(:), P_nw(:), P_LO(:), loop(:)
    real(dl) Sigma2, sigma_g, cs2, k_pt, k, damp, wiggle, smooth, ratio2, W
    integer itf, ik, j, j_max

    if (this%PT_kpt_amp <= 0 .or. this%PT_cs2_kcut <= 0) then
        call GlobalError('PTHalofit: PT_kpt_amp and PT_cs2_kcut must be positive', error_nonlinear)
        return
    end if

    CAMB_Pk%nonlin_ratio = 1
    if (allocated(this%BaseModel)) then
        call this%BaseModel%GetNonLinRatios(State, CAMB_Pk)
        if (global_error_flag /= 0) return
        base_ratio = CAMB_Pk%nonlin_ratio
        if (this%BaseModel%HasBaryonicFeedback()) then
            dark_matter_model = this%BaseModel%DarkMatterOnly()
            call dark_matter_model%GetNonLinRatios(State, CAMB_Pk)
            if (global_error_flag /= 0) return
        end if
        ! nonlin_ratio is now for the model without feedback
    end if

    !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)

    call grid%Init(CAMB_Pk, this%Min_kh_nonlinear, huge(1._dl))
    !$OMP PARALLEL DO IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), SCHEDULE(DYNAMIC), &
    !$OMP PRIVATE(P, P_nw, P_LO, loop, Sigma2, sigma_g, cs2, k_pt, k, damp, wiggle, smooth, ratio2, W), &
    !$OMP PRIVATE(itf, ik, j, j_max)
    do itf = 1, CAMB_Pk%num_z
        if (grid%ik1 <= grid%ik2) then
            if (.not. allocated(P)) &
                allocate(P(grid%n), P_nw(grid%n), P_LO(grid%n), loop(grid%j1:grid%j2))
            call grid%GetPower(CAMB_Pk, itf, P)
            sigma_g = sqrt(loop_dlnk*sum(P*grid%k**3*exp(-(grid%k*sigma_g_R)**2))/(2*const_pi**2))
            cs2 = this%PT_cs2_amp*sigma_g**this%PT_cs2_pow
            j_max = grid%j2
            if (allocated(base_ratio)) then
                k_pt = this%PT_kpt_amp*sigma_g**this%PT_kpt_pow
                j_max = min(j_max, grid%PointsUpTo(k_pt*k_over_kpt_max))
            end if
            call GetNoWiggle(grid%n, P, P_nw)
            Sigma2 = BAO_Sigma2(grid, P_nw)
            P_LO = P_nw + exp(-Sigma2*grid%k**2)*(P - P_nw)
            if (j_max > grid%j1) call grid%GetLoop(term_dd, P_LO, j_max, loop)

            do ik = grid%ik1, grid%ik2
                k = exp(CAMB_Pk%log_kh(ik))
                if (grid%LastPoint(ik) > j_max) exit
                smooth = grid%Interpolate(ik, P_nw(grid%j1:grid%j2))
                wiggle = exp(CAMB_Pk%matpower(ik, itf)) - smooth
                damp = exp(-Sigma2*k**2)
                ratio2 = max(min_ratio2, exp(-2*cs2*k**2*exp(-(k/this%PT_cs2_kcut)**4))* &
                    (smooth + damp*(1 + Sigma2*k**2)*wiggle + grid%Interpolate(ik, loop))/(smooth + wiggle))
                if (allocated(base_ratio)) then
                    W = exp(-(k/k_pt)**4)
                    base_ratio(ik, itf) = base_ratio(ik, itf)*(sqrt(ratio2)/CAMB_Pk%nonlin_ratio(ik, itf))**W
                else
                    CAMB_Pk%nonlin_ratio(ik, itf) = sqrt(ratio2)
                end if
            end do
        end if
    end do
    !$OMP END PARALLEL DO
    if (allocated(base_ratio)) CAMB_Pk%nonlin_ratio = base_ratio

    end subroutine TPTHalofit_GetNonLinRatios

    subroutine GetNoWiggle(n, P, P_nw)
    ! Power spectrum without BAO wiggles, from smoothing over log(k) as in Appendix A of arXiv:1509.02120. Here log(P)
    ! is smoothed, with a kernel that leaves cubics unchanged (a Gaussian times a quadratic), so that the broad-band
    ! shape is preserved without having to divide by a no-wiggle fitting formula first.
    integer, intent(in) :: n
    real(dl), intent(in) :: P(n)
    real(dl), intent(out) :: P_nw(n)
    real(dl), parameter :: width = 0.25_dl ! in log(k)
    integer, parameter :: m = int(5*width/loop_dlnk)
    real(dl) kernel(-m:m), logP(1 - m:n + m)
    integer j

    do j = -m, m
        kernel(j) = (j*loop_dlnk/width)**2
        kernel(j) = exp(-kernel(j)/2)*(3 - kernel(j))
    end do
    kernel = kernel/sum(kernel)

    logP(1:n) = log(P)
    do j = 1, m
        ! continue as power laws at the ends
        logP(1 - j) = logP(1) - j*(logP(2) - logP(1))
        logP(n + j) = logP(n) + j*(logP(n) - logP(n - 1))
    end do
    do j = 1, n
        P_nw(j) = exp(dot_product(kernel, logP(j - m:j + m)))
    end do

    end subroutine GetNoWiggle

    real(dl) function BAO_Sigma2(grid, P_nw)
    ! Damping scale squared for the BAO wiggles from long-wavelength displacements,
    !   1/(6 pi^2) int_0^k_s dq P_nw(q) [1 - j_0(q l_BAO) + 2 j_2(q l_BAO)]
    ! from arXiv:1605.02149, with k_s and l_BAO as used by arXiv:2004.10607.
    ! Dependence on the choice of k_s and l_BAO is higher order and very small.
    type(TOneLoopGrid), intent(in) :: grid
    real(dl), intent(in) :: P_nw(:)
    real(dl), parameter :: l_BAO = 110._dl, k_s = 0.2_dl ! in Mpc/h, h/Mpc
    real(dl) x, j0, j2
    integer j

    BAO_Sigma2 = 0
    do j = 1, grid%n
        if (grid%k(j) > k_s) exit
        x = grid%k(j)*l_BAO
        if (x < 0.01_dl) then
            BAO_Sigma2 = BAO_Sigma2 + grid%k(j)*P_nw(j)*0.3_dl*x**2
        else
            j0 = sin(x)/x
            j2 = 3*(j0 - cos(x))/x**2 - j0
            BAO_Sigma2 = BAO_Sigma2 + grid%k(j)*P_nw(j)*(1 - j0 + 2*j2)
        end if
    end do
    BAO_Sigma2 = BAO_Sigma2*loop_dlnk/(6*const_pi**2)

    end function BAO_Sigma2

    end module PTHalofit
