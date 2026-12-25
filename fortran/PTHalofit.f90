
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
    ! Newtonian velocities (theta = -div v/aH, volume weighted) are combined in the same way, but with fits to
    ! simulations on smaller scales (arXiv:2605.13948) rather than a halo model. The one-loop corrections for theta are
    ! larger than for the density, and also negative on quasi-linear scales, so are used in the form 1/(1 - x)
    ! rather than 1 + x (the same at one-loop order, but closer to simulations), and only up to k_theta = k_pt/4:
    !   P_tt/P_lin = (1 - P_tt,loop/P_lin)^{-W} (P_tt,fit/P_lin)^{1-W},      W = exp(-(k/k_theta)^4)
    ! No counterterm is included, as the simulations do not clearly need one for k < k_theta. The cross-spectrum is
    ! P_dt = r sqrt(P_dd P_tt), where counterterms cancel in the one-loop result for the correlation coefficient r:
    !   ln r = W (P_dt,loop - (P_dd,loop + P_tt,loop)/2)/P_lin + (1 - W) ln r_fit,      W = exp(-(2k/k_pt)^4)
    ! ("loop" here is the difference from linear, including infrared resummation). P_dd includes any baryonic feedback.
    !
    ! Results depend only on the linear total matter power spectrum at each redshift, so assume the kernels are close
    ! to those for Einstein-de Sitter, and that massive neutrinos are light.
    use results
    use Transfer
    use NonLinear, only: THalofit
    use SecondOrderPK, only: TOneLoopGrid, term_dd, term_vv, term_dv, num_terms, loop_dlnk
    implicit none
    private

    real(dl), parameter :: sigma_g_R = 5._dl ! smoothing scale for sigma_g, Mpc/h
    real(dl), parameter :: k_over_kpt_max = 2._dl ! largest k/k_pt where W is not negligible (> 1e-7)
    real(dl), parameter :: min_ratio2 = 1e-4_dl ! smallest P_PT/P_linear, if perturbation theory breaks down
    ! scales up to which perturbation theory is used for velocities, relative to k_pt for the density
    real(dl), parameter :: kpt_factor_vv = 0.25_dl, kpt_factor_corr = 0.5_dl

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
    procedure :: GetNonLinRatios_All => TPTHalofit_GetNonLinRatios_All
    procedure :: HasVelocities => TPTHalofit_HasVelocities
    procedure, private :: CheckParams
    procedure, private :: k_pt => TPTHalofit_k_pt
    procedure, nopass :: SelfPointer => TPTHalofit_SelfPointer
    end type TPTHalofit

    type TResummedPower
        ! Linear power at one redshift on the points of a TOneLoopGrid, separated into BAO wiggles and smooth power
        real(dl), allocatable :: P(:), P_nw(:), P_LO(:)
        real(dl) :: Sigma2, sigma_g
    contains
    procedure :: Init => TResummedPower_Init
    procedure :: OneLoopRatio => TResummedPower_OneLoopRatio
    end type TResummedPower

    type TVelocityFit
        ! Fits to simulations of arXiv:2605.13948 for velocities, at one redshift
        real(dl) :: h, sigma_v2, amp, growth2
        real(dl) :: a(3), c(2), A_mc
    contains
    procedure :: Init => TVelocityFit_Init
    procedure :: PowerRatio => TVelocityFit_PowerRatio
    procedure :: LogCorrelation => TVelocityFit_LogCorrelation
    end type TVelocityFit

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

    subroutine CheckParams(this)
    class(TPTHalofit), intent(in) :: this

    if (this%PT_kpt_amp <= 0 .or. this%PT_cs2_kcut <= 0) &
        call GlobalError('PTHalofit: PT_kpt_amp and PT_cs2_kcut must be positive', error_nonlinear)

    end subroutine CheckParams

    pure real(dl) function TPTHalofit_k_pt(this, sigma_g)
    ! Scale up to which perturbation theory is used for the density, in h/Mpc
    class(TPTHalofit), intent(in) :: this
    real(dl), intent(in) :: sigma_g

    TPTHalofit_k_pt = this%PT_kpt_amp*sigma_g**this%PT_kpt_pow

    end function TPTHalofit_k_pt

    subroutine TPTHalofit_GetNonLinRatios(this, State, CAMB_Pk)
    ! Fill the CAMB_Pk%nonlin_ratio array with sqrt(non-linear power/linear power)
    !$ use omp_lib, only: omp_set_num_threads
    class(TPTHalofit) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    type(TOneLoopGrid) grid
    type(TResummedPower) lin
    type(THalofit) dark_matter_model
    real(dl), allocatable :: base_ratio(:, :), loop(:)
    real(dl) cs2, k_pt, k, ratio2, W
    integer itf, ik, j_max

    call this%CheckParams()
    if (global_error_flag /= 0) return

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
    if (grid%ik1 <= grid%ik2) then
        !$OMP PARALLEL DO IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), SCHEDULE(DYNAMIC), &
        !$OMP PRIVATE(lin, loop, cs2, k_pt, k, ratio2, W, itf, ik, j_max)
        do itf = 1, CAMB_Pk%num_z
            if (.not. allocated(loop)) allocate(loop(grid%j1:grid%j2))
            call lin%Init(grid, CAMB_Pk, itf)
            cs2 = this%PT_cs2_amp*lin%sigma_g**this%PT_cs2_pow
            j_max = grid%j2
            if (allocated(base_ratio)) then
                k_pt = this%k_pt(lin%sigma_g)
                j_max = min(j_max, grid%PointsUpTo(k_pt*k_over_kpt_max))
            end if
            if (j_max > grid%j1) call grid%GetLoop(term_dd, lin%P_LO, j_max, loop)

            do ik = grid%ik1, grid%ik2
                if (grid%LastPoint(ik) > j_max) exit
                k = exp(CAMB_Pk%log_kh(ik))
                ratio2 = max(min_ratio2, exp(-2*cs2*k**2*exp(-(k/this%PT_cs2_kcut)**4))* &
                    lin%OneLoopRatio(grid, CAMB_Pk, ik, itf, loop))
                if (allocated(base_ratio)) then
                    W = exp(-(k/k_pt)**4)
                    base_ratio(ik, itf) = base_ratio(ik, itf)*(sqrt(ratio2)/CAMB_Pk%nonlin_ratio(ik, itf))**W
                else
                    CAMB_Pk%nonlin_ratio(ik, itf) = sqrt(ratio2)
                end if
            end do
        end do
        !$OMP END PARALLEL DO
    end if
    if (allocated(base_ratio)) CAMB_Pk%nonlin_ratio = base_ratio

    end subroutine TPTHalofit_GetNonLinRatios

    logical function TPTHalofit_HasVelocities(this)
    class(TPTHalofit), intent(in) :: this

    TPTHalofit_HasVelocities = .true.

    end function TPTHalofit_HasVelocities

    subroutine TPTHalofit_GetNonLinRatios_All(this, State, CAMB_Pk)
    ! Get ratios for the velocity and density-velocity power spectra, using CAMB_Pk%nonlin_ratio for the density
    !$ use omp_lib, only: omp_set_num_threads
    class(TPTHalofit) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    type(TOneLoopGrid) grid
    type(TResummedPower) lin
    type(TVelocityFit) fit
    real(dl), allocatable :: loop(:, :)
    real(dl) h, k_vv, k_corr, k, log_vv, log_corr, W, x(num_terms)
    integer itf, ik, term, j_max, j_vv

    call this%CheckParams()
    if (global_error_flag /= 0) return
    select type (State)
    class is (CAMBdata)
        h = State%CP%H0/100
    class default
        call GlobalError('PTHalofit: unsupported state type for velocities', error_nonlinear)
        return
    end select

    allocate(CAMB_Pk%nonlin_ratio_vv(CAMB_Pk%num_k, CAMB_Pk%num_z), &
        CAMB_Pk%nonlin_ratio_vd(CAMB_Pk%num_k, CAMB_Pk%num_z), source=1._dl)

    !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)

    call grid%Init(CAMB_Pk, this%Min_kh_nonlinear, huge(1._dl))
    if (grid%ik1 > grid%ik2) return
    !$OMP PARALLEL DO IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), SCHEDULE(DYNAMIC), &
    !$OMP PRIVATE(lin, fit, loop, k_vv, k_corr, k, log_vv, log_corr, W, x, itf, ik, term, j_max, j_vv)
    do itf = 1, CAMB_Pk%num_z
        if (.not. allocated(loop)) allocate(loop(grid%j1:grid%j2, num_terms))
        call lin%Init(grid, CAMB_Pk, itf)
        call fit%Init(grid, lin%P, h)
        k_vv = this%k_pt(lin%sigma_g)*kpt_factor_vv
        k_corr = this%k_pt(lin%sigma_g)*kpt_factor_corr
        j_vv = min(grid%j2, grid%PointsUpTo(k_vv*k_over_kpt_max))
        j_max = min(grid%j2, grid%PointsUpTo(k_corr*k_over_kpt_max))
        if (j_max > grid%j1) then
            do term = 1, num_terms
                call grid%GetLoop(term, lin%P_LO, j_max, loop(:, term))
            end do
        end if
        do ik = grid%ik1, grid%ik2
            k = exp(CAMB_Pk%log_kh(ik))
            log_vv = log(fit%PowerRatio(k, exp(CAMB_Pk%matpower(ik, itf)), &
                grid%Interpolate(ik, lin%P_nw(grid%j1:grid%j2))))
            log_corr = fit%LogCorrelation(k)
            if (grid%LastPoint(ik) <= j_max) then
                do term = 1, num_terms
                    x(term) = lin%OneLoopRatio(grid, CAMB_Pk, ik, itf, loop(:, term)) - 1
                end do
                W = exp(-(k/k_corr)**4)
                ! (never positive, apart from interpolation errors)
                log_corr = W*min(0._dl, x(term_dv) - (x(term_dd) + x(term_vv))/2) + (1 - W)*log_corr
                if (grid%LastPoint(ik) <= j_vv) then
                    W = exp(-(k/k_vv)**4)
                    log_vv = -W*log(max(0.1_dl, 1 - x(term_vv))) + (1 - W)*log_vv
                end if
            end if
            CAMB_Pk%nonlin_ratio_vv(ik, itf) = exp(log_vv/2)
            CAMB_Pk%nonlin_ratio_vd(ik, itf) = sqrt(CAMB_Pk%nonlin_ratio(ik, itf)*exp(log_vv/2 + log_corr))
        end do
    end do
    !$OMP END PARALLEL DO

    end subroutine TPTHalofit_GetNonLinRatios_All

    subroutine TResummedPower_Init(this, grid, CAMB_Pk, itf)
    class(TResummedPower) :: this
    type(TOneLoopGrid), intent(in) :: grid
    type(MatterPowerData), intent(in) :: CAMB_Pk
    integer, intent(in) :: itf

    if (.not. allocated(this%P)) allocate(this%P(grid%n), this%P_nw(grid%n), this%P_LO(grid%n))
    call grid%GetPower(CAMB_Pk, itf, this%P)
    this%sigma_g = sqrt(loop_dlnk*sum(this%P*grid%k**3*exp(-(grid%k*sigma_g_R)**2))/(2*const_pi**2))
    call GetNoWiggle(grid%n, this%P, this%P_nw)
    this%Sigma2 = BAO_Sigma2(grid, this%P_nw)
    this%P_LO = this%P_nw + exp(-this%Sigma2*grid%k**2)*(this%P - this%P_nw)

    end subroutine TResummedPower_Init

    real(dl) function TResummedPower_OneLoopRatio(this, grid, CAMB_Pk, ik, itf, loop) result(ratio2)
    ! Infrared-resummed one-loop power (without counterterm) relative to the linear power, from the one-loop correction
    class(TResummedPower), intent(in) :: this
    type(TOneLoopGrid), intent(in) :: grid
    type(MatterPowerData), intent(in) :: CAMB_Pk
    integer, intent(in) :: ik, itf
    real(dl), intent(in) :: loop(grid%j1:grid%j2)
    real(dl) x, smooth, wiggle

    x = this%Sigma2*exp(2*CAMB_Pk%log_kh(ik))
    smooth = grid%Interpolate(ik, this%P_nw(grid%j1:grid%j2))
    wiggle = exp(CAMB_Pk%matpower(ik, itf)) - smooth
    ratio2 = (smooth + exp(-x)*(1 + x)*wiggle + grid%Interpolate(ik, loop))/(smooth + wiggle)

    end function TResummedPower_OneLoopRatio

    subroutine TVelocityFit_Init(this, grid, P, h)
    ! Fits of arXiv:2605.13948, which are functions of sigma_12, the linear rms in spheres of radius 12 Mpc.
    ! Two equations differ from those in v1 of the paper, to agree with the results in their figures: c(1) and c(2) have
    ! powers 2, 4, 6 of sigma_12 (not 1, 2, 3), and the BAO damping is exp(-k^2 sigma_v^2) (not exp(-k^2 sigma_v^2/2)).
    ! The width of the Gaussian also has inconsistent notation: the figures need exp(-(ln k - C)^2/1.245).
    ! For k < 0.56/Mpc and z < 1.6, independent simulations (arXiv:2608.16489) support the velocity power to about 2-4%.
    ! The fits are for 0.2 < sigma_12 < 1. They do not become linear for small sigma_12, so for sigma_12 < 0.2 the
    ! correction to P_tt at 0.2 is scaled by sigma_12^2, as for one-loop corrections (c already has this limit).
    ! For sigma_12 > 1 the result for 1 is used.
    class(TVelocityFit) :: this
    type(TOneLoopGrid), intent(in) :: grid
    real(dl), intent(in) :: P(grid%n), h
    real(dl), parameter :: s_min = 0.2_dl, s_max = 1._dl
    real(dl) x, var, s, window
    integer j

    this%h = h
    var = 0
    do j = 1, grid%n
        x = 12*h*grid%k(j)
        if (x < 0.05_dl) then
            window = 1 - x**2/10
        else
            window = 3*(sin(x) - x*cos(x))/x**3
        end if
        var = var + P(j)*grid%k(j)**3*window**2
    end do
    var = var*loop_dlnk/(2*const_pi**2)
    s = min(s_max, max(s_min, sqrt(var)))
    this%growth2 = min(1._dl, var/s_min**2)
    this%amp = s**2/var
    this%sigma_v2 = loop_dlnk*sum(P*grid%k)/(6*const_pi**2)
    ! units of a, c and A_mc are powers of Mpc
    this%a = [s*(0.2895_dl + s*(3.448_dl - s*2.925_dl)), &
        1.176_dl - s*(11.4_dl - s*(14.76_dl - s*2.134_dl)), &
        -0.8032_dl + s*(6.697_dl - s*(5.915_dl + s*1.712_dl))]
    this%A_mc = 11.39_dl - s**2*(338.4_dl + s**2*4751)
    s = min(s_max**2, var)
    this%c = [s*(0.851_dl - s*(1.328_dl - s*0.7462_dl)), s*(-0.1596_dl + s*(4.262_dl - s*2.769_dl))]

    end subroutine TVelocityFit_Init

    pure real(dl) function LogDamping(k, a1, a2, a3)
    ! -k (a1 + a2 k + a3 k^2), continued as a power law (or constant, rather than increasing) in k above the largest k
    ! of the fits. This is only to give reasonable behaviour, there it is not calibrated: compared to the simulations of
    ! arXiv:2608.16489, P_tt is about 5-20% too high for k of 0.8-1/Mpc.
    real(dl), intent(in) :: k, a1, a2, a3
    real(dl), parameter :: k_max = 0.56_dl ! 1/Mpc
    real(dl) kc

    kc = min(k, k_max)
    LogDamping = -kc*(a1 + kc*(a2 + kc*a3))
    if (k > k_max) LogDamping = LogDamping - max(0._dl, kc*(a1 + kc*(2*a2 + kc*3*a3)))*log(k/k_max)

    end function LogDamping

    pure real(dl) function TVelocityFit_PowerRatio(this, kh, P, P_nw) result(ratio2)
    ! Velocity power relative to linear power P, where P_nw is without BAO wiggles
    class(TVelocityFit), intent(in) :: this
    real(dl), intent(in) :: kh, P, P_nw
    real(dl) k, damp

    k = kh*this%h
    damp = exp(-this%amp*this%sigma_v2*kh**2)
    ratio2 = (damp + (1 - damp)*P_nw/P)*exp(LogDamping(k, this%a(1), this%a(2), this%a(3))) + &
        this%A_mc*exp(-(log(k) + 3.156_dl)**2/1.245_dl)*this%h**3/(P*this%amp)
    ratio2 = max(min_ratio2, 1 + this%growth2*(ratio2 - 1))

    end function TVelocityFit_PowerRatio

    pure real(dl) function TVelocityFit_LogCorrelation(this, kh)
    ! Log of the density-velocity correlation coefficient
    class(TVelocityFit), intent(in) :: this
    real(dl), intent(in) :: kh

    TVelocityFit_LogCorrelation = LogDamping(kh*this%h, this%c(1), this%c(2), 0._dl)

    end function TVelocityFit_LogCorrelation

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
    real(dl) x, j0, j2, weight
    integer j

    BAO_Sigma2 = 0
    do j = 1, grid%n
        ! Fraction of the step around this point that is below k_s, so that the result varies continuously with the grid
        weight = min(1._dl, log(k_s/grid%k(j))/loop_dlnk + 0.5_dl)
        if (weight <= 0) exit
        x = grid%k(j)*l_BAO
        if (x < 0.01_dl) then
            BAO_Sigma2 = BAO_Sigma2 + weight*grid%k(j)*P_nw(j)*0.3_dl*x**2
        else
            j0 = sin(x)/x
            j2 = 3*(j0 - cos(x))/x**2 - j0
            BAO_Sigma2 = BAO_Sigma2 + weight*grid%k(j)*P_nw(j)*(1 - j0 + 2*j2)
        end if
    end do
    BAO_Sigma2 = BAO_Sigma2*loop_dlnk/(6*const_pi**2)

    end function BAO_Sigma2

    end module PTHalofit
