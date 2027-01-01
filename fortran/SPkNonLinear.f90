    module SPkNonLinear
! Wrapper non-linear model: apply SP(k) suppression on top of a base non-linear model.
    use precision
    use results
    use NonLinear, only: THalofit, halofit_mead2020_feedback
    use PTHalofit, only: TPTHalofit
    use config
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private

    real(dl), parameter :: SPk_calibrated_z_min = 0.0_dl
    real(dl), parameter :: SPk_calibrated_z_max = 3.0_dl
    real(dl), parameter :: SPk_calibrated_k_max = 12.0_dl
    real(dl), parameter :: SPk_min_suppression = 1e-6_dl

    integer, parameter :: SPk_rel_power_law = 1
    integer, parameter :: SPk_rel_cosmo_power_law = 2
    integer, parameter :: SPk_rel_double_power_law = 3

    ! Fits of Salcido et al. (2023, MNRAS 523, 2247), for spherical overdensities of 200 and 500 (last index)
    ! Quadratic coefficients in (1+z) for a, b, g, lambda_a, lambda_b, mu_a, mu_b, mu_c, nu_a, nu_b, nu_c
    integer, parameter :: SPk_num_params = 11
    real(dl), parameter :: SPk_params(3, SPk_num_params, 2) = reshape([ &
        15.24311120000861_dl, -1.2436699435560352_dl, 0.14837558774401766_dl, &
        14.969187892657688_dl, -1.0993025612653198_dl, 0.12905587245129102_dl, &
        0.8000441576980428_dl, -0.01715621131893159_dl, 0.06131887249968379_dl, &
        0.02178116280689233_dl, -0.0077564325654746955_dl, 0.0007915576054589781_dl, &
        3.0878286643613437_dl, 0.4529677646796634_dl, 0.001552571083240605_dl, &
        0.6930259177449359_dl, -0.16913553700233935_dl, 0.04263185199898842_dl, &
        3.161914061444856_dl, 0.8616834297321924_dl, 0.011346427353554053_dl, &
        5.532188503256583_dl, -3.0864672185252537_dl, 0.5083422518560442_dl, &
        413.00988701513904_dl, 311.63957063032285_dl, 37.89105940901369_dl, &
        -11.243859405779181_dl, -0.34421412616421965_dl, 0.3343548325485801_dl, &
        3.476463891168505_dl, -0.018333059687988575_dl, -0.08276237963970698_dl, &
        14.783423122120318_dl, -0.999062404857228_dl, 0.12062854541689262_dl, &
        14.620528368613265_dl, -0.9136466201011957_dl, 0.10835389086945699_dl, &
        0.9671320682693298_dl, -0.03185388045484575_dl, 0.02650236152450093_dl, &
        0.019349810078190303_dl, -0.007410668383424459_dl, 0.0008334762393555539_dl, &
        2.9566773924238143_dl, 0.6205340408676114_dl, -0.001928273640110775_dl, &
        0.715853343781141_dl, -0.19276613600825665_dl, 0.04948240117059147_dl, &
        3.385355123440431_dl, 0.9658906605139421_dl, -0.06825861100375574_dl, &
        4.457257708010122_dl, -2.191853871334233_dl, 0.45457701107254733_dl, &
        478.86477329610375_dl, 429.88795783439946_dl, 249.25655627821902_dl, &
        -11.227459319819815_dl, -0.5581080204509223_dl, 0.4489962047114509_dl, &
        3.499449440557995_dl, -0.08488559389068073_dl, -0.0923847866118189_dl], &
        [3, SPk_num_params, 2])

    ! Calibrated range of the baryon fraction: for the minimum and maximum (third index), log10 is quadratic in the
    ! log10 halo mass, with coefficients (second index) at each of the redshift nodes
    integer, parameter :: SPk_num_z = 6
    real(dl), parameter :: SPk_limit_z_nodes(SPk_num_z) = [0.0_dl, 0.125_dl, 0.5_dl, 1.0_dl, 2.0_dl, 3.0_dl]
    real(dl), parameter :: SPk_limits(SPk_num_z, 3, 2, 2) = reshape([ &
        63.59373179416563_dl, 59.88726319810792_dl, 56.365373020207954_dl, &
        39.64033211739476_dl, 91.48777680660496_dl, 45.013496639467114_dl, &
        -9.731727022847117_dl, -9.176876134517682_dl, -8.677101127391419_dl, &
        -6.141984569473165_dl, -14.545324008239655_dl, -7.155837194116757_dl, &
        0.36717360571115487_dl, 0.34646698848026913_dl, 0.32901138538950075_dl, &
        0.23315608004243354_dl, 0.5737424941339003_dl, 0.280547072910215_dl, &
        18.37309024305502_dl, 19.39185050748328_dl, 23.581135709114342_dl, &
        9.921243320018773_dl, 5.886510333331434_dl, 3.2505595228962156_dl, &
        -2.759876785639794_dl, -2.9057029039529163_dl, -3.5325526537664476_dl, &
        -1.4680671748329108_dl, -0.8608020248618151_dl, -0.4637637299766807_dl, &
        0.10310665850449997_dl, 0.10833932967483784_dl, 0.13187267761804813_dl, &
        0.05397858264481507_dl, 0.031183646792386614_dl, 0.016278390350696954_dl, &
        75.5677443552107_dl, 79.78651701865594_dl, 12.453646158973672_dl, &
        119.15086918977593_dl, -44.84238282598863_dl, -7.6276638395020955_dl, &
        -11.520848743752344_dl, -12.198643828164334_dl, -2.0331966873703737_dl, &
        -18.404036176901812_dl, 7.0469849096252615_dl, 1.391204616961_dl, &
        0.4340110697019119_dl, 0.4611079754178873_dl, 0.07774265268071975_dl, &
        0.705717707613519_dl, -0.2811444520707123_dl, -0.06643766025515274_dl, &
        29.7098168708338_dl, 34.60582857431024_dl, 43.06158434616325_dl, &
        20.02440685404008_dl, 10.119926258411336_dl, 7.046905277066627_dl, &
        -4.468289444788325_dl, -5.194226654546699_dl, -6.461887652137118_dl, &
        -2.9536733023513286_dl, -1.4994660666136326_dl, -1.020435592470318_dl, &
        0.16735646291136727_dl, 0.1942560839764333_dl, 0.2418483292735806_dl, &
        0.10842596379693702_dl, 0.055362809275934344_dl, 0.0367046507001731_dl], &
        [SPk_num_z, 3, 2, 2])

    type, extends(TNonLinearModel) :: TSPkNonLinear
        class(TNonLinearModel), allocatable :: BaseModel
        logical :: SPk_feedback = .false.
        integer :: SPk_SO = 200
        integer :: SPk_relation_kind = SPk_rel_power_law
        real(dl) :: SPk_fb_a = 1.0_dl
        real(dl) :: SPk_fb_pow = 0.0_dl
        real(dl) :: SPk_fb_pivot = 1.0_dl
        real(dl) :: SPk_alpha = 0.0_dl
        real(dl) :: SPk_beta = 0.0_dl
        real(dl) :: SPk_gamma = 0.0_dl
        real(dl) :: SPk_epsilon = 0.0_dl
        real(dl) :: SPk_m_pivot = 1.0_dl
    contains
    procedure :: Init => TSPkNonLinear_Init
    procedure :: ReadParams => TSPkNonLinear_ReadParams
    procedure :: GetNonLinRatios => TSPkNonLinear_GetNonLinRatios
    procedure :: GetNonLinRatios_All => TSPkNonLinear_GetNonLinRatios_All
    procedure :: HasVelocities => TSPkNonLinear_HasVelocities
    procedure, nopass :: PythonClass => TSPkNonLinear_PythonClass
    procedure, nopass :: SelfPointer => TSPkNonLinear_SelfPointer
    procedure, private :: ValidateConfig => TSPkNonLinear_ValidateConfig
    end type TSPkNonLinear

    public TSPkNonLinear

    contains

    pure real(dl) function SPk_AkimaInterp(z, y_nodes) result(y)
    ! Akima interpolation between the redshift nodes
    real(dl), intent(in) :: z, y_nodes(SPk_num_z)
    integer, parameter :: n = SPk_num_z
    real(dl) :: slope(-1:n + 1) ! slope(i) is for the interval from node i, extrapolated at both ends
    real(dl) :: h, s, t(2), w1, w2
    integer :: i, j

    slope(1:n - 1) = (y_nodes(2:n) - y_nodes(1:n - 1))/(SPk_limit_z_nodes(2:n) - SPk_limit_z_nodes(1:n - 1))
    slope(0) = 2*slope(1) - slope(2)
    slope(-1) = 2*slope(0) - slope(1)
    slope(n) = 2*slope(n - 1) - slope(n - 2)
    slope(n + 1) = 2*slope(n) - slope(n - 1)

    i = min(n - 1, count(SPk_limit_z_nodes <= z))
    do j = 1, 2
        ! derivative at node i+j-1
        associate(m => slope(i + j - 3:i + j))
            w1 = abs(m(4) - m(3))
            w2 = abs(m(2) - m(1))
            if (w1 + w2 > 0) then
                t(j) = (w1*m(2) + w2*m(3))/(w1 + w2)
            else
                t(j) = (m(2) + m(3))/2
            end if
        end associate
    end do
    h = SPk_limit_z_nodes(i + 1) - SPk_limit_z_nodes(i)
    s = (z - SPk_limit_z_nodes(i))/h
    y = (1 + 2*s)*(1 - s)**2*y_nodes(i) + s*(1 - s)**2*h*t(1) + s**2*(3 - 2*s)*y_nodes(i + 1) + s**2*(s - 1)*h*t(2)

    end function SPk_AkimaInterp

    pure real(dl) function SPk_BaryonFraction(this, m_opt, e_ratio) result(fb)
    ! Baryon fraction relative to Omega_b/Omega_m for halo mass m_opt, where e_ratio = E(z)/E(0.3)
    class(TSPkNonLinear), intent(in) :: this
    real(dl), intent(in) :: m_opt, e_ratio

    select case (this%SPk_relation_kind)
    case (SPk_rel_cosmo_power_law)
        fb = exp(this%SPk_alpha)/100*(m_opt/1e14_dl)**(this%SPk_beta - 1)*e_ratio**this%SPk_gamma
    case (SPk_rel_double_power_law)
        fb = this%SPk_epsilon/2*((m_opt/this%SPk_m_pivot)**this%SPk_alpha + &
            (m_opt/this%SPk_m_pivot)**this%SPk_beta)*e_ratio**this%SPk_gamma
    case default
        fb = this%SPk_fb_a*(m_opt/this%SPk_fb_pivot)**this%SPk_fb_pow
    end select

    end function SPk_BaryonFraction

    pure real(dl) function SPk_Suppression(log10_kh, fb, p) result(sup)
    ! Compute the SP(k) suppression factor for a single (k, z) point, from parameters p(z)
    real(dl), intent(in) :: log10_kh, fb, p(SPk_num_params)
    real(dl) :: x0, x1, x2

    associate(x => log10_kh, lambda_a => p(4), lambda_b => p(5), mu_a => p(6), mu_b => p(7), mu_c => p(8), &
        nu_a => p(9), nu_b => p(10), nu_c => p(11))
        x0 = 1 + lambda_a*exp(lambda_b*x)
        x1 = mu_a + (1 - mu_a)/(1 + exp(mu_b*x + mu_c))
        x2 = nu_a*exp(-((x - nu_b)/nu_c)**2/2)
    end associate
    sup = max(SPk_min_suppression, x0 - (x0 - x1)*exp(-x2*fb))

    end function SPk_Suppression

    function TSPkNonLinear_PythonClass()
    character(len=:), allocatable :: TSPkNonLinear_PythonClass

    TSPkNonLinear_PythonClass = 'SPkNonLinear'

    end function TSPkNonLinear_PythonClass

    subroutine TSPkNonLinear_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TSPkNonLinear), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TSPkNonLinear_SelfPointer

    subroutine TSPkNonLinear_Init(this, State)
    class(TSPkNonLinear) :: this
    class(TCAMBdata), target :: State

    if (.not. allocated(this%BaseModel)) allocate(THalofit :: this%BaseModel)
    call this%BaseModel%Init(State) ! can change Min_kh_nonlinear
    this%Min_kh_nonlinear = this%BaseModel%Min_kh_nonlinear

    end subroutine TSPkNonLinear_Init

    subroutine TSPkNonLinear_ReadParams(this, Ini)
    use IniObjects
    class(TSPkNonLinear) :: this
    class(TIniFile), intent(in) :: Ini

    if (.not. allocated(this%BaseModel)) allocate(THalofit :: this%BaseModel)
    call this%BaseModel%ReadParams(Ini)

    this%SPk_feedback = Ini%Read_Logical('SPk_feedback', .false.)
    this%SPk_SO = Ini%Read_Int('SPk_SO', 200)
    this%SPk_relation_kind = Ini%Read_Int('SPk_relation_kind', SPk_rel_power_law)
    this%SPk_fb_a = Ini%Read_Double('SPk_fb_a', 1.0_dl)
    this%SPk_fb_pow = Ini%Read_Double('SPk_fb_pow', 0.0_dl)
    this%SPk_fb_pivot = Ini%Read_Double('SPk_fb_pivot', 1.0_dl)
    this%SPk_alpha = Ini%Read_Double('SPk_alpha', 0.0_dl)
    this%SPk_beta = Ini%Read_Double('SPk_beta', 0.0_dl)
    this%SPk_gamma = Ini%Read_Double('SPk_gamma', 0.0_dl)
    this%SPk_epsilon = Ini%Read_Double('SPk_epsilon', 0.0_dl)
    this%SPk_m_pivot = Ini%Read_Double('SPk_m_pivot', 1.0_dl)

    end subroutine TSPkNonLinear_ReadParams

    subroutine TSPkNonLinear_ValidateConfig(this)
    class(TSPkNonLinear), intent(in) :: this

    if (this%SPk_SO /= 200 .and. this%SPk_SO /= 500) then
        call GlobalError('SP(k): SPk_SO must be 200 or 500', error_nonlinear)
    else if (this%SPk_relation_kind < SPk_rel_power_law .or. this%SPk_relation_kind > SPk_rel_double_power_law) then
        call GlobalError('SP(k): SPk_relation_kind must be 1 (power_law), 2 (cosmo_power_law), ' // &
            'or 3 (double_power_law)', error_nonlinear)
    else if (this%SPk_relation_kind == SPk_rel_power_law .and. this%SPk_fb_pivot <= 0.0_dl) then
        call GlobalError('SP(k): SPk_fb_pivot must be > 0 for power_law relation', error_nonlinear)
    else if (this%SPk_relation_kind == SPk_rel_double_power_law .and. this%SPk_m_pivot <= 0.0_dl) then
        call GlobalError('SP(k): SPk_m_pivot must be > 0 for double_power_law relation', error_nonlinear)
    else if (this%SPk_feedback) then
        call SPk_CheckBaseModel(this%BaseModel)
    end if

    end subroutine TSPkNonLinear_ValidateConfig

    recursive subroutine SPk_CheckBaseModel(model)
    ! Check that baryonic feedback is not already included in the base model
    class(TNonLinearModel), intent(in) :: model

    select type (model)
    type is (THalofit)
        if (model%HasBaryonicFeedback()) then
            if (model%halofit_version == halofit_mead2020_feedback) then
                call GlobalError('SP(k) is not compatible with halofit_version=mead2020_feedback', error_nonlinear)
            else
                call GlobalError('SP(k) cannot be combined with HMCode_A_baryon/' &
                    // 'HMCode_eta_baryon baryonic corrections in HMCode 2015/2016', error_nonlinear)
            end if
        end if
    type is (TPTHalofit)
        if (allocated(model%BaseModel)) call SPk_CheckBaseModel(model%BaseModel)
    class default
        continue
    end select

    end subroutine SPk_CheckBaseModel

    subroutine TSPkNonLinear_GetNonLinRatios(this, State, CAMB_Pk)
    class(TSPkNonLinear) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    integer :: itf, i, j, i_SO
    real(dl) :: z, log_kh, log10_m, fb, e_ratio, p(SPk_num_params), c(3, 2), limits(2)
    logical, save :: warned_z = .false., warned_k = .false., warned_fb = .false.

    if (.not. allocated(this%BaseModel)) allocate(THalofit :: this%BaseModel)

    call this%ValidateConfig()
    if (global_error_flag /= 0) return
    call this%BaseModel%GetNonLinRatios(State, CAMB_Pk)
    if (global_error_flag /= 0) return

    if (.not. this%SPk_feedback) return

    i_SO = merge(2, 1, this%SPk_SO == 500)
    if (CAMB_Pk%log_kh(CAMB_Pk%num_k) > log(SPk_calibrated_k_max)) &
        call WarnOnce(warned_k, 'SP(k) suppression for k > 12 h/Mpc set to that at the calibrated maximum k')

    do itf = 1, CAMB_Pk%num_z
        z = CAMB_Pk%redshifts(itf)
        if (z < SPk_calibrated_z_min .or. z > SPk_calibrated_z_max) then
            call WarnOnce(warned_z, 'SP(k) skipped outside the calibrated redshift range, z = 0 to 3')
            cycle
        end if
        select type (State)
        class is (CAMBdata)
            e_ratio = State%Hofz(z)/State%Hofz(0.3_dl)
        class default
            call MpiStop('SP(k): unsupported state type for Hofz evaluation')
        end select
        p = SPk_params(1, :, i_SO) + (1 + z)*(SPk_params(2, :, i_SO) + (1 + z)*SPk_params(3, :, i_SO))
        do j = 1, 2
            do i = 1, 3
                c(i, j) = SPk_AkimaInterp(z, SPk_limits(:, i, j, i_SO))
            end do
        end do
        do i = 1, CAMB_Pk%num_k
            log_kh = min(CAMB_Pk%log_kh(i), log(SPk_calibrated_k_max))
            ! halo mass that determines the suppression at this k
            log10_m = p(1) - (p(1) - p(2))*exp(p(3)*log_kh)
            fb = SPk_BaryonFraction(this, 10**log10_m, e_ratio)
            limits = [0.8_dl, 1.2_dl]*10**(c(1, :) + log10_m*(c(2, :) + log10_m*c(3, :)))
            if (fb < limits(1) .or. fb > limits(2)) then
                call WarnOnce(warned_fb, 'SP(k) baryon fraction outside calibrated fitting limits; ' // &
                    'setting out-of-range points to NaN')
                CAMB_Pk%nonlin_ratio(i, itf) = ieee_value(1.0_dl, ieee_quiet_nan)
            else
                CAMB_Pk%nonlin_ratio(i, itf) = CAMB_Pk%nonlin_ratio(i, itf)* &
                    sqrt(SPk_Suppression(log_kh/log(10._dl), fb, p))
            end if
        end do
    end do

    contains

    subroutine WarnOnce(warned, message)
    logical, intent(inout) :: warned
    character(len=*), intent(in) :: message

    if (FeedbackLevel > 0 .and. .not. warned) then
        write(*, '(a)') 'WARNING: ' // message
        warned = .true.
    end if

    end subroutine WarnOnce

    end subroutine TSPkNonLinear_GetNonLinRatios

    logical function TSPkNonLinear_HasVelocities(this)
    class(TSPkNonLinear), intent(in) :: this

    TSPkNonLinear_HasVelocities = .false.
    if (allocated(this%BaseModel)) TSPkNonLinear_HasVelocities = this%BaseModel%HasVelocities()

    end function TSPkNonLinear_HasVelocities

    subroutine TSPkNonLinear_GetNonLinRatios_All(this, State, CAMB_Pk)
    ! Velocities are from the base model (with no effect of feedback on the velocity). It may use the density result,
    ! including the suppression, for the cross-spectrum.
    class(TSPkNonLinear) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk

    call this%BaseModel%GetNonLinRatios_All(State, CAMB_Pk)

    end subroutine TSPkNonLinear_GetNonLinRatios_All

    end module SPkNonLinear
