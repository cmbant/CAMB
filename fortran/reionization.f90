
    module Reionization
    use precision
    use MiscUtils
    use classes
    use results
    implicit none
    private

    ! Default tanh reionization, and an alternative exponential model with fixed minimum z_re

    ! This module has smooth tanh reionization of specified mid-point (z_{re}) and width
    ! The tanh function is in the variable (1+z)**Rionization_zexp
    ! Rionization_zexp = 1.5 has the property that for the same z_{re}
    ! the optical depth agrees with infinitely sharp model for matter domination
    ! So tau and zre can be mapped into each other easily (for any symmetric window)
    ! However for generality the module maps tau into z_{re} using a binary search
    ! so could be easily modified for other monatonic parameterizations.

    ! The ionization history must be twice differentiable.

    ! AL March 2008
    ! AL July 2008 - added trap for setting optical depth without use_optical_depth
    ! AL Aug 2023 - added exponential model and refactored classes

    ! See CAMB notes for further discussion: http://cosmologist.info/notes/CAMB.pdf

    real(dl), parameter :: Reionization_DefFraction = -1._dl
    ! if -1 set from YHe assuming Hydrogen and first ionization of Helium follow each other

    real(dl) :: Tanh_zexp = 1.5_dl

    type, extends(TReionizationModel) :: TBaseTauWithHeReionization
        ! Parameterization that can take tau as an input, using redshift as a one-parameter mapping to tau
        ! includes simple tanh fitting of second reionization of helium
        logical  :: use_optical_depth = .false.
        real(dl) :: redshift = 10._dl
        real(dl) :: optical_depth = 0._dl
        real(dl) :: fraction = Reionization_DefFraction
        ! Parameters for the second reionization of Helium
        logical  :: include_helium_fullreion = .true.
        real(dl) :: helium_redshift = 3.5_dl
        real(dl) :: helium_delta_redshift = 0.4_dl
        real(dl) :: helium_redshiftstart = 5.5_dl
        real(dl) :: tau_solve_accuracy_boost = 1._dl
        real(dl) :: timestep_boost = 1._dl
        real(dl) :: max_redshift = 50._dl
        real(dl) :: min_redshift = 0._dl
        ! The rest are internal to this module.
        real(dl), private :: fHe
        real(dl), private :: fraction_used ! fraction, or its default for the helium abundance
        class(CAMBdata), pointer :: State
    contains
    procedure :: ReadParams => TBaseTauWithHeReionization_ReadParams
    procedure :: Init => TBaseTauWithHeReionization_Init
    procedure, nopass :: GetZreFromTau => TBaseTauWithHeReionization_GetZreFromTau
    procedure, private :: zreFromOptDepth => TBaseTauWithHeReionization_zreFromOptDepth
    procedure :: SecondHelium_xe => TBaseTauWithHeReionization_SecondHelium_xe
    procedure :: SetParamsForZre => TBaseTauWithHeReionization_SetParamsForZre
    procedure :: Validate => TBaseTauWithHeReionization_Validate
    end type TBaseTauWithHeReionization

    type, extends(TBaseTauWithHeReionization) :: TTanhReionization
        real(dl) :: delta_redshift = 0.5_dl
        ! The rest are internal to this module.
        real(dl), private :: WindowVarMid, WindowVarDelta
    contains
    procedure :: x_e => TTanhReionization_xe
    procedure :: get_timesteps => TTanhReionization_get_timesteps
    procedure :: ReadParams => TTanhReionization_ReadParams
    procedure :: Validate => TTanhReionization_Validate
    procedure :: SetParamsForZre => TTanhReionization_SetParamsForZre
    procedure, nopass :: SelfPointer => TTanhReionization_SelfPointer
    end type TTanhReionization

    type, extends(TBaseTauWithHeReionization) :: TExpReionization
        ! An ionization fraction that decreases exponentially at high z, saturating to
        ! fully inionized at fixed redshift.
        ! This model has a minimum non-zero tau
        ! Similar to e.g.  arXiv:1509.02785, arXiv:2006.16828
        real(dl) :: reion_redshift_complete = 6.1_dl
        ! The exponent is multiplied by 1/(1 + reion_exp_smooth_width/(z - reion_redshift_complete)**2) so that
        ! derivatives are continuous (i.e. it is smoothed over a redshift range of about the square root of this)
        real(dl) :: reion_exp_smooth_width = 0.1_dl
        real(dl) :: reion_exp_power = 1._dl ! scaling propto exp(-lambda (z-reion_redshift_complete)**reion_exp_power)
        ! at high z
    contains
    procedure :: x_e => TExpReionization_xe
    procedure :: get_timesteps => TExpReionization_get_timesteps
    procedure :: Init => TExpReionization_Init
    procedure :: ReadParams => TExpReionization_ReadParams
    procedure, nopass :: SelfPointer => TExpReionization_SelfPointer
    end type TExpReionization

    ! Exponential model ionization fraction (relative to its final value) at which reionization starts
    real(dl), parameter :: exp_reion_frac_start = 1e-4_dl

    public TBaseTauWithHeReionization, TTanhReionization, TExpReionization

    contains

    subroutine TBaseTauWithHeReionization_Init(this, State)
    use constants
    use MathUtils
    class(TBaseTauWithHeReionization) :: this
    class(TCAMBdata), target :: State
    procedure(state_function) :: dtauda

    select type (State)
    class is (CAMBdata)
        this%State => State

        this%fHe = State%CP%Yhe/(mass_ratio_He_H*(1.d0 - State%CP%Yhe))
        if (this%Reionization) then

            if (this%optical_depth /= 0._dl .and. .not. this%use_optical_depth .and. print_fortran_warnings) &
                write(*, *) 'WARNING: You seem to have set the optical depth, but use_optical_depth = F'

            if (this%use_optical_depth .and. this%optical_depth < 0.001 &
                .or. .not. this%use_optical_depth .and. this%redshift < 0.001) then
                this%Reionization = .false.
            end if

        end if

        if (this%Reionization) then

            this%fraction_used = this%fraction
            if (this%fraction == Reionization_DefFraction) &
                this%fraction_used = 1._dl + this%fHe ! H + singly ionized He

            if (this%use_optical_depth) then
                call this%zreFromOptDepth()
                if (global_error_flag /= 0) return
                if (FeedbackLevel > 0) write(*, '("Reion redshift       =  ",f6.3)') this%redshift
            end if

            call this%SetParamsForZre()

            ! this is a check, agrees very well in default parameterization
            if (FeedbackLevel > 1) write(*, '("Integrated opt depth = ",f7.4)') this%State%GetReionizationOptDepth()

        end if
    end select

    end subroutine TBaseTauWithHeReionization_Init

    function TBaseTauWithHeReionization_SecondHelium_xe(this, z) result(xe)
    class(TBaseTauWithHeReionization) :: this
    real(dl), intent(in) :: z
    real(dl) xe, tgh, xod

    if (this%include_helium_fullreion .and. z < this%helium_redshiftstart) then
        ! Effect of Helium becoming fully ionized is small so details not important
        xod = (this%helium_redshift - z)/this%helium_delta_redshift
        if (xod > 100) then
            tgh = 1.d0
        else
            tgh = tanh(xod)
        end if

        xe = this%fHe*(tgh + 1._dl)/2._dl
    else
        xe = 0.d0
    end if

    end function TBaseTauWithHeReionization_SecondHelium_xe

    subroutine TBaseTauWithHeReionization_ReadParams(this, Ini)
    use IniObjects
    class(TBaseTauWithHeReionization) :: this
    class(TIniFile), intent(in) :: Ini

    this%Reionization = Ini%Read_Logical('reionization')
    if (this%Reionization) then

        this%use_optical_depth = Ini%Read_Logical('re_use_optical_depth')

        if (this%use_optical_depth) then
            this%optical_depth = Ini%Read_Double('re_optical_depth')
        else
            this%redshift = Ini%Read_Double('re_redshift')
        end if
        call Ini%Read('max_zrei', this%max_redshift)

        call Ini%Read('re_ionization_frac', this%fraction)
        call Ini%Read('include_helium_fullreion', this%include_helium_fullreion)
        call Ini%Read('re_helium_redshift', this%helium_redshift)
        call Ini%Read('re_helium_delta_redshift', this%helium_delta_redshift)

        this%helium_redshiftstart = Ini%Read_Double('re_helium_redshiftstart', &
            this%helium_redshift + 5*this%helium_delta_redshift)

        call Ini%Read('reion_include_heating', this%include_heating)
        call Ini%Read('reion_temperature', this%reion_temperature)

    end if

    end subroutine TBaseTauWithHeReionization_ReadParams

    subroutine TBaseTauWithHeReionization_SetParamsForZre(this)
    class(TBaseTauWithHeReionization) :: this

    end subroutine TBaseTauWithHeReionization_SetParamsForZre

    subroutine TBaseTauWithHeReionization_Validate(this, OK)
    class(TBaseTauWithHeReionization), intent(in) :: this
    logical, intent(inout) :: OK

    if (this%Reionization) then
        if (this%use_optical_depth) then
            if (this%optical_depth < 0 .or. this%optical_depth > 0.9 .or. &
                this%include_helium_fullreion .and. this%optical_depth < 0.01) then
                OK = .false.
                write(*, *) 'Optical depth is strange. You have:', this%optical_depth
            end if
        end if
        if (this%fraction /= Reionization_DefFraction .and. (this%fraction < 0 .or. this%fraction > 1.5)) then
            OK = .false.
            write(*, *) 'Reionization fraction strange. You have: ', this%fraction
        end if
    end if

    end subroutine TBaseTauWithHeReionization_Validate

    subroutine TBaseTauWithHeReionization_zreFromOptDepth(this)
    ! General routine to find zre parameter given optical depth
    use MathUtils, only: brentq
    class(TBaseTauWithHeReionization) :: this
    real(dl) try_b, try_t, z_tol
    real(dl) f_bot, f_top, fzero, xzero
    integer iflag

    try_b = this%min_redshift
    try_t = this%max_redshift
    z_tol = 1e-3_dl/this%tau_solve_accuracy_boost
    ! Avoid evaluating exactly at a non-zero lower boundary, where some models are singular.
    if (try_b > 0._dl) try_b = min(try_b + z_tol, try_t)

    f_bot = TBaseTauWithHeReionization_tau_minus_optical_depth(this, try_b)
    if (global_error_flag /= 0) return
    f_top = TBaseTauWithHeReionization_tau_minus_optical_depth(this, try_t)
    if (global_error_flag /= 0) return

    if (f_bot == 0._dl) then
        this%redshift = try_b
        fzero = f_bot
    else if (f_top == 0._dl) then
        this%redshift = try_t
        fzero = f_top
    else if (f_bot*(f_top/abs(f_top)) < 0._dl) then
        call brentq(this, TBaseTauWithHeReionization_tau_minus_optical_depth, try_b, try_t, z_tol, &
            xzero, fzero, iflag, f_bot, f_top)
        if (iflag /= 0) then
            call GlobalError('TBaseTauWithHeReionization_zreFromOptDepth: failed to converge', error_reionization)
            return
        end if
        this%redshift = xzero
    else if (abs(f_bot) < abs(f_top)) then
        this%redshift = try_b
        fzero = f_bot
    else
        this%redshift = try_t
        fzero = f_top
    end if

    call this%SetParamsForZre()

    if (.not. abs(fzero) <= 0.002 .and. global_error_flag == 0) then ! (also if NaN)
        write(*, *) 'TBaseTauWithHeReionization_zreFromOptDepth: Did not converge to optical depth'
        write(*, *) 'tau =', fzero + this%optical_depth, 'optical_depth = ', this%optical_depth
        write(*, *) try_t, try_b
        write(*, *) '(If running a chain, have you put a constraint on tau?)'
        call GlobalError('Reionization did not converge to optical depth', error_reionization)
    end if

    end subroutine TBaseTauWithHeReionization_zreFromOptDepth

    real(dl) function TBaseTauWithHeReionization_tau_minus_optical_depth(obj, zre)
    class(*) :: obj
    real(dl), intent(in) :: zre

    select type (this => obj)
    class is (TBaseTauWithHeReionization)
        this%redshift = zre
        call this%SetParamsForZre()
        TBaseTauWithHeReionization_tau_minus_optical_depth = &
            this%State%GetReionizationOptDepth() - this%optical_depth
    class default
        error stop 'TBaseTauWithHeReionization_tau_minus_optical_depth: unexpected solver state'
    end select

    end function TBaseTauWithHeReionization_tau_minus_optical_depth

    real(dl) function TBaseTauWithHeReionization_GetZreFromTau(P, tau)
    type(CAMBParams) :: P, P2
    real(dl) tau
    integer error
    type(CAMBdata) :: State

    P2 = P

    select type (Reion => P2%Reion)
    class is (TBaseTauWithHeReionization)
        Reion%Reionization = .true.
        Reion%use_optical_depth = .true.
        Reion%optical_depth = tau
    end select
    call State%SetParams(P2, error)
    if (error /= 0) then
        global_error_flag = 0 ! error is returned as -1, so must not affect later calls
        TBaseTauWithHeReionization_GetZreFromTau = -1
    else
        select type (Reion => State%CP%Reion)
        class is (TBaseTauWithHeReionization)
            if (Reion%Reionization) then
                TBaseTauWithHeReionization_GetZreFromTau = Reion%redshift
            else
                ! tau too small, so reionization was switched off; redshift is not a solution for tau
                TBaseTauWithHeReionization_GetZreFromTau = 0
            end if
        end select
    end if

    end function TBaseTauWithHeReionization_GetZreFromTau

    function TTanhReionization_xe(this, z, tau, xe_recomb)
    ! a and time tau are redundant, both provided for convenience
    ! xe_recomb is xe(tau_start) from recombination (typically very small, ~2e-4)
    ! xe should map smoothly onto xe_recomb
    class(TTanhReionization) :: this
    real(dl), intent(in) :: z
    real(dl), intent(in), optional :: tau, xe_recomb
    real(dl) TTanhReionization_xe
    real(dl) tgh, xod
    real(dl) xstart

    xstart = PresentDefault(0._dl, xe_recomb)

    xod = (this%WindowVarMid - (1 + z)**Tanh_zexp)/this%WindowVarDelta
    if (xod > 100) then
        tgh = 1.d0
    else
        tgh = tanh(xod)
    end if
    TTanhReionization_xe = (this%fraction_used - xstart)*(tgh + 1._dl)/2._dl + xstart + &
        this%SecondHelium_xe(z)

    end function TTanhReionization_xe

    subroutine TTanhReionization_get_timesteps(this, n_steps, z_start, z_Complete)
    ! minimum number of time steps to use between tau_start and tau_complete
    ! Scaled by AccuracyBoost later
    ! steps may be set smaller than this anyway
    class(TTanhReionization) :: this
    integer, intent(out) :: n_steps
    real(dl), intent(out) :: z_start, z_Complete

    n_steps = nint(50*this%timestep_boost)
    z_start = this%redshift + this%delta_redshift*8
    z_Complete = max(0.d0, this%redshift - this%delta_redshift*8)

    end subroutine TTanhReionization_get_timesteps

    subroutine TTanhReionization_SetParamsForZre(this)
    class(TTanhReionization) :: this

    this%WindowVarMid = (1._dl + this%redshift)**Tanh_zexp
    this%WindowVarDelta = Tanh_zexp*(1._dl + this%redshift)**(Tanh_zexp - 1._dl)*this%delta_redshift

    end subroutine TTanhReionization_SetParamsForZre

    subroutine TTanhReionization_ReadParams(this, Ini)
    use IniObjects
    class(TTanhReionization) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TBaseTauWithHeReionization%ReadParams(Ini)
    if (this%Reionization) call Ini%Read('re_delta_redshift', this%delta_redshift)

    end subroutine TTanhReionization_ReadParams

    subroutine TTanhReionization_Validate(this, OK)
    class(TTanhReionization), intent(in) :: this
    logical, intent(inout) :: OK

    call this%TBaseTauWithHeReionization%Validate(OK)
    if (this%Reionization) then
        if (.not. this%use_optical_depth) then
            if (this%redshift < 0 .or. this%redshift + this%delta_redshift*3 > this%max_redshift .or. &
                this%include_helium_fullreion .and. this%redshift < this%helium_redshift) then
                OK = .false.
                write(*, *) 'Reionization redshift strange. You have: ', this%redshift
            end if
        end if
        if (this%delta_redshift > 3 .or. this%delta_redshift < 0.1) then
            ! Very narrow windows likely to cause problems in interpolation etc.
            ! Very broad likely to conflict with quasar data at z=6
            OK = .false.
            write(*, *) 'Reionization delta_redshift is strange. You have: ', this%delta_redshift
        end if
    end if

    end subroutine TTanhReionization_Validate

    subroutine TTanhReionization_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TTanhReionization), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TTanhReionization_SelfPointer

    subroutine TExpReionization_Init(this, State)
    class(TExpReionization) :: this
    class(TCAMBdata), target :: State

    if (this%Reionization) then
        if (this%reion_exp_power <= 0 .or. this%reion_exp_smooth_width < 0 .or. this%reion_redshift_complete < 0) then
            call GlobalError('ExpReionization: reion_exp_power must be positive, and reion_exp_smooth_width and ' // &
                'reion_redshift_complete not negative', error_reionization)
            return
        end if
        if (this%use_optical_depth) then
            if (this%optical_depth >= 0.001_dl .and. this%max_redshift <= this%reion_redshift_complete) &
                call GlobalError('ExpReionization: max_redshift must be larger than reion_redshift_complete', &
                error_reionization)
        else if (this%redshift >= 0.001_dl .and. this%redshift <= this%reion_redshift_complete) then
            call GlobalError('ExpReionization: redshift must be larger than reion_redshift_complete', &
                error_reionization)
        end if
        if (global_error_flag /= 0) return
    end if
    this%min_redshift = this%reion_redshift_complete
    call this%TBaseTauWithHeReionization%Init(State)

    end subroutine TExpReionization_Init

    function TExpReionization_xe(this, z, tau, xe_recomb)
    ! a and time tau are redundant, both provided for convenience
    ! xe_recomb is xe(tau_start) from recombination (typically very small, ~2e-4)
    ! xe should map smoothly onto xe_recomb
    class(TExpReionization) :: this
    real(dl), intent(in) :: z
    real(dl), intent(in), optional :: tau, xe_recomb
    real(dl) TExpReionization_xe
    real(dl) lam, xstart, smoothing, frac

    xstart = PresentDefault(0._dl, xe_recomb)

    if (z <= this%reion_redshift_complete + 1d-6) then
        TExpReionization_xe = this%fraction_used
    else
        lam = -log(0.5)/(this%redshift - this%reion_redshift_complete)**this%reion_exp_power
        smoothing = 1/(1 + this%reion_exp_smooth_width/(z - this%reion_redshift_complete)**2)
        frac = exp(-lam*(z - this%reion_redshift_complete)**this%reion_exp_power*smoothing)
        if (frac > exp_reion_frac_start) then
            ! Go smoothly to zero at the start, as the CMB sources depend on derivatives of the visibility
            TExpReionization_xe = frac*(1 - (exp_reion_frac_start/frac)**2)**2*(this%fraction_used - xstart) + xstart
        else
            TExpReionization_xe = xstart
        end if
    end if

    TExpReionization_xe = TExpReionization_xe + this%SecondHelium_xe(z)

    end function TExpReionization_xe

    subroutine TExpReionization_get_timesteps(this, n_steps, z_start, z_complete)
    ! minimum number of time steps to use between tau_start and tau_complete
    ! Scaled by AccuracyBoost later
    ! steps may be set smaller than this anyway
    class(TExpReionization) :: this
    integer, intent(out) :: n_steps
    real(dl), intent(out) :: z_start, z_complete
    real(dl) lam, dz, log_diff
    integer i

    n_steps = nint(50*this%timestep_boost)
    z_complete = this%reion_redshift_complete
    z_start = z_complete
    ! Can be equal when searching for the redshift for an optical depth
    if (this%redshift <= this%reion_redshift_complete) return
    lam = -log(0.5)/(this%redshift - this%reion_redshift_complete)**this%reion_exp_power
    ! Redshift where the exponential in x_e is exp_reion_frac_start. Newton iteration in log(dz) for the smoothing,
    ! which converges from below as the logarithm of the exponent is concave
    dz = (-log(exp_reion_frac_start)/lam)**(1/this%reion_exp_power)
    do i = 1, 50
        log_diff = log(-log(exp_reion_frac_start)*(1 + this%reion_exp_smooth_width/dz**2) &
            /(lam*dz**this%reion_exp_power))
        dz = dz*exp(log_diff/(this%reion_exp_power + &
            2*this%reion_exp_smooth_width/(dz**2 + this%reion_exp_smooth_width)))
        if (abs(log_diff) < 1e-10_dl) exit
    end do
    z_start = this%reion_redshift_complete + dz

    end subroutine TExpReionization_get_timesteps

    subroutine TExpReionization_ReadParams(this, Ini)
    use IniObjects
    class(TExpReionization) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TBaseTauWithHeReionization%ReadParams(Ini)
    if (this%Reionization) then
        call Ini%Read('reion_redshift_complete', this%reion_redshift_complete)
        call Ini%Read('reion_exp_smooth_width', this%reion_exp_smooth_width)
        call Ini%Read('reion_exp_power', this%reion_exp_power)
    end if

    end subroutine TExpReionization_ReadParams

    subroutine TExpReionization_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TExpReionization), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TExpReionization_SelfPointer

    end module Reionization
