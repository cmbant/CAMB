    module classes
    use precision
    use MpiUtils
    use Interpolation, only: TSpline1D, TCubicSpline, TLogRegularCubicSpline
    use IniObjects
    use config, only: GlobalError, error_nonlinear
    implicit none

    type MatterTransferData
        ! Computed data
        integer :: num_q_trans = 0 ! number of steps in k for transfer calculation
        real(dl), dimension(:), allocatable :: q_trans
        real(dl), dimension(:), allocatable :: sigma_8
        real(dl), dimension(:), allocatable :: sigma2_vdelta_8 ! growth from sigma_{v delta}
        real, dimension(:, :, :), allocatable :: TransferData
        ! TransferData(entry,k_index,z_index) for entry=Tranfer_kh.. Transfer_tot
    contains
    procedure :: Free => MatterTransferData_Free
    end type MatterTransferData

    real(dl), parameter :: tail_dlogk = 0.1_dl

    type MatterPowerData
        ! everything is a function of k/h
        integer :: num_k, num_z
        integer :: var = 0 ! transfer function variable used for matpower, if set
        real(dl), dimension(:), allocatable :: log_kh, redshifts
        ! matpower is log(P_k)
        real(dl), dimension(:, :), allocatable :: matpower, ddmat
        ! extrapolation of matpower from the last log_kh, at intervals of tail_dlogk (first index from 0)
        real(dl), dimension(:, :), allocatable :: tail
        ! if NonLinear, nonlin_ratio =  sqrt(P_nonlinear/P_linear)
        ! function of k and redshift NonLinearScaling(k_index,z_index)
        real(dl), dimension(:, :), allocatable :: nonlin_ratio
        ! Sources
        real(dl), dimension(:), allocatable :: log_k
        real(dl), dimension(:, :), allocatable :: vvpower, ddvvpower
        real(dl), dimension(:, :), allocatable :: vdpower, ddvdpower

        real(dl), dimension(:, :), allocatable :: nonlin_ratio_vv
        real(dl), dimension(:, :), allocatable :: nonlin_ratio_vd

    end type MatterPowerData

    ! Classes that can be accessed from python and contain allocatable objects and arrays or other classes
    ! In Python inherited from F2003Class (defined in baseconfig)
    ! All python-accessible inherited classes must define SelfPointer, and use @fortran_class decorator in python
    ! Allocatable objects can only contain instances of python-accessible classes so they can be identified from python.
    ! Class could be abstract and SelfPointer deferred, but Fortran then doesn't allow called inherited "super()"
    ! methods implemented in abstract classes
    type TPythonInterfacedClass
    contains
    ! SelfPointer must be overridden for each class to be referenced from python.
    ! Gets a class pointer from an untyped pointer.
    procedure, nopass :: SelfPointer
    ! PythonClass gets string of python class name; not actually used internally
    procedure, nopass :: PythonClass
    ! Replace is for copying over this type with an instance of the same type
    ! It must be defined for any class used as a non-allocatable python structure field that can be assigned to
    procedure :: Replace
    end type TPythonInterfacedClass

    type PythonClassPtr
        class(TPythonInterfacedClass), pointer :: Ref => null()
    end type

    type PythonClassAllocatable
        class(TPythonInterfacedClass), allocatable :: P
    end type PythonClassAllocatable

    type, extends(TPythonInterfacedClass) :: TCambComponent
    contains
    procedure :: ReadParams => TCambComponent_ReadParams
    procedure :: Validate => TCambComponent_Validate
    end type TCambComponent

    type, extends(TPythonInterfacedClass) :: TCAMBParameters
        ! Actual type defined in model.f90
    end type TCAMBParameters

    type, extends(TPythonInterfacedClass) :: TCAMBdata
        ! Actual type defined in results.f90
    end type TCAMBdata

    type, extends(TCambComponent) :: TNonLinearModel
        real(dl) :: Min_kh_nonlinear = 0.005_dl
    contains
    procedure :: Init => TNonLinearModel_Init
    procedure :: GetNonLinRatios => TNonLinearModel_GetNonLinRatios
    procedure :: GetNonLinRatios_All => TNonLinearModel_GetNonLinRatios_All
    procedure :: HasVelocities => TNonLinearModel_HasVelocities
    end type TNonLinearModel

    type, extends(TCambComponent) :: TInitialPower
    contains
    procedure :: ScalarPower => TInitialPower_ScalarPower
    procedure :: TensorPower => TInitialPower_TensorPower
    procedure :: Init => TInitialPower_Init
    procedure :: Effective_ns => TInitalPower_Effective_ns
    end type TInitialPower

    type, extends(TCambComponent) :: TRecombinationModel
        real(dl) :: min_a_evolve_Tm = 1._dl/(1 + 900._dl) ! scale factor at which to start evolving Delta_TM
    contains
    procedure :: Init => TRecombinationModel_init
    procedure :: x_e => TRecombinationModel_xe ! ionization fraction
    procedure :: xe_Tm => TRecombinationModel_xe_Tm ! ionization fraction and baryon temperature
    procedure :: T_m => TRecombinationModel_tm ! baryon temperature
    procedure :: T_s => TRecombinationModel_ts ! Spin temperature
    procedure :: Version => TRecombinationModel_version
    procedure :: dDeltaxe_dtau => TRecombinationModel_dDeltaxe_dtau
    procedure :: get_Saha_z => TRecombinationModel_Get_Saha_z
    procedure :: neutral_fractions => TRecombinationModel_neutral_fractions
    end type

    type, extends(TCambComponent) :: TReionizationModel
        logical  :: Reionization = .true.
        logical  :: include_heating = .false.
        real(dl) :: reion_temperature = 1.0d4
    contains
    procedure :: Init => TReionizationModel_Init
    procedure :: x_e => TReionizationModel_xe
    procedure :: get_timesteps => TReionizationModel_get_timesteps
    end type TReionizationModel

    contains

    subroutine TCambComponent_ReadParams(this, Ini)
    class(TCambComponent) :: this
    class(TIniFile), intent(in) :: Ini

    end subroutine TCambComponent_ReadParams

    subroutine TCambComponent_Validate(this, OK)
    class(TCambComponent), intent(in) :: this
    logical, intent(inout) :: OK

    end subroutine TCambComponent_Validate

    function PythonClass()
    character(len=:), allocatable :: PythonClass

    PythonClass = ''
    error stop 'PythonClass Not implemented'

    end function PythonClass

    subroutine SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TPythonInterfacedClass), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType
    error stop 'Class must define SelfPointer function returning pointer to actual type'

    end subroutine SelfPointer

    subroutine Replace(this, replace_with)
    class(TPythonInterfacedClass), target :: this
    class(TPythonInterfacedClass) :: replace_with

    error stop 'Assignment not implemented for this class'

    end subroutine Replace

    subroutine TNonLinearModel_Init(this, State)
    class(TNonLinearModel) :: this
    class(TCAMBdata), target :: State

    end subroutine TNonLinearModel_Init

    subroutine TNonLinearModel_GetNonLinRatios(this, State, CAMB_Pk)
    class(TNonLinearModel) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    error stop 'GetNonLinRatios Not implemented'

    end subroutine TNonLinearModel_GetNonLinRatios

    subroutine TNonLinearModel_GetNonLinRatios_All(this, State, CAMB_Pk)
    ! For models with HasVelocities, allocate and fill CAMB_Pk%nonlin_ratio_vv and CAMB_Pk%nonlin_ratio_vd.
    ! This is called after GetNonLinRatios, so CAMB_Pk%nonlin_ratio is already set.
    class(TNonLinearModel) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk

    call GlobalError('NonLinearModel does not include non-linear velocities: ' // &
        'use linear velocity power spectra, or PTHalofit', error_nonlinear)

    end subroutine TNonLinearModel_GetNonLinRatios_All

    logical function TNonLinearModel_HasVelocities(this)
    ! Whether GetNonLinRatios_All is supported
    class(TNonLinearModel), intent(in) :: this

    TNonLinearModel_HasVelocities = .false.

    end function TNonLinearModel_HasVelocities

    function TInitialPower_ScalarPower(this, k)
    class(TInitialPower) :: this
    real(dl), intent(in) :: k
    real(dl) TInitialPower_ScalarPower

    TInitialPower_ScalarPower = 0
    error stop 'ScalarPower not implemented'

    end function TInitialPower_ScalarPower

    function TInitialPower_TensorPower(this, k)
    class(TInitialPower) :: this
    real(dl), intent(in) :: k
    real(dl) TInitialPower_TensorPower

    TInitialPower_TensorPower = 0
    error stop 'TensorPower not implemented'

    end function TInitialPower_TensorPower

    subroutine TInitialPower_Init(this, Params)
    class(TInitialPower) :: this
    class(TCAMBParameters), intent(in) :: Params

    end subroutine TInitialPower_Init

    function TInitalPower_Effective_ns(this)
    class(TInitialPower) :: this
    real(dl) :: TInitalPower_Effective_ns

    TInitalPower_Effective_ns = 1
    call MpiStop('Power spectrum does not support an effective n_s for halofit')

    end function TInitalPower_Effective_ns

    subroutine MatterTransferData_Free(this)
    class(MatterTransferData) :: this
    integer st

    deallocate(this%q_trans, stat=st)
    deallocate(this%TransferData, stat=st)
    deallocate(this%sigma_8, stat=st)
    deallocate(this%sigma2_vdelta_8, stat=st)

    end subroutine MatterTransferData_Free

    subroutine TRecombinationModel_neutral_fractions(this, a, xe, fHe, x_HI, x_HeI)
    ! Fractions of hydrogen and helium that are neutral (for Rayleigh scattering), estimated from the total x_e
    ! assuming that helium recombines first. Models that follow hydrogen and helium separately can override this.
    class(TRecombinationModel) :: this
    real(dl), intent(in) :: a, xe, fHe
    real(dl), intent(out) :: x_HI, x_HeI

    x_HI = 1 - min(xe, 1._dl)
    x_HeI = 1 - min(max((xe - 1)/max(fHe, tiny(fHe)), 0._dl), 1._dl)

    end subroutine TRecombinationModel_neutral_fractions

    function TRecombinationModel_tm(this, a)
    class(TRecombinationModel) :: this
    real(dl), intent(in) :: a
    real(dl) TRecombinationModel_tm

    call MpiStop('TRecombinationModel_tm not implemented')
    TRecombinationModel_tm = 0

    end function TRecombinationModel_tm

    function TRecombinationModel_ts(this, a)
    class(TRecombinationModel) :: this
    ! zrec(1) is zinitial-delta_z
    real(dl), intent(in) :: a
    real(dl) TRecombinationModel_ts

    call MpiStop('TRecombinationModel_ts not implemented')
    TRecombinationModel_ts = 0

    end function TRecombinationModel_ts

    function TRecombinationModel_xe(this, a)
    class(TRecombinationModel) :: this
    real(dl), intent(in) :: a
    real(dl) TRecombinationModel_xe

    call MpiStop('TRecombinationModel_xe not implemented')
    TRecombinationModel_xe = 0

    end function TRecombinationModel_xe

    subroutine TRecombinationModel_xe_Tm(this, a, xe, Tm)
    ! Not required to implement, but may be able to optimize
    class(TRecombinationModel) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: xe, Tm

    xe = this%x_e(a)
    Tm = this%T_m(a)

    end subroutine TRecombinationModel_xe_Tm

    function TRecombinationModel_version(this) result(version)
    class(TRecombinationModel) :: this
    character(len=:), allocatable :: version

    version = ''

    end function TRecombinationModel_version

    subroutine TRecombinationModel_init(this, State, WantTSpin)
    class(TRecombinationModel), target :: this
    class(TCAMBdata), target :: State
    logical, intent(in), optional :: WantTSpin

    end subroutine TRecombinationModel_init

    function TRecombinationModel_dDeltaxe_dtau(this, a, Delta_xe, Delta_nH, Delta_Tm, hdot, kvb, adotoa)
    ! d Delta_xe/d tau for one or more modes, with perturbations of each mode in the array arguments
    class(TRecombinationModel) :: this
    real(dl), intent(in) :: a, adotoa
    real(dl), intent(in), dimension(:) :: Delta_xe, Delta_nH, Delta_Tm, hdot, kvb
    real(dl) TRecombinationModel_dDeltaxe_dtau(size(Delta_xe))

    call MpiStop('TRecombinationModel_dDeltaxe_dtau not implemented')
    TRecombinationModel_dDeltaxe_dtau = 0

    end function TRecombinationModel_dDeltaxe_dtau

    real(dl) function TRecombinationModel_Get_Saha_z(this)
    class(TRecombinationModel) :: this
    call MpiStop('TRecombinationModel_Get_Saha_z not implemented')
    TRecombinationModel_Get_Saha_z = 0

    end function

    function TReionizationModel_xe(this, z, tau, xe_recomb)
    ! a and time tau and redundant, both provided for convenience
    ! xe_recomb is xe(tau_start) from recombination (typically very small, ~2e-4)
    ! xe should map smoothly onto xe_recomb
    class(TReionizationModel) :: this
    real(dl), intent(in) :: z
    real(dl), intent(in), optional :: tau, xe_recomb
    real(dl) TReionizationModel_xe

    call MpiStop('TReionizationModel_xe not implemented')
    TReionizationModel_xe = 0

    end function TReionizationModel_xe

    subroutine TReionizationModel_get_timesteps(this, n_steps, z_start, z_Complete)
    ! minimum number of time steps to use between tau_start and tau_complete
    ! Scaled by AccuracyBoost later
    ! steps may be set smaller than this anyway
    class(TReionizationModel) :: this
    integer, intent(out) :: n_steps
    real(dl), intent(out) :: z_start, z_Complete
    call MpiStop('TReionizationModel_get_timesteps not implemented')
    n_steps = 0
    z_start = 0
    z_Complete = 0

    end subroutine TReionizationModel_get_timesteps

    subroutine TReionizationModel_Init(this, State)
    class(TReionizationModel) :: this
    class(TCAMBdata), target :: State

    end subroutine TReionizationModel_Init

    end module classes
