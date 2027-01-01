    ! Recombination module for CAMB, using RECFAST

    ! -------------------------------------------------------------------------------
    ! Integrator for Cosmic Recombination of Hydrogen and Helium,
    ! developed by Douglas Scott (dscott@astro.ubc.ca)
    ! based on calculations in the paper Seager, Sasselov & Scott
    ! (ApJ, 523, L1, 1999).
    ! and "fudge" updates in Wong, Moss & Scott (2008).
    !
    ! Permission to use, copy, modify and distribute without fee or royalty at
    ! any tier, this software and its documentation, for any purpose and without
    ! fee or royalty is hereby granted, provided that you agree to comply with
    ! the following copyright notice and statements, including the disclaimer,
    ! and that the same appear on ALL copies of the software and documentation,
    ! including modifications that you make for internal use or for distribution:
    !
    ! Copyright 1999-2010 by University of British Columbia.  All rights reserved.
    !
    ! THIS SOFTWARE IS PROVIDED "AS IS", AND U.B.C. MAKES NO
    ! REPRESENTATIONS OR WARRANTIES, EXPRESS OR IMPLIED.
    ! BY WAY OF EXAMPLE, BUT NOT LIMITATION,
    ! U.B.C. MAKES NO REPRESENTATIONS OR WARRANTIES OF
    ! MERCHANTABILITY OR FITNESS FOR ANY PARTICULAR PURPOSE OR THAT
    ! THE USE OF THE LICENSED SOFTWARE OR DOCUMENTATION WILL NOT INFRINGE
    ! ANY THIRD PARTY PATENTS, COPYRIGHTS, TRADEMARKS OR OTHER RIGHTS.
    !
    ! -------------------------------------------------------------------------------
    !
    ! CN     Name:        RECFAST
    ! C
    ! CP     Purpose:  Calculate ionised fraction as a function of redshift.
    ! CP            Solves for H and He simultaneously, and includes
    ! CP           H "fudge factor" for low z effect, as well as
    ! CP           HeI fudge factor.
    ! C
    ! CD     Description: Solves for ionisation history since recombination
    ! CD     using the equations in Seager, Sasselov & Scott (ApJ, 1999).
    ! CD     The Cosmological model can be flat or open.
    ! CD  The matter temperature is also followed, with an update from
    ! CD  Scott & Scott (2009).
    ! CD  The values for \alpha_B for H are from Hummer (1994).
    ! CD  The singlet HeI coefficient is a fit from the full code.
    ! CD  Additional He "fudge factors" are as described in Wong, Moss
    ! CD  and Scott (2008).
    ! CD  Extra fitting function included (in optical depth) to account
    ! CD  for extra H physics described in Rubino-Martin et al. (2010).
    ! CD  Care is taken to use the most accurate constants.
    ! C
    ! CA     Variables:
    ! CA     z is redshift
    ! CA     x is total ionised fraction, relative to H
    ! CA     x_H is ionized fraction of H - y(1) in R-K routine
    ! CA     x_He is ionized fraction of He - y(2) in R-K routine
    ! CA       (note that x_He=n_He+/n_He here and not n_He+/n_H)
    ! CA     Tmat is matter temperature
    ! CA     aTmat=a*Tmat=Tmat/(1+z) is the stored temperature variable - y(3) in R-K routine
    ! CA     a_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     b_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     c_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     d_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     a_VF is Verner and Ferland type fitting parameter for Helium
    ! CA     b_VF is Verner and Ferland type fitting parameter for Helium
    ! CA     T_0 is Verner and Ferland type fitting parameter for Helium
    ! CA     T_1 is Verner and Ferland type fitting parameter for Helium
    ! CA     Tnow is the observed CMB temperature today
    ! CA     fHe is He/H number ratio
    ! CA     Trad and Tmat are radiation and matter temperatures
    ! CA     Hz is the value of H at the specific z (in s^-1)
    ! CA     n is number density of hydrogen, and Nnow its value today
    ! CA     zinitial and zfinal are starting and ending redshifts
    ! CA     not4: ratio of 4He atomic mass to 1H atomic mass
    ! CA     Lambda: 2s-1s two photon rate for Hydrogen
    ! CA     Lambda_He: 2s-1s two photon rate for Helium
    ! CA     L_H_ion: level for H ionization in m^-1
    ! CA     L_H_alpha: level for H Ly alpha in m^-1
    ! CA     L_He1_ion: level for HeI ionization
    ! CA     L_He2_ion: level for HeII ionization
    ! CA     L_He_2s: level for HeI 2s
    ! CA     L_He_2p: level for HeI 2p (21P1-11S0) in m^-1
    ! CA     Lalpha: Ly alpha wavelength in SI
    ! CA     Lalpha_He: Helium I 2p-1s wavelength in SI
    ! CA     CDB: temperature for ionization from n=2 for H (3.4eV)
    ! CA     CDB_He: temperature for ionization from 2s for He (3.97eV)
    ! CA     CB1: temperature for ionization from the ground state for H
    ! CA     CB1_He1: CB1 for HeI ionization potential
    ! CA     CB1_He2: CB1 for HeII ionization potential
    ! CA     CR=2*Pi*(m_e/h_P)*(k_B/h_P)
    ! CA     CK=Lalpha**3/(8.*Pi)
    ! CA     CK_He=Lalpha_He**3/(8.*Pi)
    ! CA     CL=C*h_P/(k_B*Lalpha)
    ! CA     CL_He=C*h_P*L_He_2s/k_B
    ! CA     CT=(8./3.)*(sigma_thomson/(m_e*C))*a_rad
    ! CA     Bfact=(E_2p-E_2s)/k_B, for the extra Boltzmann factor exp(Bfact/T)
    ! CA Parameters and quantities to describe the extra triplet states
    ! CA  and also the continuum opacity of H, with a fitting function
    ! CA  suggested by KIV, astro-ph/0703438
    ! CA a_trip: used to fit HeI triplet recombination rate
    ! CA b_trip: used to fit HeI triplet recombination rate
    ! CA L_He_2Pt: level for 23P012-11S0 in m^-1
    ! CA L_He_2St: level for 23S1-11S0 in m^-1
    ! CA L_He2St_ion: level for 23S1-continuum in m^-1
    ! CA A2P_s: Einstein A coefficient for He 21P1-11S0
    ! CA A2P_t: Einstein A coefficient for He 23P1-11S0
    ! CA sigma_He_2Ps: H ionization x-section at HeI 21P1-11S0 freq. in m^2
    ! CA sigma_He_2Pt: H ionization x-section at HeI 23P1-11S0 freq. in m^2
    ! CA Hswitch is an boolean for modifying the H recombination
    ! CA AGauss1 is the amplitude of the 1st Gaussian for the H fudging
    ! CA AGauss2 is the amplitude of the 2nd Gaussian for the H fudging
    ! CA zGauss1 is the ln(1+z) central value of the 1st Gaussian
    ! CA zGauss2 is the ln(1+z) central value of the 2nd Gaussian
    ! CA wGauss1 is the width of the 1st Gaussian
    ! CA wGauss2 is the width of the 2nd Gaussian
    ! C
    ! CH     History:
    ! CH     CREATED            (simplest version) 19th March 1989
    ! CH     RECREATED    11th January 1995
    ! CH               includes variable Cosmology
    ! CH               initial conditions are Saha
    ! CH     MODIFIED     January 1995 (include Hummer's 1994 alpha table)
    ! CH               January 1995 (include new value for 2s-1s rate)
    ! CH               January 1995 (expand comments)
    ! CH               March 1995 (add Saha for Helium)
    ! CH               August 1997 (add HeII alpha table)
    ! CH               July 1998 (include OmegaT correction and H fudge factor)
    ! CH               Nov 1998 (change Trad to Tmat in Rup)
    ! CH               Jan 1999 (tidied up for public consumption)
    ! CH               Sept 1999 (switch to formula for alpha's, fix glitch)
    ! CH                  Sept 1999 modified to CMBFAST by US & MZ
    ! CH                     Nov 1999 modified for F90 and CAMB (AML)
    ! CH                     Aug 2000 modified to prevent overflow error in He_Boltz (AML)
    ! CH                     Feb 2001 corrected fix of Aug 2000 (AML)
    ! CH                     Oct 2001 fixed error in hubble parameter, now uses global function (AML)
    !                       March 2003 fixed bugs reported by savita gahlaut
    !                       March 2005 added option for corrections from astro-ph/0501672.
    !                                  thanks to V.K.Dubrovich, S.I.Grachev
    !                       June 2006 defined RECFAST_fudge as free parameter (AML)
    !                       October 2006 (included new value for G)
    !                       October 2006 (improved m_He/m_H to be "not4")
    !                       October 2006 (fixed error, x for x_H in part of f(1))
    ! CH              January 2008 (improved HeI recombination effects,
    ! CH                       including HeI rec. fudge factor)
    !                Feb 2008   Recfast 1.4 changes above added (AML)
    !                           removed Dubrovich option (wrong anyway)
    ! CH              Sept 2008 (added extra term to make transition, smoother for Tmat evolution)
    !                Sept 2008 Recfast 1.4.2 changes above added (AML)
    !                          General recombination module structure, fix to make He x_e smooth also in recfast (AML)
    ! CH              Jan 2010 (added fitting function to modify K to match x_e(z) for new H physics)
    ! AL              June 2012 updated fudge parameters to match HyRec and CosmoRec (AML)
    ! AL              Sept 2012 changes now in public recfast, version number changed to match Recfast 1.5.2.
    ! AL              Apr 2026 updated to use variable nZ and interpolate a*T_m,
    ! AL                      and added optional HeI recombination rate correction fit. New CosmoRec fudges.
    ! AL              Dec 2026 algebraic tight-coupling T_m from the actual H(z), bounded first-order lag
    ! AL                      corrections to the H and He Saha solutions, explicit Runge-Kutta integration only.


    module Recombination
    use constants
    use classes
    use DarkAge21cm
    use Interpolation, only: cubic_spline_regular_horner_coefficients, cubic_spline_regular_second_derivs
    use MathUtils
    use RungeKutta75Module, only: TRungeKutta75, TClassRungeKutta75, rk75_nwork
    use config, only: GlobalError, error_recombination
    use results
    use MpiUtils, only: MpiStop
    implicit none
    private

    real(dl), parameter :: zinitial = 1e4_dl ! highest redshift
    real(dl), parameter :: zfinal = 0._dl

    real(dl), parameter :: RECFAST_fudge_He_default = 0.8472367977_dl ! Helium fudge parameter
    logical, parameter  :: RECFAST_Hswitch_default = .true. ! include H corrections (v1.5, 2010)
    logical, parameter  :: RECFAST_He_rate_correction_default = .true.
    real(dl), parameter :: RECFAST_He_rate_zmin = 1500._dl
    real(dl), parameter :: RECFAST_He_rate_zmax = 3000._dl
    real(dl), parameter :: RECFAST_He_rate_a0 = 0.07805480599148856_dl
    real(dl), parameter :: RECFAST_He_rate_a1 = 0.899368710079757_dl
    real(dl), parameter :: RECFAST_He_rate_a2 = -3.063896868095767_dl
    real(dl), parameter :: RECFAST_He_rate_d2 = 3.752520187028219_dl
    real(dl), parameter :: RECFAST_He_rate_d4 = 18.126758791787946_dl
    real(dl), parameter :: RECFAST_He_rate_z0 = 1968.1134791219417_dl
    real(dl), parameter :: RECFAST_He_rate_width = 774.0312440582285_dl
    real(dl), parameter :: RECFAST_fudge_default = 1.14_dl ! 1.14_dl
    real(dl), parameter :: RECFAST_fudge_default2 = 1.105d0 + 0.02d0
    integer, parameter :: RECFAST_nz_default = 2046
    real(dl), parameter :: RECFAST_x_He_freeze_threshold = 1.e-8_dl

    ! Near-equilibrium regimes are solved analytically, so the explicit integrator never
    ! integrates a stiff equation: T_m is algebraic while H*t_C is small (switch
    ! latched at an output node), and H/He follow Saha plus a first-order lag.
    real(dl), parameter :: RECFAST_Tm_handover_frac = 3.7e-4_dl
    real(dl), parameter :: RECFAST_Saha_He_end_xHe = 0.997_dl
    real(dl), parameter :: RECFAST_He_lag_xHe_max = 0.999_dl
    real(dl), parameter :: RECFAST_Saha_H_end_xH = 0.995_dl
    real(dl), parameter :: RECFAST_H_lag_xH_max = 0.9999_dl
    real(dl), parameter :: RECFAST_delta_xe_end_xH = 0.985_dl

    type RecombinationData
        real(dl), private :: Recombination_saha_z ! Redshift above which hydrogen can be taken to be fully ionized
        real(dl), private :: NNow, fHe, Tnow
        integer, private :: nz = 0
        real(dl), private :: delta_z = 0._dl
        ! Cubic polynomials between each redshift zinitial - i*delta_z and the next, for i = 1, nz - 1 (second index).
        ! For temperatures T, these are for a*T
        real(dl), allocatable, private :: xe(:, :), aTm(:, :), aTs(:, :)
        ! Regime flags. The integrator must be restarted when they change.
        logical, private :: algebraic_Tm_active = .true.
        logical, private :: hydrogen_saha_active = .true.

        class(CAMBdata), pointer, private :: State
    end type RecombinationData

    type, extends(TRecombinationModel) :: TRecfast
        real(dl) :: RECFAST_fudge = RECFAST_fudge_default2
        real(dl) :: RECFAST_fudge_He = RECFAST_fudge_He_default
        logical  :: RECFAST_Hswitch = RECFAST_Hswitch_default
        logical  :: RECFAST_He_rate_correction = RECFAST_He_rate_correction_default
        ! HeI recombination always uses the physics for RECFAST_Heswitch=6 of the original RECFAST:
        ! singlet Sobolev escape, H continuum opacity in the singlet channel,
        ! triplet recombination, and H continuum opacity in the triplet channel.

        ! If RECFAST_Hswitch, Gaussian fits for extra H physics (fit to CosmoRec accuracy6 H10, 2026)
        real(dl) :: AGauss1 = -0.1395272483d0 ! Amplitude of 1st Gaussian
        real(dl) :: AGauss2 = 0.0729891952d0 ! Amplitude of 2nd Gaussian
        real(dl) :: zGauss1 = 7.2813061282d0 ! ln(1+z) of 1st Gaussian
        real(dl) :: zGauss2 = 6.7667038679d0 ! ln(1+z) of 2nd Gaussian
        real(dl) :: wGauss1 = 0.1638966410d0 ! Width of 1st Gaussian
        real(dl) :: wGauss2 = 0.2785834127d0 ! Width of 2nd Gaussian
        integer  :: Nz = RECFAST_nz_default
        type(RecombinationData), allocatable :: Calc
    contains
    procedure :: ReadParams => TRecfast_ReadParams
    procedure :: Validate => TRecfast_Validate
    procedure :: Init => TRecfast_init
    procedure :: x_e => TRecfast_xe
    procedure :: xe_Tm => TRecfast_xe_Tm ! ionization fraction and baryon temperature
    procedure :: T_m => TRecfast_tm ! baryon temperature
    procedure :: T_s => TRecfast_ts ! Spin temperature
    procedure :: Version => TRecfast_version
    procedure :: dDeltaxe_dtau => TRecfast_dDeltaxe_dtau
    procedure :: get_Saha_z => TRecfast_Get_Saha_z
    procedure, nopass :: SelfPointer => TRecfast_SelfPointer

    end type TRecfast

    character(len=*), parameter :: Recfast_Version = 'Recfast_2.0.0'

    integer, parameter :: n_eq = 3

    real(dl), parameter :: not4 = mass_ratio_He_H ! mass He/H atom

    real(dl), parameter :: Lambda = 8.2245809d0
    real(dl), parameter :: Lambda_He = 51.3d0 ! new value from Dalgarno
    real(dl), parameter :: L_H_ion = 1.096787737d7 ! level for H ion. (in m^-1)
    real(dl), parameter :: L_H_alpha = 8.225916453d6 ! averaged over 2 levels
    real(dl), parameter :: L_He1_ion = 1.98310772d7 ! from Drake (1993)
    real(dl), parameter :: L_He2_ion = 4.389088863d7 ! from JPhysChemRefData (1987)
    real(dl), parameter :: L_He_2s = 1.66277434d7 ! from Drake (1993)
    real(dl), parameter :: L_He_2p = 1.71134891d7 ! from Drake (1993)
    ! 2 photon rates and atomic levels in SI units

    real(dl), parameter :: A2P_s = 1.798287d9 ! Morton, Wu & Drake (2006)
    real(dl), parameter :: A2P_t = 177.58d0 ! Lach & Pachuski (2001)
    real(dl), parameter :: L_He_2Pt = 1.690871466d7 ! Drake & Morton (2007)
    real(dl), parameter :: L_He_2St = 1.5985597526d7 ! Drake & Morton (2007)
    real(dl), parameter :: L_He2St_ion = 3.8454693845d6 ! Drake & Morton (2007)
    real(dl), parameter :: sigma_He_2Ps = 1.436289d-22 ! Hummer & Storey (1998)
    real(dl), parameter :: sigma_He_2Pt = 1.484872d-22 ! Hummer & Storey (1998)
    ! Atomic data for HeI

    ! Set up some constants so they don't have to be calculated later
    real(dl), parameter :: Lalpha = 1.d0/L_H_alpha
    real(dl), parameter :: Lalpha_He = 1.d0/L_He_2p
    real(dl), parameter :: CDB = h_P*c*(L_H_ion - L_H_alpha)/k_B
    real(dl), parameter :: CDB_He = h_P*c*(L_He1_ion - L_He_2s)/k_B ! 2s, not 2p
    real(dl), parameter :: CB1 = h_P*c*L_H_ion/k_B
    real(dl), parameter :: CB1_He1 = h_P*c*L_He1_ion/k_B ! ionization for HeI
    real(dl), parameter :: CB1_He2 = h_P*c*L_He2_ion/k_B ! ionization for HeII
    real(dl), parameter :: CR = const_twopi*(m_e/h_P)*(k_B/h_P)
    real(dl), parameter :: CK = Lalpha**3/(const_eightpi)
    real(dl), parameter :: CK_He = Lalpha_He**3/(const_eightpi)
    real(dl), parameter :: CL = c*h_P/(k_B*Lalpha)
    real(dl), parameter :: CL_He = c*h_P/(k_B/L_He_2s) ! comes from det.bal. of 2s-1s
    real(dl), parameter :: CT = Compton_CT/MPC_in_sec

    real(dl), parameter :: Bfact = h_P*c*(L_He_2p - L_He_2s)/k_B

    ! the Pequignot, Petitjean & Boisson fitting parameters for Hydrogen
    real(dl), parameter :: a_PPB = 4.309d0, b_PPB = -0.6166d0, c_PPB = 0.6703d0, d_PPB = 0.5300d0

    procedure(state_function), private :: dtauda

    public TRecfast, CB1

    contains

    subroutine TRecfast_ReadParams(this, Ini)
    use IniObjects
    class(TRecfast) :: this
    class(TIniFile), intent(in) :: Ini

    this%RECFAST_fudge_He = Ini%Read_Double('RECFAST_fudge_He', RECFAST_fudge_He_default)
    if (Ini%Read_Int('RECFAST_Heswitch', 6) /= 6) then
        call GlobalError("RECFAST_Heswitch is no longer configurable; only RECFAST_Heswitch=6 is supported", &
            error_recombination)
        return
    end if
    this%RECFAST_Hswitch = Ini%Read_Logical('RECFAST_Hswitch', RECFAST_Hswitch_default)
    this%RECFAST_He_rate_correction = Ini%Read_Logical('RECFAST_He_rate_correction', &
        RECFAST_He_rate_correction_default)
    if (Ini%HasKey('RECFAST_H_fudge')) then
        this%RECFAST_fudge = Ini%Read_Double('RECFAST_H_fudge', RECFAST_fudge_default2)
    else
        this%RECFAST_fudge = Ini%Read_Double('RECFAST_fudge', RECFAST_fudge_default)
        if (this%RECFAST_Hswitch) then
            this%RECFAST_fudge = this%RECFAST_fudge - (RECFAST_fudge_default - RECFAST_fudge_default2)
        end if
    end if
    call Ini%Read('AGauss1', this%AGauss1)
    call Ini%Read('AGauss2', this%AGauss2)
    call Ini%Read('zGauss1', this%zGauss1)
    call Ini%Read('zGauss2', this%zGauss2)
    call Ini%Read('wGauss1', this%wGauss1)
    call Ini%Read('wGauss2', this%wGauss2)
    this%Nz = Ini%Read_Int("RECFAST_nz", this%Nz)
    ! RECFAST_use_rosenbrock, RECFAST_rosenbrock_handoff_xH and RECFAST_rosenbrock_tol
    ! (CAMB 2.0.0-2.0.5) are obsolete and ignored.

    end subroutine TRecfast_ReadParams

    subroutine TRecfast_Validate(this, OK)
    class(TRecfast), intent(in) :: this
    logical, intent(inout) :: OK

    if (this%Nz < 2) then
        OK = .false.
        write(*, *) "RECFAST_nz must be at least 2"
    end if

    end subroutine TRecfast_Validate

    subroutine GetTableIndex(Calc, a, i, x)
    ! Interval i of the table at scale factor a, and position x in it from 0 to 1. Constant outside the table.
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: a
    integer, intent(out) :: i
    real(dl), intent(out) :: x

    x = min(max((zinitial - (1/a - 1))/Calc%delta_z, 1._dl), real(Calc%nz, dl))
    i = min(int(x), Calc%nz - 1)
    x = x - i

    end subroutine GetTableIndex

    pure real(dl) function Cubic(c, x)
    real(dl), intent(in) :: c(4), x

    Cubic = c(1) + x*(c(2) + x*(c(3) + x*c(4)))

    end function Cubic

    function TRecfast_tm(this, a)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl) TRecfast_tm, xe

    call this%xe_Tm(a, xe, TRecfast_tm)

    end function TRecfast_tm

    function TRecfast_ts(this, a)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl) TRecfast_ts, x
    integer i

    call GetTableIndex(this%Calc, a, i, x)
    TRecfast_ts = Cubic(this%Calc%aTs(:, i), x)/a

    end function TRecfast_ts

    function TRecfast_xe(this, a)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl) TRecfast_xe, x
    integer i

    call GetTableIndex(this%Calc, a, i, x)
    TRecfast_xe = Cubic(this%Calc%xe(:, i), x)

    end function TRecfast_xe

    subroutine TRecfast_xe_Tm(this, a, xe, Tm)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: xe, Tm
    real(dl) x
    integer i

    call GetTableIndex(this%Calc, a, i, x)
    xe = Cubic(this%Calc%xe(:, i), x)
    if (1/a - 1 < zinitial - this%Calc%delta_z) then
        Tm = Cubic(this%Calc%aTm(:, i), x)/a
    else
        ! Small differences from the photon temperature are used for the sound speed, so they must not be constant
        Tm = this%Calc%Tnow/a
    end if

    end subroutine TRecfast_xe_Tm

    function TRecfast_version(this) result(this_version)
    class(TRecfast) :: this
    character(len=:), allocatable :: this_version

    this_version = Recfast_Version

    end function TRecfast_version

    subroutine TRecfast_init(this, State, WantTSpin)
    use MiscUtils
    implicit none
    class(TRecfast), target :: this
    class(TCAMBdata), target :: State
    logical, intent(in), optional :: WantTSpin
    type(RecombinationData), pointer :: Calc
    type(TRungeKutta75) :: rk
    real(dl) :: w(n_eq, rk75_nwork), y(n_eq)
    real(dl) :: z, ainv, z_scale, minus_z, x, Hz
    real(dl) :: Trad, Tmat, Tspin, C10, tau_21Ts
    real(dl), allocatable :: xe(:), aTm(:), aTs(:) ! at each row of the table
    integer :: i, ind
    real(dl), parameter :: rk_tol = 1e-6_dl
    ! Longest steps in rows of the table, while helium (and then hydrogen) is recombining. Outputs are interpolated, and
    ! longer steps for hydrogen give small discontinuities in higher derivatives of x_e that affect the C_l at low L.
    integer, parameter :: max_step_rows_He = 4, max_step_rows_H = 2
    procedure(TClassRungeKutta75) :: RungeKutta75
    logical :: use_ode, tight_coupling

    if (.not. allocated(this%Calc)) allocate(this%Calc)
    Calc => this%Calc

    select type (State)
    class is (CAMBdata)
        Calc%State => State
        ! Still make a (two-point) table, as not all callers check for errors before using it
        if (this%Nz < 2) call GlobalError("Recfast Nz (RECFAST_nz) must be at least 2", error_recombination)
        Calc%nz = max(2, nint(this%Nz*State%CP%Accuracy%BackgroundTimeStepBoost))
        Calc%delta_z = (zinitial - zfinal)/Calc%nz
        allocate(xe(Calc%nz), aTm(Calc%nz))
        if (DefaultFalse(WantTSpin)) allocate(aTs(Calc%nz))

        Calc%Recombination_saha_z = 0.d0
        Calc%Tnow = State%CP%tcmb
        Calc%fHe = State%fHe
        Calc%NNow = State%Nnow
        Calc%algebraic_Tm_active = .true.
        Calc%hydrogen_saha_active = .true.

        y = [1._dl, 1._dl, Calc%Tnow]
        rk%step = Calc%delta_z
        rk%max_step_size = max_step_rows_He*Calc%delta_z
        rk%dense_limit = -zfinal
        rk%error_floor = 1e-3_dl
        ind = 3
        use_ode = .false.

        do i = 1, Calc%nz
            z = zinitial - i*Calc%delta_z
            ainv = 1._dl + z
            z_scale = Calc%Tnow/COBE_CMBTemp*ainv - 1

            if (z_scale > 3500._dl) then
                ! Saha equilibrium of HeIII, where the ratio of g's is 1 for He++ <-> He+
                x = 1._dl + Calc%fHe*(1._dl + &
                    SahaIonizationFraction(SahaRatio(Calc, ainv, CB1_He2), 1._dl + Calc%fHe, Calc%fHe))
            else
                if (.not. use_ode) then
                    if (y(2) > RECFAST_Saha_He_end_xHe) then
                        y(2) = SahaWithLag(this, z, y, 2)
                    else
                        ! The integration variable is -z, so that it increases
                        use_ode = .true.
                        minus_z = -(z + Calc%delta_z)
                    end if
                end if
                if (use_ode) then
                    if (ind > 0) then ! (after a failure, fill the rest of the table with the last values)
                        call RungeKutta75(this, n_eq, ION, minus_z, y, -z, &
                            rk_tol/State%CP%Accuracy%IntTolBoost, ind, rk, n_eq, w)
                        if (ind /= 3) call GlobalError("Recfast integration failed", error_recombination)
                    end if
                    if (Calc%hydrogen_saha_active) then
                        ! The full hydrogen rate is stiff here, so x_H is algebraic until released at an output node.
                        y(1) = SahaWithLag(this, z, y, 1)
                        if (y(1) <= RECFAST_Saha_H_end_xH) then
                            Calc%hydrogen_saha_active = .false.
                            rk%max_step_size = max_step_rows_H*Calc%delta_z
                            call rk%Restart()
                        end if
                    end if
                end if
                x = y(1) + Calc%fHe*y(2)
            end if

            ! Record perturbation handoff at accepted output nodes, not RHS stages.
            if (y(1) > RECFAST_delta_xe_end_xH) Calc%Recombination_saha_z = z

            if (Calc%algebraic_Tm_active) then
                ! Store exactly the temperature used by the rate evaluation
                Hz = ainv*ainv/dtauda(State, 1._dl/ainv)/MPC_in_sec
                call AlgebraicMatterTemperature(Calc%Tnow, Calc%fHe, ainv, x, Hz, y(3), tight_coupling)
                if (use_ode .and. .not. tight_coupling) then
                    Calc%algebraic_Tm_active = .false.
                    ! The temperature equation is stiff at first, and longer trial steps can give negative temperatures
                    rk%step = min(rk%step, 2*RECFAST_Tm_handover_frac*ainv)
                    call rk%Restart()
                end if
            end if

            xe(i) = x
            aTm(i) = y(3)

            if (allocated(aTs)) then
                ! Local equilibrium, including the optical depth. Evolving T_s only changes it by about 1e-5.
                Trad = Calc%Tnow*ainv
                Tmat = y(3)*ainv
                C10 = Calc%NNow*ainv**3*(kappa_HH_21cm(Tmat, .false.)*(1 - y(1)) &
                    + kappa_eH_21cm(Tmat, .false.)*x)
                tau_21Ts = line21_const*Calc%NNow*ainv*dtauda(State, 1/ainv)/1000

                Tspin = Trad*(C10/Trad + A10/T_21cm)/(C10/Tmat + A10/T_21cm) + &
                    tau_21Ts/2*A10*(1/(C10*T_21cm/Tmat + A10) - 1/(C10*T_21cm/Trad + A10))

                aTs(i) = Tspin/ainv
            end if

        end do

        call SetTable(Calc%xe, xe)
        ! At low z, adiabatic cooling gives Tmat ~ (1+z)^2, so a*Tmat ~ (1+z).
        call SetTable(Calc%aTm, aTm, End2=aTm(Calc%nz)/(1._dl + zfinal))
        if (allocated(aTs)) call SetTable(Calc%aTs, aTs)
    class default
        call MpiStop('Wrong state type')
    end select

    contains

    subroutine SetTable(table, f, End2)
    real(dl), allocatable, intent(inout) :: table(:, :)
    real(dl), intent(in) :: f(:)
    real(dl), intent(in), optional :: End2
    real(dl), allocatable :: d2f(:)

    if (allocated(table)) deallocate(table)
    allocate(table(4, size(f) - 1), d2f(size(f)))
    call cubic_spline_regular_second_derivs(-Calc%delta_z, f, size(f), d2f, End2=End2)
    call cubic_spline_regular_horner_coefficients(Calc%delta_z, f, d2f, table, size(f))

    end subroutine SetTable

    end subroutine TRecfast_init

    pure real(dl) function EscapeProbability(tau)
    ! Sobolev escape probability (1 - exp(-tau))/tau, with a series at small tau
    real(dl), intent(in) :: tau

    if (abs(tau) < 1.e-6_dl) then
        EscapeProbability = 1._dl - tau/2._dl + tau*tau/6._dl
    else
        EscapeProbability = (1._dl - exp(-tau))/tau
    end if

    end function EscapeProbability

    pure real(dl) function SahaRatio(Calc, ainv, ionization_temperature)
    ! At the radiation temperature
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: ainv, ionization_temperature

    SahaRatio = exp(1.5_dl*log(CR*Calc%Tnow/ainv) - ionization_temperature/(Calc%Tnow*ainv))/Calc%NNow

    end function SahaRatio

    pure real(dl) function SahaIonizationFraction(R, electrons_other, abundance)
    ! Solve x*(electrons_other + abundance*x) = R*(1-x), using the
    ! rationalized root to avoid cancellation at large R.
    real(dl), intent(in) :: R, electrons_other, abundance
    real(dl) :: b

    if (R <= 0._dl) then
        SahaIonizationFraction = 0._dl
    else
        b = electrons_other + R
        SahaIonizationFraction = 2._dl*R/(b + sqrt(b*b + 4._dl*abundance*R))
    end if

    end function SahaIonizationFraction

    real(dl) function SahaWithLag(this, z, y, k) result(x)
    ! Ionization fraction y(k) of hydrogen (k = 1) or HeI (k = 2), from linearizing the full rate F about the root x_eq
    ! of the Saha equation at the radiation temperature, x = x_eq + (x_eq' - F(z, x_eq))/J with J = dF/dx. The
    ! residual F matters because the rates use the (slightly lower) matter temperature. The correction is
    ! bounded to stay within the validity of the near-equilibrium approximation.
    class(TRecfast), target :: this
    real(dl), intent(in) :: z, y(n_eq)
    integer, intent(in) :: k
    real(dl) :: ainv, R, T_ion, electrons_other, abundance, max_x, dR, d_electrons_other
    real(dl) :: y_eq(n_eq), f(n_eq), y_step(n_eq), f_step(n_eq), h, J, dx

    associate(Calc => this%Calc)
        ainv = 1._dl + z
        if (k == 1) then
            T_ion = CB1
            R = SahaRatio(Calc, ainv, T_ion)
            electrons_other = Calc%fHe*y(2)
            abundance = 1._dl
            max_x = RECFAST_H_lag_xH_max
        else
            T_ion = CB1_He1
            R = 4._dl*SahaRatio(Calc, ainv, T_ion) ! ratio of g's is 4 for He+ <-> He0
            electrons_other = 1._dl
            abundance = Calc%fHe
            max_x = RECFAST_He_lag_xHe_max
        end if
        x = SahaIonizationFraction(R, electrons_other, abundance)
        if (x > max_x) return

        y_eq = y
        y_eq(k) = x
        call EvaluateRecfastODE(this, z, y_eq, f, .true.)
        ! J by a one-sided difference towards lower ionization. This goes through the same RHS, so it includes the
        ! dependence of the algebraic T_m on x_e; its O(h) error is negligible for a first-order lag.
        h = -1.e-6_dl*x
        y_step = y_eq
        y_step(k) = x + h
        call EvaluateRecfastODE(this, z, y_step, f_step, .true.)
        J = (f_step(k) - f(k))/h
        if (J > 0._dl) then
            ! Differentiate x*(electrons_other + abundance*x) = R*(1-x)
            dR = R*(T_ion/(Calc%Tnow*ainv) - 1.5_dl)/ainv
            d_electrons_other = merge(Calc%fHe*f(2), 0._dl, k == 1)
            dx = ((1 - x)*dR - x*d_electrons_other)/(electrons_other + 2*abundance*x + R)
            x = x + min(max((dx - f(k))/J, -0.5_dl*x), 0.5_dl*(1._dl - x))
        end if
    end associate

    end function SahaWithLag

    pure subroutine AlgebraicMatterTemperature(Tnow, fHe, ainv, x, Hz, aTmat, tightly_coupled)
    ! Set d(T_rad - T_m)/dz = 0 in the full temperature equation.
    ! With q = H*t_C, eps = T_rad*q/(1+2*q); the neglected derivative
    ! contributes at order q**2. Returns a*T_m.
    real(dl), intent(in) :: Tnow, fHe, ainv, x, Hz
    real(dl), intent(out) :: aTmat
    logical, intent(out) :: tightly_coupled
    real(dl) :: Trad, coupling, ion_sum, den

    Trad = Tnow*ainv
    coupling = CT*Trad**4/Hz
    ion_sum = 1._dl + x + fHe
    ! Write q/(1+2*q) as ion_sum/(coupling*x + 2*ion_sum), avoiding 1/x.
    den = coupling*x + 2._dl*ion_sum
    aTmat = Tnow*(1._dl - ion_sum/den)
    tightly_coupled = ion_sum < RECFAST_Tm_handover_frac*coupling*x

    end subroutine AlgebraicMatterTemperature

    subroutine HydrogenRates(this, ainv, Tmat, Hz, alpha, beta, K)
    ! Recombination (alpha) and photoionization (beta) coefficients, including the fudge factor for out of equilibrium
    ! effects at low z, and the Peebles coefficient K = lambda_alpha^3/(8 pi H) with corrections
    class(TRecfast), intent(in) :: this
    real(dl), intent(in) :: ainv, Tmat, Hz
    real(dl), intent(out) :: alpha, beta, K
    real(dl) :: log_T, log_1pz

    ! PPB fit, identical to Hummer's table
    log_T = log(Tmat*1.d-4)
    alpha = this%RECFAST_fudge*1.d-19*a_PPB*exp(b_PPB*log_T)/(1._dl + c_PPB*exp(d_PPB*log_T))
    beta = alpha*CR*Tmat*sqrt(CR*Tmat)*exp(-CDB/Tmat)
    K = CK/Hz
    if (this%RECFAST_Hswitch) then
        ! fit a double Gaussian correction function
        log_1pz = log(this%Calc%Tnow/COBE_CMBTemp*ainv)
        K = K*(1.0d0 + this%AGauss1*exp(-((log_1pz - this%zGauss1)/this%wGauss1)**2) &
            + this%AGauss2*exp(-((log_1pz - this%zGauss2)/this%wGauss2)**2))
    end if

    end subroutine HydrogenRates

    subroutine EvaluateRecfastODE(this, z, y, f, full_hydrogen)
    class(TRecfast), target :: this
    real(dl), intent(in) :: z, y(n_eq)
    real(dl), intent(out) :: f(n_eq)
    logical, intent(in) :: full_hydrogen
    real(dl) :: x, n, n_He, Trad, Tmat, x_H, x_He, Hz, aTmat, ainv
    real(dl) :: alpha, beta, K, K_He, Rup_He, Rdown_He, He_Boltz
    !       the Verner and Ferland type fitting parameters for Helium
    !       fixed to match those in the SSS papers, and now correct
    real(dl), parameter :: a_VF = 10.d0**(-16.744d0), b_VF = 0.711d0
    real(dl), parameter :: T_0 = 10.d0**(0.477121d0), T_1 = 10.d0**(5.114d0)
    !      fitting parameters for HeI triplets
    !      (matches Hummer's table with <1% error for 10^2.8 < T/K < 10^4)
    real(dl), parameter :: a_trip = 10.d0**(-16.306d0), b_trip = 0.761d0
    ! KIV (2007) H continuum opacity fit shape for the singlet and triplet channels
    real(dl), parameter :: pb_s = 0.36d0, pb_t = 0.66d0, qb_t = 0.9d0
    real(dl) :: inv_Tmat, cr_tmat_32, sq_0, log_0, log_1
    real(dl) :: pHe_s, pHe_t, AHcon, Rdown_trip, trip_rate, Rup_trip_ratio
    real(dl) :: u, u2, z_scale, x_H_neutral, x_He_neutral
    logical :: tight_coupling
    type(RecombinationData), pointer :: Recomb

    Recomb => this%Calc
    f = 0._dl

    x_H = y(1)
    x_He = y(2)
    ainv = 1._dl + z
    if (.not. full_hydrogen) &
        x_H = SahaIonizationFraction(SahaRatio(Recomb, ainv, CB1), Recomb%fHe*x_He, 1._dl)
    x = x_H + Recomb%fHe*x_He
    ! Bound the neutral fractions so a stiff overshoot (x > 1) cannot zero or flip the sign of the rate denominators
    x_H_neutral = max(1.d0 - x_H, 0._dl)
    x_He_neutral = max(1.d0 - x_He, 0._dl)
    n = Recomb%NNow*ainv**3
    n_He = Recomb%fHe*n
    Trad = Recomb%Tnow*ainv
    Hz = ainv**2/dtauda(Recomb%State, 1._dl/ainv)/MPC_in_sec

    if (Recomb%algebraic_Tm_active) then
        ! y(3) is dormant until the thermal handoff
        call AlgebraicMatterTemperature(Recomb%Tnow, Recomb%fHe, ainv, x, Hz, aTmat, tight_coupling)
    else
        aTmat = y(3)
        ! Original RECFAST formula is for dTmat/dz. Using Tmat=(1+z)*aTmat and Trad=(1+z)*Tnow gives:
        f(3) = (CT*Trad**4*x*(aTmat - Recomb%Tnow)/(Hz*(1._dl + x + Recomb%fHe)) + aTmat)/ainv
    end if
    Tmat = ainv*aTmat

    ! Full hydrogen rate. While x_H is algebraic y(1) is not used, so f(1) = 0.
    if (full_hydrogen) then
        call HydrogenRates(this, ainv, Tmat, Hz, alpha, beta, K)
        f(1) = (x*x_H*n*alpha - beta*exp(-CL/Tmat)*(1.d0 - x_H))/(Hz*ainv) &
            *(1.d0 + K*Lambda*n*x_H_neutral)/(1.d0 + K*(Lambda + beta)*n*x_H_neutral)
    end if

    ! turn off the He once it is small
    if (Recomb%fHe > 0._dl .and. x_He >= RECFAST_x_He_freeze_threshold) then
        inv_Tmat = 1._dl/Tmat
        cr_tmat_32 = CR*Tmat*sqrt(CR*Tmat)
        ! calculate He using a fit to a Verner & Ferland type formula
        sq_0 = sqrt(Tmat/T_0)
        log_0 = log(1.d0 + sq_0)
        log_1 = log(1.d0 + sqrt(Tmat/T_1))
        ! typo here corrected by Wayne Hu and Savita Gahlaut
        Rdown_He = a_VF/sq_0*exp(-((1.d0 - b_VF)*log_0 + (1.d0 + b_VF)*log_1))
        Rup_He = 4.d0*Rdown_He*cr_tmat_32*exp(-CDB_He*inv_Tmat)
        ! Avoid overflow (pointed out by Jacques Roland)
        He_Boltz = exp(min(Bfact*inv_Tmat, 680.d0))

        if (x_He > 0.98d0) then
            K_He = CK_He/Hz ! Peebles coefficient for helium when nearly fully ionized
            trip_rate = 0
        else
            ! Singlet 2^1P-1^1S Sobolev escape probability, and H continuum opacity
            pHe_s = EscapeProbability(A2P_s*CK_He*3.d0*n_He*x_He_neutral/Hz)
            AHcon = 0
            if (x_H < 0.9999999_dl) &
                AHcon = ContinuumOpacityRate(A2P_s, L_He_2p, sigma_He_2Ps, pb_s, this%RECFAST_fudge_He)
            K_He = 1.d0/((A2P_s*pHe_s + AHcon)*3.d0*n_He*x_He_neutral)

            ! Triplet recombination through 2^3P-1^1S, with H continuum opacity
            Rdown_trip = a_trip/sq_0*exp(-((1.d0 - b_trip)*log_0 + (1.d0 + b_trip)*log_1))
            pHe_t = EscapeProbability(A2P_t*n_He*x_He_neutral*3.d0/(const_eightpi*Hz*L_He_2Pt**3))
            AHcon = 0
            if (x_H <= 0.99999_dl) AHcon = ContinuumOpacityRate(A2P_t, L_He_2Pt, sigma_He_2Pt, pb_t, qb_t)/3.d0
            ! Photoionization rate divided by the 2^3P/2^3S Boltzmann factor. 4/3 is the statistical weight.
            Rup_trip_ratio = Rdown_trip*cr_tmat_32*(4.d0/3.d0) &
                *exp(-h_P*c*(L_He2St_ion - (L_He_2Pt - L_He_2St))/k_B*inv_Tmat)
            trip_rate = (x*x_He*n*Rdown_trip - x_He_neutral*4.d0*Rdown_trip*cr_tmat_32 &
                *exp(-h_P*c*(L_He2St_ion + L_He_2St)/k_B*inv_Tmat)) &
                *(A2P_t*pHe_t + AHcon)/(Rup_trip_ratio + A2P_t*pHe_t + AHcon)
        end if

        f(2) = ((x*x_He*n*Rdown_He - Rup_He*exp(-CL_He*inv_Tmat)*(1.d0 - x_He)) &
            *(1.d0 + K_He*Lambda_He*n_He*x_He_neutral*He_Boltz) &
            /(1.d0 + K_He*(Lambda_He + Rup_He)*n_He*x_He_neutral*He_Boltz) + trip_rate)/(Hz*ainv)

        z_scale = Recomb%Tnow/COBE_CMBTemp*ainv - 1
        if (this%RECFAST_He_rate_correction .and. x_He <= 0.98d0 .and. z_scale > RECFAST_He_rate_zmin &
            .and. z_scale < RECFAST_He_rate_zmax) then
            u = (z_scale - RECFAST_He_rate_z0)/RECFAST_He_rate_width
            u2 = u*u
            f(2) = f(2)*(1._dl + (RECFAST_He_rate_a0 + RECFAST_He_rate_a1*u + RECFAST_He_rate_a2*u2) &
                /(1._dl + RECFAST_He_rate_d2*u2 + RECFAST_He_rate_d4*u2*u2))
        end if
    end if

    contains

    real(dl) function ContinuumOpacityRate(A_2P, L_2P, sigma_2P, p, q)
    ! A*p_(con,H) for H continuum opacity, using the fitting formula suggested by Kholupenko, Ivanchik &
    ! Varshalovich (2007)
    real(dl), intent(in) :: A_2P, L_2P, sigma_2P, p, q
    real(dl) Doppler, gamma_2P

    Doppler = c*L_2P*sqrt(2.d0*k_B*Tmat/(m_H*not4*c*c))
    gamma_2P = 3.d0*A_2P*Recomb%fHe*x_He_neutral/(sqrt(const_pi)*sigma_2P*const_eightpi*Doppler*L_2P**2 &
        *x_H_neutral)
    ContinuumOpacityRate = A_2P/(1.d0 + p*gamma_2P**q)

    end function ContinuumOpacityRate

    end subroutine EvaluateRecfastODE

    subroutine ION(this, Ndim, minus_z, y, f)
    ! Derivatives with respect to -z
    class(TRecfast), target :: this
    integer Ndim
    real(dl) :: minus_z
    real(dl) :: y(Ndim), f(Ndim)

    call EvaluateRecfastODE(this, -minus_z, y, f, .not. this%Calc%hydrogen_saha_active)
    f = -f

    end subroutine ION

    function TRecfast_dDeltaxe_dtau(this, a, Delta_xe, Delta_nH, Delta_Tm, hdot, kvb, adotoa)
    ! d Delta_xe/d tau assuming Helium all neutral and temperature perturbations negligible
    ! it is not accurate for x_e of order 1
    ! The perturbations are arrays over modes; the background rates only depend on time so are calculated once
    class(TRecfast) :: this
    real(dl), intent(in) :: a, adotoa
    real(dl), intent(in), dimension(:) :: Delta_xe, Delta_nH, Delta_Tm, hdot, kvb
    real(dl) TRecfast_dDeltaxe_dtau(size(Delta_xe))
    real(dl) xedot, n, Tmat, x_H, Hz, C_r, Rup, Rdown, K, clh
    real(dl), dimension(size(Delta_xe)) :: Delta_alpha, Delta_beta, Delta_K, dlnC_r

    associate(Calc => this%Calc, Delta_Tg => Delta_Tm)
        call this%xe_Tm(a, x_H, Tmat)
        x_H = min(1._dl, x_H)
        n = Calc%NNow/a**3
        clh = adotoa ! conformal time Hubble
        Hz = clh/a/MPC_in_sec ! normal time in seconds
        call HydrogenRates(this, 1/a, Tmat, Hz, Rdown, Rup, K)
        C_r = a*(1.d0 + K*Lambda*n*(1.d0 - x_H))/(1.d0 + K*(Lambda + Rup)*n*(1.d0 - x_H))*MPC_in_sec

        xedot = -(x_H**2*n*Rdown - Rup*(1.d0 - x_H)*exp(-CL/Tmat))*C_r

        Delta_alpha = (b_PPB + c_PPB*(Tmat/1d4)**d_PPB*(b_PPB - d_PPB))/(1 + c_PPB*(Tmat/1d4)**d_PPB)*Delta_Tg
        Delta_beta = Delta_alpha + (3./2 + CDB/Tmat)*Delta_Tg ! (Rup = beta)
        Delta_K = -hdot/clh - kvb/clh/3

        dlnC_r = -Rup*K*n*((Delta_nH + Delta_K + Delta_beta*(1 + K*Lambda*n*(1 - x_H)))*(1 - x_H) - x_H*Delta_xe) &
            /(1.d0 + K*(Lambda + Rup)*n*(1.d0 - x_H))/(1.d0 + K*Lambda*n*(1.d0 - x_H))

        TRecfast_dDeltaxe_dtau = xedot/x_H*(dlnC_r + Delta_alpha - Delta_xe) &
            - C_r*((2*Delta_xe + Delta_nH)*x_H*n*Rdown &
            + (Delta_xe - (3./2 + CB1/Tmat)*(1/x_H - 1)*Delta_Tg)*Rup*exp(-CL/Tmat))
    end associate

    ! Approximate form valid at late times
    !        dDeltaxe_dtau = xedot/x_H*(Delta_alpha + Delta_xe + Delta_nH)

    end function TRecfast_dDeltaxe_dtau

    real(dl) function TRecfast_Get_Saha_z(this)
    class(TRecfast) :: this
    TRecfast_Get_Saha_z = this%Calc%Recombination_saha_z

    end function

    subroutine TRecfast_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TRecfast), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TRecfast_SelfPointer

    end module Recombination
