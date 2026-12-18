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
    ! CA     Arguments:
    ! CA     Name, Description
    ! CA     real(dl) throughout
    ! CA
    ! CA     z is redshift - W is sqrt(1+z), like conformal time
    ! CA     x is total ionised fraction, relative to H
    ! CA     x_H is ionized fraction of H - y(1) in R-K routine
    ! CA     x_He is ionized fraction of He - y(2) in R-K routine
    ! CA       (note that x_He=n_He+/n_He here and not n_He+/n_H)
    ! CA     Tmat is matter temperature
    ! CA     aTmat=a*Tmat=Tmat/(1+z) is the stored temperature variable - y(3) in R-K routine
    ! CA     f's are the derivatives of the Y's
    ! CA     alphaB is case B recombination rate
    ! CA     alpHe is the singlet only HeII recombination rate
    ! CA     a_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     b_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     c_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     d_PPB is Pequignot, Petitjean & Boisson fitting parameter for Hydrogen
    ! CA     a_VF is Verner and Ferland type fitting parameter for Helium
    ! CA     b_VF is Verner and Ferland type fitting parameter for Helium
    ! CA     T_0 is Verner and Ferland type fitting parameter for Helium
    ! CA     T_1 is Verner and Ferland type fitting parameter for Helium
    ! CA     Tnow is the observed CMB temperature today
    ! CA     Yp is the primordial helium abundance
    ! CA     fHe is He/H number ratio = Yp/4(1-Yp)
    ! CA     Trad and Tmat are radiation and matter temperatures
    ! CA     epsilon is the approximate difference (=Trad-Tmat) at high z
    ! CA     OmegaB is Omega in baryons today
    ! CA     H is Hubble constant in units of 100 km/s/Mpc
    ! CA     HO is Hubble constant in SI units
    ! CA     bigH is 100 km/s/Mpc in SI units
    ! CA     Hz is the value of H at the specific z (in ION)
    ! CA     G is grvitational constant
    ! CA     n is number density of hydrogen
    ! CA     Nnow is number density today
    ! CA     x0 is initial ionized fraction
    ! CA     x_H0 is initial ionized fraction of Hydrogen
    ! CA     x_He0 is initial ionized fraction of Helium
    ! CA     rhs is dummy for calculating x0
    ! CA     zinitial and zfinal are starting and ending redshifts
    ! CA     zeq is the redshift of matter-radiation equality
    ! CA     zstart and zend are for each pass to the integrator
    ! CA     C,k_B,h_P: speed of light, Boltzmann's and Planck's constants
    ! CA     m_e,m_H: electron mass and mass of H atom in SI
    ! CA     not4: ratio of 4He atomic mass to 1H atomic mass
    ! CA     sigma: Thomson cross-section
    ! CA     a_rad: radiation constant for u=aT^4
    ! CA     Lambda: 2s-1s two photon rate for Hydrogen
    ! CA     Lambda_He: 2s-1s two photon rate for Helium
    ! CA     DeltaB: energy of first excited state from continuum = 3.4eV
    ! CA     DeltaB_He: energy of first excited state from cont. for He = 3.97eV
    ! CA     L_H_ion: level for H ionization in m^-1
    ! CA     L_H_alpha: level for H Ly alpha in m^-1
    ! CA     L_He1_ion: level for HeI ionization
    ! CA     L_He2_ion: level for HeII ionization
    ! CA     L_He_2s: level for HeI 2s
    ! CA     L_He_2p: level for HeI 2p (21P1-11S0) in m^-1
    ! CA     Lalpha: Ly alpha wavelength in SI
    ! CA     Lalpha_He: Helium I 2p-1s wavelength in SI
    ! CA     mu_H,mu_T: mass per H atom and mass per particle
    ! CA     H_frac: follow Tmat when t_Compton / t_Hubble > H_frac
    ! CA     CDB=DeltaB/k_B                     Constants derived from B1,B2,R
    ! CA     CDB_He=DeltaB_He/k_B  n=2-infinity for He in Kelvin
    ! CA     CB1=CDB*4.         Lalpha and sigma_Th, calculated
    ! CA     CB1_He1: CB1 for HeI ionization potential
    ! CA     CB1_He2: CB1 for HeII ionization potential
    ! CA     CR=2*Pi*(m_e/h_P)*(k_B/h_P)  once and passed in a common block
    ! CA     CK=Lalpha**3/(8.*Pi)
    ! CA     CK_He=Lalpha_He**3/(8.*Pi)
    ! CA     CL=C*h_P/(k_B*Lalpha)
    ! CA     CL_He=C*h_P/(k_B*Lalpha_He)
    ! CA     CT=(8./3.)*(sigma/(m_e*C))*a
    ! CA     Bfact=exp((E_2p-E_2s)/kT)    Extra Boltzmann factor
    ! CA b_He= "fudge factor" for HeI, to approximate higher z behaviour
    ! CA Old Heswitch=6 HeI recombination physics is always used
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
    ! CA CL_PSt = h_P*C*(L_He_2Pt - L_He_2st)/k_B
    ! CA CfHe_t: triplet statistical correction
    ! CA Hswitch is an boolean for modifying the H recombination
    ! CA AGauss1 is the amplitude of the 1st Gaussian for the H fudging
    ! CA AGauss2 is the amplitude of the 2nd Gaussian for the H fudging
    ! CA zGauss1 is the ln(1+z) central value of the 1st Gaussian
    ! CA zGauss2 is the ln(1+z) central value of the 2nd Gaussian
    ! CA wGauss1 is the width of the 1st Gaussian
    ! CA wGauss2 is the width of the 2nd Gaussian


    ! CA     tol: tolerance for the integrator
    ! CA     rk_settings,w(3,9): work space for RungeKuttaDP45
    ! CA     Ndim: number of d.e.'s to solve (integer)
    ! CA     Nz: number of output redshitf (integer)
    ! CA     I: loop index (integer)
    ! CA     ind,nw: work-space for RungeKuttaDP45 (integer)
    ! C
    ! CF     File & device access:
    ! CF     Unit /I,IO,O  /Name (if known)
    ! C
    ! CM     Modules called:
    ! CM     RungeKuttaDP45 (numerical integrator)
    ! CM     GET_INIT (initial values for ionization fractions)
    ! CM     ION (ionization and Temp derivatives)
    ! C
    ! CC     Comments:
    ! CC     none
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
    ! AL                      corrections to the H and He Saha solutions, explicit RK45 integration only.


    module Recombination
    use constants
    use classes
    use DarkAge21cm
    use Interpolation, only: cubic_spline_regular_horner_coefficients, cubic_spline_regular_second_derivs
    use MathUtils
    use RungeKuttaDP45Module, only: RungeKuttaDP45Settings, TClassRungeKuttaDP45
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

    ! Near-equilibrium regimes are solved analytically, so the explicit RK45 never
    ! integrates a stiff equation: T_m is algebraic while H*t_C is small (switch
    ! latched at an output node), and H/He follow Saha plus a first-order lag.
    real(dl), parameter :: RECFAST_Tm_handover_frac = 3.7e-4_dl
    real(dl), parameter :: RECFAST_Saha_He_end_xHe = 0.998_dl
    real(dl), parameter :: RECFAST_He_lag_xHe_max = 0.999_dl
    real(dl), parameter :: RECFAST_Saha_H_end_xH = 0.99_dl
    real(dl), parameter :: RECFAST_delta_xe_end_xH = 0.985_dl

    type RecombinationData
        real(dl) :: Recombination_saha_z ! Redshift at which saha OK
        real(dl), private :: NNow, fHe
        integer, private :: nz = 0
        real(dl), private :: delta_z = 0._dl, minz = zfinal, maxz = zinitial
        real(dl), allocatable, private :: zrec(:), xrec(:), dxrec(:), Tsrec(:), dTsrec(:), tmrec(:), dtmrec(:), &
            xrec_horner(:, :), tsrec_horner(:, :), tmrec_horner(:, :)
        ! tmrec stores a*Tmat = Tmat/(1+z)
        ! tsrec stores a*Tspin = Tspin/(1+z)
        real(dl), private :: DeltaB, DeltaB_He, Lalpha, mu_H, mu_T

        real(dl), private :: Tnow, fu
        integer, private :: n_eq = 3
        logical :: doTspin = .false.
        ! Regime flags, fixed throughout each RK45 call.
        logical :: algebraic_Tm_active = .true.
        logical :: hydrogen_saha_active = .false.

        class(CAMBdata), pointer :: State
    end type RecombinationData

    type, extends(TRecombinationModel) :: TRecfast
        real(dl) :: RECFAST_fudge = RECFAST_fudge_default2
        real(dl) :: RECFAST_fudge_He = RECFAST_fudge_He_default
        logical  :: RECFAST_Hswitch = RECFAST_Hswitch_default
        logical  :: RECFAST_He_rate_correction = RECFAST_He_rate_correction_default
        ! HeI recombination always uses the old RECFAST_Heswitch=6 physics:
        ! singlet Sobolev escape, H continuum opacity in the singlet channel,
        ! triplet recombination, and H continuum opacity in the triplet channel.

        ! fudge parameter if RECFAST_Hswitch
        ! Gaussian fits for extra H physics (fit to CosmoRec accuracy6 H10, 2026)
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

    logical, parameter :: evolve_Ts = .false. ! local equilibrium is very accurate
    real(dl), parameter :: Do21cm_minev = 1/(1 + 400.) ! at which to evolve T_s

    real(dl), parameter :: bigH = 100.0d3/Mpc ! Ho in s-1
    real(dl), parameter :: sigma = sigma_thomson
    real(dl), parameter :: not4 = mass_ratio_He_H ! mass He/H atom

    real(dl), parameter :: B01 = 3*B10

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
    real(dl), parameter :: DeltaB = h_P*c*(L_H_ion - L_H_alpha)
    real(dl), parameter :: CDB = DeltaB/k_B
    real(dl), parameter :: DeltaB_He = h_P*c*(L_He1_ion - L_He_2s) ! 2s, not 2p
    real(dl), parameter :: CDB_He = DeltaB_He/k_B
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

    procedure(state_function), private :: dtauda

    public TRecfast, CB1

    contains

    subroutine TRecfast_ReadParams(this, Ini)
    use IniObjects
    class(TRecfast) :: this
    class(TIniFile), intent(in) :: Ini
    integer :: legacy_heswitch

    this%RECFAST_fudge_He = Ini%Read_Double('RECFAST_fudge_He', RECFAST_fudge_He_default)
    if (Ini%HasKey('RECFAST_Heswitch')) then
        legacy_heswitch = Ini%Read_Int('RECFAST_Heswitch', 6)
        if (legacy_heswitch /= 6) then
            call GlobalError("RECFAST_Heswitch is no longer configurable; only RECFAST_Heswitch=6 is supported", &
                error_recombination)
            return
        end if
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

    function TRecfast_tm(this, a)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl) z, zst, TRecfast_tm, aTmat_stored, az
    integer ihi

    z = 1/a - 1
    associate(Calc => this%Calc)
        if (z >= Calc%maxz) then
            TRecfast_tm = Calc%Tnow/a
        else
            if (z <= Calc%minz) then
                TRecfast_tm = (1._dl + zfinal)*Calc%tmrec(Calc%nz)
            else
                zst = (zinitial - z)/Calc%delta_z
                ihi = int(zst)
                az = zst - real(ihi, dl)
                aTmat_stored = Calc%tmrec_horner(1, ihi) + az*(Calc%tmrec_horner(2, ihi) &
                    + az*(Calc%tmrec_horner(3, ihi) + az*Calc%tmrec_horner(4, ihi)))
                TRecfast_tm = (1._dl + z)*aTmat_stored
            end if
        end if
    end associate

    end function TRecfast_tm

    function TRecfast_ts(this, a)
    class(TRecfast) :: this
    ! zrec(1) is zinitial-delta_z
    real(dl), intent(in) :: a
    real(dl) zst, z, az, TRecfast_ts, aTspin_stored
    integer ihi

    z = 1/a - 1
    associate(Calc => this%Calc)
        if (z >= Calc%maxz) then
            TRecfast_ts = (1._dl + z)*Calc%Tsrec(1)
        else
            if (z <= Calc%minz) then
                TRecfast_ts = (1._dl + zfinal)*Calc%Tsrec(Calc%nz)
            else
                zst = (zinitial - z)/Calc%delta_z
                ihi = int(zst)
                az = zst - real(ihi, dl)
                aTspin_stored = Calc%tsrec_horner(1, ihi) + az*(Calc%tsrec_horner(2, ihi) &
                    + az*(Calc%tsrec_horner(3, ihi) + az*Calc%tsrec_horner(4, ihi)))
                TRecfast_ts = (1._dl + z)*aTspin_stored
            end if
        end if
    end associate

    end function TRecfast_ts

    function TRecfast_xe(this, a)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl) zst, z, az, TRecfast_xe
    integer ihi

    z = 1/a - 1
    associate(Calc => this%Calc)
        if (z >= Calc%maxz) then
            TRecfast_xe = Calc%xrec(1)
        else
            if (z <= Calc%minz) then
                TRecfast_xe = Calc%xrec(Calc%nz)
            else
                zst = (zinitial - z)/Calc%delta_z
                ihi = int(zst)
                az = zst - real(ihi, dl)
                TRecfast_xe = Calc%xrec_horner(1, ihi) + az*(Calc%xrec_horner(2, ihi) + az*(Calc%xrec_horner(3, ihi) + &
                    az*Calc%xrec_horner(4, ihi)))
            end if
        end if
    end associate

    end function TRecfast_xe

    subroutine TRecfast_xe_Tm(this, a, xe, Tm)
    class(TRecfast) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: xe, Tm
    real(dl) z, zst, aTmat_stored, az
    integer ihi

    z = 1/a - 1
    associate(Calc => this%Calc)
        if (z >= Calc%maxz) then
            xe = Calc%xrec(1)
            Tm = Calc%Tnow/a
        else
            if (z <= Calc%minz) then
                xe = Calc%xrec(Calc%nz)
                Tm = (1._dl + zfinal)*Calc%tmrec(Calc%nz)
            else
                zst = (zinitial - z)/Calc%delta_z
                ihi = int(zst)
                az = zst - real(ihi, dl)
                xe = Calc%xrec_horner(1, ihi) + az*(Calc%xrec_horner(2, ihi) + az*(Calc%xrec_horner(3, ihi) + &
                    az*Calc%xrec_horner(4, ihi)))
                aTmat_stored = Calc%tmrec_horner(1, ihi) + az*(Calc%tmrec_horner(2, ihi) &
                    + az*(Calc%tmrec_horner(3, ihi) + az*Calc%tmrec_horner(4, ihi)))
                Tm = (1._dl + z)*aTmat_stored
            end if
        end if
    end associate

    end subroutine TRecfast_xe_Tm

    subroutine EnsureRecfastStorage(Calc, target_nz, OK)
    type(RecombinationData), intent(inout) :: Calc
    integer, intent(in) :: target_nz
    logical, intent(out) :: OK
    logical :: needs_allocate

    OK = .false.
    if (target_nz < 2) then
        call GlobalError("recfast_nz must be at least 2", error_recombination)
        return
    end if

    needs_allocate = .not. allocated(Calc%zrec)
    if (.not. needs_allocate) needs_allocate = size(Calc%zrec) /= target_nz

    if (needs_allocate .and. allocated(Calc%zrec)) then
        deallocate(Calc%zrec, Calc%xrec, Calc%dxrec, Calc%Tsrec, Calc%dTsrec, Calc%tmrec, Calc%dtmrec, &
            Calc%xrec_horner, Calc%tsrec_horner, Calc%tmrec_horner)
    end if

    Calc%nz = target_nz
    Calc%delta_z = (zinitial - zfinal)/real(Calc%nz, dl)
    Calc%minz = zfinal + 1.e-12_dl*Calc%delta_z
    Calc%maxz = zinitial - Calc%delta_z - 1.e-12_dl*Calc%delta_z
    if (needs_allocate) then
        allocate(Calc%zrec(Calc%nz), Calc%xrec(Calc%nz), Calc%dxrec(Calc%nz), Calc%Tsrec(Calc%nz), &
            Calc%dTsrec(Calc%nz), Calc%tmrec(Calc%nz), Calc%dtmrec(Calc%nz), Calc%xrec_horner(4, Calc%nz - 1), &
            Calc%tsrec_horner(4, Calc%nz - 1), Calc%tmrec_horner(4, Calc%nz - 1))
    end if
    OK = .true.

    end subroutine EnsureRecfastStorage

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
    real(dl) :: Trad, Tmat, Tspin, ainv
    integer :: i
    type(RecombinationData), pointer :: Calc
    logical, intent(in), optional :: WantTSpin
    real(dl) :: z, x, x0, x_H, x_H0, x_He0, Yp
    real(dl) :: zstart, zend, z_scale, rk45_tol_use, background_step_boost
    type(RungeKuttaDP45Settings) :: rk_settings
    real(dl), dimension(:, :), allocatable :: w
    real(dl) :: y(4), y_row_start(4)
    real(dl) :: C10, tau_21Ts
    integer :: ind, nw, internal_nz
    real(dl), parameter :: rk45_tol = 3d-6 ! Input tolerance for RungeKuttaDP45
    procedure(TClassRungeKuttaDP45) :: RungeKuttaDP45
    logical :: storage_ok
    logical :: row_uses_ode, node_tight, hydrogen_released
    real(dl) :: aTm_alg, Hz_node, delta_lag, R_He
    real(dl) :: x_He_eq_prev, z_row_start

    if (.not. allocated(this%Calc)) allocate(this%Calc)
    Calc => this%Calc

    select type (State)
    class is (CAMBdata)
        Calc%State => State
        Calc%doTspin = DefaultFalse(WantTSpin)
        background_step_boost = max(State%CP%Accuracy%BackgroundTimeStepBoost, 1.e-12_dl)
        internal_nz = max(2, nint(this%Nz*background_step_boost))
        call EnsureRecfastStorage(Calc, internal_nz, storage_ok)
        if (.not. storage_ok) return

        Calc%n_eq = 3
        if (evolve_Ts) Calc%n_eq = 4
        allocate(w(Calc%n_eq, 9))

        Calc%Recombination_saha_z = 0.d0

        Calc%Tnow = State%CP%tcmb

        z = zinitial
        ainv = 1._dl + z

        Yp = State%CP%Yhe

        ! sort out the helium abundance parameters
        Calc%mu_H = 1.d0/(1.d0 - Yp) ! Mass per H atom
        Calc%mu_T = not4/(not4 - (not4 - 1.d0)*Yp) ! Mass per atom
        Calc%fHe = Yp/(not4*(1.d0 - Yp)) ! n_He_tot / n_H_tot

        Calc%NNow = 3._dl*bigH**2*State%CP%ombh2/(const_eightpi*G*Calc%mu_H*m_H)

        ! Fudge factor to approximate for low z out of equilibrium effect
        Calc%fu = this%RECFAST_fudge
        rk45_tol_use = rk45_tol/State%CP%Accuracy%IntTolBoost

        call get_init(Calc, z, x_H0, x_He0, x0)

        y(1) = x_H0
        y(2) = x_He0

        Calc%algebraic_Tm_active = .true.
        Calc%hydrogen_saha_active = .false.
        hydrogen_released = .false.
        Hz_node = ainv*ainv/dtauda(State, 1._dl/ainv)/MPC_in_sec
        call AlgebraicMatterTemperature(Calc%Tnow, Calc%fHe, ainv, x0, Hz_node, y(3), node_tight)
        y(4) = y(3)
        ! Set up work-space stuff for RungeKuttaDP45
        ind = 1
        nw = Calc%n_eq
        rk_settings%reuse_first_derivative = .true.
        x_He_eq_prev = x_He0

        do i = 1, Calc%nz
            !       calculate the start and end redshift for the interval at each z
            !       or just at each z
            zstart = zinitial - real(i - 1, dl)*Calc%delta_z
            zend = zinitial - real(i, dl)*Calc%delta_z

            z = zend
            ainv = 1._dl + z
            z_scale = Calc%Tnow/COBE_CMBTemp*ainv - 1

            ! Continue the HeIII Saha solution through z_scale = 3500,
            ! then use HeI Saha (with lag) until the equilibrium fraction reaches 0.998.
            row_uses_ode = z_scale <= 3500._dl .and. x_He_eq_prev <= RECFAST_Saha_He_end_xHe
            if (.not. row_uses_ode .or. Calc%algebraic_Tm_active) &
                Hz_node = ainv*ainv/dtauda(State, 1._dl/ainv)/MPC_in_sec

            if (.not. row_uses_ode) then
                if (z_scale > 3500._dl) then
                    call get_init(Calc, z, x_H0, x_He0, x0)
                else
                    x_H0 = 1._dl
                    R_He = 4._dl*SahaRatio(Calc, ainv, Calc%Tnow*ainv, CB1_He1)
                    x_He0 = SahaIonizationFraction(R_He, 1._dl, Calc%fHe)
                    x0 = 1._dl + Calc%fHe*x_He0
                    x_He_eq_prev = x_He0
                    if (Calc%fHe > 0._dl .and. x_He0 < RECFAST_He_lag_xHe_max) then
                        call HeliumLag(this, Calc, z, R_He, x_H0, x_He0, delta_lag)
                        x_He0 = x_He0 + delta_lag
                        x0 = x0 + Calc%fHe*delta_lag
                    end if
                end if
                y(1:2) = [x_H0, x_He0]
            else
                ! In a nonstandard background the last Saha node can already
                ! be outside tight coupling. Start with the full thermal ODE.
                if (Calc%algebraic_Tm_active .and. .not. node_tight) then
                    Calc%algebraic_Tm_active = .false.
                    ind = 1
                    rk_settings%first_derivative_valid = .false.
                end if
                y_row_start = y
                z_row_start = zstart
                if (y(1) <= RECFAST_Saha_H_end_xH) hydrogen_released = .true.
                if (.not. hydrogen_released) then
                    ! The full hydrogen rate is stiff here. Evolve helium and the
                    ! hydrogen Saha slope through the row, then add the lag.
                    Calc%hydrogen_saha_active = .true.
                    rk_settings%first_derivative_valid = .false.
                    call RungeKuttaDP45(this, nw, ION, zstart, y, zend, rk45_tol_use, ind, rk_settings, nw, w)
                    Calc%hydrogen_saha_active = .false.
                    call HydrogenSahaWithLag(this, Calc, z, y, x_H0)
                    rk_settings%first_derivative_valid = .false.
                    if (x_H0 > RECFAST_Saha_H_end_xH) then
                        y(1) = x_H0
                        y(4) = y(3)
                    else
                        ! Release hydrogen once, using the full rate over this
                        ! crossing interval. Restore the state and RK workspace.
                        hydrogen_released = .true.
                        y = y_row_start
                        zstart = z_row_start
                        ind = 1
                        rk_settings%first_derivative_valid = .false.
                        call RungeKuttaDP45(this, nw, ION, zstart, y, zend, rk45_tol_use, ind, rk_settings, nw, w)
                    end if
                else
                    call RungeKuttaDP45(this, nw, ION, zstart, y, zend, rk45_tol_use, ind, rk_settings, nw, w)
                end if
                x0 = y(1) + Calc%fHe*y(2)
            end if

            ! Record perturbation handoff at accepted output nodes, not RHS stages.
            if (y(1) > RECFAST_delta_xe_end_xH) Calc%Recombination_saha_z = zend

            ! The temperature is algebraic on Saha rows and until the common thermal
            ! handoff. Store exactly the temperature used by the rate evaluation.
            if (.not. row_uses_ode .or. Calc%algebraic_Tm_active) then
                call AlgebraicMatterTemperature(Calc%Tnow, Calc%fHe, ainv, x0, Hz_node, aTm_alg, node_tight)
                y(3) = aTm_alg
                if (.not. evolve_Ts .or. zend >= 1/Do21cm_minev - 1) y(4) = y(3)
                if (row_uses_ode .and. Calc%algebraic_Tm_active .and. .not. node_tight) then
                    Calc%algebraic_Tm_active = .false.
                    ind = 1
                    rk_settings%first_derivative_valid = .false.
                end if
            end if
            if (.not. evolve_Ts) y(4) = y(3)

            Trad = Calc%Tnow*ainv
            Tmat = ainv*y(3)
            x_H = y(1)
            x = x0

            Calc%zrec(i) = zend
            Calc%xrec(i) = x
            Calc%tmrec(i) = y(3)

            if (Calc%doTspin) then
                if (evolve_Ts .and. zend < 1/Do21cm_minev - 1) then
                    Tspin = ainv*y(4)
                else
                    C10 = Calc%NNow*ainv**3*(kappa_HH_21cm(Tmat, .false.)*(1 - x_H) &
                        + kappa_eH_21cm(Tmat, .false.)*x)
                    tau_21Ts = line21_const*Calc%NNow*ainv*dtauda(State, 1/ainv)/1000

                    Tspin = Trad*(C10/Trad + A10/T_21cm)/(C10/Tmat + A10/T_21cm) + &
                        tau_21Ts/2*A10*(1/(C10*T_21cm/Tmat + A10) - 1/(C10*T_21cm/Trad + A10))

                    y(4) = Tspin/ainv
                end if

                Calc%Tsrec(i) = y(4)

            end if

        end do

        call cubic_spline_regular_second_derivs(-Calc%delta_z, Calc%xrec, Calc%nz, Calc%dxrec)
        ! At low z, adiabatic cooling gives Tmat ~ (1+z)^2, so a*Tmat ~ (1+z).
        call cubic_spline_regular_second_derivs(-Calc%delta_z, Calc%tmrec, Calc%nz, Calc%dtmrec, &
            End2=Calc%tmrec(Calc%nz)/(1._dl + zfinal))
        call cubic_spline_regular_horner_coefficients(Calc%delta_z, Calc%xrec, Calc%dxrec, &
            Calc%xrec_horner, Calc%nz)
        call cubic_spline_regular_horner_coefficients(Calc%delta_z, Calc%tmrec, Calc%dtmrec, &
            Calc%tmrec_horner, Calc%nz)
        if (Calc%doTspin) then
            call cubic_spline_regular_second_derivs(-Calc%delta_z, Calc%Tsrec, Calc%nz, Calc%dTsrec)
            call cubic_spline_regular_horner_coefficients(Calc%delta_z, Calc%Tsrec, Calc%dTsrec, &
                Calc%tsrec_horner, Calc%nz)
        end if
    class default
        call MpiStop('Wrong state type')
    end select

    end subroutine TRecfast_init

    ! ===============================================================
    subroutine get_init(Calc, z, x_H0, x_He0, x0)

    !       Set up the initial conditions so it will work for general,
    !       but not pathological choices of zstart
    !       Initial ionization fraction using Saha for relevant species
    type(RecombinationData) :: Calc
    real(dl) :: z, x0, rhs, x_H0, x_He0, z_scale, ainv, Trad

    ainv = 1._dl + z
    Trad = Calc%Tnow*ainv
    z_scale = Calc%Tnow/COBE_CMBTemp*ainv - 1

    if (z_scale > 8000._dl) then
        x_H0 = 1._dl
        x_He0 = 1._dl
        x0 = 1._dl + 2._dl*Calc%fHe

    else if (z_scale > 3500._dl) then

        x_H0 = 1._dl
        x_He0 = 1._dl
        rhs = SahaRatio(Calc, ainv, Trad, CB1_He2) ! ratio of g's is 1 for He++ <-> He+
        x0 = 1._dl + Calc%fHe*(1._dl + SahaIonizationFraction(rhs, 1._dl + Calc%fHe, Calc%fHe))

    else if (z_scale > 2000._dl) then

        x_H0 = 1._dl
        rhs = 4._dl*SahaRatio(Calc, ainv, Trad, CB1_He1) ! ratio of g's is 4 for He+ <-> He0
        x_He0 = SahaIonizationFraction(rhs, 1._dl, Calc%fHe)
        x0 = 1._dl + Calc%fHe*x_He0

    else

        rhs = SahaRatio(Calc, ainv, Trad, CB1)
        x_H0 = SahaIonizationFraction(rhs, 0._dl, 1._dl)
        x_He0 = 0._dl
        x0 = x_H0
    end if

    end subroutine get_init

    pure real(dl) function EscapeProbability(tau)
    ! Sobolev escape probability (1 - exp(-tau))/tau, with a series at small tau
    real(dl), intent(in) :: tau

    if (abs(tau) < 1.e-6_dl) then
        EscapeProbability = 1._dl - tau/2._dl + tau*tau/6._dl
    else
        EscapeProbability = (1._dl - exp(-tau))/tau
    end if

    end function EscapeProbability

    pure real(dl) function SahaRatio(Calc, ainv, T, ionization_temperature)
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: ainv, T, ionization_temperature

    SahaRatio = exp(1.5_dl*log(CR*(T/ainv)/ainv) - ionization_temperature/T)/Calc%NNow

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

    pure real(dl) function SahaSlope(Calc, ainv, R, ionization_temperature, x, b, abundance, db_dz)
    ! Differentiate x*(b + abundance*x) = R*(1-x) at T_rad.
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: ainv, R, ionization_temperature, x, b, abundance, db_dz
    real(dl) :: dlnR_dz

    dlnR_dz = (ionization_temperature/(Calc%Tnow*ainv) - 1.5_dl)/ainv
    SahaSlope = (x*(b + abundance*x)*dlnR_dz - x*db_dz)/(b + 2._dl*abundance*x + R)

    end function SahaSlope

    subroutine HeliumLag(this, Calc, z, R, x_H, x_He, delta)
    ! Linearize the full rate about the radiation-temperature Saha root:
    ! delta = (x_eq' - F(z,x_eq))/J. The residual matters because the rates
    ! use the (slightly lower) matter temperature. Bound the correction
    ! to stay within the validity of the near-equilibrium approximation.
    class(TRecfast), target :: this
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: z, R, x_H, x_He
    real(dl), intent(out) :: delta
    real(dl) :: ainv, dxeq_dz, ylag(3), flag(3), J

    ainv = 1._dl + z
    dxeq_dz = SahaSlope(Calc, ainv, R, CB1_He1, x_He, 1._dl, Calc%fHe, 0._dl)
    ylag = [x_H, x_He, Calc%Tnow]
    call EvaluateRecfastODE(this, 3, z, ylag, flag, .true.)
    J = RateDiagonal(this, z, ylag, flag, 2)
    delta = 0._dl
    if (J > 0._dl) delta = min(max((dxeq_dz - flag(2))/J, -0.5_dl*x_He), &
        0.5_dl*(1._dl - x_He))

    end subroutine HeliumLag

    subroutine HydrogenSahaWithLag(this, Calc, z, y, x_H)
    ! Linearize the full rate about the radiation-temperature Saha root,
    ! just as for helium. The residual F includes the difference between
    ! radiation and the actual matter temperature used by the rate.
    class(TRecfast), target :: this
    type(RecombinationData), intent(in) :: Calc
    real(dl), intent(in) :: z, y(:)
    real(dl), intent(out) :: x_H
    real(dl) :: ylag(3), flag(3), J, dxeq_dz, delta, R, ainv, b

    ainv = 1._dl + z
    b = Calc%fHe*y(2)
    R = SahaRatio(Calc, ainv, Calc%Tnow*ainv, CB1)
    x_H = SahaIonizationFraction(R, b, 1._dl)
    ylag = [x_H, y(2), y(3)]
    call EvaluateRecfastODE(this, 3, z, ylag, flag, .true.)
    J = RateDiagonal(this, z, ylag, flag, 1)
    if (J > 0._dl) then
        dxeq_dz = SahaSlope(Calc, ainv, R, CB1, x_H, b, 1._dl, Calc%fHe*flag(2))
        delta = min(max((dxeq_dz - flag(1))/J, -0.5_dl*x_H), 0.5_dl*(1._dl - x_H))
        x_H = x_H + delta
    end if

    end subroutine HydrogenSahaWithLag

    real(dl) function RateDiagonal(this, z, y, f0, k)
    ! dF_k/dx_k for the lag corrections, by a one-sided difference towards lower
    ! ionization. This goes through the same RHS, so it includes the dependence of
    ! the algebraic T_m on x_e; its O(h) error is negligible for a first-order lag.
    class(TRecfast), target :: this
    real(dl), intent(in) :: z, y(3), f0(3)
    integer, intent(in) :: k
    real(dl) :: ypert(3), fpert(3), h

    h = -1.e-6_dl*y(k)
    ypert = y
    ypert(k) = y(k) + h
    call EvaluateRecfastODE(this, 3, z, ypert, fpert, .true.)
    RateDiagonal = (fpert(k) - f0(k))/h

    end function RateDiagonal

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

    subroutine EvaluateRecfastODE(this, Ndim, z, y, f, full_hydrogen)
    class(TRecfast), target :: this
    integer, intent(in) :: Ndim
    real(dl), intent(in) :: z, y(Ndim)
    real(dl), intent(out) :: f(Ndim)
    logical, intent(in) :: full_hydrogen
    real(dl) :: x, n, n_He, Trad, Tmat, Tspin, x_H, x_He, Hz, aTmat, ainv, aTs
    real(dl) :: Rup, Rdown, K, K_He, Rup_He, Rdown_He, He_Boltz
    ! the Pequignot, Petitjean & Boisson fitting parameters for Hydrogen
    real(dl), parameter :: a_PPB = 4.309d0, b_PPB = -0.6166d0, c_PPB = 0.6703d0, d_PPB = 0.5300d0
    !       the Verner and Ferland type fitting parameters for Helium
    !       fixed to match those in the SSS papers, and now correct
    real(dl), parameter :: a_VF = 10.d0**(-16.744d0), b_VF = 0.711d0
    real(dl), parameter :: T_0 = 10.d0**(0.477121d0), T_1 = 10.d0**(5.114d0)
    !      fitting parameters for HeI triplets
    !      (matches Hummer's table with <1% error for 10^2.8 < T/K < 10^4)
    real(dl), parameter :: a_trip = 10.d0**(-16.306d0), b_trip = 0.761d0
    real(dl) :: ainv2, ainv3, inv_ainv, inv_Tmat
    real(dl) :: Trad3, Trad4, theta, log_theta, theta_d, cr_tmat, cr_tmat_32
    real(dl) :: sq_0, sq_1, one_plus_sq_0, one_plus_sq_1, cpd, pgq_s, pgq_t
    real(dl) :: log_one_plus_sq_0, log_one_plus_sq_1, log_1pz, gauss_arg1, gauss_arg2
    real(dl) :: ion_sum, tauHe_s, pHe_s
    real(dl) :: Rdown_trip, Rup_trip
    real(dl) :: Doppler, gamma_2Ps, qb_s, AHcon
    ! KIV (2007) H continuum opacity fit shapes for the singlet and triplet channels
    real(dl), parameter :: pb_s = 0.36d0, pb_t = 0.66d0, qb_t = 0.9d0
    real(dl) :: tauHe_t, pHe_t, CL_PSt, CfHe_t, gamma_2Pt, AHcon_t
    real(dl) :: daTmat_dz, dTspin_dz
    real(dl) :: C10, z_scale, x_H_eq, R_saha, b_saha
    real(dl) :: He_rate_factor, He_rate_u, He_rate_u2
    real(dl) :: A_H, B_H, C_H, x_H_neutral, x_He_neutral, A_He, A_trip_term, BHe, CHe
    real(dl) :: denH, EHe, EPSt, ETrip, LHe, MHe, RupE, RupHeE, RupTripE
    logical :: he_active, he_corrections, tight_coupling, algebraic_Tm
    type(RecombinationData), pointer :: Recomb

    Recomb => this%Calc
    f = 0._dl

    x_H = y(1)
    x_He = y(2)
    he_active = Recomb%fHe > 0._dl .and. x_He >= RECFAST_x_He_freeze_threshold
    he_corrections = he_active .and. x_He <= 0.98d0
    x = x_H + Recomb%fHe*x_He
    ion_sum = 1.d0 + x + Recomb%fHe
    ainv = 1._dl + z
    inv_ainv = 1._dl/ainv
    ainv2 = ainv*ainv
    ainv3 = ainv2*ainv
    n = Recomb%NNow*ainv3
    n_He = Recomb%fHe*Recomb%NNow*ainv3
    Trad = Recomb%Tnow*ainv
    Trad3 = Trad*Trad*Trad
    Trad4 = Trad3*Trad
    Hz = ainv2/dtauda(Recomb%State, inv_ainv)/MPC_in_sec
    denH = Hz*ainv

    algebraic_Tm = Recomb%algebraic_Tm_active
    if (algebraic_Tm) then
        call AlgebraicMatterTemperature(Recomb%Tnow, Recomb%fHe, ainv, x, Hz, aTmat, tight_coupling)
    else
        aTmat = y(3)
    end if
    Tmat = ainv*aTmat
    inv_Tmat = 1._dl/Tmat
    cr_tmat = CR*Tmat
    cr_tmat_32 = cr_tmat*sqrt(cr_tmat)

    ! Get the radiative rates using PPQ fit, identical to Hummer's table
    theta = Tmat*1.d-4
    log_theta = log(theta)
    theta_d = exp(d_PPB*log_theta)
    cpd = c_PPB*theta_d
    Rdown = 1.d-19*a_PPB*exp(b_PPB*log_theta)/(1._dl + cpd)
    Rup = Rdown*cr_tmat_32*exp(-CDB*inv_Tmat)

    ! calculate He using a fit to a Verner & Ferland type formula
    sq_0 = sqrt(Tmat/T_0)
    sq_1 = sqrt(Tmat/T_1)
    one_plus_sq_0 = 1.d0 + sq_0
    one_plus_sq_1 = 1.d0 + sq_1
    log_one_plus_sq_0 = log(one_plus_sq_0)
    log_one_plus_sq_1 = log(one_plus_sq_1)
    ! typo here corrected by Wayne Hu and Savita Gahlaut
    Rdown_He = a_VF/sq_0*exp(-((1.d0 - b_VF)*log_one_plus_sq_0 &
        + (1.d0 + b_VF)*log_one_plus_sq_1))
    Rup_He = 4.d0*Rdown_He*cr_tmat_32*exp(-CDB_He*inv_Tmat)
    ! Avoid overflow (pointed out by Jacques Roland)
    if ((Bfact*inv_Tmat) > 680.d0) then
        He_Boltz = exp(680.d0)
    else
        He_Boltz = exp(Bfact*inv_Tmat)
    end if
    z_scale = this%Calc%Tnow/COBE_CMBTemp*ainv - 1

    ! now deal with H and its fudges
    if (.not. this%RECFAST_Hswitch) then
        K = CK/Hz
    else
        ! fit a double Gaussian correction function
        log_1pz = log(1.0d0 + z_scale)
        gauss_arg1 = (log_1pz - this%zGauss1)/this%wGauss1
        gauss_arg2 = (log_1pz - this%zGauss2)/this%wGauss2
        K = CK/Hz*(1.0d0 + this%AGauss1*exp(-gauss_arg1*gauss_arg1) &
            + this%AGauss2*exp(-gauss_arg2*gauss_arg2))
    end if

    ! add the HeI part, using same T_0 and T_1 values
    Rdown_trip = a_trip/sq_0*exp(-((1.d0 - b_trip)*log_one_plus_sq_0 &
        + (1.d0 + b_trip)*log_one_plus_sq_1))
    Rup_trip = Rdown_trip*exp(-h_P*c*L_He2St_ion/k_B*inv_Tmat)*cr_tmat_32*(4.d0/3.d0)
    ! last factor here is the statistical weight

    tauHe_s = 0._dl
    pHe_s = 1._dl
    K_He = CK_He/Hz
    AHcon = 0._dl
    AHcon_t = 0._dl
    CfHe_t = 0._dl
    CL_PSt = 0._dl
    EPSt = 0._dl
    He_rate_factor = 1._dl
    if (this%RECFAST_He_rate_correction .and. he_corrections .and. z_scale > RECFAST_He_rate_zmin &
        .and. z_scale < RECFAST_He_rate_zmax) then
        He_rate_u = (z_scale - RECFAST_He_rate_z0)/RECFAST_He_rate_width
        He_rate_u2 = He_rate_u*He_rate_u
        He_rate_factor = 1._dl + (RECFAST_He_rate_a0 + RECFAST_He_rate_a1*He_rate_u &
            + RECFAST_He_rate_a2*He_rate_u2)/(1._dl + RECFAST_He_rate_d2*He_rate_u2 &
            + RECFAST_He_rate_d4*He_rate_u2*He_rate_u2)
    end if

    ! Use Peebles coefficient for helium when He is frozen out or nearly fully ionized;
    ! otherwise apply the old RECFAST_Heswitch=6 helium corrections below.
    if (he_corrections) then
        ! Singlet 2^1P-1^1S Sobolev escape probability.
        tauHe_s = A2P_s*CK_He*3.d0*n_He*(1.d0 - x_He)/Hz
        pHe_s = EscapeProbability(tauHe_s)
        K_He = 1.d0/(A2P_s*pHe_s*3.d0*n_He*(1.d0 - x_He))
        if (x_H < 0.9999999d0) then
            ! AL changed July 08 to get smoother Helium

            ! H continuum opacity in the HeI singlet channel, using the fitting
            ! formula suggested by Kholupenko, Ivanchik & Varshalovich (2007).
            ! First get the Doppler width parameter.
            Doppler = 2.d0*k_B*Tmat/(m_H*not4*c*c)
            Doppler = c*L_He_2p*sqrt(Doppler)
            gamma_2Ps = 3.d0*A2P_s*Recomb%fHe*(1.d0 - x_He)*c*c
            gamma_2Ps = gamma_2Ps/(sqrt(const_pi)*sigma_He_2Ps*const_eightpi*Doppler*(1.d0 - x_H))
            gamma_2Ps = gamma_2Ps/((c*L_He_2p)**2)
            qb_s = this%RECFAST_fudge_He
            ! calculate AHcon, the value of A*p_(con,H) for H continuum opacity
            pgq_s = pb_s*gamma_2Ps**qb_s
            AHcon = A2P_s/(1.d0 + pgq_s)
            K_He = 1.d0/((A2P_s*pHe_s + AHcon)*3.d0*n_He*(1.d0 - x_He))
        end if

        ! Triplet recombination through 2^3P-1^1S, with optional H continuum
        ! opacity in the triplet channel when neutral hydrogen is available.
        tauHe_t = A2P_t*n_He*(1.d0 - x_He)*3.d0
        tauHe_t = tauHe_t/(const_eightpi*Hz*L_He_2Pt**3)
        pHe_t = EscapeProbability(tauHe_t)
        CL_PSt = h_P*c*(L_He_2Pt - L_He_2St)/k_B
        EPSt = exp(-CL_PSt*inv_Tmat)
        if (x_H > 0.99999d0) then
            CfHe_t = A2P_t*pHe_t*EPSt
            CfHe_t = CfHe_t/(Rup_trip + CfHe_t)
        else
            Doppler = 2.d0*k_B*Tmat/(m_H*not4*c*c)
            Doppler = c*L_He_2Pt*sqrt(Doppler)
            gamma_2Pt = 3.d0*A2P_t*Recomb%fHe*(1.d0 - x_He)*c*c
            gamma_2Pt = gamma_2Pt/(sqrt(const_pi)*sigma_He_2Pt*const_eightpi*Doppler*(1.d0 - x_H))
            gamma_2Pt = gamma_2Pt/((c*L_He_2Pt)**2)
            pgq_t = pb_t*gamma_2Pt**qb_t
            AHcon_t = A2P_t/(1.d0 + pgq_t)/3.d0
            CfHe_t = (A2P_t*pHe_t + AHcon_t)*EPSt
            CfHe_t = CfHe_t/(Rup_trip + CfHe_t)
        end if
    end if

    ! Full hydrogen rate, except during an explicitly selected Saha row.
    RupE = Rup*exp(-CL*inv_Tmat)
    A_H = x*x_H*n*Rdown - RupE*(1.d0 - x_H)
    if (full_hydrogen) then
        ! Bound the neutral fraction so a stiff overshoot (x_H > 1) cannot zero C_H.
        x_H_neutral = max(1.d0 - x_H, 0._dl)
        B_H = 1.d0 + K*Lambda*n*x_H_neutral
        C_H = 1.d0/Recomb%fu + K*Lambda*n*x_H_neutral/Recomb%fu + K*Rup*n*x_H_neutral
        f(1) = A_H*B_H/(denH*C_H)
    end if

    ! turn off the He once it is small
    if (.not. he_active) then
        f(2) = 0._dl
    else
        EHe = exp(-CL_He*inv_Tmat)
        RupHeE = Rup_He*EHe
        A_He = x*x_He*n*Rdown_He - RupHeE*(1.d0 - x_He)
        ! As for hydrogen, bound the neutral fraction so a stiff overshoot (x_He > 1)
        ! cannot zero or flip the sign of C_He.
        x_He_neutral = max(1.d0 - x_He, 0._dl)
        LHe = Lambda_He*n_He*x_He_neutral*He_Boltz
        MHe = (Lambda_He + Rup_He)*n_He*x_He_neutral*He_Boltz
        BHe = 1.d0 + K_He*LHe
        CHe = 1.d0 + K_He*MHe
        f(2) = A_He*BHe/(denH*CHe)

        if (he_corrections) then
            ETrip = exp(-h_P*c*L_He_2St/k_B*inv_Tmat)
            RupTripE = 3.d0*Rup_trip*ETrip
            A_trip_term = x*x_He*n*Rdown_trip - (1.d0 - x_He)*RupTripE
            f(2) = f(2) + A_trip_term*CfHe_t/denH
        end if
        f(2) = He_rate_factor*f(2)
    end if

    if (.not. full_hydrogen) then
        b_saha = Recomb%fHe*x_He
        R_saha = SahaRatio(Recomb, ainv, Trad, CB1)
        x_H_eq = SahaIonizationFraction(R_saha, b_saha, 1._dl)
        f(1) = SahaSlope(Recomb, ainv, R_saha, CB1, x_H_eq, b_saha, 1._dl, Recomb%fHe*f(2))
    end if

    if (algebraic_Tm) then
        ! y(3) is dormant until the thermal handoff; the rates use aTmat above.
        daTmat_dz = 0._dl
    else
        ! Original RECFAST formula is for dTmat/dz. Using Tmat=(1+z)*aTmat and Trad=(1+z)*Tnow gives:
        ! d(aTmat)/dz = [CT*Trad^4*x*(aTmat-Tnow)/(Hz*(1+x+fHe)) + aTmat]/(1+z).
        daTmat_dz = (CT*Trad4*x*(aTmat - Recomb%Tnow)/(Hz*ion_sum) + aTmat)*inv_ainv
    end if

    f(3) = daTmat_dz

    if (Ndim > 3) then
        if (algebraic_Tm) then
            f(4) = 0._dl
        else
            if (z < 1/Do21cm_minev - 1) then
                aTs = y(4)
                Tspin = ainv*aTs
                C10 = n*(kappa_HH_21cm(Tmat, .false.)*(1.d0 - x_H) + kappa_eH_21cm(Tmat, .false.)*x)
                dTspin_dz = 4*Tspin/(Hz*ainv)*((Tspin/Tmat - 1._dl)*C10 + Trad/T_21cm*(Tspin/Trad - 1._dl)*A10)
                dTspin_dz = dTspin_dz - f(1)*Tspin/(1.d0 - x_H)
                f(4) = (dTspin_dz - aTs)/ainv
            else
                f(4) = daTmat_dz
            end if
        end if
    end if

    end subroutine EvaluateRecfastODE

    subroutine ION(this, Ndim, z, y, f)
    class(TRecfast), target :: this
    integer Ndim
    real(dl) :: z
    real(dl) :: y(Ndim), f(Ndim)

    call EvaluateRecfastODE(this, Ndim, z, y, f, .not. this%Calc%hydrogen_saha_active)

    end subroutine ION

    function TRecfast_dDeltaxe_dtau(this, a, Delta_xe, Delta_nH, Delta_Tm, hdot, kvb, adotoa)
    ! d x_e/d tau assuming Helium all neutral and temperature perturbations negligible
    ! it is not accurate for x_e of order 1
    class(TRecfast) :: this
    real(dl) TRecfast_dDeltaxe_dtau
    real(dl), intent(in) :: a, Delta_xe, Delta_nH, Delta_Tm, hdot, kvb, adotoa
    real(dl) Delta_Tg
    real(dl) xedot, z, x, n, n_He, Trad, Tmat, x_H, Hz, C_r, dlnC_r
    real(dl) Rup, Rdown, K
    ! the Pequignot, Petitjean & Boisson fitting parameters for Hydrogen
    real(dl), parameter :: a_PPB = 4.309d0, b_PPB = -0.6166d0, c_PPB = 0.6703d0, d_PPB = 0.5300d0
    real(dl) Delta_alpha, Delta_beta, Delta_K, clh
    real(dl) xe

    associate(Calc => this%Calc)
        Delta_Tg = Delta_Tm
        call this%xe_Tm(a, xe, Tmat)
        x_H = min(1._dl, xe)

        z = 1/a - 1

        x = x_H

        n = Calc%NNow/a**3
        n_He = Calc%fHe*n
        Trad = Calc%Tnow/a
        clh = adotoa ! conformal time Hubble
        Hz = clh/a/MPC_in_sec ! normal time in seconds

        ! Get the radiative rates using PPQ fit, identical to Hummer's table

        Rdown = 1.d-19*a_PPB*(Tmat/1.d4)**b_PPB &
            /(1._dl + c_PPB*(Tmat/1.d4)**d_PPB) ! alpha
        Rup = Rdown*(CR*Tmat)**(1.5d0)*exp(-CDB/Tmat)

        K = CK/Hz ! Peebles coefficient K=lambda_a^3/8piH

        Rdown = Rdown*Calc%fu
        Rup = Rup*Calc%fu
        C_r = a*(1.d0 + K*Lambda*n*(1.d0 - x_H))/(1.d0 + K*(Lambda + Rup)*n*(1.d0 - x_H))*MPC_in_sec

        xedot = -(x*x_H*n*Rdown - Rup*(1.d0 - x_H)*exp(-CL/Tmat))*C_r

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
