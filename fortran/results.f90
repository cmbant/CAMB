! Modules used by cmbmain and other routines.

    !     Code for Anisotropies in the Microwave Background
    !     by Antony Lewis (http://cosmologist.info) and Anthony Challinor
    !     See readme.html for documentation.
    !
    !     Based on CMBFAST  by  Uros Seljak and Matias Zaldarriaga, itself based
    !     on Boltzmann code written by Edmund Bertschinger, Chung-Pei Ma and Paul Bode.
    !     Original CMBFAST copyright and disclaimer:
    !
    !     Copyright 1996 by Harvard-Smithsonian Center for Astrophysics and
    !     the Massachusetts Institute of Technology.  All rights reserved.
    !
    !     THIS SOFTWARE IS PROVIDED "AS IS", AND M.I.T. OR C.f.A. MAKE NO
    !     REPRESENTATIONS OR WARRANTIES, EXPRESS OR IMPLIED.
    !     By way of example, but not limitation,
    !     M.I.T. AND C.f.A MAKE NO REPRESENTATIONS OR WARRANTIES OF
    !     MERCHANTABILITY OR FITNESS FOR ANY PARTICULAR PURPOSE OR THAT
    !     THE USE OF THE LICENSED SOFTWARE OR DOCUMENTATION WILL NOT INFRINGE
    !     ANY THIRD PARTY PATENTS, COPYRIGHTS, TRADEMARKS OR OTHER RIGHTS.
    !
    !     portions of this software are based on the COSMICS package of
    !     E. Bertschinger.  See the LICENSE file of the COSMICS distribution
    !     for restrictions on the modification and distribution of this software.

    module results
    use precision
    use constants, only: const_pi, const_twopi
    use MiscUtils
    use RangeUtils
    use StringUtils
    use MathUtils
    use config
    use model
    use Interpolation
    !$ use omp_lib, only: omp_get_max_threads
    implicit none
    public

    type TBackgroundOutputs
        real(dl), allocatable :: H(:), DA(:), rs_by_D_v(:)
    end type TBackgroundOutputs

    integer, parameter :: derived_age = 1, derived_zstar = 2, derived_rstar = 3, derived_thetastar = 4, &
        derived_DAstar = 5, derived_zdrag = 6, derived_rdrag = 7, derived_kD = 8, derived_thetaD = 9, &
        derived_zEQ = 10, derived_keq = 11, derived_thetaEQ = 12, derived_theta_rs_EQ = 13
    integer, parameter :: nthermo_derived = 13
    real(dl), parameter :: lsample_scale_tol = 0.03_dl
    ! Limber switch for number counts with the next-order Limber approximation, in units of chi0/sigma_chi
    ! (first-order Limber uses 12; next order is 2-4 times more accurate at 6-8 than first order at 12)
    real(dl), parameter :: limber_next_order_switch = 7._dl
    ! Largest sigma_tau^3 max|S'''|/max|S| of the density source S of a window (1.4 for a Gaussian, 2.4 for a top hat
    ! with tanh edges, 6.6 for a Tukey window) for next-order Limber; sharper ones (e.g. with kinks) use first order
    real(dl), parameter :: limber_next_order_max_sharpness = 10._dl
    ! Next order only switches lower if the other terms of the source (mainly redshift distortions), which have no
    ! correction, are below this fraction of the density there: errors just above the switch are 1.4e-3 at 0.03
    real(dl), parameter :: limber_next_order_max_other = 0.025_dl
    ! Species with larger nu_masses (17 eV at the neutrino temperature) are matter by equality (grhom_early): warm dark matter
    real(dl), parameter :: nu_mass_early_matter = 1.e5_dl
    integer, parameter :: arr_omp_min_n = 128
    integer, parameter :: redshift_arr_omp_min_n = 256
    ! Fiducial r_s(zdrag)/D_M from inifiles/planck_2018.ini, matching the high-l template cosmology.
    real(dl), parameter :: planck2018_drag_angle = 0.010392206684501_dl
    ! Fiducial r_s(z_star)/D_A(z_star) (theta_star) for the same model
    real(dl), parameter :: planck2018_thetastar = 0.010410832045136_dl

    type lSamples
        integer :: nl = 0
        integer :: lmin = 2
        integer, allocatable :: l(:)
        ! When samples are added only for redshift windows (ResolveWindowBAO), the indices in l of the samples
        ! used for the CMB spectra (the multipoles there would be without the windows)
        integer, allocatable :: cmb_ix(:)
        logical :: use_spline_template = .true.
        real(dl) :: template_l_scale = 1._dl
    contains
    procedure :: Init => lSamples_init
    procedure :: IndexOf => lSamples_indexOf
    procedure :: CMBSamples => lSamples_CMBSamples
    procedure :: InterpolateClArr
    procedure :: InterpolateClArrTemplated
    end type lSamples

    logical, parameter :: dowinlens = .false. ! not used, test getting CMB lensing using visibility
    integer, parameter :: thermal_history_def_timesteps = 20000

    type TThermoHorner
        real(dl) :: cs2b(4), opacity(4), a(4), dopacity(4)
    end type TThermoHorner

    ! Rayleigh scattering (arXiv:1307.8148). The cross-section relative to Thomson is
    ! sum_p c_p (nu (1+z)/rayleigh_nu_eff)^p for p = 4, 6, ..., with nu the frequency observed today.
    ! Photon perturbations and opacities are expanded in powers p of nu/rayleigh_nu_ref. Series in frequency are
    ! arrays with index 0 for the frequency-independent term and index i for power p = 2i + 2.
    integer, parameter :: max_rayleigh_orders = 5
    real(dl), parameter :: rayleigh_nu_ref = 545._dl ! GHz (also used by the python module)
    real(dl), parameter :: rayleigh_nu_eff = 3.1017e6_dl ! GHz, sqrt(8/9) c R_A
    real(dl), parameter :: rayleigh_coeffs(max_rayleigh_orders) = [1._dl, 638._dl/243, 1299667._dl/236196, &
        1626820991._dl/153055008, 16276075281641._dl/826497043200._dl]
    ! Above this redshift hydrogen and helium are taken to have no neutral fraction: 1 - x_e is only round-off there
    real(dl), parameter :: rayleigh_max_z = 3000._dl

    type TRayleighThermo
        integer :: n = 0 ! number of powers of frequency, p = 4, 6, ..., 2n+2
        logical :: drag = .false. ! include in the drag on the baryons (and so in the drag epoch)
        real(dl) :: coeff(max_rayleigh_orders) = 0 ! opacity of power p is coeff*a^(-p)*B
        ! <(nu/rayleigh_nu_ref)^p> over the CMB photons, weighted as for temperature perturbations
        real(dl) :: moments(max_rayleigh_orders) = 0
        ! B = akthom/a^2*(neutral fraction) and derivatives with respect to the table index, and the optical depth
        ! to today from each power of frequency, with its derivative
        real(dl), dimension(:), allocatable :: B, dB, ddB, dddB
        real(dl), dimension(:, :), allocatable :: depth, ddepth
    end type TRayleighThermo

    type TThermoData
        logical :: HasThermoData = .false. ! Has it been computed yet for current parameters?
        ! Background thermal history, interpolated from precomputed tables
        integer :: nthermo ! Number of table steps
        ! baryon temperature, sound speed, ionization fractions, and opacity
        real(dl), dimension(:), allocatable :: tb, cs2, xe, dotmu
        ! e^(-tau) and derivatives
        real(dl), dimension(:), allocatable :: emmu, demmu, ddotmu, dddotmu, ddddotmu
        real(dl), dimension(:), allocatable :: ScaleFactor, adot, dadot
        real(dl), dimension(:), allocatable :: winlens, dwinlens
        type(TThermoHorner), dimension(:), allocatable :: thermo_horner
        real(dl) tauminn, dlntau
        real(dl) dlntau_inv ! 1/dlntau, to avoid division in the interpolation table lookups
        real(dl) :: tight_tau, actual_opt_depth
        real(dl) :: matter_verydom_tau
        ! Square of the comoving photon diffusion length, 1/k_D^2, with acoustic oscillations damped by exp(-(k/k_D)^2)
        real(dl), dimension(:), allocatable :: diffusion_length2
        real(dl) :: recombination_saha_tau
        ! sound horizon and recombination redshifts
        real(dl) :: r_drag0 = 0, z_star = 0, z_drag = 0  !!JH for updated BAO likelihood.
        real(dl), dimension(:), allocatable :: step_redshift, rhos_fac, drhos_fac
        real(dl) :: tau_start_redshiftwindows, tau_end_redshiftwindows
        logical :: has_lensing_windows = .false.
        real(dl) recombination_Tgas_tau
        type(TRayleighThermo), allocatable :: Rayleigh ! only allocated with Rayleigh scattering
        type(TCubicSpline) :: ScaleFactorAtTime
        ! Mapping between redshift and time
        real(dl), private, dimension(:), allocatable :: redshift_time, dredshift_time
        real(dl), private, dimension(:), allocatable :: arhos_fac, darhos_fac, ddarhos_fac
    contains
    procedure :: Init => Thermo_Init
    procedure :: OpacityToTime => Thermo_OpacityToTime
    procedure :: DiffusionToTime => Thermo_DiffusionToTime
    procedure :: Values => Thermo_values
    procedure :: ExpansionValues => Thermo_expansion_values
    procedure :: IonizationFunctionsAtTime
    procedure :: RayleighOpacities => Thermo_RayleighOpacities
    procedure :: RayleighSeries => Thermo_RayleighSeries
    procedure, private :: InitRayleigh => Thermo_InitRayleigh
    procedure, private :: DoWindowSpline
    procedure, private :: SetTimeSteps
    procedure, private :: SetTimeStepWindows
    end type TThermoData

    ! Sources
    type CalWins
        real(dl), allocatable :: awin_lens(:), dawin_lens(:)
    end type CalWins

    type LimberRec
        integer n1, n2 ! corresponding time step array indices
        real(dl), dimension(:), allocatable :: k
        real(dl), dimension(:), allocatable :: Source
        ! next-order Limber (number counts), if used: density term and its correction, for which
        ! P(k) [Dens DensCorr' + DensCorr Dens'] is subtracted from C_l for pairs of windows that both have it
        real(dl), dimension(:), allocatable :: Dens, DensCorr
    end type LimberRec

    type ClTransferData
        ! Cl transfer function variables
        ! values of q for integration over q to get C_ls
        type(lSamples) :: ls ! l that are computed
        integer :: NumSources
        ! Changes -scalars:  2 for just CMB, 3 for lensing
        ! - tensors: T and E and phi (for lensing), and T, E, B respectively

        type(TRanges) :: q
        real(dl), dimension(:, :, :), allocatable :: Delta_p_l_k
        ! Lensing potential to use for correlations with T, E and custom sources, if not the same as Delta_p_l_k(3, :, :)
        real(dl), dimension(:, :), allocatable :: Delta_lens_cmb

        ! The L index of the lowest L to use for Limber
        integer, dimension(:), allocatable :: Limber_l_min
        ! For each l, the set of k in each limber window
        ! indices LimberWindow(SourceNum,l)
        type(LimberRec), dimension(:, :), allocatable :: Limber_windows

        ! The maximum L needed for non-Limber
        integer max_index_nonlimber

        ! Flat scalar transfer functions of the Rayleigh templates, (2*templates, l, q) with T, E for each power
        real(dl), dimension(:, :, :), allocatable :: Delta_rayleigh

    end type ClTransferData

    type TCLdata
        type(ClTransferData) :: CTransScal, CTransTens, CTransVec

        real(dl), dimension(:, :), allocatable :: Cl_scalar, Cl_tensor, Cl_vector
        ! Indices are Cl_xxx( l , Cl_type)
        ! where Cl_type is one of the above constants

        real(dl), dimension(:, :, :), allocatable :: Cl_Scalar_Array
        ! Indices are Cl_xxx( l , field1,field2)
        ! where ordering of fields is T, E, \psi (CMB lensing potential), window_1, window_2...

        ! The following are set only if doing lensing
        integer :: lmax_lensed = 0 ! Only accurate to rather less than this
        real(dl), dimension(:, :), allocatable :: Cl_lensed
        ! Cl_lensed(l, Cl_type) are the interpolated Cls

        ! Spectra of the Rayleigh templates, (l, CT_Temp:CT_Cross, p, q) for field 1 of template p and field 2 of
        ! template q, where p, q = 0 is the primary and p = i is power 2i + 2 of the frequency
        real(dl), dimension(:, :, :, :), allocatable :: Cl_rayleigh
        ! The same for the lensed spectra, only calculated when requested (see lensing LensRayleighCls)
        real(dl), dimension(:, :, :, :), allocatable :: Cl_rayleigh_lensed
        ! and for tensors, including BB
        real(dl), dimension(:, :, :, :), allocatable :: Cl_rayleigh_tensor
    contains
    procedure :: InitCls => TCLdata_InitCls
    procedure :: FreeCls => TCLdata_FreeCls
    procedure :: output_cl_files => TCLdata_output_cl_files
    procedure :: output_lens_pot_files => TCLdata_output_lens_pot_files
    procedure :: NormalizeClsAtL => TCLdata_NormalizeClsAtL
    procedure :: output_veccl_files => TCLdata_output_veccl_files
    end type TCLdata

    type TTimeSources
        ! values of q to evolve the propagation equations to compute the sources
        type(TRanges) :: Evolve_q
        real(dl), dimension(:, :, :), allocatable :: LinearSrc ! Sources and second derivs
        ! LinearSrc indices  ( k_index, source_index, time_step_index )
        integer SourceNum, NonCustomSourceNum
        ! SourceNum is total number sources (2 or 3 for scalars, 3 for tensors).
        ! Sources of the Rayleigh templates, (k_index, 2*templates, time_step_index) with T, E for each power
        real(dl), dimension(:, :, :), allocatable :: RayleighSrc
    end type TTimeSources

    type, extends(TCAMBdata) :: CAMBdata

        type(CAMBParams) :: CP

        real(dl) ThermoDerivedParams(nthermo_derived)

        logical flat, closed

        !     grhocrit = kappa*a^2*rho_crit(0)
        !     grhornomass = grhor*number of massless neutrino species
        !     taurst,taurend - time at start/end of recombination
        !     dtaurec - dtau during recombination
        !     adotrad - a(tau) in radiation era
        real(dl) grhocrit, grhog, grhor, grhob, grhoc, grhov, grhornomass, grhok
        real(dl) taurst, dtaurec, taurend, tau_maxvis, adotrad

        real(dl) Omega_de
        real(dl) curv, curvature_radius, Ksign ! curvature_radius = 1/sqrt(|curv|), Ksign = 1,0 or -1
        real(dl) tau0, DMt0 ! time today and comoving angular diameter distance to the big bang
        real(dl) scale ! peak position scaling relative to fiducial (Planck). e.g. for scaling lSamp%l sampling.
        real(dl) curv_flat_DM_ratio ! Ratio DMt0s/this%tau0, measures impact of curvature on geometry

        real(dl) akthom ! sigma_T * (number density of protons now)
        real(dl) fHe ! n_He_tot / n_H_tot
        real(dl) Nnow
        real(dl) z_eq ! defined assuming all neutrinos massless, except for any included in grhom_early
        ! as grhob + grhoc, plus massive species that are cold well before matter-radiation equality
        real(dl) grhom_early
        ! Neutrinos
        real(dl) grhormass(max_nu)
        ! nu_masses = m_nu*c**2/(k_B*T_nu0)
        real(dl) nu_masses(max_nu)
        integer :: num_transfer_redshifts = 1
        real(dl), allocatable :: transfer_redshifts(:)
        integer :: PK_redshifts_index(max_transfer_redshifts)

        ! C_L/PK not computed; initial power spectrum data, instead get Delta_q_l array
        logical :: OnlyTransfer = .false.
        ! If true, sigma_8 is not calculated either]]
        logical :: HasScalarTimeSources = .false. ! No power spectra, only time transfer functions

        logical :: get_growth_sigma8 = .true.
        ! gets sigma_vdelta, like sigma8 but using velocity-density cross power,
        ! in late LCDM f*sigma8 = sigma_vdelta^2/sigma8

        logical :: needs_good_pk_sampling = .false. ! not currently used

        logical :: call_again = .false.
        ! if being called again with same parameters to get different thing

        logical :: resolve_all_transfer_k = .false.
        ! CMB transfer functions finely sampled at all k where they are calculated, not just those needed for the C_l

        real(dl) :: reion_tau_start, reion_tau_complete
        integer :: reion_n_steps

        type(TNuPerturbations) :: NuPerturbations

        type(TBackgroundOutputs) :: BackgroundOutputs

        ! Time steps for sampling sources
        type(TRanges) :: TimeSteps
        ! Background interpolation tables for thermal history etc.
        type(TThermoData) :: ThermoData

        real(dl), allocatable :: transfer_times(:)

        ! Longest time step that resolves the variation of the dark energy, see DarkEnergyTimeStep
        real(dl) :: dark_energy_time_step = 0._dl

        ! Matter transfer data
        type(MatterTransferData) :: MT

        ! Matter power spectrum for default variable (used for non-linear corrections)
        type(MatterPowerData), allocatable :: CAMB_PK

        type(TCLdata) :: CLdata

        integer :: num_redshiftwindows = 0
        integer :: num_extra_redshiftwindows = 0
        ! number of density-only sources kept (after the others) for next-order Limber
        integer :: num_limber_dens_sources = 0
        type(TRedWin), allocatable :: Redshift_W(:)
        real(dl), dimension(:), allocatable :: optical_depths_for21cm

        type(TTimeSources), allocatable :: ScalarTimeSources
        integer :: Scalar_C_last = C_PhiE

    contains
    procedure :: DeltaTime => CAMBdata_DeltaTime
    procedure :: DeltaTimeArr => CAMBdata_DeltaTimeArr
    procedure :: TimeOfz => CAMBdata_TimeOfz
    procedure :: TimeOfzArr => CAMBdata_TimeOfzArr
    procedure :: DeltaPhysicalTimeGyr => CAMBdata_DeltaPhysicalTimeGyr
    procedure :: DeltaPhysicalTimeGyrArr => CAMBdata_DeltaPhysicalTimeGyrArr
    procedure :: AngularDiameterDistance => CAMBdata_AngularDiameterDistance
    procedure :: AngularDiameterDistanceArr => CAMBdata_AngularDiameterDistanceArr
    procedure :: AngularDiameterDistance2 => CAMBdata_AngularDiameterDistance2
    procedure :: AngularDiameterDistance2Arr => CAMBdata_AngularDiameterDistance2Arr
    procedure :: LuminosityDistance => CAMBdata_LuminosityDistance
    procedure :: ComovingRadialDistance => CAMBdata_ComovingRadialDistance
    procedure :: ComovingRadialDistanceArr => CAMBdata_ComovingRadialDistanceArr
    procedure :: GetBackgroundDensities => CAMBdata_GetBackgroundDensities
    procedure :: Hofz => CAMBdata_Hofz
    procedure :: HofzArr => CAMBdata_HofzArr
    procedure :: sound_horizon => CAMBdata_sound_horizon
    procedure :: sound_horizon_zArr => CAMBdata_sound_horizon_zArr
    procedure :: RedshiftAtTimeArr => CAMBdata_RedshiftAtTimeArr
    procedure :: BAO_D_v => CAMBdata_BAO_D_v
    procedure :: CosmomcTheta => CAMBdata_CosmomcTheta
    procedure :: get_lmax_lensed => CAMBdata_get_lmax_lensed
    procedure :: get_zstar => CAMBdata_get_zstar
    procedure :: lensing_template_l_scale => CAMBdata_lensing_template_l_scale
    procedure :: DarkEnergyStressEnergy => CAMBdata_DarkEnergyStressEnergy
    procedure :: SetParams => CAMBdata_SetParams
    procedure :: Free => CAMBdata_Free
    procedure :: grho_no_de
    procedure :: GetReionizationOptDepth
    procedure :: rofChi
    procedure :: cosfunc
    procedure :: tanfunc
    procedure :: invsinfunc
    procedure :: GetComputedPKRedshifts
    procedure :: binary_search
    procedure, nopass :: PythonClass => CAMBdata_PythonClass
    procedure, nopass :: SelfPointer => CAMBdata_SelfPointer
#if defined(__GFORTRAN__) && (( __GNUC__ < 15 ) || ( __GNUC__ == 15 && __GNUC_MINOR__ < 2 ))
    final :: CAMBdata_final ! Workaround for gfortran bug https://gcc.gnu.org/bugzilla/show_bug.cgi?id=120637
#endif
    end type CAMBdata

    ! What Thermo_Init sets, so that it can be put back after using a different start time
    type TThermoState
        type(TThermoData) :: ThermoData
        type(TRanges) :: TimeSteps
        type(TBackgroundOutputs) :: BackgroundOutputs
        type(TRedWin), allocatable :: Redshift_W(:)
        real(dl), allocatable :: optical_depths_for21cm(:)
        real(dl) :: ThermoDerivedParams(nthermo_derived)
        real(dl) :: taurst, dtaurec, taurend, tau_maxvis, reion_tau_start, reion_tau_complete, scale
        integer :: reion_n_steps
    contains
    procedure :: Save => TThermoState_Save
    procedure :: Restore => TThermoState_Restore
    end type TThermoState

    interface
    function state_function(obj, a)
    use precision
    import CAMBdata
    class(CAMBdata) :: obj
    real(dl), intent(in) :: a
    real(dl) :: state_function
    end function state_function
    end interface

    procedure(state_function), private :: dtauda

    ! Small helpers used in the interpolation table lookups; private so they can be inlined
    private :: Thermo_table_index, cubic_horner
    private :: CheckSupportedParams, DarkEnergyTimeStep

    contains

    function CAMBdata_PythonClass()
    character(len=:), allocatable :: CAMBdata_PythonClass
    CAMBdata_PythonClass = 'CAMBdata'

    end function CAMBdata_PythonClass

    subroutine CAMBdata_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(CAMBdata), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine CAMBdata_SelfPointer

    subroutine CAMBdata_SetParams(this, P, error, DoReion, call_again, background_only)
    ! Initialize background variables; does not yet calculate thermal history
    use constants
    class(CAMBdata), target :: this
    type(CAMBParams), intent(in) :: P
    real(dl) fractional_number, conv
    integer, optional :: error ! Zero if OK
    logical, optional :: DoReion
    logical, optional :: call_again, background_only
    logical WantReion, calling_again
    integer nu_i, actual_massless
    real(dl) nu_massless_degeneracy, neff_i, eta_k, h2, nu_perturb_accuracy, max_nu_mass
    real(dl), parameter :: massive_nu_transfer_q_boost_mass = 600._dl
    real(dl), parameter :: massive_nu_transfer_q_5point_mass = 4300._dl
    real(dl) zpeak, sigma_z, zpeakstart, zpeakend
    type(TRedWin), pointer :: Win
    logical back_only
    ! Constants in SI units

    global_error_flag = 0

    if ((P%WantTensors .or. P%WantVectors) .and. P%WantTransfer .and. .not. P%WantScalars) then
        call GlobalError('Cannot generate tensor C_l and transfer without scalar C_l', error_unsupported_params)
    end if

    if (.not. allocated(P%DarkEnergy)) then
        call GlobalError('DarkEnergy not set', error_darkenergy)
    end if
    if (.not. allocated(P%Reion)) call GlobalError('Reion not set', error_reionization)
    if (.not. allocated(P%Recomb)) call GlobalError('Recomb not set', error_recombination)
    if (P%NonLinear /= NonLinear_none .and. .not. allocated(P%NonLinearModel) .and. &
        .not. DefaultFalse(background_only)) call GlobalError('NonLinearModel not set', error_nonlinear)

    if (.not. DefaultFalse(background_only)) call CheckSupportedParams(P)

    if (present(error)) error = global_error_flag
    if (global_error_flag /= 0) return

    WantReion = DefaultTrue(DoReion)
    calling_again = DefaultFalse(call_again)
    back_only = DefaultFalse(background_only)

    if (calling_again) then
        this%CP%WantDerivedParameters = .false.
        this%CP%Accuracy = P%Accuracy
        this%CP%Transfer%high_precision = P%Transfer%high_precision
        this%CP%Reion%Reionization = P%Reion%Reionization
        this%CP%WantTransfer = P%WantTransfer
        this%CP%WantScalars = P%WantScalars
        this%CP%WantTensors = P%WantTensors
        this%CP%WantVectors = P%WantVectors
        this%CP%WantCls = P%WantCls
    else
        this%CP = P
        this%CP%Max_eta_k = max(this%CP%Max_eta_k, this%CP%Max_eta_k_tensor)
    end if

    if (P%WantTransfer .and. .not. back_only) then
        this%CP%WantScalars = .true.
        if (.not. P%WantCls) then
            ! High-precision P(k) needs accurate polarization (~3e-4 effect at k~0.1/Mpc)
            if (.not. P%Transfer%high_precision) this%CP%Accuracy%AccuratePolarization = .false.
        end if
    end if

    if (.not. calling_again) then
        this%ThermoData%HasThermoData = .false.
        this%ThermoDerivedParams = 0
        if (allocated(this%BackgroundOutputs%H)) deallocate(this%BackgroundOutputs%H, &
            this%BackgroundOutputs%DA, this%BackgroundOutputs%rs_by_D_v)
        ! (lensing_template_l_scale uses z_star when set by the thermal history for these parameters)
        this%ThermoData%z_star = 0
        if (this%CP%Num_Nu_massive /= sum(this%CP%Nu_mass_numbers(1:this%CP%Nu_mass_eigenstates))) then
            if (sum(this%CP%Nu_mass_numbers(1:this%CP%Nu_mass_eigenstates)) /= 0) &
                call GlobalError('Num_Nu_Massive is not sum of Nu_mass_numbers', error_unsupported_params)
        end if
10      if (this%CP%omnuh2 < 1.e-7_dl) this%CP%omnuh2 = 0
        if (this%CP%omnuh2 == 0 .and. this%CP%Num_Nu_massive /= 0) then
            if (this%CP%share_delta_neff) then
                this%CP%Num_Nu_massless = this%CP%Num_Nu_massless + this%CP%Num_Nu_massive
            else
                this%CP%Num_Nu_massless = this%CP%Num_Nu_massless &
                    + sum(this%CP%Nu_mass_degeneracies(1:this%CP%Nu_mass_eigenstates))
            end if
            this%CP%Num_Nu_massive = 0
            this%CP%Nu_mass_numbers = 0
        end if

        nu_massless_degeneracy = this%CP%Num_Nu_massless ! N_eff for massless neutrinos
        if (this%CP%Num_Nu_massive > 0) then
            if (this%CP%Nu_mass_eigenstates == 0) &
                call GlobalError('Have Num_nu_massive>0 but no nu_mass_eigenstates', error_unsupported_params)
            if (this%CP%Nu_mass_eigenstates == 1 .and. this%CP%Nu_mass_numbers(1) == 0) &
                this%CP%Nu_mass_numbers(1) = this%CP%Num_Nu_massive
            if (all(this%CP%Nu_mass_numbers(1:this%CP%Nu_mass_eigenstates) == 0)) &
                this%CP%Nu_mass_numbers = 1 ! just assume one for all
            if (this%CP%share_delta_neff) then
                ! default case of equal heating of all neutrinos
                fractional_number = this%CP%Num_Nu_massless + this%CP%Num_Nu_massive
                actual_massless = int(this%CP%Num_Nu_massless + 1e-6_dl)
                neff_i = fractional_number/(actual_massless + this%CP%Num_Nu_massive)
                nu_massless_degeneracy = neff_i*actual_massless
                this%CP%Nu_mass_degeneracies(1:this%CP%Nu_mass_eigenstates) = &
                    this%CP%Nu_mass_numbers(1:this%CP%Nu_mass_eigenstates)*neff_i
            end if
            if (abs(sum(this%CP%Nu_mass_fractions(1:this%CP%Nu_mass_eigenstates)) - 1) > 1e-4) &
                call GlobalError('Nu_mass_fractions do not add up to 1', error_unsupported_params)
        else
            this%CP%Nu_mass_eigenstates = 0
        end if

        if (global_error_flag /= 0) then
            if (present(error)) error = global_error_flag
            return
        end if

        call this%ThermoData%ScaleFactorAtTime%Clear()

        this%flat = (abs(this%CP%omk) <= OmegaKFlat)
        this%closed = this%CP%omk < -OmegaKFlat

        if (this%flat) then
            this%curv = 0
            this%Ksign = 0
            this%curvature_radius = 1._dl ! so we can use tau/curvature_radius, etc, where r's cancel
        else
            this%curv = -this%CP%omk/((c/1000)/this%CP%H0)**2
            this%Ksign = sign(1._dl, this%curv)
            this%curvature_radius = 1._dl/sqrt(abs(this%curv))
        end if
        !  grho gives the contribution to the expansion rate from: (g) photons,
        !  (r) one flavor of relativistic neutrino (2 degrees of freedom),
        !  (m) nonrelativistic matter (for Omega=1).  grho is actually
        !  8*pi*G*rho/c^2 at a=1, with units of Mpc**(-2).
        !  a = tau(Mpc)*adotrad, with a = 1 today, assuming 3 neutrinos.
        !  (Used only to set the initial conformal time.)

        ! H0 is in km/s/Mpc

        this%grhocrit = 3*this%CP%H0**2/c**2*1000**2 ! 3*h0^2/c^2 (=8*pi*G*rho_crit/c^2)

        this%grhog = kappa/c**2*4*sigma_boltz/c**3*this%CP%TCMB**4*Mpc**2 ! 8*pi*G/c^2*4*sigma_B/c^3 T^4
        ! grhog = 1.4952d-13*tcmb**4
        this%grhor = 7._dl/8*(4._dl/11)**(4._dl/3)*this%grhog ! 7/8*(4/11)^(4/3)*grhog (per neutrino species)
        ! grhor = 3.3957d-14*tcmb**4

        ! correction for fractional number of neutrinos, e.g. 3.04 to give slightly higher T_nu hence rhor
        ! for massive Nu_mass_degeneracies parameters account for heating from grhor

        this%grhornomass = this%grhor*nu_massless_degeneracy
        this%grhormass = 0
        do nu_i = 1, this%CP%Nu_mass_eigenstates
            this%grhormass(nu_i) = this%grhor*this%CP%Nu_mass_degeneracies(nu_i)
        end do
        h2 = (this%CP%H0/100)**2
        this%grhoc = this%grhocrit*this%CP%omch2/h2
        this%grhob = this%grhocrit*this%CP%ombh2/h2
        this%grhok = this%grhocrit*this%CP%omk
        this%Omega_de = 1 - (this%CP%omch2 + this%CP%ombh2 + this%CP%omnuh2)/h2 - this%CP%omk &
            - (this%grhornomass + this%grhog)/this%grhocrit
        this%grhov = this%grhocrit*this%Omega_de

        ! adotrad gives da/dtau in the asymptotic radiation-dominated era:
        this%adotrad = sqrt((this%grhog + this%grhornomass + sum(this%grhormass(1:this%CP%Nu_mass_eigenstates)))/3)

        this%Nnow = this%CP%ombh2/h2*(1 - this%CP%Yhe)*this%grhocrit*c**2/kappa/m_H/Mpc**2

        this%akthom = sigma_thomson*this%Nnow*Mpc
        ! sigma_T * (number density of protons now)

        this%fHe = this%CP%Yhe/(mass_ratio_He_H*(1.d0 - this%CP%Yhe)) ! n_He_tot / n_H_tot

        this%grhom_early = this%grhob + this%grhoc
        if (this%CP%omnuh2 /= 0) then
            ! nu_masses = m_nu(i)*c**2/(k_B*T_nu0)
            do nu_i = 1, this%CP%Nu_mass_eigenstates
                this%nu_masses(nu_i) = ThermalNuBackground%find_nu_mass_for_rho( &
                    this%CP%omnuh2/h2*this%CP%Nu_mass_fractions(nu_i) &
                    *this%grhocrit/this%grhormass(nu_i))
            end do
            if (all(this%nu_masses(1:this%CP%Nu_mass_eigenstates) == 0)) then
                ! All density accounted for by massless, so just use massless
                this%CP%omnuh2 = 0
                goto 10
            end if
            ! Just prevent divide by zero
            this%nu_masses(1:this%CP%Nu_mass_eigenstates) = max(this%nu_masses(1:this%CP%Nu_mass_eigenstates), 1e-3_dl)
            do nu_i = 1, this%CP%Nu_mass_eigenstates
                if (this%nu_masses(nu_i) > nu_mass_early_matter) this%grhom_early = this%grhom_early &
                    + this%CP%omnuh2/h2*this%CP%Nu_mass_fractions(nu_i)*this%grhocrit
            end do
            nu_perturb_accuracy = P%Accuracy%AccuracyBoost*P%Accuracy%neutrino_q_boost
            if (AccuracyTarget > 0) then
                ! Use 4 q points once massive neutrinos are nonrelativistic through the transfer range.
                ! The heaviest transfer cases need the 5-point rule.
                max_nu_mass = maxval(this%nu_masses(1:this%CP%Nu_mass_eigenstates))
                if (max_nu_mass > massive_nu_transfer_q_5point_mass) then
                    nu_perturb_accuracy = max(nu_perturb_accuracy, 2.001_dl)
                else if (max_nu_mass > massive_nu_transfer_q_boost_mass) then
                    nu_perturb_accuracy = max(nu_perturb_accuracy, 1.001_dl)
                end if
            end if
            call this%NuPerturbations%Init(nu_perturb_accuracy)
        else
            this%nu_masses = 0
        end if
        this%z_eq = this%grhom_early/(this%grhog + this%grhornomass &
            + sum(this%grhormass(1:this%CP%Nu_mass_eigenstates), mask=this%nu_masses(1:this%CP%Nu_mass_eigenstates) &
            <= nu_mass_early_matter)) - 1
        call this%CP%DarkEnergy%Init(this)
        if (global_error_flag == 0) this%dark_energy_time_step = DarkEnergyTimeStep(this)
        if (global_error_flag == 0) this%tau0 = this%TimeOfz(0._dl)
        if (global_error_flag == 0) then
            this%DMt0 = this%curvature_radius*this%rofChi(this%tau0/this%curvature_radius)
            this%scale = 1._dl ! set to actual measure of peak scale relative to fiducial later.
            this%curv_flat_DM_ratio = this%DMt0/this%tau0
            if (this%closed .and. this%tau0/this%curvature_radius > 3.14) then
                call GlobalError('chi >= pi in closed model not supported', error_unsupported_params)
            end if
            if (WantReion) call this%CP%Reion%Init(this)
            if (this%CP%NonLinear /= NonLinear_none .and. .not. back_only) &
                call this%CP%NonLinearModel%Init(this)
        end if
    end if
    if (allocated(this%CP%SourceWindows) .and. .not. back_only) then
        if (.not. (this%CP%WantScalars .and. this%CP%WantCls)) then
            ! Redshift_W is only allocated (below) when C_l are wanted
            this%num_redshiftwindows = 0
        else
            this%num_redshiftwindows = size(this%CP%SourceWindows)
        end if
    else
        this%num_redshiftwindows = 0
        this%CP%SourceTerms%limber_windows = .false.
    end if

    this%num_extra_redshiftwindows = 0
    this%num_limber_dens_sources = 0
    if (this%CP%WantScalars .and. this%CP%WantCls .and. this%num_redshiftwindows > 0) then
        eta_k = this%CP%Max_eta_k
        if (allocated(this%Redshift_W)) deallocate(this%Redshift_W)
        allocate(this%Redshift_W(this%num_redshiftwindows))
        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(zpeak, sigma_z, zpeakstart, zpeakend, nu_i, Win)
        do nu_i = 1, this%num_redshiftwindows
            Win => this%Redshift_W(nu_i)
            Win%Window => this%CP%SourceWindows(nu_i)%Window
            Win%kind = Win%Window%source_type
            call Win%Window%GetScales(zpeak, sigma_z, zpeakstart, zpeakend)
            if (FeedbackLevel > 1) then
                write(*, *) FormatString('Window scales: %d peak: %f, sigma: %f, start:%f, end %f', &
                    nu_i, zpeak, sigma_z, zpeakstart, zpeakend)
            end if
            Win%Redshift = zpeak
            Win%tau = this%TimeOfz(zpeak, tol=1e-4_dl)
            Win%sigma_tau = sigma_z*dtauda(this, 1/(1 + zpeak))/(1 + zpeak)**2
            Win%tau_peakstart = this%TimeOfz(zpeakstart, tol=1e-4_dl)
            Win%tau_peakend = this%TimeOfz(max(0._dl, zpeakend), tol=1e-4_dl)
            Win%chi0 = this%tau0 - Win%tau
            Win%chimin = min(Win%chi0, this%tau0 - this%TimeOfz(max(0.05_dl, zpeakend), tol=1e-4_dl))
            !$OMP CRITICAL
            this%CP%Max_eta_k = max(this%CP%Max_eta_k, this%tau0*WindowKmaxForL(Win, this%CP, this%CP%Max_l))
            ! Magnification has a lensing kernel, so needs the k range of a lensing window
            if (AccuracyTarget > 0 .and. Win%kind == window_counts .and. this%CP%SourceTerms%counts_lensing) &
                this%CP%Max_eta_k = max(this%CP%Max_eta_k, this%tau0*this%CP%Accuracy%AccuracyBoost* &
                this%CP%Accuracy%KmaxBoost*18*this%CP%Max_l/Win%chi0)
            ! k used without Limber below the switch (more than the above for lensing at low Max_l)
            this%CP%Max_eta_k = max(this%CP%Max_eta_k, this%tau0*WindowKmaxNonLimber(Win, this%CP, &
                min(this%CP%Max_l, Win_Limber_ell(Win, this%CP, this%CP%Max_l))))
            if (Win%Window%source_type == window_21cm) this%CP%Do21cm = .true.
            !$OMP END CRITICAL
        end do
        ! (assigned in order, so that saved time sources match a later calculation with the same windows)
        do nu_i = 1, this%num_redshiftwindows
            if (this%Redshift_W(nu_i)%Window%source_type == window_counts .and. P%SourceTerms%counts_lensing) then
                this%num_extra_redshiftwindows = this%num_extra_redshiftwindows + 1
                this%Redshift_W(nu_i)%mag_index = this%num_extra_redshiftwindows
            end if
            if (Win_NextOrderLimber(this%Redshift_W(nu_i), this%CP)) then
                this%num_limber_dens_sources = this%num_limber_dens_sources + 1
                this%Redshift_W(nu_i)%limber_dens_index = this%num_limber_dens_sources
            end if
        end do
        if (eta_k /= this%CP%Max_eta_k .and. FeedbackLevel > 0) &
            write(*, *) 'source max_eta_k: ', this%CP%Max_eta_k, 'kmax = ', this%CP%Max_eta_k/this%tau0
    end if

    if ((this%CP%NonLinear == NonLinear_Lens .or. this%CP%NonLinear == NonLinear_both) .and. &
        this%CP%WantCls .and. this%CP%WantScalars .and. this%CP%Max_eta_k/this%tau0 > this%CP%Transfer%kmax) then
        this%CP%Transfer%kmax = this%CP%Max_eta_k/this%tau0
        if (FeedbackLevel > 0) write(*, *) 'kmax changed to ', this%CP%Transfer%kmax
    end if

    if (P%WantTransfer .and. .not. back_only) then
        call this%GetComputedPKRedshifts(this%CP, this%CP%Max_eta_k)
    end if

    if (global_error_flag /= 0) then
        if (present(error)) error = global_error_flag
        return
    end if

    if (present(error)) then
        error = 0
    else if (FeedbackLevel > 0 .and. .not. calling_again) then
        write(*, '("Om_b h^2             = ",f9.6)') P%ombh2
        write(*, '("Om_c h^2             = ",f9.6)') P%omch2
        write(*, '("Om_nu h^2            = ",f9.6)') P%omnuh2
        write(*, '("Om_darkenergy        = ",f9.6)') this%Omega_de
        write(*, '("Om_K                 = ",f9.6)') P%omk
        write(*, '("Om_m (inc Om_u)      = ",f9.6)') (P%ombh2 + P%omch2 + P%omnuh2)/h2
        write(*, '("100 theta (CosmoMC)  = ",f9.6)') 100*this%CosmomcTheta()
        if (this%CP%Num_Nu_massive > 0) then
            write(*, '("N_eff (total)        = ",f9.6)') nu_massless_degeneracy + &
                sum(this%CP%Nu_mass_degeneracies(1:this%CP%Nu_mass_eigenstates))
            do nu_i = 1, this%CP%Nu_mass_eigenstates
                conv = k_B*(8*this%grhor/this%grhog/7)**0.25*this%CP%TCMB/eV* &
                    (this%CP%Nu_mass_degeneracies(nu_i)/this%CP%Nu_mass_numbers(nu_i))**0.25 ! approx 1.68e-4
                write(*, '(I2, " nu, g=",f9.6," m_nu*c^2/k_B/T_nu0= ",f0.2," (m_nu= ",f9.3," eV)")') &
                    this%CP%Nu_mass_numbers(nu_i), this%CP%Nu_mass_degeneracies(nu_i), &
                    this%nu_masses(nu_i), conv*this%nu_masses(nu_i)
            end do
        end if
    end if

    end subroutine CAMBdata_SetParams

    function DarkEnergyTimeStep(this) result(step)
    ! Longest conformal time step (Mpc) that resolves the variation of the dark energy, or zero if not known. For a
    ! tabulated w(a) this is the shortest over the table of a step in log(a) with
    !   Omega_de(a)*abs(w'')*dlna**2 = max_change
    ! where w'' is the second derivative with respect to log(a), about A/s**2 for a feature of amplitude A and width s.
    class(CAMBdata) :: this
    real(dl) step
    real(dl), parameter :: max_change = 0.02_dl, tiny_change = 1.e-10_dl
    real(dl) a, dtau_da, omega_de, dlna
    integer i

    step = 0
    if (.not. this%CP%DarkEnergy%SmoothEvolution()) return
    step = huge(1._dl)
    select type (DE => this%CP%DarkEnergy)
    class is (TDarkEnergyEqnOfState)
        if (.not. DE%use_tabulated_w) return
        associate(w => DE%equation_of_state)
            do i = 1, w%n
                a = exp(w%X(i))
                dtau_da = dtauda(this, a)
                omega_de = abs(this%grhov*DE%grho_de(a)*dtau_da**2/3) ! (can be negative in flat models)
                dlna = sqrt(max_change/max(omega_de*abs(w%ddF(i)), tiny_change))
                ! w' is discontinuous at the start of the table, as w is constant before
                if (i == 1) dlna = min(dlna, max_change/max(omega_de*abs(w%Derivative(w%X(1))), tiny_change))
                step = min(step, dlna*a*dtau_da)
            end do
        end associate
    end select

    end function DarkEnergyTimeStep

    subroutine CheckSupportedParams(P)
    ! Settings that are not supported by the perturbation code (rather than stopping there)
    type(CAMBParams), intent(in) :: P
    integer i, num_windows
    logical non_flat, has_sources, single_21cm

    if (P%WantTransfer) then
        if (any(P%Transfer%PK_redshifts(1:P%Transfer%PK_num_redshifts) < 0)) &
            call GlobalError('Matter power redshifts must be non-negative', error_unsupported_params)
        associate(z => P%Transfer%PK_redshifts, n => P%Transfer%PK_num_redshifts)
            ! (with some tolerance as the results are interpolated in time)
            if (any(z(1:n - 1) - z(2:n) <= 1.e-8_dl*(1 + z(2:n)))) &
                call GlobalError('Matter power redshifts must be in decreasing order and not repeated', &
                error_unsupported_params)
        end associate
    end if
    if (P%Scalar_initial_condition == 0 .and. (P%WantScalars .or. P%WantTransfer)) then
        ! initial_vector, needs all initial_nummodes = 5 amplitudes
        if (allocated(P%InitialConditionVector)) then
            i = size(P%InitialConditionVector)
        else
            i = 0
        end if
        if (i < 5) then
            call GlobalError('initial_vector needs InitialConditionVector with 5 amplitudes', error_unsupported_params)
        else if (P%InitialConditionVector(2) /= 0 .and. P%omch2 == 0) then
            call GlobalError('CDM isocurvature needs non-zero omch2', error_unsupported_params)
        end if
    end if
    if (P%Scalar_initial_condition == 2 .and. P%omch2 == 0 .and. (P%WantScalars .or. P%WantTransfer)) &
        call GlobalError('initial_iso_CDM needs non-zero omch2', error_unsupported_params)
    if (P%SourceTerms%line_reionization .and. P%WantScalars) then
        num_windows = 0
        if (P%WantCls .and. allocated(P%SourceWindows)) num_windows = size(P%SourceWindows)
        single_21cm = .false.
        if (num_windows == 1) single_21cm = P%SourceWindows(1)%Window%source_type == window_21cm
        if ((num_windows > 0 .or. P%Do21cm) .and. .not. single_21cm) &
            call GlobalError('line_reionization requires a single source window, of type 21cm', &
            error_unsupported_params)
    end if
    if (P%Rayleigh%max_power /= 0) then
        if (.not. any(P%Rayleigh%max_power == [4, 6, 8, 10, 12])) &
            call GlobalError('Rayleigh max_power must be 0, 4, 6, 8, 10 or 12', error_unsupported_params)
    end if
    if (P%Rayleigh%max_power /= 0 .or. P%Rayleigh%test_frequency /= 0) then
        if (abs(P%omk) > OmegaKFlat) &
            call GlobalError('Rayleigh scattering is only supported in flat models', error_unsupported_params)
        if (P%WantCls .and. P%WantVectors) &
            call GlobalError('Rayleigh scattering is not supported for vector modes', error_unsupported_params)
        if (P%SourceTerms%line_reionization) &
            call GlobalError('Rayleigh scattering is not supported with 21cm line_reionization', &
            error_unsupported_params)
    end if
    if (.not. P%WantCls) return
    if (P%Min_l < 1 .or. P%Min_l > 2) call GlobalError('min_l must be 1 or 2', error_unsupported_params)
    if ((P%WantScalars .or. P%WantVectors) .and. P%Max_l < P%Min_l .or. &
        P%WantTensors .and. P%Max_l_tensor < P%Min_l) &
        call GlobalError('max_l must be at least min_l', error_unsupported_params)
    if (P%WantScalars .and. P%DoLensing) then
        ! lensed spectra are calculated up to at most max_l - (lens_output_margin - lens_convolution_gap)
        if (P%lens_output_margin < 0) &
            call GlobalError('lens_output_margin must not be negative', error_unsupported_params)
        if (P%Max_l - (P%lens_output_margin - lens_convolution_gap) < P%Min_l .or. P%Max_l <= P%Min_l) &
            call GlobalError('max_l is too small for lensed spectra (see lens_output_margin)', &
            error_unsupported_params)
    end if
    non_flat = abs(P%omk) > OmegaKFlat
    if (P%WantVectors) then
        if (P%Num_Nu_massive /= 0 .and. P%omnuh2 >= 1.e-7_dl) &
            call GlobalError('Massive neutrinos are not supported for vector modes', error_unsupported_params)
        if (non_flat) call GlobalError('Vectors not supported in non-flat models', error_unsupported_params)
    end if
    has_sources = P%CustomSources%num_custom_sources > 0
    if (allocated(P%SourceWindows)) then
        has_sources = has_sources .or. size(P%SourceWindows) > 0
        do i = 1, size(P%SourceWindows)
            select type (Win => P%SourceWindows(i)%Window)
            class is (TGaussianSourceWindow)
                if (Win%sigma <= 0) call GlobalError('GaussianSourceWindow sigma must be positive', &
                    error_unsupported_params)
            end select
        end do
    end if
    if (P%WantScalars .and. non_flat .and. has_sources) &
        call GlobalError('Source windows and custom sources are only supported in flat models', &
        error_unsupported_params)

    end subroutine CheckSupportedParams

    subroutine CAMBdata_final(this)
    type(CAMBdata) :: this

    call this%Free()

    end subroutine CAMBdata_final

    subroutine CAMBdata_Free(this)
    class(CAMBdata) :: this

    call Free_ClTransfer(this%CLdata%CTransScal)
    call Free_ClTransfer(this%CLdata%CTransVec)
    call Free_ClTransfer(this%CLdata%CTransTens)
    call this%CLdata%FreeCls()
    call this%MT%Free()
    ! (not in MT%Free, which Transfer_Allocate calls before allocating num_q_trans points)
    this%MT%num_q_trans = 0
    if (allocated(this%ScalarTimeSources)) deallocate(this%ScalarTimeSources)
    if (allocated(this%CAMB_PK)) deallocate(this%CAMB_PK)

    end subroutine CAMBdata_Free

    function CAMBdata_DeltaTime(this, a1, a2, in_tol)
    class(CAMBdata) :: this
    real(dl) CAMBdata_DeltaTime, atol
    real(dl), intent(in) :: a1, a2
    real(dl), intent(in), optional :: in_tol

    atol = PresentDefault(base_tol/1000/exp(this%CP%Accuracy%AccuracyBoost*this%CP%Accuracy%IntTolBoost - 1), in_tol)
    CAMBdata_DeltaTime = Integrate_a_sections(this, dtauda_obj, a1, a2, atol)

    end function CAMBdata_DeltaTime

    function Integrate_a_sections(this, f, a1, a2, tol) result(res)
    ! Romberg integration of f between scale factors a1 and a2 to relative accuracy tol.
    ! A wide range is integrated in sections with equal ratios of a, so that structure at a << a2
    ! (e.g. matter-radiation equality or early dark energy) does not need tiny steps in a everywhere.
    ! The sections only need a few steps, so a tighter tolerance is used for them: the result is then at least
    ! as accurate as integrating the whole range at once, where the late-time part is very over-sampled.
    ! Narrow ranges use the same tighter tolerance, so that sums of integrals over adjacent ranges agree with
    ! the integral over the whole range. The tolerance is not tightened below 1e-12 (or tol, if smaller), where
    ! rounding errors would stop the Romberg iteration from converging.
    class(CAMBdata) :: this
    procedure(obj_function) :: f
    real(dl), intent(in) :: a1, a2, tol
    real(dl) res, a_low, a_high, a_min, a_max, section_tol
    real(dl), parameter :: section = 0.25_dl, section_tol_fac = 0.01_dl
    integer, parameter :: max_sections = 14 ! the last section is from a1 to 0.25**13 a2 ~ 1.5e-8 a2
    integer i

    section_tol = max(tol*section_tol_fac, min(tol, 1e-12_dl))
    a_min = min(a1, a2)
    a_max = max(a1, a2)
    if (a_min >= 0 .and. a_min < a_max*section .and. a_max < huge(a_max)) then
        res = 0
        a_high = a_max
        do i = 1, max_sections
            a_low = a_high*section
            if (a_low <= a_min .or. i == max_sections) a_low = a_min
            res = res + Integrate_Romberg(this, f, a_low, a_high, section_tol)
            if (a_low == a_min .or. global_error_flag /= 0) exit
            a_high = a_low
        end do
        if (a1 > a2) res = -res
    else
        ! narrow range, or negative, infinite or NaN limits
        res = Integrate_Romberg(this, f, a1, a2, section_tol)
    end if

    end function Integrate_a_sections

    subroutine CAMBdata_DeltaTimeArr(this, arr, a1, a2, n, tol)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: a1(n), a2(n)
    real(dl), intent(in), optional :: tol
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        arr(i) = this%DeltaTime(a1(i), a2(i), tol)
    end do

    end subroutine CAMBdata_DeltaTimeArr

    function CAMBdata_TimeOfz(this, z, tol)
    class(CAMBdata) :: this
    real(dl) CAMBdata_TimeOfz
    real(dl), intent(in), optional :: tol
    real(dl), intent(in) :: z

    CAMBdata_TimeOfz = this%DeltaTime(0._dl, 1._dl/(z + 1._dl), tol)

    end function CAMBdata_TimeOfz

    subroutine CAMBdata_TimeOfzArr(this, arr, z, n, tol)
    ! z array must be monotonically *decreasing* so times increasing
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z(n)
    real(dl), intent(in), optional :: tol
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        if (i == 1) then
            arr(i) = this%DeltaTime(0._dl, 1/(1 + z(1)), tol)
        else
            if (z(i) < z(i - 1)) then
                arr(i) = this%DeltaTime(1/(1 + z(i - 1)), 1/(1 + z(i)), tol)
            else if (z(i) < z(i - 1) + 1e-6_dl) then
                arr(i) = 0
            else
                error stop 'CAMBdata_TimeOfzArr redshifts must be decreasing'
            end if
        end if
    end do
    !$OMP END PARALLEL DO
    do i = 2, n
        arr(i) = arr(i) + arr(i - 1)
    end do

    end subroutine CAMBdata_TimeOfzArr

    function CAMBdata_DeltaPhysicalTimeGyr(this, a1, a2, in_tol)
    use constants
    class(CAMBdata) :: this
    real(dl), intent(in) :: a1, a2
    real(dl), intent(in), optional :: in_tol
    real(dl) CAMBdata_DeltaPhysicalTimeGyr, atol

    atol = PresentDefault(1d-4/exp(this%CP%Accuracy%AccuracyBoost - 1), in_tol)
    CAMBdata_DeltaPhysicalTimeGyr = Integrate_a_sections(this, dtda, a1, a2, atol)*Mpc/c/Gyr

    end function CAMBdata_DeltaPhysicalTimeGyr

    subroutine CAMBdata_DeltaPhysicalTimeGyrArr(this, arr, a1, a2, n, tol)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: a1(n), a2(n)
    real(dl), intent(in), optional :: tol
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        arr(i) = this%DeltaPhysicalTimeGyr(a1(i), a2(i), tol)
    end do

    end subroutine CAMBdata_DeltaPhysicalTimeGyrArr

    function CAMBdata_AngularDiameterDistance(this, z)
    class(CAMBdata) :: this
    ! This is the physical (non-comoving) angular diameter distance in Mpc
    real(dl) CAMBdata_AngularDiameterDistance
    real(dl), intent(in) :: z

    CAMBdata_AngularDiameterDistance = this%curvature_radius/(1 + z)* &
        this%rofChi(this%ComovingRadialDistance(z)/this%curvature_radius)

    end function CAMBdata_AngularDiameterDistance

    subroutine CAMBdata_AngularDiameterDistanceArr(this, arr, z, n)
    class(CAMBdata) :: this
    ! This is the physical (non-comoving) angular diameter distance in Mpc for array of z
    ! z array must be monotonically increasing
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z(n)
    integer i

    call this%ComovingRadialDistanceArr(arr, z, n, 1e-4_dl)
    if (this%flat) then
        arr = arr/(1 + z)
    else
        do i = 1, n
            arr(i) = this%curvature_radius/(1 + z(i))*this%rofChi(arr(i)/this%curvature_radius)
        end do
    end if

    end subroutine CAMBdata_AngularDiameterDistanceArr

    function CAMBdata_AngularDiameterDistance2(this, z1, z2)
    ! z1 < z2, otherwise returns zero
    ! From http://www.slac.stanford.edu/~amantz/work/fgas14/#cosmomc
    class(CAMBdata) :: this
    real(dl) CAMBdata_AngularDiameterDistance2
    real(dl), intent(in) :: z1, z2

    if (z2 <= z1) then
        CAMBdata_AngularDiameterDistance2 = 0
    else
        CAMBdata_AngularDiameterDistance2 = this%curvature_radius/(1 + z2)* &
            this%rofChi(this%DeltaTime(1/(1 + z2), 1/(1 + z1))/this%curvature_radius)
    end if

    end function CAMBdata_AngularDiameterDistance2

    subroutine CAMBdata_AngularDiameterDistance2Arr(this, arr, z1, z2, n)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z1(n), z2(n)
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        arr(i) = this%AngularDiameterDistance2(z1(i), z2(i))
    end do
    !$OMP END PARALLEL DO

    end subroutine CAMBdata_AngularDiameterDistance2Arr

    function CAMBdata_LuminosityDistance(this, z)
    class(CAMBdata) :: this
    real(dl) CAMBdata_LuminosityDistance
    real(dl), intent(in) :: z

    CAMBdata_LuminosityDistance = this%AngularDiameterDistance(z)*(1 + z)**2

    end function CAMBdata_LuminosityDistance

    function CAMBdata_ComovingRadialDistance(this, z)
    class(CAMBdata) :: this
    real(dl) CAMBdata_ComovingRadialDistance
    real(dl), intent(in) :: z

    CAMBdata_ComovingRadialDistance = this%DeltaTime(1/(1 + z), 1._dl)

    end function CAMBdata_ComovingRadialDistance

    subroutine CAMBdata_ComovingRadialDistanceArr(this, arr, z, n, tol)
    ! z array must be monotonically increasing
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z(n)
    real(dl), intent(in) :: tol
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        if (i == 1) then
            if (z(i) <= 0._dl) then
                arr(i) = 0
            else
                arr(i) = this%DeltaTime(1/(1 + z(i)), 1._dl, tol)
            end if
        else
            if (z(i) < z(i - 1)) error stop 'ComovingRadialDistanceArr redshifts out of order'
            arr(i) = this%DeltaTime(1/(1 + z(i)), 1/(1 + z(i - 1)), tol)
        end if
    end do
    !$OMP END PARALLEL DO
    do i = 2, n
        arr(i) = arr(i) + arr(i - 1)
    end do

    end subroutine CAMBdata_ComovingRadialDistanceArr

    function CAMBdata_Hofz(this, z)
    ! non-comoving Hubble in MPC units, divide by MPC_in_sec to get in SI units
    ! multiply by c/1e3 to get in km/s/Mpc units
    class(CAMBdata) :: this
    real(dl) CAMBdata_Hofz, a
    real(dl), intent(in) :: z

    a = 1/(1 + z)
    CAMBdata_Hofz = 1/(a**2*dtauda(this, a))

    end function CAMBdata_Hofz

    subroutine CAMBdata_HofzArr(this, arr, z, n)
    ! non-comoving Hubble in MPC units, divide by MPC_in_sec to get in SI units
    ! multiply by c/1e3 to get in km/s/Mpc units
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z(n)
    integer i
    real(dl) :: a

    do i = 1, n
        a = 1/(1 + z(i))
        arr(i) = 1/(a**2*dtauda(this, a))
    end do

    end subroutine CAMBdata_HofzArr

    real(dl) function CAMBdata_sound_horizon(this, z)
    class(CAMBdata) :: this
    real(dl), intent(in) :: z

    CAMBdata_sound_horizon = Integrate_a_sections(this, dsound_da_exact, 1d-9, 1/(z + 1), 1e-6_dl)

    end function CAMBdata_sound_horizon

    subroutine CAMBdata_sound_horizon_zArr(this, arr, z, n)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: z(n)
    integer i

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(n >= arr_omp_min_n)
    do i = 1, n
        arr(i) = this%sound_horizon(z(i))
    end do

    end subroutine CAMBdata_sound_horizon_zArr

    subroutine CAMBdata_RedshiftAtTimeArr(this, arr, tau, n)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(out) :: arr(n)
    real(dl), intent(in) :: tau(n)
    integer i
    real(dl) om

    if (this%ThermoData%ScaleFactorAtTime%n == 0) &
        call GlobalError('RedshiftAtTimeArr: background history not calculated', error_unsupported_params)
    if (global_error_flag /= 0) return
    !$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(om, i), IF(n >= redshift_arr_omp_min_n)
    do i = 1, n
        if (tau(i) < this%ThermoData%tauminn*1.1) then
            om = (this%grhob + this%grhoc)/ &
                sqrt(3*(this%grhog + sum(this%grhormass(1:this%CP%Nu_mass_eigenstates)) + this%grhornomass))
            arr(i) = 1/(this%adotrad*tau(i)*(1 + om*tau(i)/4)) - 1
        else
            arr(i) = 1/this%ThermoData%ScaleFactorAtTime%Value(tau(i)) - 1
        end if
    end do

    end subroutine CAMBdata_RedshiftAtTimeArr

    real(dl) function BAO_D_v_from_DA_H(z, DA, Hz)
    real(dl), intent(in) :: z, DA, Hz
    real(dl) ADD

    ADD = DA*(1.d0 + z)
    BAO_D_v_from_DA_H = ((ADD)**2.d0*z/Hz)**(1.d0/3.d0)

    end function BAO_D_v_from_DA_H

    real(dl) function CAMBdata_BAO_D_v(this, z)
    class(CAMBdata) :: this
    real(dl), intent(in) :: z

    CAMBdata_BAO_D_v = BAO_D_v_from_DA_H(z, this%AngularDiameterDistance(z), this%Hofz(z))

    end function CAMBdata_BAO_D_v

    function CAMBdata_lensing_template_l_scale(this) result(scale)
    ! Ratio of the acoustic angular scale theta_star of the fiducial model of the high-L lensing template to that of
    ! this model: multipole l in this model has the acoustic phase of about l/scale in the template.
    ! Uses z_star from the thermal history (calculated when C_l are wanted), else the drag-epoch ratio State%scale.
    class(CAMBdata) :: this
    real(dl) scale, zstar, rstar, DA

    scale = this%scale
    zstar = this%ThermoData%z_star
    if (zstar > 0) then
        rstar = this%sound_horizon(zstar)
        DA = this%AngularDiameterDistance(zstar)*(1 + zstar)
        if (rstar > 0 .and. DA > 0) scale = planck2018_thetastar/(rstar/DA)
    end if

    end function CAMBdata_lensing_template_l_scale

    function CAMBdata_get_zstar(this)
    class(CAMBdata) :: this
    real(dl) CAMBdata_get_zstar
    real(dl) z_scale

    call this%CP%Recomb%Init(this)
    z_scale = COBE_CMBTemp/this%CP%TCMB
    CAMBdata_get_zstar = this%binary_search(noreion_optdepth, 1.d0, 700.d0*z_scale, &
        2000.d0*z_scale, 1d-3*z_scale, 100.d0*z_scale, 5000.d0*z_scale)

    end function CAMBdata_get_zstar

    function CAMBdata_CosmomcTheta(this)
    class(CAMBdata) :: this
    real(dl) zstar, astar, atol, rs, DA
    real(dl) CAMBdata_CosmomcTheta
    real(dl) ombh2, omdmh2

    ombh2 = this%CP%ombh2
    omdmh2 = (this%CP%omch2 + this%CP%omnuh2)

    !!From Hu & Sugiyama
    zstar = 1048*(1 + 0.00124*ombh2**(-0.738))*(1 + &
        (0.0783*ombh2**(-0.238)/(1 + 39.5*ombh2**0.763))* &
        (omdmh2 + ombh2)**(0.560/(1 + 21.1*ombh2**1.81)))

    astar = 1/(1 + zstar)
    atol = 1e-6
    rs = Integrate_a_sections(this, dsound_da_approx, 1d-8, astar, atol)
    DA = this%AngularDiameterDistance(zstar)/astar
    CAMBdata_CosmomcTheta = rs/DA

    end function CAMBdata_CosmomcTheta

    subroutine CAMBdata_GetBackgroundDensities(this, n, a_arr, densities)
    ! return array of 8*pi*G*rho*a**4 for each species
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(in) :: a_arr(n)
    real(dl) :: grhov_t, rhonu, grhonu, a
    real(dl), intent(out) :: densities(8, n)
    integer nu_i, i

    do i = 1, n
        a = a_arr(i)
        call this%CP%DarkEnergy%BackgroundDensityAndPressure(this%grhov, a, grhov_t)
        grhonu = 0

        if (this%CP%Num_Nu_massive /= 0) then
            ! Get massive neutrino density relative to massless
            do nu_i = 1, this%CP%Nu_mass_eigenstates
                call ThermalNuBackground%rho(a*this%nu_masses(nu_i), rhonu)
                grhonu = grhonu + rhonu*this%grhormass(nu_i)
            end do
        end if

        densities(2, i) = this%grhok*a**2
        densities(3, i) = this%grhoc*a
        densities(4, i) = this%grhob*a
        densities(5, i) = this%grhog
        densities(6, i) = this%grhornomass
        densities(7, i) = grhonu
        densities(8, i) = grhov_t*a**2
        densities(1, i) = sum(densities(2:8, i))
    end do

    end subroutine CAMBdata_GetBackgroundDensities

    integer function CAMBdata_get_lmax_lensed(this)
    class(CAMBdata) :: this
    CAMBdata_get_lmax_lensed = this%CLdata%lmax_lensed

    end function CAMBdata_get_lmax_lensed

    ! Build master redshift array from array of desired Nonlinear lensing (NLL)
    ! redshifts and an array of desired Power spectrum (PK) redshifts.
    ! At the same time fill arrays for NLL and PK that indicate indices
    ! of their desired redshifts in the master redshift array.
    subroutine GetComputedPKRedshifts(this, Params, eta_k_max)

    class(CAMBdata) :: this
    type(CAMBParams), intent(inout) :: Params
    real(dl), intent(in) :: eta_k_max
    ! A PK redshift replaces an NLL interpolation node when it is within
    ! this fraction of the local NLL grid spacing.
    real(dl), parameter :: NLL_merge_fraction = 0.1_dl
    real(dl), parameter :: roundoff_tol = 1.e-5_dl
    integer i, iPK, iNLL, NLL_num_redshifts
    real(dl) :: maxRedshift, NL_Boost, fraction, zPK, zNLL, merge_tol
    real(dl), allocatable :: NLL_redshifts(:)
    real(dl), allocatable :: NLL_spacing(:)
    real(dl), allocatable :: redshifts(:)

    NLL_num_redshifts = 0

    associate(P => Params%Transfer)

        ! (transfer-only runs have no late-time sources to scale)
        if ((Params%NonLinear == NonLinear_Lens .or. &
            Params%NonLinear == NonLinear_both) .and. &
            Params%WantCls .and. Params%WantScalars .and. Params%WantLateTimeSources()) then

            if (Params%Do21cm) then

                if (this%num_redshiftwindows == 0) then
                    call GlobalError('Non-linear 21cm needs a source window', error_unsupported_params)
                    return
                end if
                if (maxval( &
                    this%Redshift_W(1:this%num_redshiftwindows)%Redshift) /= &
                    minval(this%Redshift_W(1:this%num_redshiftwindows)%Redshift)) then

                    call GlobalError('Non-linear 21cm currently only for narrow window at one redshift', &
                        error_unsupported_params)
                    return
                end if

                if (Params%DoLensing .and. Params%Want_CMB_lensing .and. print_fortran_warnings) write(*, *) &
                    'WARNING: non-linear corrections are not applied to CMB lensing with 21cm windows'

                P%kmax = max(P%kmax, eta_k_max/10000._dl)

                NLL_num_redshifts = 1

                allocate(NLL_redshifts(NLL_num_redshifts))
                allocate(NLL_spacing(NLL_num_redshifts))

                NLL_redshifts(1) = this%Redshift_W(1)%Redshift

                ! No grid spacing exists for a single interpolation node.
                NLL_spacing(1) = 0._dl

            else

                NL_Boost = Params%Accuracy%AccuracyBoost*Params%Accuracy%NonlinSourceBoost
                P%kmax = max(P%kmax, 5._dl*NL_Boost)
                ! Non-linear models use smaller scales than this. They can be extrapolated (MatterPowerData_SetTail), but
                ! not the cutoff from warm dark matter
                if (any(this%nu_masses(1:Params%Nu_mass_eigenstates) > nu_mass_early_matter)) &
                    P%kmax = max(P%kmax, Params%H0)
                maxRedshift = 10._dl

                ! Number of z^{3/2}-spaced nodes for non-linear lensing interpolation
                NLL_num_redshifts = max(2, nint(30._dl*NL_Boost))

                if (NL_Boost >= 2.5_dl) then
                    ! Only notionally more accurate, but more stable for RS.
                    maxRedshift = 15._dl
                end if

                allocate(NLL_redshifts(NLL_num_redshifts))
                allocate(NLL_spacing(NLL_num_redshifts))

                NLL_spacing = 0._dl

                do i = 1, NLL_num_redshifts
                    fraction = real(NLL_num_redshifts - i, dl)/real(NLL_num_redshifts - 1, dl)

                    ! z = z_max * fraction^(3/2)
                    NLL_redshifts(i) = maxRedshift*fraction*sqrt(fraction)

                    if (i > 1) then
                        ! Associate each node with the interval on its
                        ! lower-redshift side. For fraction^(3/2) sampling
                        ! this is the smaller adjacent interval.
                        NLL_spacing(i - 1) = abs(NLL_redshifts(i - 1) - NLL_redshifts(i))

                        ! For the final node, use the preceding interval.
                        NLL_spacing(i) = NLL_spacing(i - 1)
                    end if
                end do

            end if
        end if

        if (allocated(this%transfer_redshifts)) then
            deallocate(this%transfer_redshifts)
        end if

        if (NLL_num_redshifts == 0) then

            this%num_transfer_redshifts = P%PK_num_redshifts

            allocate(this%transfer_redshifts(this%num_transfer_redshifts))

            if (this%num_transfer_redshifts > 0) then
                this%transfer_redshifts = P%PK_redshifts(1:this%num_transfer_redshifts)
                this%PK_redshifts_index(1:this%num_transfer_redshifts) = &
                    [(i, i=1, this%num_transfer_redshifts)]
            end if
        else
            allocate(redshifts(NLL_num_redshifts + P%PK_num_redshifts))

            i = 0
            iPK = 1
            iNLL = 1

            ! Both input lists are ordered from high to low redshift.
            do while (iPK <= P%PK_num_redshifts .or. iNLL <= NLL_num_redshifts)

                if (iPK > P%PK_num_redshifts) then
                    i = i + 1
                    redshifts(i) = NLL_redshifts(iNLL)
                    iNLL = iNLL + 1
                else if (iNLL > NLL_num_redshifts) then
                    i = i + 1
                    redshifts(i) = P%PK_redshifts(iPK)
                    this%PK_redshifts_index(iPK) = i
                    iPK = iPK + 1
                else
                    zPK = P%PK_redshifts(iPK)
                    zNLL = NLL_redshifts(iNLL)

                    merge_tol = max(roundoff_tol, NLL_merge_fraction*NLL_spacing(iNLL))

                    ! Keep the NLL z=0 endpoint to bound the source-time interpolation.
                    if (zPK > zNLL + merge_tol .or. (zNLL == 0._dl .and. zPK > roundoff_tol)) then
                        i = i + 1
                        redshifts(i) = zPK
                        this%PK_redshifts_index(iPK) = i
                        iPK = iPK + 1
                    else if (zNLL > zPK + merge_tol) then
                        i = i + 1
                        redshifts(i) = zNLL
                        iNLL = iNLL + 1
                    else
                        ! Keep the exact requested PK redshift and discard redundant nearby NLL interpolation node.
                        ! Very close nodes could generate spurious numerical interpolation errors
                        i = i + 1
                        redshifts(i) = zPK
                        this%PK_redshifts_index(iPK) = i

                        iPK = iPK + 1
                        iNLL = iNLL + 1
                    end if
                end if
            end do

            this%num_transfer_redshifts = i

            allocate(this%transfer_redshifts(this%num_transfer_redshifts))

            this%transfer_redshifts = redshifts(1:this%num_transfer_redshifts)

        end if

    end associate

    end subroutine GetComputedPKRedshifts

    subroutine CAMBdata_DarkEnergyStressEnergy(this, a, grhov_t, w, n)
    class(CAMBdata) :: this
    integer, intent(in) :: n
    real(dl), intent(in) :: a(n)
    real(dl), intent(out) :: grhov_t(n), w(n)
    integer i

    do i = 1, n
        call this%CP%DarkEnergy%BackgroundDensityAndPressure(1._dl, a(i), grhov_t(i), w(i))
    end do
    grhov_t = grhov_t/a**2

    end subroutine CAMBdata_DarkEnergyStressEnergy

    pure function rofChi(this, Chi) ! sinh(chi) for open, sin(chi) for closed.
    class(CAMBdata), intent(in) :: this
    real(dl), intent(in) :: Chi
    real(dl) :: rofChi

    if (this%flat) then
        rofChi = Chi
    else if (this%closed) then
        rofChi = sin(Chi)
    else
        rofChi = sinh(Chi)
    end if

    end function rofChi

    pure function cosfunc (this, Chi)
    class(CAMBdata), intent(in) :: this
    real(dl), intent(in) :: Chi
    real(dl) :: cosfunc

    if (this%flat) then
        cosfunc = 1._dl
    else if (this%closed) then
        cosfunc = cos(Chi)
    else
        cosfunc = cosh(Chi)
    end if

    end function cosfunc

    pure function tanfunc(this, Chi)
    class(CAMBdata), intent(in) :: this
    real(dl), intent(in) :: Chi
    real(dl) :: tanfunc
    if (this%flat) then
        tanfunc = Chi
    else if (this%closed) then
        tanfunc = tan(Chi)
    else
        tanfunc = tanh(Chi)
    end if

    end function tanfunc

    pure function invsinfunc(this, x)
    class(CAMBdata), intent(in) :: this
    real(dl), intent(in) :: x
    real(dl) :: invsinfunc

    if (this%flat) then
        invsinfunc = x
    else if (this%closed) then
        invsinfunc = asin(x)
    else
        invsinfunc = log((x + sqrt(1._dl + x**2)))
    end if

    end function invsinfunc

    function dtauda_obj(obj, a)
    ! obj_function wrapper for passing dtauda to Integrate_Romberg
    class(*) :: obj
    real(dl), intent(in) :: a
    real(dl) :: dtauda_obj

    select type (this => obj)
    class is (CAMBdata)
        dtauda_obj = dtauda(this, a)
    class default
        error stop 'dtauda_obj: expected CAMBdata'
    end select

    end function dtauda_obj

    function dsound_da_exact(obj, a)
    class(*) :: obj
    real(dl), intent(in) :: a
    real(dl) dsound_da_exact, R, cs

    select type (this => obj)
    class is (CAMBdata)
        R = 3*this%grhob*a/(4*this%grhog)
        cs = 1.0d0/sqrt(3*(1 + R))
        dsound_da_exact = dtauda(this, a)*cs
    class default
        error stop 'dsound_da_exact: expected CAMBdata'
    end select

    end function dsound_da_exact

    function dsound_da_approx(obj, a)
    ! approximate form used e.g. by CosmoMC for theta
    class(*) :: obj
    real(dl), intent(in) :: a
    real(dl) dsound_da_approx, R, cs

    select type (this => obj)
    class is (CAMBdata)
        R = 3.0d4*a*this%CP%ombh2
        ! R = 3*grhob*a / (4*grhog) //above is mostly within 0.2% and used for previous consistency
        cs = 1.0d0/sqrt(3*(1 + R))
        dsound_da_approx = dtauda(this, a)*cs
    class default
        error stop 'dsound_da_approx: expected CAMBdata'
    end select

    end function dsound_da_approx

    function dtda(obj, a)
    class(*) :: obj
    real(dl), intent(in) :: a
    real(dl) dtda

    dtda = dtauda_obj(obj, a)*a

    end function

    function ddamping_da(obj, a)
    class(*) :: obj
    real(dl) :: ddamping_da
    real(dl), intent(in) :: a
    real(dl) :: R

    select type (this => obj)
    class is (CAMBdata)
        R = this%ThermoData%r_drag0*a
        ! ignoring reionisation, not relevant for distance measures
        ddamping_da = (R**2 + 16*(1 + R)/15)/(1 + R)**2*dtauda(this, a)*a**2/(this%CP%Recomb%x_e(a)*this%akthom)
    class default
        error stop 'ddamping_da: expected CAMBdata'
    end select

    end function ddamping_da

    function noreion_doptdepth_dz(obj, z)
    class(*) :: obj
    real(dl) :: noreion_doptdepth_dz
    real(dl), intent(in) :: z
    real(dl) :: a

    a = 1._dl/(1._dl + z)

    select type (this => obj)
    class is (CAMBdata)
        ! ignoring reionisation, not relevant for distance measures
        noreion_doptdepth_dz = this%CP%Recomb%x_e(a)*this%akthom*dtauda(this, a)
    class default
        error stop 'noreion_doptdepth_dz: expected CAMBdata'
    end select

    end function noreion_doptdepth_dz

    function noreion_optdepth(this, z)
    class(CAMBdata) :: this
    real(dl) noreion_optdepth
    real(dl), intent(in) :: z

    noreion_optdepth = Integrate_Romberg(this, noreion_doptdepth_dz, 0.d0, z, 1d-5, 20, 100)

    end function noreion_optdepth

    real(dl) function Rayleigh_B(State, a, xe) result(B)
    ! akthom/a^2 times the neutral fraction: the Rayleigh opacity of power p is coeff_p*a^(-p)*B
    class(CAMBdata) :: State
    real(dl), intent(in) :: a, xe
    real(dl) x_HI, x_HeI

    B = 0
    if (a*(1 + rayleigh_max_z) < 1) return
    call State%CP%Recomb%neutral_fractions(a, xe, State%fHe, x_HI, x_HeI)
    B = State%akthom/a**2*(x_HI + State%CP%Rayleigh%helium_ratio*State%fHe*x_HeI)

    end function Rayleigh_B

    pure subroutine RayleighScaled(R, a, B, kappa)
    ! coeff_p*a^(-p)*B for each power p of the frequency
    type(TRayleighThermo), intent(in) :: R
    real(dl), intent(in) :: a, B
    real(dl), intent(out) :: kappa(max_rayleigh_orders)
    real(dl) inv_a2, apow
    integer i

    inv_a2 = 1/a**2
    apow = inv_a2
    kappa = 0
    do i = 1, R%n
        apow = apow*inv_a2
        kappa(i) = R%coeff(i)*apow*B
    end do

    end subroutine RayleighScaled

    pure function RayleighSeriesMul(n, a, b) result(c)
    ! Product of two series in frequency, dropping powers above 2n + 2
    integer, intent(in) :: n
    real(dl), intent(in) :: a(0:n), b(0:n)
    real(dl) c(0:n)
    integer i, j

    c(0) = a(0)*b(0)
    do i = 1, n
        c(i) = a(0)*b(i) + a(i)*b(0)
        do j = 1, i - 2
            c(i) = c(i) + a(j)*b(i - 1 - j)
        end do
    end do

    end function RayleighSeriesMul

    pure function RayleighSeriesExp(n, a) result(e)
    ! exp of a series with no frequency-independent term, using e' = a' e for the derivative with respect to log(nu)
    integer, intent(in) :: n
    real(dl), intent(in) :: a(0:n)
    real(dl) e(0:n)
    integer i, j

    e(0) = 1
    do i = 1, n
        e(i) = (2*i + 2)*a(i)
        do j = 1, i - 2
            e(i) = e(i) + (2*j + 2)*a(j)*e(i - 1 - j)
        end do
        e(i) = e(i)/(2*i + 2)
    end do

    end function RayleighSeriesExp

    pure real(dl) function hermite(y, dy, i, d)
    ! Cubic interpolation from values and derivatives with respect to the table index
    real(dl), intent(in) :: y(*), dy(*), d
    integer, intent(in) :: i

    hermite = y(i) + d*(dy(i) + d*(3*(y(i + 1) - y(i)) - 2*dy(i) - dy(i + 1) &
        + d*(dy(i) + dy(i + 1) + 2*(y(i) - y(i + 1)))))

    end function hermite

    subroutine Thermo_InitRayleigh(this, State)
    ! Set up the Rayleigh scattering tables (the values are filled in by Thermo_Init)
    use constants, only: k_B, h_P, const_pi
    class(TThermoData) :: this
    class(CAMBdata) :: State
    ! zeta(p+4) for p = 4, 6, ..., 12
    real(dl), parameter :: zetas(max_rayleigh_orders) = [const_pi**8/9450, const_pi**10/93555, &
        691*const_pi**12/638512875, 2*const_pi**14/18243225, 3617*const_pi**16/325641566250._dl]
    real(dl) x_ref, fac
    integer i, j, p

    associate(CP => State%CP)
        if (CP%Rayleigh%max_power == 0 .and. CP%Rayleigh%test_frequency == 0) return
        allocate(this%Rayleigh)
        associate(R => this%Rayleigh)
            R%n = merge(CP%NumRayleighTemplates(), max_rayleigh_orders, CP%Rayleigh%max_power /= 0)
            R%drag = CP%Rayleigh%baryon_coupling .or. CP%Rayleigh%max_power == 0
            x_ref = k_B*CP%TCMB/(h_P*rayleigh_nu_ref*1e9_dl)
            do i = 1, R%n
                p = 2*i + 2
                R%coeff(i) = rayleigh_coeffs(i)*(rayleigh_nu_ref/rayleigh_nu_eff)**p
                if (CP%Rayleigh%test_frequency /= 0) then
                    R%moments(i) = (CP%Rayleigh%test_frequency/rayleigh_nu_ref)**p
                else
                    ! <x^p> = (p+4)! zeta(p+4)/(4! zeta(4)) for x = h nu/kT, weighted by x^4 e^x/(e^x-1)^2
                    fac = 1
                    do j = 5, p + 4
                        fac = fac*j
                    end do
                    R%moments(i) = x_ref**p*fac*zetas(i)/(const_pi**4/90)
                end if
            end do
            allocate(R%B(this%nthermo), R%dB(this%nthermo), R%ddB(this%nthermo), R%dddB(this%nthermo))
            allocate(R%depth(this%nthermo, R%n), R%ddepth(this%nthermo, R%n))
            R%B(1) = 0
        end associate
    end associate

    end subroutine Thermo_InitRayleigh

    subroutine Thermo_RayleighOpacities(this, tau, a, kappa, depth)
    ! Rayleigh opacity of each power of frequency at time tau (scale factor a), and optionally the optical depth
    ! from each power to today
    class(TThermoData), intent(in) :: this
    real(dl), intent(in) :: tau, a
    real(dl), intent(out) :: kappa(max_rayleigh_orders)
    real(dl), intent(out), optional :: depth(max_rayleigh_orders)
    real(dl) d, B
    integer i, j

    call Thermo_table_index(this, tau, i, d)
    associate(R => this%Rayleigh)
        if (i < this%nthermo) then
            B = hermite(R%B, R%dB, i, d)
        else
            B = R%B(this%nthermo)
        end if
        call RayleighScaled(R, a, B, kappa)
        if (present(depth)) then
            depth = 0
            if (i < this%nthermo) then
                do j = 1, R%n
                    depth(j) = hermite(R%depth(:, j), R%ddepth(:, j), i, d)
                end do
            end if
        end if
    end associate

    end subroutine Thermo_RayleighOpacities

    subroutine Thermo_RayleighSeries(this, tau, a, adotoa, adotoadot, opacity, dopacity, ddopacity, exptau, &
        kappa, dkappa, e, g, dg, ddg)
    ! At output times, the Rayleigh opacities and derivatives of each power of frequency, and the series in frequency of
    ! exp(-optical depth), the visibility and its two time derivatives, including the Thomson terms given
    class(TThermoData), intent(in) :: this
    real(dl), intent(in) :: tau, a, adotoa, adotoadot, opacity, dopacity, ddopacity, exptau
    real(dl), intent(out), dimension(max_rayleigh_orders) :: kappa, dkappa
    real(dl), intent(out), dimension(0:max_rayleigh_orders) :: e, g, dg, ddg
    real(dl), dimension(max_rayleigh_orders) :: ddkappa, B0, B1, B2
    real(dl), dimension(0:max_rayleigh_orders) :: depth, K, dK, ddK, K2
    real(dl) d, B, dB, ddB, scale
    integer i, j, n, p

    n = this%Rayleigh%n
    depth = 0
    call this%RayleighOpacities(tau, a, kappa, depth(1:max_rayleigh_orders))
    call Thermo_table_index(this, tau, i, d)
    associate(R => this%Rayleigh)
        if (i < this%nthermo) then
            B = hermite(R%B, R%dB, i, d)
            scale = 1/(tau*this%dlntau)
            dB = hermite(R%dB, R%ddB, i, d)*scale
            ddB = (hermite(R%ddB, R%dddB, i, d) - this%dlntau**2*tau*dB)*scale**2
        else
            B = 0
            dB = 0
            ddB = 0
        end if
        ! a^(-p) times B and its derivatives
        call RayleighScaled(R, a, B, B0)
        call RayleighScaled(R, a, dB, B1)
        call RayleighScaled(R, a, ddB, B2)
    end associate
    dkappa = 0
    ddkappa = 0
    do j = 1, n
        p = 2*j + 2
        kappa(j) = B0(j)
        dkappa(j) = B1(j) - p*adotoa*B0(j)
        ddkappa(j) = B2(j) - 2*p*adotoa*B1(j) + p*(p*adotoa**2 - adotoadot)*B0(j)
    end do
    e = 0
    g = 0
    dg = 0
    ddg = 0
    K(0) = opacity
    dK(0) = dopacity
    ddK(0) = ddopacity
    K(1:n) = kappa(1:n)
    dK(1:n) = dkappa(1:n)
    ddK(1:n) = ddkappa(1:n)
    e(0:n) = exptau*RayleighSeriesExp(n, -depth(0:n))
    ! g = K e, g' = (K^2 + K') e, g'' = (K^3 + 3 K K' + K'') e
    g(0:n) = RayleighSeriesMul(n, K(0:n), e(0:n))
    K2(0:n) = RayleighSeriesMul(n, K(0:n), K(0:n))
    dg(0:n) = RayleighSeriesMul(n, K2(0:n) + dK(0:n), e(0:n))
    ddg(0:n) = RayleighSeriesMul(n, RayleighSeriesMul(n, K(0:n), K2(0:n) + 3*dK(0:n)) + ddK(0:n), e(0:n))

    end subroutine Thermo_RayleighSeries

    function ddragoptdepth_dz(obj, z)
    class(*) :: obj
    real(dl) :: ddragoptdepth_dz
    real(dl), intent(in) :: z
    real(dl) :: a, kappa(max_rayleigh_orders)

    a = 1._dl/(1._dl + z)

    select type (this => obj)
    class is (CAMBdata)
        ddragoptdepth_dz = noreion_doptdepth_dz(this, z)/this%ThermoData%r_drag0/a
        if (allocated(this%ThermoData%Rayleigh)) then
            associate(R => this%ThermoData%Rayleigh)
                if (R%drag) then
                    ! Rayleigh opacity averaged over the photon momentum distribution
                    call RayleighScaled(R, a, Rayleigh_B(this, a, this%CP%Recomb%x_e(a)), kappa)
                    ddragoptdepth_dz = ddragoptdepth_dz + sum(R%moments(1:R%n)*kappa(1:R%n)) &
                        *dtauda(this, a)*a**2/this%ThermoData%r_drag0/a
                end if
            end associate
        end if
    class default
        error stop 'ddragoptdepth_dz: expected CAMBdata'
    end select

    end function ddragoptdepth_dz

    function dragoptdepth(this, z)
    class(CAMBdata) :: this
    real(dl) dragoptdepth
    real(dl), intent(in) :: z

    dragoptdepth = Integrate_Romberg(this, ddragoptdepth_dz, 0.d0, z, 1d-5, 20, 100)

    end function dragoptdepth

    function reion_doptdepth_dz(obj, z)
    class(*) :: obj
    real(dl) :: reion_doptdepth_dz
    real(dl), intent(in) :: z

    select type (this => obj)
    class is (CAMBdata)
        reion_doptdepth_dz = this%CP%Reion%x_e(z)*this%akthom*dtauda(this, 1._dl/(1._dl + z))
    class default
        error stop 'reion_doptdepth_dz: expected CAMBdata'
    end select

    end function reion_doptdepth_dz

    function grho_no_de(this, a) result(grhoa2)
    ! Return 8*pi*G*rho_no_de*a**4 where rho_no_de includes everything except dark energy.
    class(CAMBdata) :: this
    real(dl), intent(in) :: a
    real(dl) grhoa2, rhonu
    integer nu_i

    grhoa2 = this%grhok*a**2 + (this%grhoc + this%grhob)*a + this%grhog + this%grhornomass

    if (this%CP%Num_Nu_massive /= 0) then
        ! Get massive neutrino density relative to massless
        do nu_i = 1, this%CP%Nu_mass_eigenstates
            call ThermalNuBackground%rho(a*this%nu_masses(nu_i), rhonu)
            grhoa2 = grhoa2 + rhonu*this%grhormass(nu_i)
        end do
    end if

    end function grho_no_de

    function GetReionizationOptDepth(this)
    class(CAMBdata) :: this
    real(dl) GetReionizationOptDepth
    integer n
    real(dl) zstart, zend

    call this%CP%Reion%get_timesteps(n, zstart, zend)
    GetReionizationOptDepth = Integrate_Romberg(this, reion_doptdepth_dz, 0.d0, zstart, &
        1d-5/this%CP%Accuracy%AccuracyBoost)

    end function GetReionizationOptDepth

    real(dl) function binary_search(this, func, goal, x1, x2, tol, widex1, widex2)
    ! This is about twice as inefficient as Brent
    class(CAMBdata) :: this
    procedure(state_function) :: func
    real(dl), intent(in) :: goal, x1, x2, tol
    real(dl), intent(in), optional :: widex1, widex2 ! Wider range in case of failure
    real(dl) try_t, try_b, avg, D_try, last_bot, last_top, diff
    integer count
    logical wide

    try_b = x1
    try_t = x2
    diff = tol*2
    count = 0
    wide = .false.
    do while (diff > tol)
        if (count > 100) then
            if (.not. wide .and. present(widex1)) then
                count = 0
                wide = .true.
                try_b = widex1
                try_t = widex2
            else
                call GlobalError(FormatString('binary_search (e.g for optical depth) did not converge: ' // &
                    'Base range %f-%f.', x1, x2), error_reionization)
                binary_search = 0
                return
            end if
        end if
        avg = (try_b + try_t)/2
        D_try = func(this, avg)
        count = count + 1
        if (D_try < goal) then
            try_b = avg
            last_bot = D_try
        else
            try_t = avg
            last_top = D_try
        end if
        diff = abs(D_try - goal)
    end do
    if (try_b == x1) last_bot = func(this, x1)
    if (try_t == x2) last_top = func(this, x2)
    binary_search = (try_t*(goal - last_bot) + try_b*(last_top - goal))/(last_top - last_bot)

    end function binary_search

    ! Sources
    function WindowKmaxForL(W, CP, ell) result(res)
    class(CAMBParams), intent(in) :: CP
    type(TRedWin), intent(in) :: W
    real(dl) res
    integer, intent(in) :: ell

    if (W%kind == window_lensing) then
        res = CP%Accuracy%AccuracyBoost*18*ell/W%chi0
    else
        ! On large scales power can be aliased from smaller, so make sure k goes up until at least the turnover
        ! in the matter power spectrum
        res = max(0.05_dl, 2.5*ell/W%chimin)
        ! Very narrow windows at low lmax also get power from radial modes up to k ~ 1/sigma_tau
        if (AccuracyTarget > 0) res = max(res, min(0.5_dl, 1/W%sigma_tau))
        res = CP%Accuracy%AccuracyBoost*res
    end if

    res = res*CP%Accuracy%KmaxBoost

    end function WindowKmaxForL

    function WindowKmaxNonLimber(W, CP, ell) result(res)
    ! k to which a window is integrated without Limber below its switch L = ell. Lensing kernels reach small
    ! chi, where k ~ l/chi: 18 l/chi0 left lensing C_l about 1% low just below the switch. The magnification
    ! source of number counts has the lensing kernel of the window (and only it goes beyond WindowKmaxForL).
    class(CAMBParams), intent(in) :: CP
    type(TRedWin), intent(in) :: W
    integer, intent(in) :: ell
    real(dl) res

    res = WindowKmaxForL(W, CP, ell)
    if (AccuracyTarget > 0) then
        if (W%kind == window_lensing) then
            res = 2*res
        else if (W%kind == window_counts .and. CP%SourceTerms%counts_lensing) then
            res = max(res, 2*CP%Accuracy%AccuracyBoost*CP%Accuracy%KmaxBoost*18*ell/W%chi0)
        end if
    end if

    end function WindowKmaxNonLimber

    function lSamples_CMBSamples(this) result(lCMB)
    ! The samples used for the CMB spectra: all, or those listed in cmb_ix when samples were added for windows
    class(lSamples), intent(in) :: this
    type(lSamples) :: lCMB

    lCMB%lmin = this%lmin
    lCMB%use_spline_template = this%use_spline_template
    lCMB%template_l_scale = this%template_l_scale
    if (allocated(this%cmb_ix)) then
        lCMB%nl = size(this%cmb_ix)
        lCMB%l = this%l(this%cmb_ix)
    else
        lCMB%nl = this%nl
        lCMB%l = this%l
    end if

    end function lSamples_CMBSamples

    function lSamples_indexOf(lSet, l)
    class(lSamples) :: lSet
    integer, intent(in) :: l
    integer lSamples_indexOf, i

    do i = 2, lSet%nl
        if (l < lSet%l(i)) then
            lSamples_indexOf = i - 1
            return
        end if
    end do
    lSamples_indexOf = lSet%nl

    end function lSamples_indexOf

    subroutine lSamples_init(this, State, lmin, max_l)
    ! This subroutines initializes lSet%l arrays. Other values will be interpolated.
    class(lSamples) :: this
    class(CAMBdata), target :: State
    integer, intent(in) :: lmin, max_l
    integer lind, lvar, step, top, bot, lmin_log
    integer, allocatable :: ls(:)
    real(dl) AScale, growth
    logical shift_penultimate

    allocate(ls(max_l))
    if (allocated(this%l)) deallocate(this%l)
    if (allocated(this%cmb_ix)) deallocate(this%cmb_ix)
    this%lmin = lmin
    this%use_spline_template = State%CP%use_cl_spline_template
    ! The template is adiabatic, so not used for pure isocurvature modes (1 is adiabatic, 0 is initial_vector)
    if (State%CP%Scalar_initial_condition > 1) then
        this%use_spline_template = .false.
    else if (State%CP%Scalar_initial_condition == 0 .and. allocated(State%CP%InitialConditionVector)) then
        if (State%CP%InitialConditionVector(1) == 0) this%use_spline_template = .false.
    end if
    this%template_l_scale = 1._dl
    if (this%use_spline_template) this%template_l_scale = State%lensing_template_l_scale()
    lmin_log = State%CP%min_l_logl_sampling
    associate(Accuracy => State%CP%Accuracy)
        if (State%scale < 1._dl - lsample_scale_tol) then
            AScale = State%scale/Accuracy%lSampleBoost
        else
            AScale = 1._dl/Accuracy%lSampleBoost
        end if

        if (Accuracy%lSampleBoost >= 50) then
            ! just do all of them
            lind = 0
            do lvar = lmin, max_l
                lind = lind + 1
                ls(lind) = lvar
            end do
            this%nl = lind
            allocate(this%l(lind))
            this%l = ls(1:lind)
            return
        end if

        ! Each block appends only values up to max_l; top always holds the nominal end of the last block,
        ! so once a block has been cut off at max_l the later blocks are empty.
        lind = 0
        call AddRange(lmin, 10, 1)

        if (Accuracy%AccurateReionization) then
            call AddRange(11, 14, 1)
            if (Accuracy%lSampleBoost > 1) then
                call AddRange(15, 37, 1)
            else if (AccuracyTarget > 0 .and. (State%CP%WantScalars .or. State%flat .and. State%CP%WantTensors)) then
                ! (flat tensors use the same values as scalars so that they can share a Bessel function table)
                call AddRange(15, 18, 1)
                call AddRange(19, 37, 2)
            else
                call AddRange(15, 37, 2)
            end if

            step = max(nint(5*AScale), 2)
            bot = 40
            top = bot + step*10
        else
            if (Accuracy%lSampleBoost > 1) then
                call AddRange(11, 15, 1)
            else
                call AddRange(12, 15, 3)
            end if
            step = max(nint(10*AScale), 3)
            bot = 15 + max(step/2, 2)
            top = bot + step*7
        end if
        call AddRange(bot, top, step)

        if (State%CP%Log_lvalues) then
            ! Useful for generating smooth things like 21cm to high l
            lvar = top + step
            step = max(nint(20*AScale), 4)
            do
                lvar = lvar + step
                if (lvar > max_l) exit
                lind = lind + 1
                ls(lind) = lvar
                step = nint(step*1.2) ! log spacing
            end do
            ! Always end exactly at max_l
            if (ls(lind) /= max_l) call AddRange(max_l, max_l, 1)
        else
            step = max(nint(20*AScale), 4)
            bot = top + step
            top = bot + step*2
            call AddRange(bot, top, step)
            ! Not in flat case so interpolation table is the same when using lower l_max
            shift_penultimate = .not. State%flat .and. max_l <= lmin_log .and. top < max_l

            if (top < max_l) then
                step = max(nint(25*AScale), 4)
                ! Get EE right around l=200 by putting extra point at 175
                bot = top + step
                top = bot + step
                call AddRange(bot, top, step)
            end if

            if (top < max_l) then
                if (.not. this%use_spline_template) then
                    step = max(nint(42*AScale), 7)
                else
                    step = max(nint(50*AScale), 7)
                end if
                bot = top + step
                call AddRange(bot, lmin_log, step)

                if (max_l > lmin_log) then
                    ! Above lmin_log the unlensed C_L are smoothly damping. The default initial
                    ! step ~ 400 with 1.5x growth produces few, widely-spaced samples just above
                    ! lmin_log where the unlensed is not yet exponentially small, driving lensed
                    ! C_L interpolation errors. Use a smaller initial step and slower growth
                    ! when AccuracyTarget is on for lensed scalar CMB.
                    if (AccuracyTarget > 0 .and. State%CP%Want_CMB .and. State%CP%WantScalars) then
                        step = max(nint(100*AScale), 50)
                        growth = 1.1_dl
                    else
                        step = max(nint(400*AScale), 50)
                        growth = 1.5_dl
                    end if
                    lvar = ls(lind)
                    do
                        lvar = lvar + step
                        if (lvar > max_l) exit
                        lind = lind + 1
                        ls(lind) = lvar
                        step = nint(step*growth) ! log spacing
                    end do
                    ! (never above max_l, for lens_output_margin < lens_convolution_gap)
                    lvar = min(max_l, max_l - (State%CP%lens_output_margin - lens_convolution_gap))
                    if (ls(lind) < lvar) then
                        ! Try to keep lensed spectra up to specified lmax
                        lind = lind + 1
                        ls(lind) = lvar
                    else if (ls(lind) - ls(lind - 1) > State%CP%lens_output_margin - lens_convolution_gap) then
                        ls(lind) = lvar
                    end if
                end if
            end if
            ! Always end exactly at max_l
            if (ls(lind) /= max_l) call AddRange(max_l, max_l, 1)
            if (shift_penultimate) ls(lind - 1) = int(max_l + ls(lind - 2))/2
            if (top <= max_l .and. State%CP%WantScalars .and. .not. State%CP%DoLensing) then
                ! Unlensed spectra are output right up to max_l, where the natural spline end condition is only
                ! accurate for the oscillating C_l if the last intervals are short
                step = max(nint(15*AScale), 2)
                lind = lind - 1
                do lvar = max_l - 2*step, max_l - step, step
                    if (lvar > ls(lind) + step/2) call AddRange(lvar, lvar, 1)
                end do
                ! (when both are too close to the sample below them, the last interval is still too long)
                if (max_l - ls(lind) > step) call AddRange((ls(lind) + max_l)/2, (ls(lind) + max_l)/2, 1)
                call AddRange(max_l, max_l, 1)
            end if
        end if
        if (State%num_redshiftwindows > 0 .and. AccuracyTarget > 0) call ResolveWindowBAO
    end associate
    this%nl = lind
    allocate(this%l, source=ls(1:lind))

    contains

    subroutine ResolveWindowBAO
    ! Number count and 21cm windows narrower than a few BAO scales have C_l oscillating with period
    ! 2 pi chi/r_s (chi the window distance), out to l ~ k chi where the BAO in P(k) have damped away.
    ! Subdivide longer gaps so each period has about six samples (spline error ~1e-3 of the BAO amplitude).
    real(dl), parameter :: r_bao = 147._dl, k_bao_max = 0.35_dl
    integer, allocatable :: old(:), cmb_ix(:)
    integer i, j, n, cap

    old = ls(1:lind)
    allocate(cmb_ix(size(old)))
    cmb_ix(1) = 1
    lind = 1
    do i = 2, size(old)
        cap = huge(cap)
        do j = 1, State%num_redshiftwindows
            associate(W => State%Redshift_W(j))
                if (W%kind /= window_lensing .and. W%sigma_tau < 3*r_bao .and. old(i - 1) < k_bao_max*W%chi0) &
                    cap = min(cap, max(2, nint(AScale*W%chi0/r_bao)))
            end associate
        end do
        n = (old(i) - old(i - 1) - 1)/cap + 1
        do j = 1, n
            lind = lind + 1
            ls(lind) = old(i - 1) + (j*(old(i) - old(i - 1)))/n
        end do
        cmb_ix(i) = lind
    end do
    if (lind > size(old)) call move_alloc(cmb_ix, this%cmb_ix)

    end subroutine ResolveWindowBAO

    subroutine AddRange(first, last, step)
    ! Append first, first+step, ... up to last, dropping any values above max_l
    integer, intent(in) :: first, last, step
    integer l

    do l = first, min(last, max_l), step
        lind = lind + 1
        ls(lind) = l
    end do

    end subroutine AddRange

    end subroutine lSamples_init

    subroutine InterpolateClArr(lSet, iCl, all_Cl, max_index)
    class(lSamples), intent(in) :: lSet
    real(dl), intent(in) :: iCl(1:*)
    real(dl), intent(out) :: all_Cl(lSet%lmin:*)
    integer, intent(in), optional :: max_index
    integer il, llo, lhi, xi
    real(dl) ddCl(lSet%nl)
    real(dl) xl(lSet%nl)
    real(dl) a0, b0, ho
    integer max_ind

    max_ind = PresentDefault(lSet%nl, max_index)

    if (max_ind > lSet%nl) call MpiStop('Wrong max_ind in InterpolateClArr')

    if (max_ind == 1) then
        ! Single sample (max_l = lmin), nothing to interpolate
        all_Cl(lSet%lmin) = iCl(1)
        return
    end if

    xl = real(lSet%l(1:lSet%nl), dl)
    call cubic_spline_second_derivs(xl, iCl, max_ind, ddCl)

    llo = 1
    do il = lSet%lmin, lSet%l(max_ind)
        xi = il
        if ((xi > lSet%l(llo + 1)) .and. (llo < max_ind)) then
            llo = llo + 1
        end if
        lhi = llo + 1
        associate(llo_l => lSet%l(llo), lhi_l => lSet%l(lhi), &
            iCl_llo => iCl(llo), iCl_lhi => iCl(lhi), &
            ddCl_llo => ddCl(llo), ddCl_lhi => ddCl(lhi))
            ho = lhi_l - llo_l
            a0 = (lhi_l - xi)/ho
            b0 = 1._dl - a0

            all_Cl(il) = a0*iCl_llo + b0*iCl_lhi - a0*b0*((1._dl + a0)*ddCl_llo + &
                (1._dl + b0)*ddCl_lhi)*ho*ho/6
        end associate
    end do

    end subroutine InterpolateClArr

    subroutine InterpolateClArrTemplated(lSet, iCl, all_Cl, max_ind, template_index)
    class(lSamples), intent(in) :: lSet
    real(dl), intent(in) :: iCl(*)
    real(dl), intent(out) :: all_Cl(lSet%lmin:*)
    integer, intent(in) :: max_ind
    integer, intent(in), optional :: template_index
    integer maxdelta, il
    real(dl) template_scale
    real(dl) DeltaCL(lSet%nl)
    real(dl), allocatable :: tmpall(:), template_cl(:)

    if (max_ind > lSet%nl) call MpiStop('Wrong max_ind in InterpolateClArrTemplated')
    if (lSet%use_spline_template .and. present(template_index)) then
        if (template_index <= 3) then
            ! interpolate only the difference between the C_l and an accurately interpolated template.
            ! Using unlensed for template, seems to be good enough
            ! The template is shifted in l by the acoustic peak-scale ratio, with fitted amplitude.
            maxdelta = max_ind
            template_scale = lSet%template_l_scale
            do while (maxdelta > 1 .and. lSet%l(maxdelta)/template_scale > lmax_extrap_highl)
                maxdelta = maxdelta - 1
            end do
            if (lSet%l(maxdelta)/template_scale > lmax_extrap_highl) then
                call lSet%InterpolateClArr(iCl, all_Cl, max_ind)
                return
            end if

            allocate(template_cl(lSet%lmin:lSet%l(maxdelta)))
            do il = lSet%lmin, lSet%l(maxdelta)
                template_cl(il) = HighLTemplateAt(il/template_scale, template_index)
            end do
            call FitTemplateAmplitude
            do il = 1, maxdelta
                DeltaCL(il) = iCl(il) - template_cl(lSet%l(il))
            end do

            call lSet%InterpolateClArr(DeltaCL, all_Cl, maxdelta)

            all_Cl(lSet%lmin:lSet%l(maxdelta)) = all_Cl(lSet%lmin:lSet%l(maxdelta)) + template_cl
            deallocate(template_cl)

            if (maxdelta < max_ind) then
                ! directly interpolate high L where no template (doesn't effect lensing spectrum much anyway)
                allocate(tmpall(lSet%lmin:lSet%l(max_ind)))
                call lSet%InterpolateClArr(iCl, tmpall, max_ind)
                ! overlap to reduce interpolation artefacts
                all_Cl(lSet%l(max(1, maxdelta - 2)):lSet%l(max_ind)) = &
                    tmpall(lSet%l(max(1, maxdelta - 2)):lSet%l(max_ind))
                deallocate(tmpall)
            end if
            return
        end if
    end if

    call lSet%InterpolateClArr(iCl, all_Cl, max_ind)

    contains

    subroutine FitTemplateAmplitude
    ! Multiply template_cl by the linear function of l that best fits the sampled C_l (weighted least squares).
    ! Models differ from the template in amplitude and damping, and the oscillations left in the difference would
    ! otherwise dominate the interpolation error. The same linear function is used outside the fitted range, as a kink
    ! in the difference would give interpolation errors.
    integer, parameter :: fit_lmin = 100, fit_lmax = 4000, slope_min_lmax = 1000
    ! The template EE is not accurate above this, and crosses zero at about 7000
    integer, parameter :: template_fit_lmax = 6000
    ! Smallest factor relative to that at fit_lmin, as linear functions for models with more damping can become negative
    real(dl), parameter :: min_factor = 0.02_dl
    integer :: i, l_bottom, l_top
    real(dl) :: x, w, t, y, det, amp, slope, s0, s1, s2, r0, r1, factor

    l_bottom = min(fit_lmin, lSet%l(maxdelta)/2)
    l_top = 0
    s0 = 0
    s1 = 0
    s2 = 0
    r0 = 0
    r1 = 0
    do i = 1, maxdelta
        associate(l => lSet%l(i))
            if (l < l_bottom .or. l > fit_lmax .or. l > template_fit_lmax*template_scale) cycle
            if (template_index == C_Cross) then
                w = HighLTemplateAt(l/template_scale, C_Temp)*HighLTemplateAt(l/template_scale, C_E)
            else
                w = template_cl(l)**2
            end if
            if (w <= 0) cycle
            l_top = l
            x = real(l - fit_lmin, dl)/fit_lmax
            t = template_cl(l)
            y = iCl(i)
            s0 = s0 + t**2/w
            s1 = s1 + x*t**2/w
            s2 = s2 + x**2*t**2/w
            r0 = r0 + t*y/w
            r1 = r1 + x*t*y/w
        end associate
    end do
    if (s0 <= 0) return
    det = s0*s2 - s1**2
    if (l_top >= slope_min_lmax .and. det > 0) then
        amp = (s2*r0 - s1*r1)/det
        slope = (s0*r1 - s1*r0)/det
    else
        ! too short a range to constrain the slope
        amp = r0/s0
        slope = 0
    end if
    do i = lSet%lmin, lSet%l(maxdelta)
        factor = amp + slope*(i - fit_lmin)/fit_lmax
        ! (smooth, and changes factors that are not small very little)
        if (amp > 0) factor = (factor + sqrt(factor**2 + 4*(min_factor*amp)**2))/2
        template_cl(i) = template_cl(i)*factor
    end do

    end subroutine FitTemplateAmplitude

    end subroutine InterpolateClArrTemplated

    pure subroutine Thermo_table_index(this, tau, i, d)
    ! Index into the log-spaced thermal history tables, and fractional offset within the step
    class(TThermoData), intent(in) :: this
    real(dl), intent(in) :: tau
    integer, intent(out) :: i
    real(dl), intent(out) :: d

    d = log(tau/this%tauminn)*this%dlntau_inv + 1._dl
    i = int(d)
    d = d - i

    end subroutine Thermo_table_index

    pure function cubic_horner(c, d) result(y)
    ! Cubic in d from the pre-computed Horner coefficients
    real(dl), intent(in) :: c(4), d
    real(dl) y

    y = c(1) + d*(c(2) + d*(c(3) + d*c(4)))

    end function cubic_horner

    subroutine Thermo_values(this, tau, a, cs2b, opacity, dopacity)
    ! Compute unperturbed sound speed squared,
    ! and ionization fraction by interpolating pre-computed tables.
    ! If requested also get time derivative of opacity
    class(TThermoData) :: this
    real(dl), intent(in) :: tau
    real(dl), intent(out) :: a, cs2b, opacity
    real(dl), intent(out), optional :: dopacity
    integer i
    real(dl) d

    call Thermo_table_index(this, tau, i, d)
    if (i < 1) then
        ! Linear interpolation if out of bounds (should not occur).
        write(*, *) 'tau, taumin = ', tau, this%tauminn
        call MpiStop('thermo out of bounds')
    else if (i >= this%nthermo) then
        cs2b = this%cs2(this%nthermo)
        opacity = this%dotmu(this%nthermo)
        a = 1
        if (present(dopacity)) then
            dopacity = this%ddotmu(this%nthermo)/(tau*this%dlntau)
        end if
    else
        associate(horner => this%thermo_horner(i))
            cs2b = cubic_horner(horner%cs2b, d)
            opacity = cubic_horner(horner%opacity, d)
            a = cubic_horner(horner%a, d)*tau
            if (present(dopacity)) dopacity = cubic_horner(horner%dopacity, d)/(tau*this%dlntau)
        end associate
    end if

    end subroutine Thermo_values

    subroutine Thermo_expansion_values(this, tau, a, adot, opacity)
    class(TThermoData) :: this
    real(dl), intent(in) :: tau
    real(dl), intent(out) :: a, adot, opacity
    integer i
    real(dl) d

    call Thermo_table_index(this, tau, i, d)
    if (i < 1) then
        call MpiStop('thermo out of bounds')
    else if (i >= this%nthermo) then
        opacity = this%dotmu(this%nthermo)
        a = 1
        adot = this%adot(this%nthermo)
    else
        associate(horner => this%thermo_horner(i))
            a = cubic_horner(horner%a, d)*tau
            opacity = cubic_horner(horner%opacity, d)
            adot = (this%adot(i) + d*(this%dadot(i) + d*(3*(this%adot(i + 1) - this%adot(i)) &
                - 2*this%dadot(i) - this%dadot(i + 1) + d*(this%dadot(i) + this%dadot(i + 1) &
                + 2*(this%adot(i) - this%adot(i + 1))))))
        end associate
    end if

    end subroutine Thermo_expansion_values

    function Thermo_DiffusionToTime(this, length2) result(tau)
    ! Time when the square of the photon diffusion length is length2 (later than today if never)
    class(TThermoData) :: this
    real(dl), intent(in) :: length2
    real(dl) tau
    integer lo, hi, mid

    lo = 1
    hi = this%nthermo
    tau = 2*this%tauminn*exp((hi - 1)*this%dlntau)
    if (this%diffusion_length2(hi) <= length2) return
    do while (hi - lo > 1)
        mid = (lo + hi)/2
        if (this%diffusion_length2(mid) > length2) then
            hi = mid
        else
            lo = mid
        end if
    end do
    tau = this%tauminn*exp((lo - 1 + (length2 - this%diffusion_length2(lo)) &
        /(this%diffusion_length2(hi) - this%diffusion_length2(lo)))*this%dlntau)

    end function Thermo_DiffusionToTime

    function Thermo_OpacityToTime(this, opacity)
    class(TThermoData) :: this
    real(dl), intent(in) :: opacity
    integer j
    real(dl) Thermo_OpacityToTime
    ! The answer is approximate (first table point below the opacity). Coarse steps first, as the table is long
    j = 1
    do while (j + 100 < this%nthermo)
        if (this%dotmu(j + 100) <= opacity) exit
        j = j + 100
    end do
    do while (j < this%nthermo)
        if (this%dotmu(j) <= opacity) exit
        j = j + 1
    end do

    Thermo_OpacityToTime = exp((j - 1)*this%dlntau)*this%tauminn

    end function Thermo_OpacityToTime

    subroutine Thermo_Init(this, State, taumin)
    !  Compute and save unperturbed baryon temperature and ionization fraction
    !  as a function of time.  With nthermo=10000, xe(tau) has a relative
    ! accuracy (numerical integration precision) better than 1.e-5.
    use constants
    use StringUtils
    class(TThermoData) :: this
    class(CAMBdata), target :: State
    real(dl), intent(in) :: taumin
    integer nthermo
    real(dl) bg_ratio
    real(dl) tau01, a0, barssc, dtau
    real(dl) tau, a, a2
    real(dl) adot, fe, thomc0
    real(dl) dtbdla, vfi, cf1, maxvis, vis, z_scale
    integer ncount, i, j1, iv, ns
    real(dl), allocatable :: spline_data(:)
    real(dl) last_dotmu, om
    real(dl) a_verydom
    real(dl) awin_lens1p, awin_lens2p, dwing_lens, rs, DA
    real(dl) da_lin ! linear scale factor step used when inverting tau(a)
    real(dl) a_eq, rs_eq, tau_eq, rstar
    integer noutput
    type(CalWins), dimension(:), allocatable, target :: RW
    real(dl) awin_lens1(State%num_redshiftwindows), awin_lens2(State%num_redshiftwindows)
    real(dl) Tspin, Trad, rho_fac, window, tau_eps
    integer transfer_ix(State%CP%Transfer%PK_num_redshifts)
    integer RW_i, j2
    real(dl) Tb21cm, winamp, z, background_boost
    character(len=:), allocatable :: outstr
    real(dl), allocatable :: taus(:), dcs2(:)
    real(dl), allocatable :: xe_a(:), sdotmu(:), opts(:)
    real(dl) dSF1, dSF2, delta, sf1, sf2
    real(dl), allocatable :: scale_factors(:), times(:), dt(:)
    ! Thermodynamic sound-speed temporaries.
    real(dl) :: T_reion, denom, yheat, Tg, muinv, cs2_orig, cs2_heat, Tb_orig, xe_HHeI
    logical :: thermo_use_omp
    type(TCubicSpline) :: dotmuSp
    integer ninverse, nlin, j_maxvis
    real(dl) dlna, zstar_min, zstar_max
    real(dl) reion_z_start, reion_z_complete
    real(dl) rayleigh_kappa(max_rayleigh_orders)
    logical rayleigh_as_thomson
    real(dl), allocatable :: rayleigh_opacity(:, :)
    type(CAMBParams), pointer :: CP

    CP => State%CP
    thermo_use_omp = .false.
    !$ thermo_use_omp = omp_get_max_threads() > 1
    this%has_lensing_windows = .false.

    ! Allocate memory outside parallel region to keep ifort happy
    background_boost = CP%Accuracy%BackgroundTimeStepBoost*CP%Accuracy%AccuracyBoost
    if (background_boost > 20 .and. print_fortran_warnings) then
        write(*, *) 'Warning: very small time steps can give less accurate spline derivatives'
        write(*, *) 'e.g. around reionization if not matched very smoothly'
    end if
    ! Higher q starts earlier; scale by log(taumin) so actual step size is not made worse by increasing k_max
    nthermo = nint(thermal_history_def_timesteps*log(1.4e4/taumin)/log(1.4e4/2e-4)*background_boost)
    this%tauminn = 0.95d0*taumin
    this%dlntau = log(State%tau0/this%tauminn)/(nthermo - 1)

    do RW_i = 1, State%num_redshiftwindows
        ! Make sure steps small enough for any features in source window functions
        associate(win => State%Redshift_W(RW_i))
            if ((win%kind /= window_21cm .or. .not. CP%transfer_21cm_cl) .and. &
                win%sigma_tau/5/background_boost < win%tau*(exp(this%dlntau) - 1)) then
                this%dlntau = log(win%sigma_tau/5/background_boost/win%tau + 1)
                nthermo = nint(log(State%tau0/this%tauminn)/this%dlntau) + 1
                this%dlntau = log(State%tau0/this%tauminn)/(nthermo - 1)
            end if
        end associate
    end do
    this%nthermo = nthermo
    this%dlntau_inv = 1/this%dlntau
    if (allocated(this%Rayleigh)) deallocate(this%Rayleigh)
    call this%InitRayleigh(State)
    ! (test hook: opacity at one frequency added to the Thomson opacity)
    rayleigh_as_thomson = CP%Rayleigh%max_power == 0 .and. CP%Rayleigh%test_frequency /= 0
    if (allocated(this%Rayleigh)) allocate(rayleigh_opacity(this%Rayleigh%n, nthermo), source=0._dl)
    allocate(spline_data(nthermo), sdotmu(nthermo), dcs2(nthermo))

    if (allocated(this%tb)) then
        ! nested: .and. does not short-circuit, and size() of an unallocated array is invalid
        if (this%nthermo /= size(this%tb)) then
            deallocate(this%ScaleFactor, this%cs2, this%ddotmu)
            deallocate(this%adot, this%dadot)
            deallocate(this%tb, this%xe, this%emmu, this%dotmu)
            deallocate(this%demmu, this%dddotmu, this%ddddotmu)
            deallocate(this%thermo_horner)
            if (dowinlens .and. allocated(this%winlens)) deallocate(this%winlens, this%dwinlens)
        end if
    end if
    if (.not. allocated(this%tb)) then
        allocate(this%ScaleFactor(nthermo), this%cs2(nthermo), this%ddotmu(nthermo))
        allocate(this%adot(nthermo), this%dadot(nthermo))
        allocate(this%tb(nthermo), this%xe(nthermo), this%emmu(nthermo), this%dotmu(nthermo))
        allocate(this%demmu(nthermo), this%dddotmu(nthermo), this%ddddotmu(nthermo))
        allocate(this%thermo_horner(nthermo))
        if (dowinlens) allocate(this%winlens(nthermo), this%dwinlens(nthermo))
    end if

    if (State%num_redshiftwindows > 0) then
        allocate(this%redshift_time(nthermo), this%dredshift_time(nthermo))
        allocate(this%arhos_fac(nthermo), this%darhos_fac(nthermo), this%ddarhos_fac(nthermo))
        allocate(RW(State%num_redshiftwindows))
    end if

    do RW_i = 1, State%num_redshiftwindows
        associate(RedWin => State%Redshift_W(RW_i))
            RedWin%tau_start = 0
            RedWin%tau_end = State%tau0
            if (RedWin%kind == window_lensing .or. RedWin%kind == window_counts &
                .and. CP%SourceTerms%counts_lensing) then
                allocate(RW(RW_i)%awin_lens(nthermo))
                allocate(RW(RW_i)%dawin_lens(nthermo))
                RW(RW_i)%awin_lens(1) = 0
            end if
        end associate
    end do
    om = (State%grhob + State%grhoc)/ &
        sqrt(3*(State%grhog + sum(State%grhormass(1:CP%Nu_mass_eigenstates)) + State%grhornomass))
    a0 = this%tauminn*State%adotrad*(1 + om*this%tauminn/4)
    ninverse = nint(background_boost*log(1/a0)/log(1/2d-10)*4000)
    if (.not. CP%DarkEnergy%is_cosmological_constant) ninverse = ninverse*2

    nlin = ninverse/2
    allocate(scale_factors(ninverse + nlin))
    allocate(times(ninverse + nlin))
    allocate(dt(ninverse + nlin))
    allocate(taus(nthermo), xe_a(nthermo))

    ! (Do not use NUM_THREADS(2) for these small regions: with gfortran the other threads are then ended, and have to be
    ! started again for the next region, which takes over 1ms with 20 threads on Windows)
    !$OMP PARALLEL SECTIONS DEFAULT(SHARED), IF(thermo_use_omp)
    !$OMP SECTION
    call CP%Recomb%Init(State, WantTSpin=CP%Do21cm .or. CP%Evolve_delta_Ts) ! slowest individual step

    if (CP%Evolve_delta_xe) this%recombination_saha_tau = State%TimeOfz(CP%Recomb%get_Saha_z(), tol=1e-4_dl)
    if (CP%Evolve_baryon_cs .or. CP%Evolve_delta_xe .or. CP%Evolve_delta_Ts .or. CP%Do21cm) &
        this%recombination_Tgas_tau = State%TimeOfz(1/CP%Recomb%min_a_evolve_Tm - 1, tol=1e-4_dl)

    !$OMP SECTION
    ! Do other stuff while recombination calculating
    awin_lens1 = 0
    awin_lens2 = 0
    transfer_ix = 0

    call init_unit_grid_pade_derivative(spline_data, nthermo)

    this%tight_tau = 0
    this%actual_opt_depth = 0
    ncount = 0
    this%z_drag = 0.d0
    thomc0 = Compton_CT*CP%TCMB**4
    this%r_drag0 = 3.d0/4.d0*State%grhob/State%grhog
    last_dotmu = 0

    this%matter_verydom_tau = 0
    a_verydom = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeSwitchBoost &
        *5*(State%grhog + State%grhornomass)/State%grhom_early
    if (CP%Reion%Reionization) then
        call CP%Reion%get_timesteps(State%reion_n_steps, reion_z_start, reion_z_complete)
        State%reion_tau_start = max(0.05_dl, State%TimeOfz(reion_z_start, 1d-3))
        ! Time when a very small reionization fraction (assuming tanh fitting)
        State%reion_tau_complete = min(State%tau0, &
            State%reion_tau_start + State%DeltaTime(1/(1 + reion_z_start), 1/(1.d0 + reion_z_complete), 1d-3))
    else
        State%reion_tau_start = State%tau0
        State%reion_tau_complete = State%tau0
    end if
    !  Initial conditions: assume radiation-dominated universe.
    !  Assume that any entropy generation occurs before tauminn.
    !  This gives wrong temperature before pair annihilation, but
    !  the error is harmless.

    ! Get scale factor as function of time by inverting tau(a)
    dlna = log(0.2_dl/a0)/(ninverse - 1)
    do i = 2, ninverse - 1
        scale_factors(1 + i) = a0*exp((i - 1)*dlna)
    end do
    scale_factors(1) = a0
    scale_factors(2) = a0*exp(dlna/3)
    da_lin = 0.8_dl/(nlin - 2)
    do i = 1, nlin - 2
        scale_factors(ninverse + i) = 0.2_dl + (i - 1)*da_lin
    end do
    scale_factors(ninverse + nlin - 1) = 0.9_dl + 0.1_dl*scale_factors(ninverse + nlin - 2)
    scale_factors(ninverse + nlin) = 1
    do i = 1, ninverse + nlin
        dt(i) = dtauda(State, scale_factors(i))
    end do
    call this%ScaleFactorAtTime%Init(scale_factors, dt)
    call this%ScaleFactorAtTime%IntegralArray(times(2), first_index=2)
    times(1) = this%tauminn
    times(2:) = times(2:) + 2*(sqrt(1 + om*scale_factors(2)/State%adotrad) - 1)/om
    times(ninverse + nlin) = State%tau0
    call this%ScaleFactorAtTime%Init(times, scale_factors)
    taus(1) = this%tauminn
    do i = 2, nthermo - 1
        taus(i) = this%tauminn*exp((i - 1)*this%dlntau)
    end do
    taus(nthermo) = State%tau0
    call this%ScaleFactorAtTime%Array(taus(2:), this%ScaleFactor(2:))
    this%ScaleFactor(1) = a0
    this%ScaleFactor(nthermo) = 1
    this%adot(1) = 1/dtauda(State, a0)
    if (State%num_redshiftwindows > 0) then
        this%redshift_time(1) = 1._dl/a0 - 1._dl
        this%arhos_fac(1) = 0
    end if

    tau01 = this%tauminn
    do i = 2, nthermo
        ! Get recombination-independent parts of background now as function of conformal time tau
        ! Now at the log spaced time steps
        tau = taus(i)
        dtau = tau - tau01
        a = this%ScaleFactor(i)
        adot = 1/dtauda(State, a)
        this%adot(i) = adot
        if (this%matter_verydom_tau == 0 .and. a > a_verydom) then
            this%matter_verydom_tau = tau
        end if
        z = 1._dl/a - 1._dl
        if (State%num_redshiftwindows > 0) then
            this%redshift_time(i) = z
            if (a <= 1d-4) this%arhos_fac(i) = 0
            do RW_i = 1, State%num_redshiftwindows
                associate(win => RW(RW_i), RedWin => State%Redshift_W(RW_i))
                    if (a > 1d-4) then
                        window = RedWin%Window%Window_f_a(a, winamp)

                        if (RedWin%kind == window_lensing .or. RedWin%kind == window_counts &
                            .and. CP%SourceTerms%counts_lensing) then
                            if (State%tau0 - tau > 2) then
                                dwing_lens = adot*window*dtau
                                awin_lens1(RW_i) = awin_lens1(RW_i) + dwing_lens
                                awin_lens2(RW_i) = awin_lens2(RW_i) + dwing_lens/(State%tau0 - tau)
                                win%awin_lens(i) = awin_lens1(RW_i)/(State%tau0 - tau) - awin_lens2(RW_i)
                            else
                                win%awin_lens(i) = 0
                            end if
                        end if

                        if (RedWin%tau_start == 0 .and. winamp > 1e-8) then
                            RedWin%tau_start = tau01
                        else if (RedWin%tau_start /= 0 .and. RedWin%tau_end == State%tau0 .and. winamp < 1e-8) then
                            RedWin%tau_end = min(State%tau0, tau + dtau)
                            if (DebugMsgs) call WriteFormat('Window %d: tau1 = %f, tau2 = %f', &
                                RW_i, RedWin%tau_start, RedWin%tau_end)
                        else if (RedWin%tau_end /= State%tau0 .and. winamp > 1e-8) then
                            ! window with separate peaks: not the end yet
                            RedWin%tau_end = State%tau0
                        end if
                    else
                        if (RedWin%kind == window_lensing .or. RedWin%kind == window_counts &
                            .and. CP%SourceTerms%counts_lensing) then
                            win%awin_lens(i) = 0
                        end if
                    end if
                end associate
            end do
        end if
        if (CP%WantTransfer .and. CP%Do21cm .and. CP%transfer_21cm_cl) then
            do RW_i = 1, CP%Transfer%PK_num_redshifts
                if (z < CP%Transfer%PK_redshifts(RW_i) .and. transfer_ix(RW_i) == 0) then
                    transfer_ix(RW_i) = i
                end if
            end do
        end if
        tau01 = tau
    end do
    do RW_i = 1, State%num_redshiftwindows
        associate(win => RW(RW_i))
            if (State%Redshift_W(RW_i)%kind == window_lensing .or. &
                State%Redshift_W(RW_i)%kind == window_counts .and. CP%SourceTerms%counts_lensing) then
                if (awin_lens1(RW_i) /= 0._dl) then
                    this%has_lensing_windows = .true.
                    State%Redshift_W(RW_i)%has_lensing_window = .true.
                    if (FeedbackLevel > 0) write(*, '(I1," Int W              = ",f9.6)') RW_i, awin_lens1(RW_i)
                    win%awin_lens = win%awin_lens/awin_lens1(RW_i)
                else
                    State%Redshift_W(RW_i)%has_lensing_window = .false.
                end if
            else
                State%Redshift_W(RW_i)%has_lensing_window = .false.
            end if
        end associate
    end do
    !$OMP END PARALLEL SECTIONS

    if (global_error_flag /= 0) then
        call free_window_temps
        return
    end if

    call CP%Recomb%xe_Tm(a0, this%xe(1), this%tb(1))
    barssc = barssc0*(1._dl - 0.75d0*CP%Yhe + (1._dl - CP%Yhe)*this%xe(1))
    this%cs2(1) = 4._dl/3._dl*barssc*this%tb(1)
    this%dotmu(1) = this%xe(1)*State%akthom/a0**2

    do i = 2, nthermo
        call CP%Recomb%xe_Tm(this%ScaleFactor(i), xe_a(i), this%tb(i))
    end do

    do i = 2, nthermo
        tau = taus(i)
        a = this%ScaleFactor(i)
        a2 = a*a
        adot = this%adot(i)

        if (State%num_redshiftwindows > 0) then
            if (a > 1d-4) then
                if (CP%Do21cm) then
                    Tspin = CP%Recomb%T_s(a)
                    Trad = CP%TCMB/a
                    rho_fac = line21_const*State%Nnow/a**3
                    tau_eps = a*line21_const*State%Nnow/a**3/(adot/a)/Tspin/1000
                    this%arhos_fac(i) = (1 - exp(-tau_eps))/tau_eps*a*rho_fac*(1 - Trad/Tspin)/(adot/a)
                    ! arhos_fac(i) = a*rho_fac*(1 - Trad/Tspin)/(adot/a)
                else
                    rho_fac = State%grhoc/(a2*a)
                    this%arhos_fac(i) = a*rho_fac/(adot/a)
                end if
            end if
        end if

        ! If there is re-ionization, smoothly increase xe to the
        ! requested value.
        if (CP%Reion%Reionization .and. tau > State%reion_tau_start) then
            if (ncount == 0) then
                ncount = i - 1
            end if
            this%xe(i) = CP%Reion%x_e(1/a - 1, tau, this%xe(ncount))
            if (CP%Accuracy%AccurateReionization .and. CP%WantDerivedParameters) then
                this%dotmu(i) = (xe_a(i) - this%xe(i))*State%akthom/a2

                if (last_dotmu /= 0) then
                    this%actual_opt_depth = this%actual_opt_depth &
                        - 2._dl*(tau - taus(i - 1))/(1._dl/this%dotmu(i) + 1._dl/last_dotmu)
                end if
                last_dotmu = this%dotmu(i)
            end if
        else
            this%xe(i) = xe_a(i)
        end if

        fe = (1._dl - CP%Yhe)*xe_a(i)/(1._dl - 0.75d0*CP%Yhe + (1._dl - CP%Yhe)*xe_a(i))
        if (a*this%tb(i) - CP%TCMB < -1e-8) then
            dtbdla = -2._dl*this%tb(i) - thomc0*fe/adot*(a*this%tb(i) - CP%TCMB)/a**3
        else
            ! coupled to the photon temperature
            dtbdla = -this%tb(i)
        end if
        barssc = barssc0*(1._dl - 0.75d0*CP%Yhe + (1._dl - CP%Yhe)*xe_a(i))
        cs2_orig = barssc*this%tb(i)*(1 - dtbdla/this%tb(i)/3._dl)

        Tb_orig = this%tb(i)
        if (CP%Reion%Reionization .and. CP%Reion%include_heating .and. tau > State%reion_tau_start) then
            ! Reionization heating model: smoothly raise Tb to T_reion following x_e shape
            ! and map cs^2 smoothly from the original formula to ideal-gas form.
            ! Use mu^{-1} = (1 - 0.75 Y_He) + (1 - Y_He) x_e.
            T_reion = CP%Reion%reion_temperature
            ! yheat follows the H + first-He reionization x_e shape: 0 before reionization,
            ! ->1 when x_e reaches 1 + fHe (hydrogen and first helium fully ionized). These are
            ! assumed to track each other in the default model, so heating completes together
            ! with them rather than partway through (when x_e~1) as it would if normalized to 1.
            xe_HHeI = 1._dl + State%fHe
            denom = max(1.0d-12, xe_HHeI - xe_a(i))
            yheat = (this%xe(i) - xe_a(i))/denom
            if (yheat < 0) yheat = 0
            if (yheat > 1) yheat = 1
            if (yheat > 0) then
                Tg = Tb_orig + yheat*(T_reion - Tb_orig)
                this%tb(i) = Tg
                muinv = (1._dl - 0.75d0*CP%Yhe + (1._dl - CP%Yhe)*this%xe(i))
                cs2_heat = (5._dl/3._dl)*barssc0*muinv*Tg
                ! Smooth mapping
                this%cs2(i) = (1._dl - yheat)*cs2_orig + yheat*cs2_heat
            else
                this%cs2(i) = cs2_orig
            end if
        else
            !  Approximate Baryon sound speed squared (over c**2).
            !  Use pre-reionization ionization fraction for cs2-related terms for consistency
            !  (not correct, but avoids odd behaviour at very high k)
            !  https://github.com/cmbant/CAMB/issues/171
            this%cs2(i) = cs2_orig
        end if

        ! Calculation of the visibility function
        this%dotmu(i) = this%xe(i)*State%akthom/a2

        if (allocated(this%Rayleigh)) then
            ! Rayleigh scattering is neglected after reionization starts
            this%Rayleigh%B(i) = 0
            if (tau < State%reion_tau_start) this%Rayleigh%B(i) = Rayleigh_B(State, a, xe_a(i))
            call RayleighScaled(this%Rayleigh, a, this%Rayleigh%B(i), rayleigh_kappa)
            rayleigh_opacity(:, i) = rayleigh_kappa(1:this%Rayleigh%n)
            if (rayleigh_as_thomson) this%dotmu(i) = this%dotmu(i) &
                + sum(this%Rayleigh%moments(1:this%Rayleigh%n)*rayleigh_opacity(:, i))
        end if

        ! Latest end of tight coupling: limit on 1/(tau*opacity), which matters at low k
        if (this%tight_tau == 0 .and. 1/(tau*this%dotmu(i)) > 0.005_dl/max(CP%Accuracy%AccuracyBoost, 1._dl)) &
            this%tight_tau = tau
    end do

    if (allocated(this%diffusion_length2)) deallocate(this%diffusion_length2)
    allocate(this%diffusion_length2(nthermo))
    this%diffusion_length2(1) = 0
    do i = 2, nthermo
        ! d(1/k_D^2)/dtau = [R^2 + 16/15*(1 + R)]/[6*opacity*(1 + R)^2], R = 3*rho_b/(4*rho_g)
        bg_ratio = 0.75_dl*State%grhob/State%grhog*this%ScaleFactor(i)
        this%diffusion_length2(i) = this%diffusion_length2(i - 1) + this%dlntau*taus(i) &
            *(bg_ratio**2 + 16._dl/15*(1 + bg_ratio))/(6*this%dotmu(i)*(1 + bg_ratio)**2)
    end do

    if (CP%Reion%Reionization .and. (this%xe(nthermo) < 0.999d0) .and. print_fortran_warnings) then
        write(*, *) 'Warning: xe at redshift zero is < 1'
        write(*, *) 'Check input parameters an Reionization_xe'
        write(*, *) 'function in the Reionization module'
    end if

    ! Integrate for optical depth
    call dotmuSp%Init(taus(nthermo:1:-1), this%dotmu(nthermo:1:-1))
    allocate(opts(nthermo))
    call dotmuSp%IntegralArray(opts)
    sdotmu = opts(nthermo:1:-1)
    if (allocated(this%Rayleigh)) then
        ! Optical depth from each power of frequency, and B derivatives (before ScaleFactor is rescaled below)
        associate(R => this%Rayleigh)
            do j1 = 1, R%n
                call dotmuSp%Init(taus(nthermo:1:-1), rayleigh_opacity(j1, nthermo:1:-1))
                call dotmuSp%IntegralArray(opts)
                R%depth(:, j1) = -opts(nthermo:1:-1)
                R%ddepth(:, j1) = -rayleigh_opacity(j1, :)*taus*this%dlntau
            end do
            call unit_grid_pade_derivative(R%B, R%dB, nthermo, spline_data)
            call unit_grid_pade_derivative(R%dB, R%ddB, nthermo, spline_data)
            call unit_grid_pade_derivative(R%ddB, R%dddB, nthermo, spline_data)
        end associate
    end if
    do j1 = 1, nthermo
        if (sdotmu(j1) < -69) then
            this%emmu(j1) = 1.d-30
        else
            this%emmu(j1) = exp(sdotmu(j1))
            if (CP%Reion%Reionization .and. .not. CP%Accuracy%AccurateReionization .and. &
                this%actual_opt_depth == 0 .and. this%xe(j1) < 1e-3) then
                this%actual_opt_depth = -sdotmu(j1)
            end if
        end if
    end do
    z_scale = COBE_CMBTemp/CP%TCMB
    zstar_min = 700._dl*z_scale
    zstar_max = 2000._dl*z_scale
    if ((.not. CP%Reion%Reionization .or. CP%Accuracy%AccurateReionization) .and. CP%WantDerivedParameters) then
        do j1 = nint(log(100/this%tauminn)/this%dlntau), nthermo
            if (-sdotmu(j1) - this%actual_opt_depth < 1) then
                ! Bracket z_star
                zstar_min = 1/this%ScaleFactor(j1 + 1) - 1
                zstar_max = 1/this%ScaleFactor(j1 - 2) - 1
                exit
            end if
        end do
    end if

    if (CP%WantTransfer .and. CP%Do21cm .and. CP%transfer_21cm_cl) then
        if (allocated(State%optical_depths_for21cm)) deallocate(State%optical_depths_for21cm)
        allocate(State%optical_depths_for21cm(CP%Transfer%PK_num_redshifts))
        do RW_i = 1, CP%Transfer%PK_num_redshifts
            if (CP%Transfer%PK_redshifts(RW_i) < 1e-3) then
                State%optical_depths_for21cm(RW_i) = 0 ! zero may not be set correctly in transfer_ix
            else
                State%optical_depths_for21cm(RW_i) = -sdotmu(transfer_ix(RW_i))
            end if
        end do
    end if

    if (CP%Reion%Reionization .and. CP%Accuracy%AccurateReionization &
        .and. FeedbackLevel > 0 .and. CP%WantDerivedParameters) then
        write(*, '("Reion opt depth      = ",f7.4)') this%actual_opt_depth
    end if

    iv = 0
    vfi = 0._dl
    ! Getting the starting and finishing times for decoupling and time of maximum visibility
    if (ncount == 0) then
        cf1 = 1._dl
        ns = nthermo
    else
        cf1 = exp(-sdotmu(ncount))
        ns = ncount
    end if
    maxvis = 0
    do j1 = 1, ns
        vis = this%emmu(j1)*this%dotmu(j1)
        tau = taus(j1)
        vfi = vfi + vis*cf1*this%dlntau*tau
        if ((iv == 0) .and. (vfi > 1.0d-7/CP%Accuracy%AccuracyBoost)) then
            State%taurst = 9._dl/10._dl*tau
            iv = 1
        else if (iv == 1) then
            if (vis > maxvis) then
                maxvis = vis
                j_maxvis = j1
            end if
            if (vfi > 0.995) then
                State%taurend = tau
                iv = 2
                exit
            end if
        end if
    end do

    if (iv /= 2) then
        call GlobalError('ThermoData Init: failed to find end of recombination', error_reionization)
        call free_window_temps
        return
    end if

    ! Interpolate the peak with a parabola in log(tau), so that it varies smoothly with parameters: it is used as the
    ! source distance for CMB lensing
    associate(v => this%emmu(j_maxvis - 1:j_maxvis + 1)*this%dotmu(j_maxvis - 1:j_maxvis + 1))
        State%tau_maxvis = taus(j_maxvis)*exp(this%dlntau*(v(1) - v(3))/(2*(v(1) - 2*v(2) + v(3))))
    end associate

    if (dowinlens) then
        vfi = 0
        awin_lens1p = 0
        awin_lens2p = 0
        this%winlens = 0
        do j1 = 1, nthermo - 1
            vis = this%emmu(j1)*this%dotmu(j1)
            tau = taus(j1)
            vfi = vfi + vis*cf1*this%dlntau*tau
            if (vfi < 0.995) then
                dwing_lens = vis*cf1*this%dlntau*tau/0.995

                awin_lens1p = awin_lens1p + dwing_lens
                awin_lens2p = awin_lens2p + dwing_lens/(State%tau0 - tau)
            end if
            this%winlens(j1) = awin_lens1p/(State%tau0 - tau) - awin_lens2p
        end do
    end if

    ! Calculating the timesteps during recombination.

    if (CP%WantTensors) then
        State%dtaurec = min(State%dtaurec, State%taurst/160)/CP%Accuracy%AccuracyBoost
    else
        State%dtaurec = min(State%dtaurec, State%taurst/40)/CP%Accuracy%AccuracyBoost
    end if

    if (CP%Reion%Reionization) State%taurend = min(State%taurend, State%reion_tau_start)

    if (DebugMsgs) then
        write(*, *) 'taurst, taurend = ', State%taurst, State%taurend
    end if

    !$OMP PARALLEL SECTIONS DEFAULT(SHARED), PRIVATE(j2, sf1, sf2, dSF1, dSF2, delta), IF(thermo_use_omp)
    !$OMP SECTION
    call unit_grid_pade_derivative(this%dotmu, this%ddotmu, nthermo, spline_data)
    call unit_grid_pade_derivative(this%ddotmu, this%dddotmu, nthermo, spline_data)
    call unit_grid_pade_derivative(this%dddotmu, this%ddddotmu, nthermo, spline_data)
    do j2 = 1, nthermo - 1
        associate(horner => this%thermo_horner(j2))
            horner%opacity(1) = this%dotmu(j2)
            horner%opacity(2) = this%ddotmu(j2)
            horner%opacity(3) = 3*(this%dotmu(j2 + 1) - this%dotmu(j2)) - 2*this%ddotmu(j2) - this%ddotmu(j2 + 1)
            horner%opacity(4) = this%ddotmu(j2) + this%ddotmu(j2 + 1) + 2*(this%dotmu(j2) - this%dotmu(j2 + 1))

            horner%dopacity(1) = this%ddotmu(j2)
            horner%dopacity(2) = this%dddotmu(j2)
            horner%dopacity(3) = 3*(this%ddotmu(j2 + 1) - this%ddotmu(j2)) - 2*this%dddotmu(j2) - this%dddotmu(j2 + 1)
            horner%dopacity(4) = this%dddotmu(j2) + this%dddotmu(j2 + 1) + 2*(this%ddotmu(j2) - this%ddotmu(j2 + 1))
        end associate
    end do
    if (CP%want_zstar .or. CP%WantDerivedParameters .or. CP%WantCls) &
        this%z_star = State%binary_search(noreion_optdepth, 1.d0, zstar_min, zstar_max, &
        1d-3/background_boost, 100._dl*z_scale, 4000._dl*z_scale)
    this%ScaleFactor(:) = this%ScaleFactor/taus ! a/tau for dynamic range
    sf1 = this%ScaleFactor(1)
    dSF1 = (this%adot(1) - sf1)*this%dlntau
    do j2 = 1, nthermo - 1
        sf2 = this%ScaleFactor(j2 + 1)
        dSF2 = (this%adot(j2 + 1) - sf2)*this%dlntau
        delta = sf2 - sf1
        associate(a => this%thermo_horner(j2)%a)
            a(1) = sf1
            a(2) = dSF1
            a(3) = 3*delta - 2*dSF1 - dSF2
            a(4) = dSF1 + dSF2 - 2*delta
        end associate
        sf1 = sf2
        dSF1 = dSF2
    end do
    if (State%num_redshiftwindows > 0) then
        call unit_grid_pade_derivative(this%redshift_time, this%dredshift_time, nthermo, spline_data)
        call unit_grid_pade_derivative(this%arhos_fac, this%darhos_fac, nthermo, spline_data)
        call unit_grid_pade_derivative(this%darhos_fac, this%ddarhos_fac, nthermo, spline_data)
        do j2 = 1, State%num_redshiftwindows
            if (State%Redshift_W(j2)%has_lensing_window) then
                call unit_grid_pade_derivative(RW(j2)%awin_lens, RW(j2)%dawin_lens, nthermo, spline_data)
            end if
        end do
    end if
    call this%SetTimeSteps(State, State%TimeSteps)
    !$OMP SECTION
    call unit_grid_pade_derivative(this%cs2, dcs2, nthermo, spline_data)
    call unit_grid_pade_derivative(this%emmu, this%demmu, nthermo, spline_data)
    call unit_grid_pade_derivative(this%adot, this%dadot, nthermo, spline_data)
    do j2 = 1, nthermo - 1
        associate(horner => this%thermo_horner(j2))
            horner%cs2b(1) = this%cs2(j2)
            horner%cs2b(2) = dcs2(j2)
            horner%cs2b(3) = 3*(this%cs2(j2 + 1) - this%cs2(j2)) - 2*dcs2(j2) - dcs2(j2 + 1)
            horner%cs2b(4) = dcs2(j2) + dcs2(j2 + 1) + 2*(this%cs2(j2) - this%cs2(j2 + 1))
        end associate
    end do
    if (dowinlens) call unit_grid_pade_derivative(this%winlens, this%dwinlens, nthermo, spline_data)
    if (CP%want_zdrag .or. CP%WantDerivedParameters .or. CP%WantCls) &
        this%z_drag = State%binary_search(dragoptdepth, 1.d0, 800*z_scale, &
        max(zstar_max*1.1_dl, 1200._dl*z_scale), 2d-3/background_boost, 100.d0*z_scale, 4000._dl*z_scale)
    if (this%z_drag > 0) rs = State%sound_horizon(this%z_drag)
    if (this%z_drag > 0 .and. State%DMt0 > 0) State%scale = planck2018_drag_angle/(rs/State%DMt0)
    !$OMP END PARALLEL SECTIONS

    if (global_error_flag /= 0) then
        ! e.g. binary_search for z_star or z_drag failed, so rs and z_star are not usable below
        call free_window_temps
        return
    end if

    if (State%num_redshiftwindows > 0) then
        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
        do j2 = 1, State%TimeSteps%npoints
            call this%DoWindowSpline(State, j2, State%TimeSteps%points(j2), RW)
        end do
        !$OMP END PARALLEL DO
        call this%SetTimeStepWindows(State, State%TimeSteps)
    end if

    if (CP%WantDerivedParameters) then
        associate(ThermoDerivedParams => State%ThermoDerivedParams)
            ThermoDerivedParams(derived_age) = State%DeltaPhysicalTimeGyr(0.0_dl, 1.0_dl)
            rstar = State%sound_horizon(this%z_star)
            ThermoDerivedParams(derived_rstar) = rstar
            DA = State%AngularDiameterDistance(this%z_star)/(1/(this%z_star + 1))
            ThermoDerivedParams(derived_zdrag) = this%z_drag
            ThermoDerivedParams(derived_zEQ) = State%z_eq
            a_eq = 1/(1 + State%z_eq)
            ThermoDerivedParams(derived_keq) = 1/(a_eq*dtauda(State, a_eq))
            rs_eq = State%sound_horizon(State%z_eq)
            tau_eq = State%TimeOfz(State%z_eq)
            ThermoDerivedParams(derived_rdrag) = rs
            ThermoDerivedParams(derived_kD) = &
                sqrt(1.d0/(Integrate_a_sections(State, ddamping_da, 1d-8, 1/(this%z_star + 1), 1e-6_dl)/6))

            ThermoDerivedParams(derived_zstar) = this%z_star
            ThermoDerivedParams(derived_thetastar) = 100*rstar/DA
            ThermoDerivedParams(derived_DAstar) = DA/1000
            ThermoDerivedParams(derived_thetaEQ) = 100*tau_eq/DA
            ThermoDerivedParams(derived_theta_rs_EQ) = 100*rs_eq/DA
            ThermoDerivedParams(derived_thetaD) = 100*const_pi/ThermoDerivedParams(derived_kD)/DA

            if (allocated(CP%z_outputs)) then
                if (allocated(State%BackgroundOutputs%H)) &
                    deallocate(State%BackgroundOutputs%H, State%BackgroundOutputs%DA, State%BackgroundOutputs%rs_by_D_v)
                noutput = size(CP%z_outputs)
                allocate(State%BackgroundOutputs%H(noutput), State%BackgroundOutputs%DA(noutput), &
                    State%BackgroundOutputs%rs_by_D_v(noutput))
                !$OMP PARALLEL DO DEFAULT(SHARED)
                do i = 1, noutput
                    State%BackgroundOutputs%H(i) = State%Hofz(CP%z_outputs(i))
                    State%BackgroundOutputs%DA(i) = State%AngularDiameterDistance(CP%z_outputs(i))
                    State%BackgroundOutputs%rs_by_D_v(i) = rs/BAO_D_v_from_DA_H(CP%z_outputs(i), &
                        State%BackgroundOutputs%DA(i), State%BackgroundOutputs%H(i))
                end do
            end if

            if (FeedbackLevel > 0) then
                write(*, '("Age of universe/GYr  = ",f7.3)') ThermoDerivedParams(derived_age)
                write(*, '("zstar                = ",f8.2)') ThermoDerivedParams(derived_zstar)
                write(*, '("r_s(zstar)/Mpc       = ",f7.2)') ThermoDerivedParams(derived_rstar)
                write(*, '("100*theta            = ",f9.6)') ThermoDerivedParams(derived_thetastar)
                write(*, '("DA(zstar)/Gpc        = ",f9.5)') ThermoDerivedParams(derived_DAstar)

                write(*, '("zdrag                = ",f8.2)') ThermoDerivedParams(derived_zdrag)
                write(*, '("r_s(zdrag)/Mpc       = ",f7.2)') ThermoDerivedParams(derived_rdrag)

                write(*, '("k_D(zstar) Mpc       = ",f7.4)') ThermoDerivedParams(derived_kD)
                write(*, '("100*theta_D          = ",f9.6)') ThermoDerivedParams(derived_thetaD)

                write(*, '("z_EQ (if v_nu=1)     = ",f8.2)') ThermoDerivedParams(derived_zEQ)
                write(*, '("k_EQ Mpc (if v_nu=1) = ",f9.6)') ThermoDerivedParams(derived_keq)
                write(*, '("100*theta_EQ         = ",f9.6)') ThermoDerivedParams(derived_thetaEQ)
                write(*, '("100*theta_rs_EQ      = ",f9.6)') ThermoDerivedParams(derived_theta_rs_EQ)
            end if
        end associate
    end if

    ! Sources
    if (State%num_redshiftwindows > 0) then
        deallocate(RW, this%arhos_fac, this%darhos_fac, this%ddarhos_fac)
        deallocate(this%redshift_time, this%dredshift_time)
        do RW_i = 1, State%num_redshiftwindows
            associate(RedWin => State%Redshift_W(RW_i))
                if (RedWin%kind == window_21cm .and. FeedbackLevel > 0) then
                    outstr = 'z= ' // trim(RealToStr(real(RedWin%Redshift), 4)) // ': T_b = ' // &
                        trim(RealToStr(real(RedWin%Fq), 6)) // &
                        'mK; tau21 = ' // trim(RealToStr(real(RedWin%optical_depth_21), 5))
                    write(*, *) RW_i, trim(outstr)
                end if
            end associate
        end do
    end if

    if (CP%Do21cm .and. CP%transfer_21cm_cl) then
        do RW_i = 1, CP%Transfer%PK_num_redshifts
            a = 1._dl/(1 + CP%Transfer%PK_redshifts(RW_i))
            Tspin = CP%Recomb%T_s(a)
            Trad = CP%TCMB/a
            adot = 1/dtauda(State, a)
            tau_eps = a**2*line21_const*State%Nnow/a**3/adot/Tspin/1000
            Tb21cm = 1000*(1 - exp(-tau_eps))*a*(Tspin - Trad)
            if (FeedbackLevel > 0) then
                outstr = 'z= ' // trim(RealToStr(real(CP%Transfer%PK_redshifts(RW_i)))) // ': tau_21cm = ' // &
                    trim(RealToStr(real(tau_eps), 5)) // '; T_b = ' // trim(RealToStr(real(Tb21cm), 6)) // 'mK'
                write(*, *) trim(outstr)
            end if
        end do
    end if

    this%HasThermoData = .true.

    contains

    subroutine free_window_temps
    ! Free the temporary window arrays allocated above, when returning early

    if (State%num_redshiftwindows > 0) then
        deallocate(this%arhos_fac, this%darhos_fac, this%ddarhos_fac)
        deallocate(this%redshift_time, this%dredshift_time)
    end if

    end subroutine free_window_temps

    subroutine unit_grid_pade_derivative(y, dy, n, g)
    ! Fits a cubic spline to y and returns dy/di at the grid points.
    integer, intent(in) :: n
    real(dl), intent(in) :: y(n), g(n)
    real(dl), intent(out) :: dy(n)
    integer :: n1, i
    real(dl), allocatable, dimension(:) :: f

    allocate(f(n))
    n1 = n - 1
    ! Quartic fit to dy/di at boundaries, assuming d3y/di3=0.
    f(1) = (-10._dl*y(1) + 15._dl*y(2) - 6._dl*y(3) + y(4))/6._dl
    f(n) = (10._dl*y(n) - 15._dl*y(n1) + 6._dl*y(n - 2) - y(n - 3))/6._dl
    ! Solve the tridiagonal system.
    do i = 2, n1
        f(i) = g(i)*(3._dl*(y(i + 1) - y(i - 1)) - f(i - 1))
    end do
    dy(n) = f(n)
    do i = n1, 1, -1
        dy(i) = f(i) - g(i)*dy(i + 1)
    end do

    end subroutine unit_grid_pade_derivative

    subroutine init_unit_grid_pade_derivative(g, n)
    integer, intent(in) :: n
    real(dl), intent(out) :: g(n)
    integer :: i

    g(1) = 0._dl
    do i = 2, n
        g(i) = 1/(4._dl - g(i - 1))
    end do

    end subroutine init_unit_grid_pade_derivative

    end subroutine Thermo_Init

    subroutine TThermoState_Save(this, State)
    class(TThermoState), intent(out) :: this
    type(CAMBdata), intent(in) :: State

    this%ThermoData = State%ThermoData
    this%TimeSteps = State%TimeSteps
    this%BackgroundOutputs = State%BackgroundOutputs
    if (allocated(State%Redshift_W)) this%Redshift_W = State%Redshift_W
    if (allocated(State%optical_depths_for21cm)) this%optical_depths_for21cm = State%optical_depths_for21cm
    this%ThermoDerivedParams = State%ThermoDerivedParams
    this%taurst = State%taurst
    this%dtaurec = State%dtaurec
    this%taurend = State%taurend
    this%tau_maxvis = State%tau_maxvis
    this%reion_tau_start = State%reion_tau_start
    this%reion_tau_complete = State%reion_tau_complete
    this%scale = State%scale
    this%reion_n_steps = State%reion_n_steps

    end subroutine TThermoState_Save

    subroutine TThermoState_Restore(this, State)
    class(TThermoState), intent(inout) :: this
    type(CAMBdata), intent(inout) :: State

    State%ThermoData = this%ThermoData
    State%TimeSteps = this%TimeSteps
    State%BackgroundOutputs = this%BackgroundOutputs
    if (allocated(this%Redshift_W)) call move_alloc(this%Redshift_W, State%Redshift_W)
    if (allocated(this%optical_depths_for21cm)) &
        call move_alloc(this%optical_depths_for21cm, State%optical_depths_for21cm)
    State%ThermoDerivedParams = this%ThermoDerivedParams
    State%taurst = this%taurst
    State%dtaurec = this%dtaurec
    State%taurend = this%taurend
    State%tau_maxvis = this%tau_maxvis
    State%reion_tau_start = this%reion_tau_start
    State%reion_tau_complete = this%reion_tau_complete
    State%scale = this%scale
    State%reion_n_steps = this%reion_n_steps

    end subroutine TThermoState_Restore

    logical function SmoothLateSources(State)
    ! Whether the only sources are for the CMB and lensing, and vary smoothly at late times except around reionization
    class(CAMBdata), intent(in) :: State
    real(dl), parameter :: min_dark_energy_step = 100._dl

    SmoothLateSources = State%flat .and. State%CP%WantScalars .and. .not. State%CP%WantTensors .and. &
        State%num_redshiftwindows == 0 .and. State%CP%CustomSources%num_custom_sources == 0 .and. &
        State%dark_energy_time_step > min_dark_energy_step

    end function SmoothLateSources

    real(dl) function LateTimeStepFactor(State, tau_start, tau_end)
    ! Factor by which time steps are longer between tau_start and tau_end, where the late-time sources are smooth
    class(CAMBdata), intent(in) :: State
    real(dl), intent(out), optional :: tau_start, tau_end
    real(dl) :: smooth_start, smooth_end

    ! After the early ISW (which is later for low matter densities)
    smooth_start = max(1500._dl, 2.5_dl*State%taurend)
    ! Before the lensing kernel varies rapidly at small distances
    smooth_end = State%tau0 - 500
    LateTimeStepFactor = merge(1.5_dl, 1._dl, SmoothLateSources(State) .and. smooth_end > smooth_start)
    if (present(tau_start)) tau_start = smooth_start
    if (present(tau_end)) tau_end = smooth_end

    end function LateTimeStepFactor

    subroutine SetTimeSteps(this, State, TimeSteps)
    ! Set time steps to use for sampling the source functions for the CMB power spectra
    class(TThermoData) :: this
    type(TRanges) :: TimeSteps
    class(CAMBdata) State
    real(dl) dtau0, late_factor, smooth_start, smooth_end
    integer nri0, nstep
    ! Sources
    integer ix, i, nwindow, L_limb
    real(dl) keff, win_end, TimeSampleBoost, delta

    TimeSampleBoost = State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%TimeStepBoost
    call TimeSteps%Init()

    call TimeSteps%Add_delta(State%taurst, State%taurend, State%dtaurec)

    ! Calculating the timesteps after recombination
    if (State%CP%WantTensors) then
        dtau0 = max(State%taurst/40, State%tau0/2000._dl/TimeSampleBoost)
    else
        dtau0 = State%tau0/500._dl/TimeSampleBoost
        ! Don't need this since adding in Limber on small scales
        !  if (CP%DoLensing) dtau0=dtau0/2
        !  if (CP%AccurateBB) dtau0=dtau0/3 !Need to get C_Phi accurate on small scales
    end if

    late_factor = LateTimeStepFactor(State, smooth_start, smooth_end)
    if (late_factor > 1) then
        call TimeSteps%Add_delta(State%taurend, smooth_start, dtau0)
        call TimeSteps%Add_delta(smooth_start, smooth_end, dtau0*late_factor)
        call TimeSteps%Add_delta(smooth_end, State%tau0, dtau0)
        ! The visibility falls quickly after reionization (steps during reionization are also limited below)
        if (State%CP%Reion%Reionization .and. State%reion_tau_complete < smooth_end) then
            smooth_start = max(smooth_start, State%reion_tau_complete)
            smooth_end = min(smooth_end, max(State%reion_tau_complete + 1000._dl, 6500._dl))
            ! (this range can be before smooth_start for very low matter densities)
            if (smooth_end > smooth_start) call TimeSteps%Add_delta(smooth_start, smooth_end, dtau0)
        end if
    else
        call TimeSteps%Add_delta(State%taurend, State%tau0, dtau0)
    end if

    ! Sources

    this%tau_start_redshiftwindows = State%tau0
    this%tau_end_redshiftwindows = 0
    if (State%CP%WantScalars .or. State%CP%SourceTerms%line_reionization) then
        do ix = 1, State%num_redshiftwindows
            associate(win => State%Redshift_W(ix))

                win%tau_start = max(win%tau_start, State%taurst)

                if (win%kind /= window_lensing) then
                    ! Have to be careful to integrate dwinV as the window tails off
                    this%tau_end_redshiftwindows = max(win%tau_end, this%tau_end_redshiftwindows)
                    nwindow = nint(150*TimeSampleBoost)
                    win_end = win%tau_end
                else ! lensing
                    nwindow = nint(TimeSampleBoost*win%chi0/100)
                    win_end = State%tau0
                end if

                if (win%kind == window_21cm .and. (State%CP%SourceTerms%line_phot_dipole .or. &
                    State%CP%SourceTerms%line_phot_quadrupole)) nwindow = nwindow*3

                L_limb = Win_Limber_ell(win, State%CP, State%CP%Max_l)
                ! (lensing windows are integrated to higher k, WindowKmaxNonLimber, but sampling for that k
                ! does not change their C_l)
                keff = WindowKmaxForL(win, State%CP, L_limb)

                ! Keep sampling in x better than Nyquist
                nwindow = max(nwindow, nint(TimeSampleBoost*(win_end - win%tau_start)*keff/3))
                if (win%kind /= window_lensing .and. win%sigma_tau < (win_end - win%tau_start)/nwindow*8) then
                    nwindow = nint(TimeSampleBoost*(win_end - win%tau_start)/win%sigma_tau*8)
                end if
                if (FeedbackLevel > 1 .or. DebugMsgs) call WriteFormat('nwindow %d: %d', ix, nwindow)
                delta = (win_end - win%tau_start)/nwindow
                win%tau_start = win%tau_start - delta*3
                win_end = min(State%tau0, win_end + delta*2)

                this%tau_start_redshiftwindows = min(win%tau_start, this%tau_start_redshiftwindows)

                call TimeSteps%Add(win%tau_start, win_end, nwindow)
                ! This should cover whole range where not tiny

                if (win%kind /= window_lensing .and. &
                    win%tau_peakend - win%tau_peakstart < nint(60*TimeSampleBoost)*delta) then
                    call TimeSteps%Add(win%tau_peakstart, win%tau_peakend, nint(60*TimeSampleBoost))
                    ! This should be over peak
                end if
            end associate
        end do
    end if

    if (State%CP%Reion%Reionization) then
        nri0 = int(State%reion_n_steps*TimeSampleBoost)
        ! Steps while reionization going from zero to maximum
        call TimeSteps%Add(State%reion_tau_start, State%reion_tau_complete, nri0)
    end if

    ! Sources
    if (.not. State%CP%Want_CMB .and. State%CP%WantCls) then
        if (State%num_redshiftwindows == 0) then
            call GlobalError('Want_CMB=false and WantCls=true, but no redshift windows either', &
                error_unsupported_params)
        else
            call TimeSteps%Add_delta(this%tau_start_redshiftwindows, State%tau0, dtau0)
        end if
    end if

    if (global_error_flag /= 0) then
        return
    end if

    ! Create arrays out of the region information.
    call TimeSteps%GetArray()
    nstep = TimeSteps%npoints

    if (State%num_redshiftwindows > 0) then
        if (allocated(this%step_redshift)) deallocate(this%step_redshift, this%rhos_fac, this%drhos_fac)
        allocate(this%step_redshift(nstep), this%rhos_fac(nstep), this%drhos_fac(nstep))
        do i = 1, State%num_redshiftwindows
            associate(win => State%Redshift_W(i))
                ! Thermo_Init can run again on the same State (time evolution starting before tauminn)
                if (allocated(win%winF)) deallocate(win%winF, win%wing, win%dwing, win%ddwing, win%winV, &
                    win%dwinV, win%ddwinV, win%win_lens, win%wing2, win%dwing2, win%ddwing2, win%wingtau, &
                    win%dwingtau, win%ddwingtau)
                if (allocated(win%comoving_density_ev)) deallocate(win%comoving_density_ev)
                allocate(win%winF(nstep), win%wing(nstep), win%dwing(nstep), win%ddwing(nstep), &
                    win%winV(nstep), win%dwinV(nstep), win%ddwinV(nstep))
                allocate(win%win_lens(nstep), win%wing2(nstep), win%dwing2(nstep), win%ddwing2(nstep))
                allocate(win%wingtau(nstep), win%dwingtau(nstep), win%ddwingtau(nstep))
                if (win%kind == window_counts) then
                    allocate(win%comoving_density_ev(nstep))
                end if
            end associate
        end do
    end if

    if (DebugMsgs .and. FeedbackLevel > 0) call WriteFormat('Set %d time steps', nstep)

    end subroutine SetTimeSteps

    subroutine SetTimeStepWindows(this, State, TimeSteps)
    use constants
    class(TThermoData) :: this
    class(CAMBdata) :: State
    type(TRanges) :: TimeSteps
    integer i, j, jstart, ix
    real(dl) tau, a, a2
    real(dl) Tspin, Trad, rho_fac, tau_eps
    real(dl) window, winamp
    real(dl) z, rhos, adot, exp_fac
    real(dl) tmp(TimeSteps%npoints), tmp2(TimeSteps%npoints), hubble_tmp(TimeSteps%npoints)
    real(dl), allocatable, dimension(:, :) :: int_tmp, back_count_tmp
    integer ninterp

    ! Prevent false positive warnings for uninitialized
    Tspin = 0._dl
    Trad = 0._dl
    tau_eps = 0._dl
    exp_fac = 0._dl

    jstart = TimeSteps%IndexOf(this%tau_start_redshiftwindows)
    ninterp = TimeSteps%npoints - jstart + 1

    do i = 1, State%num_redshiftwindows
        associate(RedWin => State%Redshift_W(i))
            RedWin%wing = 0
            RedWin%winV = 0
            RedWin%winF = 0
            RedWin%wing2 = 0
            RedWin%dwing = 0
            RedWin%dwinV = 0
            RedWin%dwing2 = 0
            RedWin%ddwing = 0
            RedWin%ddwinV = 0
            RedWin%ddwing2 = 0
            RedWin%wingtau = 0
            RedWin%dwingtau = 0
            RedWin%ddwingtau = 0
            RedWin%Fq = 0
            if (RedWin%kind == window_counts) then
                RedWin%comoving_density_ev = 0
            end if
        end associate
    end do

    allocate(int_tmp(jstart:TimeSteps%npoints, State%num_redshiftwindows))
    int_tmp = 0
    allocate(back_count_tmp(jstart:TimeSteps%npoints, State%num_redshiftwindows))
    back_count_tmp = 0

    do j = jstart, TimeSteps%npoints
        tau = TimeSteps%points(j)
        z = this%step_redshift(j)
        a = 1._dl/(1._dl + z)
        a2 = a**2
        adot = 1._dl/dtauda(State, a)

        if (State%CP%Do21cm) then
            Tspin = State%CP%Recomb%T_s(a)
            Trad = State%CP%TCMB/a
            rho_fac = line21_const*State%Nnow/a**3 ! neglect ionization fraction
            tau_eps = a*rho_fac/(adot/a)/Tspin/1000
            exp_fac = (1 - exp(-tau_eps))/tau_eps
        else
            rho_fac = State%grhoc/a**3
        end if

        hubble_tmp(j) = adot/a

        do i = 1, State%num_redshiftwindows
            associate(RedWin => State%Redshift_W(i))
                if (tau < RedWin%tau_start) cycle

                window = RedWin%Window%Window_f_a(a, winamp)

                if (RedWin%kind == window_21cm) then
                    rhos = rho_fac*(1 - Trad/Tspin)

                    ! Want to integrate this...
                    int_tmp(j, i) = this%drhos_fac(j)*a*window

                    RedWin%winV(j) = -exp(-tau_eps)*a2*rhos*window/(adot/a)

                    RedWin%wing(j) = exp_fac*a2*rhos*window

                    ! The window that doesn't go to zero at T_s = T_gamma
                    RedWin%wing2(j) = exp_fac*a2*rho_fac*Trad/Tspin*window

                    ! Window for tau_s for the self-absoption term
                    RedWin%wingtau(j) = RedWin%wing(j)*(1 - exp(-tau_eps)/exp_fac)
                else if (RedWin%kind == window_counts) then

                    ! window is n(a) where n is TOTAL not fractional number
                    ! delta = int wing(eta) delta(eta) deta
                    RedWin%wing(j) = adot*window

                    ! Window with 1/H in
                    RedWin%wing2(j) = RedWin%wing(j)/(adot/a)

                    ! winv is g/chi for the ISW and time delay terms
                    RedWin%winV(j) = 0
                    if (tau < State%tau0 - 0.1) then
                        int_tmp(j, i) = RedWin%wing(j)/(State%tau0 - tau)
                    else
                        int_tmp(j, i) = 0
                    end if

                    if (State%CP%SourceTerms%counts_evolve) then
                        back_count_tmp(j, i) = RedWin%Window%counts_background_z(1/a - 1)/a
                        if (tau < State%tau0 - 0.1) then
                            RedWin%comoving_density_ev(j) = back_count_tmp(j, i)*(adot/a)/(State%tau0 - tau)**2
                        else
                            RedWin%comoving_density_ev(j) = 0
                        end if
                    end if
                end if
            end associate
        end do
    end do

    do i = 1, State%num_redshiftwindows
        associate(RedWin => State%Redshift_W(i))

            ! int (a*rho_s/H)' a W_f(a) d\eta, or for counts int g/chi deta
            call cubic_spline_second_derivs(TimeSteps%points(jstart:), int_tmp(jstart:, i), ninterp, tmp)
            call cubic_spline_integral_array(TimeSteps%points(jstart:), int_tmp(jstart:, i), tmp, tmp2(jstart:), &
                ninterp)
            RedWin%winV(jstart:TimeSteps%npoints) = &
                RedWin%winV(jstart:TimeSteps%npoints) + tmp2(jstart:TimeSteps%npoints)

            call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%winV(jstart:), ninterp, &
                RedWin%ddwinV(jstart:), RedWin%dwinV(jstart:))

            call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%wing(jstart:), ninterp, &
                RedWin%ddwing(jstart:), RedWin%dwing(jstart:))

            call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%wing2(jstart:), ninterp, &
                RedWin%ddwing2(jstart:), RedWin%dwing2(jstart:))

            call cubic_spline_integral_array(TimeSteps%points(jstart:), RedWin%wing(jstart:), &
                RedWin%ddwing(jstart:), RedWin%winF(jstart:), ninterp)
            RedWin%Fq = RedWin%winF(TimeSteps%npoints)

            if (RedWin%kind == window_21cm) then
                call cubic_spline_integral_array(TimeSteps%points(jstart:), RedWin%wing2(jstart:), &
                    RedWin%ddwing2(jstart:), tmp(jstart:), ninterp)
                RedWin%optical_depth_21 = tmp(TimeSteps%npoints)/(State%CP%TCMB*1000)
                ! WinF not used.. replaced below

                call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%wingtau(jstart:), ninterp, &
                    RedWin%ddwingtau(jstart:), RedWin%dwingtau(jstart:))
            else if (RedWin%kind == window_counts) then

                if (State%CP%SourceTerms%counts_evolve) then
                    call cubic_spline_derivatives(TimeSteps%points(jstart:), back_count_tmp(jstart:, i), ninterp, tmp, &
                        tmp2(jstart:))
                    do ix = jstart, TimeSteps%npoints
                        if (RedWin%wing(ix) == 0._dl) then
                            RedWin%wingtau(ix) = 0
                        else
                            ! evo bias is computed with total derivative
                            RedWin%wingtau(ix) = -tmp2(ix)*RedWin%wing(ix)/(back_count_tmp(ix, i)*hubble_tmp(ix)) &
                            ! + 5*RedWin%dlog10Ndm * ( RedWin%Wing(ix)- int_tmp(ix,i)/hubble_tmp(ix))
                            ! The correction from total to partial derivative takes 1/adot(tau0-tau) cancels
                                + 10*RedWin%Window%dlog10Ndm*RedWin%wing(ix)
                        end if
                    end do

                    ! comoving_density_ev is d log(a^3 n_s)/d eta * window
                    call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%comoving_density_ev(jstart:), &
                        ninterp, tmp, tmp2(jstart:))
                    do ix = jstart, TimeSteps%npoints
                        if (RedWin%wing(ix) == 0._dl) then
                            RedWin%comoving_density_ev(ix) = 0
                        else if (RedWin%comoving_density_ev(ix) /= 0._dl) then
                            ! correction needs to be introduced from total derivative to partial derivative
                            RedWin%comoving_density_ev(ix) = tmp2(ix)/RedWin%comoving_density_ev(ix) &
                                - 5*RedWin%Window%dlog10Ndm*(hubble_tmp(ix) + int_tmp(ix, i)/RedWin%wing(ix))
                        end if
                    end do
                else
                    RedWin%comoving_density_ev = 0
                    call cubic_spline_derivatives(TimeSteps%points(jstart:), hubble_tmp(jstart:), ninterp, tmp, &
                        tmp2(jstart:))

                    ! assume d( a^3 n_s) of background population is zero, so remaining terms are
                    ! wingtau = g*(2/H\chi + Hdot/H^2)  when s = 0; int_tmp = window/chi
                    RedWin%wingtau(jstart:TimeSteps%npoints) = &
                        2*(1 - 2.5*RedWin%Window%dlog10Ndm)*int_tmp(jstart:TimeSteps%npoints, i)/ &
                        hubble_tmp(jstart:TimeSteps%npoints) &
                        + 5*RedWin%Window%dlog10Ndm*RedWin%wing(jstart:TimeSteps%npoints) &
                        + tmp2(jstart:TimeSteps%npoints)/hubble_tmp(jstart:TimeSteps%npoints)**2 &
                        *RedWin%wing(jstart:TimeSteps%npoints)
                end if

                call cubic_spline_derivatives(TimeSteps%points(jstart:), RedWin%wingtau(jstart:), ninterp, &
                    RedWin%ddwingtau(jstart:), RedWin%dwingtau(jstart:))

                ! WinF is int[ g*(...)]
                call cubic_spline_integral_array(TimeSteps%points(jstart:), RedWin%wingtau(jstart:), &
                    RedWin%ddwingtau(jstart:), RedWin%winF(jstart:), ninterp)
            end if
        end associate
    end do

    end subroutine SetTimeStepWindows

    subroutine interp_window(TimeSteps, RedWin, tau, wing_t, wing2_t, winv_t)
    ! for evolving sources for reionization we neglect wingtau self-absorption
    type(TRanges) :: TimeSteps
    type(TRedWin) :: RedWin
    integer i
    real(dl) :: tau, wing_t, wing2_t, winv_t
    real(dl) a0, b0, ho

    i = TimeSteps%IndexOf(tau)
    if (i < TimeSteps%npoints) then
        ho = TimeSteps%points(i + 1) - TimeSteps%points(i)
        a0 = (TimeSteps%points(i + 1) - tau)/ho
        b0 = 1 - a0
        wing_t = a0*RedWin%wing(i) + b0*RedWin%wing(i + 1) + ((a0**3 - a0)*RedWin%ddwing(i) &
            + (b0**3 - b0)*RedWin%ddwing(i + 1))*ho**2/6
        wing2_t = a0*RedWin%wing2(i) + b0*RedWin%wing2(i + 1) + ((a0**3 - a0)*RedWin%ddwing2(i) &
            + (b0**3 - b0)*RedWin%ddwing2(i + 1))*ho**2/6
        winv_t = a0*RedWin%winV(i) + b0*RedWin%winV(i + 1) + ((a0**3 - a0)*RedWin%ddwinV(i) &
            + (b0**3 - b0)*RedWin%ddwinV(i + 1))*ho**2/6
    else
        wing_t = 0
        wing2_t = 0
        winv_t = 0
    end if

    end subroutine interp_window

    subroutine DoWindowSpline(this, State, j2, tau, RW)
    class(TThermoData) :: this
    class(CAMBdata) :: State
    integer j2, i, RW_i
    real(dl) d, tau
    type(CalWins) :: RW(:)

    ! Cubic-spline interpolation.
    call Thermo_table_index(this, tau, i, d)
    if (i < this%nthermo) then

        this%step_redshift(j2) = this%redshift_time(i) + &
            d*(this%dredshift_time(i) + &
            d*(3._dl*(this%redshift_time(i + 1) - this%redshift_time(i)) - 2._dl*this%dredshift_time(i) - &
            this%dredshift_time(i + 1) + &
            d*(this%dredshift_time(i) + this%dredshift_time(i + 1) + &
            2._dl*(this%redshift_time(i) - this%redshift_time(i + 1)))))

        this%rhos_fac(j2) = this%arhos_fac(i) + &
            d*(this%darhos_fac(i) + d* &
            (3._dl*(this%arhos_fac(i + 1) - this%arhos_fac(i)) - 2._dl*this%darhos_fac(i) - this%darhos_fac(i + 1) + &
            d*(this%darhos_fac(i) + this%darhos_fac(i + 1) + 2._dl*(this%arhos_fac(i) - this%arhos_fac(i + 1)))))
        this%drhos_fac(j2) = (this%darhos_fac(i) + d*(this%ddarhos_fac(i) + d*(3._dl*(this%darhos_fac(i + 1) &
            - this%darhos_fac(i)) - 2._dl*this%ddarhos_fac(i) - this%ddarhos_fac(i + 1) + d*(this%ddarhos_fac(i) &
            + this%ddarhos_fac(i + 1) + 2._dl*(this%darhos_fac(i) - this%darhos_fac(i + 1))))))/(tau &
            *this%dlntau)

        do RW_i = 1, State%num_redshiftwindows
            if (State%Redshift_W(RW_i)%has_lensing_window) then
                associate(w => State%Redshift_W(RW_i), C => RW(RW_i))

                    w%win_lens(j2) = C%awin_lens(i) + &
                        d*(C%dawin_lens(i) + d* &
                        (3._dl*(C%awin_lens(i + 1) - C%awin_lens(i)) - 2._dl*C%dawin_lens(i) - C%dawin_lens(i + 1) + &
                        d*(C%dawin_lens(i) + C%dawin_lens(i + 1) + 2._dl*(C%awin_lens(i) - C%awin_lens(i + 1)))))
                end associate
            else
                State%Redshift_W(RW_i)%win_lens(j2) = 0
            end if
        end do

    else
        this%step_redshift(j2) = 0
        this%rhos_fac(j2) = 0
        this%drhos_fac(j2) = 0
        do RW_i = 1, State%num_redshiftwindows
            associate(w => State%Redshift_W(RW_i))
                w%win_lens(j2) = 0
            end associate
        end do
    end if

    end subroutine DoWindowSpline

    subroutine IonizationFunctionsAtTime(this, tau, a, opac, dopac, ddopac, &
        vis, dvis, ddvis, expmmu, lenswin)
    class(TThermoData) :: this
    real(dl), intent(in) :: tau
    real(dl), intent(out) :: a, opac, dopac, ddopac, vis, dvis, ddvis, expmmu, lenswin
    real(dl) d, cs2
    integer i

    call this%Values(tau, a, cs2, opac, dopac)

    call Thermo_table_index(this, tau, i, d)

    if (i < this%nthermo) then
        ddopac = (this%dddotmu(i) + d*(this%ddddotmu(i) + d*(3._dl*(this%dddotmu(i + 1) &
            - this%dddotmu(i)) - 2._dl*this%ddddotmu(i) - this%ddddotmu(i + 1) &
            + d*(this%ddddotmu(i) + this%ddddotmu(i + 1) + 2._dl*(this%dddotmu(i) &
            - this%dddotmu(i + 1))))) - (this%dlntau**2)*tau*dopac) &
            /(tau*this%dlntau)**2
        expmmu = this%emmu(i) + d*(this%demmu(i) + d*(3._dl*(this%emmu(i + 1) - this%emmu(i)) &
            - 2._dl*this%demmu(i) - this%demmu(i + 1) + d*(this%demmu(i) + this%demmu(i + 1) &
            + 2._dl*(this%emmu(i) - this%emmu(i + 1)))))

        if (dowinlens) then
            lenswin = this%winlens(i) + d*(this%dwinlens(i) + d*(3._dl*(this%winlens(i + 1) - this%winlens(i)) &
                - 2._dl*this%dwinlens(i) - this%dwinlens(i + 1) + d*(this%dwinlens(i) + this%dwinlens(i + 1) &
                + 2._dl*(this%winlens(i) - this%winlens(i + 1)))))
        end if
        vis = opac*expmmu
        dvis = expmmu*(opac**2 + dopac)
        ddvis = expmmu*(opac**3 + 3*opac*dopac + ddopac)
    else
        ! Same conversion from d/di to d/dtau derivatives as above, at the end of the table
        ddopac = (this%dddotmu(this%nthermo) - (this%dlntau**2)*tau*dopac)/(tau*this%dlntau)**2
        expmmu = this%emmu(this%nthermo)
        vis = opac*expmmu
        dvis = expmmu*(opac**2 + dopac)
        ddvis = expmmu*(opac**3 + 3._dl*opac*dopac + ddopac)
    end if

    end subroutine IonizationFunctionsAtTime

    subroutine Init_ClTransfer(CTrans)
    ! Need to set the Ranges array q before calling this
    type(ClTransferData) :: CTrans
    integer st, q_ix

    if (allocated(CTrans%Delta_p_l_k)) deallocate(CTrans%Delta_p_l_k)
    if (allocated(CTrans%Delta_lens_cmb)) deallocate(CTrans%Delta_lens_cmb)
    if (allocated(CTrans%Delta_rayleigh)) deallocate(CTrans%Delta_rayleigh)
    call CTrans%q%GetArray(.true.)

    allocate(CTrans%Delta_p_l_k(CTrans%NumSources, &
        min(CTrans%max_index_nonlimber, CTrans%ls%nl), CTrans%q%npoints), stat=st)
    if (st /= 0) call MpiStop('Init_ClTransfer: Error allocating memory for transfer functions')
    ! (a large array: much of the time is for the first access to each page of memory)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do q_ix = 1, CTrans%q%npoints
        CTrans%Delta_p_l_k(:, :, q_ix) = 0
    end do
    !$OMP END PARALLEL DO

    end subroutine Init_ClTransfer

    subroutine Init_Limber(CTrans, State)
    type(ClTransferData) :: CTrans
    class(CAMBdata) :: State

    call Free_Limber(CTrans)
    allocate(CTrans%Limber_l_min(CTrans%NumSources))
    CTrans%Limber_l_min = 0
    if (State%num_redshiftwindows > 0 .or. State%CP%SourceTerms%limber_phi_lmin > 0) then
        allocate(CTrans%Limber_windows(CTrans%NumSources, CTrans%ls%nl))
    end if

    end subroutine Init_Limber

    subroutine Free_ClTransfer(CTrans)
    type(ClTransferData) :: CTrans

    if (allocated(CTrans%Delta_p_l_k)) deallocate(CTrans%Delta_p_l_k)
    if (allocated(CTrans%Delta_lens_cmb)) deallocate(CTrans%Delta_lens_cmb)
    if (allocated(CTrans%Delta_rayleigh)) deallocate(CTrans%Delta_rayleigh)
    if (allocated(CTrans%ls%l)) deallocate(CTrans%ls%l)
    if (allocated(CTrans%ls%cmb_ix)) deallocate(CTrans%ls%cmb_ix)
    call CTrans%q%Free()
    call Free_Limber(CTrans)

    end subroutine Free_ClTransfer

    subroutine Free_Limber(CTrans)
    type(ClTransferData) :: CTrans

    if (allocated(CTrans%Limber_l_min)) deallocate(CTrans%Limber_l_min)
    if (allocated(CTrans%Limber_windows)) deallocate(CTrans%Limber_windows)

    end subroutine Free_Limber

    logical function Win_NextOrderLimber(W, CP)
    ! Whether number counts use the next-order (O(1/nu^2), LoVerde & Afshordi 2008) Limber approximation, which
    ! allows a lower Limber switch. The correction is applied to the density term only (other terms are
    ! smaller by (aH/k)^2 or, for redshift distortions, already O(1/nu^2) relative to it).
    type(TRedWin), intent(in) :: W
    class(CAMBParams), intent(in) :: CP

    Win_NextOrderLimber = AccuracyTarget > 0 .and. CP%SourceTerms%limber_windows .and. &
        W%kind == window_counts .and. CP%SourceTerms%counts_density

    end function Win_NextOrderLimber

    function Win_Limber_ell(W, CP, lmax, next_order) result(ell_limb)
    ! Limber switch L; with next_order (default false), the lower switch of next-order Limber where it is used.
    ! The time steps and k sampling follow the first-order switch, so that only window results change with it.
    type(TRedWin) :: W
    type(CAMBParams) :: CP
    integer, intent(in) :: lmax
    logical, intent(in), optional :: next_order
    integer ell_limb
    real(dl) LimBoost

    if (CP%SourceTerms%limber_windows) then
        LimBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%SourceLimberBoost
        ! Turn on limber when k is a scale smaller than window width
        if (W%kind == window_lensing) then
            ell_limb = max(CP%SourceTerms%limber_phi_lmin, nint(50*LimBoost))
        else
            ! First-order Limber is about 1% off at L = 6 chi/sigma_chi, ~1e-3 at twice that
            if (PresentDefault(.false., next_order) .and. Win_NextOrderLimber(W, CP)) then
                ell_limb = max(CP%SourceTerms%limber_phi_lmin, &
                    nint(LimBoost*limber_next_order_switch*W%chi0/W%sigma_tau))
            else
                ell_limb = max(CP%SourceTerms%limber_phi_lmin, &
                    nint(LimBoost*merge(12, 6, AccuracyTarget > 0)*W%chi0/W%sigma_tau))
            end if
        end if
    else
        ell_limb = lmax
    end if

    end function Win_Limber_ell

    subroutine TCLdata_FreeCls(this)
    ! Remove the power spectra, so that they cannot be read as if they were for the next parameters
    class(TCLdata) :: this

    if (allocated(this%Cl_scalar)) deallocate(this%Cl_scalar)
    if (allocated(this%Cl_tensor)) deallocate(this%Cl_tensor)
    if (allocated(this%Cl_vector)) deallocate(this%Cl_vector)
    if (allocated(this%Cl_Scalar_Array)) deallocate(this%Cl_Scalar_Array)
    if (allocated(this%Cl_lensed)) deallocate(this%Cl_lensed)
    if (allocated(this%Cl_rayleigh)) deallocate(this%Cl_rayleigh)
    if (allocated(this%Cl_rayleigh_lensed)) deallocate(this%Cl_rayleigh_lensed)
    if (allocated(this%Cl_rayleigh_tensor)) deallocate(this%Cl_rayleigh_tensor)
    this%lmax_lensed = 0

    end subroutine TCLdata_FreeCls

    subroutine TCLdata_InitCls(this, State)
    class(TCLdata) :: this
    class(CAMBdata) :: State

    associate(CP => State%CP)
        call CheckLoadedHighLTemplate
        if (CP%WantScalars) then
            if (allocated(this%Cl_rayleigh)) deallocate(this%Cl_rayleigh)
            if (allocated(this%Cl_rayleigh_lensed)) deallocate(this%Cl_rayleigh_lensed)
            if (allocated(this%Cl_scalar)) deallocate(this%Cl_scalar)
            allocate(this%Cl_scalar(CP%Min_l:CP%Max_l, C_Temp:State%Scalar_C_last), source=0._dl)
            if (CP%Want_cl_2D_Array) then
                if (allocated(this%Cl_Scalar_Array)) deallocate(this%Cl_Scalar_Array)
                allocate(this%Cl_Scalar_Array(CP%Min_l:CP%Max_l, &
                    3 + State%num_redshiftwindows + CP%CustomSources%num_custom_sources, &
                    3 + State%num_redshiftwindows + CP%CustomSources%num_custom_sources))
                this%Cl_Scalar_Array = 0
            end if
        end if

        if (CP%WantVectors) then
            if (allocated(this%Cl_vector)) deallocate(this%Cl_vector)
            allocate(this%Cl_vector(CP%Min_l:CP%Max_l, CT_Temp:CT_Cross), source=0._dl)
        end if

        if (CP%WantTensors) then
            if (allocated(this%Cl_rayleigh_tensor)) deallocate(this%Cl_rayleigh_tensor)
            if (allocated(this%Cl_tensor)) deallocate(this%Cl_tensor)
            allocate(this%Cl_tensor(CP%Max_l_tensor, CT_Temp:CT_Cross), source=0._dl)
        end if
    end associate

    end subroutine TCLdata_InitCls

    function open_file_header(filename, col1, Columns, n) result(unit)
    character(len=*), intent(in) :: filename
    character(len=*), intent(in) :: col1
    character(len=name_tag_len), intent(in) :: Columns(:)
    integer, intent(in), optional :: n
    integer :: unit, nn

    nn = PresentDefault(6, n)

    open(newunit=unit, file=filename, form='formatted', status='replace')
    if (output_file_headers) then
        write(unit, '("#",1A' // trim(IntToStr(nn - 1)) // '," ",*(A15))') col1, Columns
    end if

    end function open_file_header

    function scalar_fieldname(i)
    integer, intent(in) :: i
    character(len=5) :: scalar_fieldname
    character(len=3), parameter :: scalar_fieldnames = 'TEP'

    if (i <= 3) then
        scalar_fieldname = scalar_fieldnames(i:i)
    else
        scalar_fieldname = 'W' // trim(IntToStr(i - 3))
    end if

    end function scalar_fieldname

    subroutine TCLdata_output_cl_files(this, State, ScalFile, ScalCovfile, TensFile, TotFile, &
        LensFile, LensTotFile, factor)
    class(TCLdata) :: this
    class(CAMBdata), target :: State
    character(len=*) ScalFile, TensFile, TotFile, LensFile, LensTotFile, ScalCovfile
    real(dl), intent(in), optional :: factor
    real(dl) :: fact
    integer :: last_C, il, i, j, unit
    real(dl), allocatable :: outarr(:, :)
    character(len=name_tag_len) :: cov_names((3 + State%num_redshiftwindows)**2)
    type(CAMBParams), pointer :: CP
    integer lmin

    CP => State%CP
    lmin = CP%Min_l

    fact = PresentDefault(1._dl, factor)

    if (CP%WantScalars .and. ScalFile /= '') then
        last_C = min(C_PhiTemp, State%Scalar_C_last)
        unit = open_file_header(ScalFile, 'L', C_name_tags(:last_C))
        do il = lmin, min(10000, CP%Max_l)
            write(unit, trim(numcat('(1I6,', last_C)) // 'E15.6)') il, fact*this%Cl_scalar(il, C_Temp:last_C)
        end do
        do il = 10100, CP%Max_l, 100
            write(unit, trim(numcat('(1E15.6,', last_C)) // 'E15.6)') real(il), &
                fact*this%Cl_scalar(il, C_Temp:last_C)
        end do
        close(unit)
    end if

    if (CP%WantScalars .and. CP%Want_cl_2D_Array .and. ScalCovfile /= '' .and. this%CTransScal%NumSources > 2) then
        allocate(outarr(1:3 + State%num_redshiftwindows, 1:3 + State%num_redshiftwindows))

        do i = 1, 3 + State%num_redshiftwindows
            do j = 1, 3 + State%num_redshiftwindows
                cov_names(j + (i - 1)*(3 + State%num_redshiftwindows)) = trim(scalar_fieldname(i)) // 'x' // &
                    trim(scalar_fieldname(j))
            end do
        end do
        unit = open_file_header(ScalCovfile, 'L', cov_names)

        do il = lmin, min(10000, CP%Max_l)
            outarr = this%Cl_Scalar_Array(il, 1:3 + State%num_redshiftwindows, 1:3 + State%num_redshiftwindows)
            outarr(1:2, :) = sqrt(fact)*outarr(1:2, :)
            outarr(:, 1:2) = sqrt(fact)*outarr(:, 1:2)
            write(unit, trim(numcat('(1I6,', (3 + State%num_redshiftwindows)**2)) // 'E15.6)') il, real(outarr)
        end do
        do il = 10100, CP%Max_l, 100
            outarr = this%Cl_Scalar_Array(il, 1:3 + State%num_redshiftwindows, 1:3 + State%num_redshiftwindows)
            outarr(1:2, :) = sqrt(fact)*outarr(1:2, :)
            outarr(:, 1:2) = sqrt(fact)*outarr(:, 1:2)
            write(unit, trim(numcat('(1E15.5,', (3 + State%num_redshiftwindows)**2)) // 'E15.6)') real(il), real(outarr)
        end do
        close(unit)
        deallocate(outarr)
    end if

    if (CP%WantTensors .and. TensFile /= '') then
        unit = open_file_header(TensFile, 'L', CT_name_tags)
        do il = lmin, CP%Max_l_tensor
            write(unit, '(1I6,4E15.6)') il, fact*this%Cl_tensor(il, CT_Temp:CT_Cross)
        end do
        close(unit)
    end if

    if (CP%WantTensors .and. CP%WantScalars .and. TotFile /= '') then
        unit = open_file_header(TotFile, 'L', CT_name_tags)
        do il = lmin, min(CP%Max_l_tensor, CP%Max_l)
            write(unit, '(1I6,4E15.6)') il, fact*(this%Cl_scalar(il, C_Temp:C_E) + this%Cl_tensor(il, C_Temp:C_E)), &
                fact*this%Cl_tensor(il, CT_B), fact*(this%Cl_scalar(il, C_Cross) + this%Cl_tensor(il, CT_Cross))
        end do
        do il = CP%Max_l_tensor + 1, CP%Max_l
            write(unit, '(1I6,4E15.6)') il, fact*this%Cl_scalar(il, C_Temp:C_E), 0._dl, fact*this%Cl_scalar(il, C_Cross)
        end do
        close(unit)
    end if

    if (CP%WantScalars .and. CP%DoLensing .and. LensFile /= '') then
        unit = open_file_header(LensFile, 'L', CT_name_tags)
        do il = lmin, this%lmax_lensed
            write(unit, '(1I6,4E15.6)') il, fact*this%Cl_lensed(il, CT_Temp:CT_Cross)
        end do
        close(unit)
    end if

    if (CP%WantScalars .and. CP%WantTensors .and. CP%DoLensing .and. LensTotFile /= '') then
        unit = open_file_header(LensTotFile, 'L', CT_name_tags)
        do il = lmin, min(CP%Max_l_tensor, this%lmax_lensed)
            write(unit, '(1I6,4E15.6)') il, fact*(this%Cl_lensed(il, CT_Temp:CT_Cross) + &
                this%Cl_tensor(il, CT_Temp:CT_Cross))
        end do
        do il = min(CP%Max_l_tensor, this%lmax_lensed) + 1, this%lmax_lensed
            write(unit, '(1I6,4E15.6)') il, fact*this%Cl_lensed(il, CT_Temp:CT_Cross)
        end do
        close(unit)
    end if

    end subroutine TCLdata_output_cl_files

    subroutine TCLdata_output_lens_pot_files(this, CP, LensPotFile, factor)
    ! Write out L TT EE BB TE PP PT PE where P is the lensing potential, all unlensed
    ! This input supported by LensPix from 2010
    class(TCLdata) :: this
    type(CAMBParams), intent(in) :: CP
    integer :: il, unit
    real(dl), intent(in), optional :: factor
    real(dl) fact, scale, BB, TT, TE, EE
    character(len=*), intent(in) :: LensPotFile
    ! output file of dimensionless [l(l+1)]^2 C_phi_phi/2pi and [l(l+1)]^(3/2) C_phi_T/2pi
    ! This is the format used by Planck_like but original LensPix uses scalar_output_file.

    ! (Cl_scalar and scalar_output_file numbers are instead l^4 C_phi and l^3 C_phi
    ! - for historical reasons)

    fact = PresentDefault(1._dl, factor)

    if (CP%WantScalars .and. CP%DoLensing .and. LensPotFile /= '') then
        unit = open_file_header(LensPotFile, 'L', lens_pot_name_tags)
        do il = CP%Min_l, min(10000, CP%Max_l)
            TT = this%Cl_scalar(il, C_Temp)
            EE = this%Cl_scalar(il, C_E)
            TE = this%Cl_scalar(il, C_Cross)
            if (CP%WantTensors .and. il <= CP%Max_l_tensor) then
                TT = TT + this%Cl_tensor(il, CT_Temp)
                EE = EE + this%Cl_tensor(il, CT_E)
                TE = TE + this%Cl_tensor(il, CT_Cross)
                BB = this%Cl_tensor(il, CT_B)
            else
                BB = 0
            end if
            scale = (real(il + 1)/il)**2/OutputDenominator ! Factor to go from old l^4 factor to new

            write(unit, '(1I6,7E15.6)') il, fact*TT, fact*EE, fact*BB, fact*TE, scale*this%Cl_scalar(il, C_Phi), &
                (real(il + 1)/il)**1.5/OutputDenominator*sqrt(fact)*this%Cl_scalar(il, C_PhiTemp:C_PhiE)
        end do
        do il = 10100, CP%Max_l, 100
            scale = (real(il + 1)/il)**2/OutputDenominator
            write(unit, '(1E15.5,7E15.6)') real(il), fact*this%Cl_scalar(il, C_Temp:C_E), 0., &
                fact*this%Cl_scalar(il, C_Cross), scale*this%Cl_scalar(il, C_Phi), &
                (real(il + 1)/il)**1.5/OutputDenominator*sqrt(fact)*this%Cl_scalar(il, C_PhiTemp:C_PhiE)
        end do
        close(unit)
    end if

    end subroutine TCLdata_output_lens_pot_files

    subroutine TCLdata_output_veccl_files(this, CP, VecFile, factor)
    class(TCLdata) :: this
    integer :: il, unit
    type(CAMBParams), intent(in) :: CP
    character(len=*), intent(in) :: VecFile
    real(dl), intent(in), optional :: factor
    real(dl) :: fact

    fact = PresentDefault(1._dl, factor)

    if (CP%WantVectors .and. VecFile /= '') then
        unit = open_file_header(VecFile, 'L', CT_name_tags)
        do il = CP%Min_l, CP%Max_l
            write(unit, '(1I6,4E15.6)') il, fact*this%Cl_vector(il, CT_Temp:CT_Cross)
        end do
        close(unit)
    end if

    end subroutine TCLdata_output_veccl_files

    subroutine TCLdata_NormalizeClsAtL(this, CP, lnorm)
    class(TCLdata) :: this
    type(CAMBParams), intent(in) :: CP
    integer, intent(in) :: lnorm
    real(dl) Norm

    if (CP%WantScalars) then
        Norm = 1/this%Cl_scalar(lnorm, C_Temp)
        this%Cl_scalar(CP%Min_l:CP%Max_l, C_Temp:C_Cross) = this%Cl_scalar(CP%Min_l:CP%Max_l, C_Temp:C_Cross)*Norm
        if (allocated(this%Cl_rayleigh)) this%Cl_rayleigh = this%Cl_rayleigh*Norm
    end if

    if (CP%WantTensors) then
        if (.not. CP%WantScalars) Norm = 1/this%Cl_tensor(lnorm, C_Temp)
        ! Otherwise Norm already set correctly
        this%Cl_tensor(CP%Min_l:CP%Max_l_tensor, CT_Temp:CT_Cross) = &
            this%Cl_tensor(CP%Min_l:CP%Max_l_tensor, CT_Temp:CT_Cross)*Norm
        if (allocated(this%Cl_rayleigh_tensor)) this%Cl_rayleigh_tensor = this%Cl_rayleigh_tensor*Norm
    end if

    end subroutine TCLdata_NormalizeClsAtL

    end module results


    module Transfer
    ! Module for matter transfer function/matter power spectrum
    use results
    implicit none
    public
    integer, parameter :: Transfer_kh = 1, Transfer_cdm = 2, Transfer_b = 3, Transfer_g = 4, &
        Transfer_r = 5, Transfer_nu = 6, & ! massless and massive neutrino
        Transfer_tot = 7, Transfer_nonu = 8, Transfer_tot_de = 9, &
    ! total perturbations with and without neutrinos, with neutrinos+dark energy in the numerator
        Transfer_Weyl = 10, & ! the Weyl potential, for lensing and ISW
        Transfer_Newt_vel_cdm = 11, Transfer_Newt_vel_baryon = 12, & ! -k v_Newtonian/H
        Transfer_vel_baryon_cdm = 13, & ! relative velocity of baryons and CDM
        Transfer_Psi_N = 14, Transfer_Phi_N = 15 ! Newtonian-gauge acceleration and curvature potentials
    ! Sources
    ! Alternatively for 21cm
    integer, parameter :: Transfer_monopole = 4, Transfer_vnewt = 5, Transfer_Tmat = 6

    integer, parameter :: Transfer_max = Transfer_Phi_N
    character(len=name_tag_len) :: Transfer_name_tags(Transfer_max - 1) = &
        ['CDM     ', 'baryon  ', 'photon  ', 'nu      ', 'mass_nu ', 'total   ', &
        'no_nu   ', 'total_de', 'Weyl    ', 'v_CDM   ', 'v_b     ', 'v_b-v_c ', 'Psi_N   ', 'Phi_N   ']
    character(len=name_tag_len) :: Transfer21cm_name_tags(Transfer_max - 1) = &
        ['CDM      ', 'baryon   ', 'monopole ', 'v_newt   ', 'delta_T_g', 'total    ', &
        'no_nu    ', 'total_de ', 'Weyl     ', 'v_CDM    ', 'v_b      ', 'v_b-v_c  ', 'Psi_N    ', 'Phi_N    ']

    logical :: transfer_interp_matterpower = .true. ! output regular grid in log k
    ! set to false to output calculated values for later interpolation

    integer :: transfer_power_var = Transfer_tot
    ! What to use to calulcate the output matter power spectrum and sigma_8
    ! Transfer_tot uses total matter perturbation

    ! Sources
    type Cl21cmVars
        type(MatterPowerData), pointer :: PK
        integer l, itf
        logical logs
        real(dl) chi
    end type Cl21cmVars

    interface Transfer_GetMatterPower
    module procedure Transfer_GetMatterPowerD, Transfer_GetMatterPowerS
    end interface

    contains

    subroutine Transfer_GetUnsplinedPower(State, M, PK, var1, var2, hubble_units)
    ! Get 2pi^2/k^3 T_1 T_2 P_R(k)
    type(MatterTransferData) :: M
    type(CAMBdata) :: State
    real(dl), intent(inout) :: PK(:, :)
    integer, intent(in), optional :: var1
    integer, intent(in), optional :: var2
    logical, intent(in), optional :: hubble_units
    real(dl) :: h, k
    integer :: nz, nk, zix, ik, s1, s2
    logical :: hnorm

    s1 = PresentDefault (transfer_power_var, var1)
    s2 = PresentDefault (transfer_power_var, var2)
    hnorm = DefaultTrue (hubble_units)

    nk = M%num_q_trans
    nz = State%CP%Transfer%PK_num_redshifts
    if (nk /= size(PK, 1) .or. nz /= size(PK, 2)) call MpiStop('Trasfer_GetUnsplinedPower wrong size')
    h = State%CP%H0/100

    if (Transfer_HasCachedPower(State, s1, s2)) then
        ! Already computed
        do zix = 1, nz
            PK(:, zix) = exp(State%CAMB_PK%matpower(:, State%PK_redshifts_index(nz - zix + 1)))
        end do
        if (.not. hnorm) PK = PK/h**3
    else

        do ik = 1, nk
            k = M%TransferData(Transfer_kh, ik, 1)*h
            do zix = 1, nz
                PK(ik, zix) = M%TransferData(s1, ik, State%PK_redshifts_index(nz - zix + 1))* &
                    M%TransferData(s2, ik, State%PK_redshifts_index(nz - zix + 1))*k* &
                    const_pi*const_twopi*State%CP%InitPower%ScalarPower(k)
            end do
        end do

        if (hnorm) PK = PK*h**3
    end if

    end subroutine Transfer_GetUnsplinedPower

    integer function Transfer_nonlinear_var()
    ! Variable used for the linear power in State%CAMB_PK, which non-linear models need to be a density

    if (any(transfer_power_var == [Transfer_cdm, Transfer_b, Transfer_tot, Transfer_nonu, Transfer_tot_de])) then
        Transfer_nonlinear_var = transfer_power_var
    else
        Transfer_nonlinear_var = Transfer_tot
    end if

    end function Transfer_nonlinear_var

    pure logical function Transfer_HasCachedPower(State, s1, s2)
    ! Whether the linear power spectrum of transfer function variables s1 and s2 is in State%CAMB_PK
    class(CAMBdata), intent(in) :: State
    integer, intent(in) :: s1, s2

    Transfer_HasCachedPower = .false.
    if (allocated(State%CAMB_PK)) Transfer_HasCachedPower = s1 == s2 .and. s1 == State%CAMB_PK%var

    end function Transfer_HasCachedPower

    subroutine Transfer_CacheNonLinRatios(State, velocities)
    ! Calculate the non-linear ratios for all of the transfer redshifts at once, and cache them in
    ! State%CAMB_PK (indexed by transfer redshift, so use State%PK_redshifts_index to get the power
    ! spectrum redshifts). Non-linear models can share redshift-independent set-up between redshifts
    ! (e.g. the HMcode growth table and BAO wiggle extraction) and parallelize over redshift, so this
    ! is much faster than making one call per redshift.
    ! With non-linear lensing there are extra transfer redshifts for interpolating the non-linear
    ! scaling of the sources; MakeNonlinearSources has then usually filled the cache already, and this
    ! only does something if it was dropped (e.g. by CAMB_TransfersToPowers on changing the initial power).
    ! If velocities, also get the velocity ratios (an error if not supported by the non-linear model).
    class(CAMBdata) :: State
    logical, intent(in), optional :: velocities

    if (.not. allocated(State%CP%NonLinearModel)) then
        ! (can be changed after a linear calculation)
        call GlobalError('NonLinearModel not set', error_nonlinear)
        return
    end if
    if (allocated(State%CAMB_PK)) then
        ! transfer_power_var can be changed after a calculation
        if (State%CAMB_PK%var /= Transfer_nonlinear_var()) deallocate(State%CAMB_PK)
    end if
    if (.not. allocated(State%CAMB_PK)) then
        allocate(State%CAMB_PK)
        State%CAMB_PK%var = Transfer_nonlinear_var()
        call Transfer_GetMatterPowerData(State, State%MT, State%CAMB_PK, &
            var1=State%CAMB_PK%var, var2=State%CAMB_PK%var)
        if (global_error_flag /= 0) then
            deallocate(State%CAMB_PK)
            return
        end if
        call State%CP%NonLinearModel%GetNonLinRatios(State, State%CAMB_PK)
        if (global_error_flag /= 0) then
            ! do not keep invalid ratios for later calls
            deallocate(State%CAMB_PK)
            return
        end if
    end if
    if (DefaultFalse(velocities) .and. .not. allocated(State%CAMB_PK%nonlin_ratio_vv)) &
        call State%CP%NonLinearModel%GetNonLinRatios_All(State, State%CAMB_PK)

    end subroutine Transfer_CacheNonLinRatios

    function Transfer_GetNonLinRatios(State, s1, s2) result(ratio)
    ! Cached sqrt(non-linear/linear power) to use for transfer function variables s1 and s2, for each wavenumber and
    ! transfer redshift. The matter density result is used for everything other than Newtonian velocities, and also for
    ! those if the non-linear model does not include velocities.
    class(CAMBdata), target :: State
    integer, intent(in) :: s1, s2
    real(dl), pointer :: ratio(:, :)
    integer :: num_v

    nullify(ratio)
    call Transfer_CacheNonLinRatios(State)
    if (global_error_flag /= 0) return
    num_v = count([s1, s2] == Transfer_Newt_vel_cdm .or. [s1, s2] == Transfer_Newt_vel_baryon .or. &
        (State%CP%Do21cm .and. [s1, s2] == Transfer_vnewt))
    if (num_v > 0 .and. State%CP%NonLinearModel%HasVelocities()) then
        call Transfer_CacheNonLinRatios(State, velocities=.true.)
        if (global_error_flag /= 0) return
        if (num_v == 2) then
            ratio => State%CAMB_PK%nonlin_ratio_vv
        else
            ratio => State%CAMB_PK%nonlin_ratio_vd
        end if
    else
        ratio => State%CAMB_PK%nonlin_ratio
    end if

    end function Transfer_GetNonLinRatios

    subroutine Transfer_GetUnsplinedNonlinearPower(State, M, PK, var1, var2, hubble_units)
    ! Get 2pi^2/k^3 T_1 T_2 P_R(k) after re-scaling for non-linear evolution (if turned on)
    type(MatterTransferData), intent(in) :: M
    type(CAMBdata), target :: State
    real(dl), intent(inout) :: PK(:, :)
    integer, intent(in), optional :: var1
    integer, intent(in), optional :: var2
    logical, intent(in), optional :: hubble_units
    real(dl), pointer :: ratio(:, :)
    integer zix, nz

    ratio => Transfer_GetNonLinRatios(State, PresentDefault(transfer_power_var, var1), &
        PresentDefault(transfer_power_var, var2))
    if (global_error_flag /= 0) return

    call Transfer_GetUnsplinedPower(State, M, PK, var1, var2, hubble_units)
    nz = State%CP%Transfer%PK_num_redshifts
    do zix = 1, nz
        PK(:, zix) = PK(:, zix)*ratio(:, State%PK_redshifts_index(nz - zix + 1))**2
    end do

    end subroutine Transfer_GetUnsplinedNonlinearPower

    subroutine Transfer_GetMatterPowerData(State, MTrans, PK_data, itf_only, var1, var2)
    ! Does *NOT* include non-linear corrections
    ! Get total matter power spectrum in units of (h Mpc^{-1})^3 ready for interpolation.
    ! Here the definition is < Delta^2(x) > = 1/(2 pi)^3 int d^3k P_k(k)
    ! We are assuming that Cls are generated so any baryonic wiggles are well sampled and that matter power
    ! spectrum is generated to beyond the CMB k_max
    class(CAMBdata) :: State
    type(MatterTransferData), intent(in) :: MTrans
    type(MatterPowerData) :: PK_data
    integer, intent(in), optional :: itf_only
    integer, intent(in), optional :: var1, var2
    real(dl) :: h, kh, k, power
    integer :: ik, nz, itf, itf_start, itf_end, s1, s2

    s1 = PresentDefault (transfer_power_var, var1)
    s2 = PresentDefault (transfer_power_var, var2)

    if (present(itf_only)) then
        itf_start = itf_only
        itf_end = itf_only
        nz = 1
    else
        itf_start = 1
        nz = size(MTrans%TransferData, 3)
        itf_end = nz
    end if
    PK_data%num_k = MTrans%num_q_trans
    PK_data%num_z = nz

    allocate(PK_data%matpower(PK_data%num_k, nz))
    allocate(PK_data%ddmat(PK_data%num_k, nz))
    allocate(PK_data%nonlin_ratio(PK_data%num_k, nz))
    allocate(PK_data%log_kh(PK_data%num_k))
    allocate(PK_data%redshifts(nz))
    PK_data%redshifts = State%transfer_redshifts(itf_start:itf_end)

    h = State%CP%H0/100

    do ik = 1, MTrans%num_q_trans
        kh = MTrans%TransferData(Transfer_kh, ik, 1)
        k = kh*h
        PK_data%log_kh(ik) = log(kh)
        power = State%CP%InitPower%ScalarPower(k)
        if (global_error_flag /= 0) then
            call MatterPowerdata_Free(PK_data)
            return
        end if
        do itf = 1, nz
            PK_data%matpower(ik, itf) = &
                log(MTrans%TransferData(s1, ik, itf_start + itf - 1)* &
                MTrans%TransferData(s2, ik, itf_start + itf - 1)*k &
                *const_pi*const_twopi*h**3*power)
        end do
    end do

    call MatterPowerdata_getsplines(PK_data)
    call MatterPowerData_SetTail(PK_data, State%CP%InitPower, h)

    end subroutine Transfer_GetMatterPowerData

    subroutine MatterPowerData_Load(PK_data, fname)
    ! Loads in kh, P_k from file for one redshiftr and one initial power spectrum
    ! Not redshift is not stored in file, so not set correctly
    ! Also note that output _matterpower file is already interpolated, so re-interpolating is probs not a good idea

    ! Get total matter power spectrum in units of (h Mpc^{-1})^3 ready for interpolation.
    ! Here there definition is < Delta^2(x) > = 1/(2 pi)^3 int d^3k P_k(k)
    use FileUtils
    character(len=*) :: fname
    type(MatterPowerData) :: PK_data
    type(TTextFile) :: F
    real(dl) kh, PK
    integer ik
    integer nz

    nz = 1
    call F%Open(fname)

    PK_data%num_k = F%Lines()
    PK_data%num_z = 1

    allocate(PK_data%matpower(PK_data%num_k, nz))
    allocate(PK_data%ddmat(PK_data%num_k, nz))
    allocate(PK_data%nonlin_ratio(PK_data%num_k, nz))
    allocate(PK_data%log_kh(PK_data%num_k))

    allocate(PK_data%redshifts(nz))
    PK_data%redshifts = 0

    do ik = 1, PK_data%num_k
        read(F%unit, *) kh, PK
        PK_data%matpower(ik, 1) = log(PK)
        PK_data%log_kh(ik) = log(kh)
    end do

    call MatterPowerdata_getsplines(PK_data)
    call F%Close()

    end subroutine MatterPowerData_Load

    subroutine MatterPowerData_SetTail(PK_data, InitPower, h)
    ! Tabulate the power on smaller scales than calculated, using matter perturbations proportional to log(k) + constant
    ! for unit primordial power (they start to grow logarithmically when entering the horizon in radiation domination)
    type(MatterPowerData) :: PK_data
    class(TInitialPower) :: InitPower
    real(dl), intent(in) :: h
    ! Extend the wavenumbers to at least tail_kh_max (as used by HMcode), and by at least a factor of tail_ratio
    real(dl), parameter :: tail_kh_max = 100, tail_ratio = 20
    integer i, itf, n, n1
    real(dl) x, dx, ratio, log_kh_n, primordial_n

    n = PK_data%num_k
    log_kh_n = PK_data%log_kh(n)
    primordial_n = InitPower%ScalarPower(exp(log_kh_n)*h)
    ! Get the growth with k from points far enough apart not to be sensitive to numerical errors
    n1 = max(1, count(PK_data%log_kh < log_kh_n - 0.3_dl))
    dx = log_kh_n - PK_data%log_kh(n1)
    allocate(PK_data%tail(0:ceiling(max(log(tail_kh_max) - log_kh_n, log(tail_ratio))/tail_dlogk), PK_data%num_z))
    do i = 0, ubound(PK_data%tail, 1)
        PK_data%tail(i, :) = PrimordialRatio(log_kh_n + i*tail_dlogk)
    end do
    do itf = 1, PK_data%num_z
        PK_data%tail(:, itf) = PK_data%tail(:, itf) + PK_data%matpower(n, itf)
        ! ratio of the perturbations at n1 and n
        ratio = exp((PK_data%matpower(n1, itf) - PK_data%matpower(n, itf) - PrimordialRatio(PK_data%log_kh(n1)))/2)
        do i = 1, ubound(PK_data%tail, 1)
            x = i*tail_dlogk/dx
            if (ratio < 1) then
                PK_data%tail(i, itf) = PK_data%tail(i, itf) + 2*log(1 + (1 - ratio)*x)
            else
                ! small-scale perturbations are suppressed, so use a power law
                PK_data%tail(i, itf) = PK_data%tail(i, itf) - 2*log(ratio)*x
            end if
        end do
    end do

    contains

    real(dl) function PrimordialRatio(log_kh)
    ! Log of the matter power relative to log_kh_n for constant matter perturbations
    real(dl), intent(in) :: log_kh

    PrimordialRatio = log(max(InitPower%ScalarPower(exp(log_kh)*h)/primordial_n, 1e-300_dl)) &
        - 3*(log_kh - log_kh_n)

    end function PrimordialRatio

    end subroutine MatterPowerData_SetTail

    subroutine MatterPowerdata_getsplines(PK_data)
    type(MatterPowerData) :: PK_data
    integer i

    do i = 1, PK_data%num_z
        call cubic_spline_second_derivs(PK_data%log_kh, PK_data%matpower(:, i), PK_data%num_k, &
            PK_data%ddmat(:, i))
    end do

    end subroutine MatterPowerdata_getsplines

    ! Sources
    subroutine MatterPowerdata_getsplines21cm(PK_data)
    type(MatterPowerData) :: PK_data
    integer i

    do i = 1, PK_data%num_z
        call cubic_spline_second_derivs(PK_data%log_k, PK_data%matpower(:, i), PK_data%num_k, &
            PK_data%ddmat(:, i))
        call cubic_spline_second_derivs(PK_data%log_k, PK_data%vvpower(:, i), PK_data%num_k, &
            PK_data%ddvvpower(:, i))
        call cubic_spline_second_derivs(PK_data%log_k, PK_data%vdpower(:, i), PK_data%num_k, &
            PK_data%ddvdpower(:, i))
    end do

    end subroutine MatterPowerdata_getsplines21cm

    subroutine MatterPowerdata_Free(PK_data)
    type(MatterPowerData) :: PK_data
    integer i
    ! this shouldn't be needed when releasing the object.
    deallocate(PK_data%log_kh, stat=i)
    deallocate(PK_data%matpower, stat=i)
    deallocate(PK_data%ddmat, stat=i)
    deallocate(PK_data%tail, stat=i)
    deallocate(PK_data%nonlin_ratio, stat=i)
    deallocate(PK_data%redshifts, stat=i)
    ! Sources
    deallocate(PK_data%log_k, stat=i)
    deallocate(PK_data%nonlin_ratio_vv, stat=i)
    deallocate(PK_data%nonlin_ratio_vd, stat=i)
    deallocate(PK_data%vvpower, stat=i)
    deallocate(PK_data%ddvvpower, stat=i)
    deallocate(PK_data%vdpower, stat=i)
    deallocate(PK_data%ddvdpower, stat=i)

    end subroutine MatterPowerdata_Free

    function MatterPowerData_k(PK, kh, itf, index_cache) result(outpower)
    ! Get matter power spectrum at particular k/h by interpolation (zero if there is an error)
    type(MatterPowerData) :: PK
    integer, intent(in) :: itf
    real (dl), intent(in) :: kh
    integer, optional :: index_cache
    real(dl) outpower

    outpower = exp(MatterPowerData_logk(PK, log(kh), itf, index_cache))

    end function MatterPowerData_k

    function MatterPowerData_logk(PK, logk, itf, index_cache) result(outpower)
    ! Get log of the matter power spectrum at particular log(k/h) by interpolation (-huge if there is an error)
    type(MatterPowerData) :: PK
    integer, intent(in) :: itf
    real (dl), intent(in) :: logk
    integer llo, lhi
    real(dl) outpower, dp
    real(dl) ho, a0, b0, x
    integer, optional :: index_cache
    integer, save :: i_last = 1

    if (logk < PK%log_kh(1)) then
        dp = (PK%matpower(2, itf) - PK%matpower(1, itf))/ &
            (PK%log_kh(2) - PK%log_kh(1))
        outpower = PK%matpower(1, itf) + dp*(logk - PK%log_kh(1))
    else if (logk > PK%log_kh(PK%num_k)) then
        ! (on small scales power only rises from numerical errors, if there is almost none, e.g. from warm dark matter)
        if (PK%matpower(PK%num_k, itf) >= PK%matpower(PK%num_k - 1, itf) .and. PK%log_kh(PK%num_k) < 0) then
            call GlobalError(FormatString('MatterPowerData_k: cannot extrapolate rising high-k matter power tail' // &
                ' from k/h=%f to requested k/h=%f', exp(PK%log_kh(PK%num_k)), exp(logk)), error_nonlinear)
            outpower = -huge(1._dl)
            return
        end if

        if (allocated(PK%tail)) then
            x = (logk - PK%log_kh(PK%num_k))/tail_dlogk
            llo = min(int(x), ubound(PK%tail, 1) - 1)
            outpower = PK%tail(llo, itf) + (x - llo)*(PK%tail(llo + 1, itf) - PK%tail(llo, itf))
        else
            dp = (PK%matpower(PK%num_k, itf) - PK%matpower(PK%num_k - 1, itf))/ &
                (PK%log_kh(PK%num_k) - PK%log_kh(PK%num_k - 1))
            outpower = PK%matpower(PK%num_k, itf) + dp*(logk - PK%log_kh(PK%num_k))
        end if
    else
        llo = min(max(1, PresentDefault(i_last, index_cache)), PK%num_k - 1)
        do while (PK%log_kh(llo) > logk)
            llo = llo - 1
        end do
        do while (PK%log_kh(llo + 1) < logk)
            llo = llo + 1
        end do
        if (present(index_cache)) then
            index_cache = llo
        else
            i_last = llo
        end if
        lhi = llo + 1
        ho = PK%log_kh(lhi) - PK%log_kh(llo)
        a0 = (PK%log_kh(lhi) - logk)/ho
        b0 = 1 - a0

        outpower = a0*PK%matpower(llo, itf) + b0*PK%matpower(lhi, itf) - &
            a0*b0*((a0 + 1)*PK%ddmat(llo, itf) + (b0 + 1)*PK%ddmat(lhi, itf))*ho**2/6

    end if

    end function MatterPowerData_logk

    ! Sources
    subroutine MatterPower21cm_k(PK, k, itf, monopole, vv, vd)
    ! Get monopole and velocity power at particular k by interpolation
    type(MatterPowerData) :: PK
    integer, intent(in) :: itf
    real (dl), intent(in) :: k
    real(dl), intent(out) :: monopole, vv, vd
    real(dl) :: logk
    integer llo, lhi
    real(dl) ho, a0, b0, f1, f2, f3
    integer, save :: i_last = 1

    logk = log(k)
    if (logk < PK%log_k(1) .or. logk > PK%log_k(PK%num_k)) then
        monopole = 0
        vv = 0
        vd = 0
        return
    else
        llo = min(i_last, PK%num_k - 1)
        do while (PK%log_k(llo) > logk)
            llo = llo - 1
        end do
        do while (PK%log_k(llo + 1) < logk)
            llo = llo + 1
        end do
        i_last = llo
        lhi = llo + 1
        ho = PK%log_k(lhi) - PK%log_k(llo)
        a0 = (PK%log_k(lhi) - logk)/ho
        b0 = 1 - a0
        f1 = (a0**3 - a0)
        f2 = (b0**3 - b0)
        f3 = ho**2/6

        monopole = a0*PK%matpower(llo, itf) + b0*PK%matpower(lhi, itf) + &
            (f1*PK%ddmat(llo, itf) &
            + f2*PK%ddmat(lhi, itf))*f3
        vv = a0*PK%vvpower(llo, itf) + b0*PK%vvpower(lhi, itf) + &
            (f1*PK%ddvvpower(llo, itf) &
            + f2*PK%ddvvpower(lhi, itf))*f3

        vd = a0*PK%vdpower(llo, itf) + b0*PK%vdpower(lhi, itf) + &
            (f1*PK%ddvdpower(llo, itf) &
            + f2*PK%ddvdpower(lhi, itf))*f3
    end if

    monopole = exp(max(-30._dl, monopole))
    vv = exp(max(-30._dl, vv))
    vd = exp(max(-30._dl, vd))

    end subroutine MatterPower21cm_k

    subroutine Transfer_GetMatterPowerS(state, MTrans, outpower, itf, minkh, dlnkh, npoints, var1, var2)
    class(CAMBdata) :: state
    type(MatterTransferData), intent(in) :: MTrans
    integer, intent(in) :: itf, npoints
    integer, intent(in), optional :: var1, var2
    real, intent(out) :: outpower(*)
    real, intent(in) :: minkh, dlnkh
    real(dl) :: outpowerd(npoints)
    real(dl) :: minkhd, dlnkhd

    minkhd = minkh; dlnkhd = dlnkh
    call Transfer_GetMatterPowerD(state, MTrans, outpowerd, itf, minkhd, dlnkhd, npoints, var1, var2)
    outpower(1:npoints) = outpowerd(1:npoints)

    end subroutine Transfer_GetMatterPowerS

    ! JD 08/13 for nonlinear lensing of CMB + LSS compatibility
    ! Changed input variable from itf to itf_PK because we are looking for the itf_PK'th
    ! redshift in the PK_redshifts array.  The position of this redshift in the master redshift
    ! array, itf, is given by itf = CP%Transfer%Pk_redshifts_index(itf_PK)
    ! Also changed (CP%NonLinear/=NonLinear_None) to
    ! CP%NonLinear/=NonLinear_none .and. CP%NonLinear/=NonLinear_Lens)
    subroutine Transfer_GetMatterPowerD(state, MTrans, outpower, itf_PK, minkh, dlnkh, npoints, var1, var2)
    ! Allows for non-smooth priordial spectra
    ! if CP%Nonlinear/ = NonLinear_none includes non-linear evolution
    ! Get total matter power spectrum at logarithmically equal intervals dlnkh of k/h starting at minkh
    ! in units of (h Mpc^{-1})^3.
    ! Here there definition is < Delta^2(x) > = 1/(2 pi)^3 int d^3k P_k(k)
    ! We are assuming that Cls are generated so any baryonic wiggles are well sampled and that matter power
    ! sepctrum is generated to beyond the CMB k_max
    class(CAMBdata), target :: state
    type(MatterTransferData), intent(in) :: MTrans

    integer, intent(in) :: itf_PK, npoints
    real(dl), intent(out) :: outpower(npoints)
    real(dl), intent(in) :: minkh, dlnkh
    integer, intent(in), optional :: var1, var2

    integer ik, llo, il, lhi, lastix, firstix
    real(dl) matpower(MTrans%num_q_trans), kh, kvals(MTrans%num_q_trans), ddmat(MTrans%num_q_trans)
    real(dl) atransfer, xi, a0, b0, ho, logmink, k, h
    integer itf
    real(dl), pointer :: ratio(:, :)
    integer :: s1, s2, sign
    logical log_interp, nonlinear

    s1 = PresentDefault (transfer_power_var, var1)
    s2 = PresentDefault (transfer_power_var, var2)

    itf = state%PK_redshifts_index(itf_PK)

    if (npoints < 2) call MpiStop('Need at least 2 points in Transfer_GetMatterPower')

    if (minkh*exp((npoints - 1)*dlnkh) > MTrans%TransferData(Transfer_kh, MTrans%num_q_trans, itf) &
        .and. FeedbackLevel > 0 .and. print_fortran_warnings) &
        write(*, *) 'Warning: extrapolating matter power in Transfer_GetMatterPower'

    nonlinear = state%CP%NonLinear /= NonLinear_none .and. state%CP%NonLinear /= NonLinear_Lens
    if (nonlinear) then
        ! Cached for all redshifts, so this only does the calculation on the first call
        ratio => Transfer_GetNonLinRatios(state, s1, s2)
        if (global_error_flag /= 0) return
    end if

    h = state%CP%H0/100
    logmink = log(minkh)
    do ik = 1, MTrans%num_q_trans
        kh = MTrans%TransferData(Transfer_kh, ik, itf)
        k = kh*h
        kvals(ik) = log(kh)
        atransfer = MTrans%TransferData(s1, ik, itf)*MTrans%TransferData(s2, ik, itf)
        if (nonlinear) atransfer = atransfer*ratio(ik, itf)**2
        matpower(ik) = atransfer*k*const_pi*const_twopi*h**3
        ! Put in power spectrum later: transfer functions should be smooth, initial power may not be
    end do
    sign = 1
    log_interp = .true.
    if (any(matpower <= 0)) then
        if (all(matpower < 0)) then
            sign = -1
        else
            log_interp = .false.
        end if
    end if
    if (log_interp) matpower = log(sign*matpower)
    call cubic_spline_second_derivs(kvals, matpower, MTrans%num_q_trans, ddmat)

    llo = 1
    lastix = npoints + 1
    firstix = npoints + 1
    do il = 1, npoints
        xi = logmink + dlnkh*(il - 1)
        if (xi < kvals(1)) then
            outpower(il) = merge(-30._dl, 0._dl, log_interp)
            cycle
        end if
        do while ((xi > kvals(llo + 1)) .and. (llo < MTrans%num_q_trans))
            llo = llo + 1
            if (llo >= MTrans%num_q_trans) exit
        end do
        if (llo == MTrans%num_q_trans) then
            lastix = il
            exit
        end if
        if (firstix > npoints) firstix = il
        lhi = llo + 1
        ho = kvals(lhi) - kvals(llo)
        a0 = (kvals(lhi) - xi)/ho
        b0 = (xi - kvals(llo))/ho

        outpower(il) = a0*matpower(llo) + b0*matpower(lhi) + ((a0**3 - a0)*ddmat(llo) &
            + (b0**3 - b0)*ddmat(lhi))*ho**2/6
    end do

    if (lastix <= npoints) then
        ! Do linear extrapolation in the log
        ! Obviouly inaccurate, non-linear etc, but OK if only using in tails of window functions
        if (lastix - firstix >= 2) then
            ! Continue the line through the last two output points inside the computed k range
            do il = lastix, npoints
                outpower(il) = 2*outpower(il - 1) - outpower(il - 2)
            end do
        else
            ! Fewer than two output points are inside the computed k range, so there is no pair of
            ! output values to continue from: use the line through the last two computed k values
            lhi = MTrans%num_q_trans
            llo = lhi - 1
            ho = kvals(lhi) - kvals(llo)
            do il = lastix, npoints
                xi = logmink + dlnkh*(il - 1)
                outpower(il) = matpower(lhi) + (xi - kvals(lhi))*(matpower(lhi) - matpower(llo))/ho
            end do
        end if
    end if

    if (log_interp) then
        outpower = sign*exp(max(-30.d0, outpower))
    end if
    associate(InitPower => state%CP%InitPower)
        do il = 1, npoints
            k = exp(logmink + dlnkh*(il - 1))*h
            outpower(il) = outpower(il)*InitPower%ScalarPower(k)
            if (global_error_flag /= 0) exit
        end do
    end associate

    end subroutine Transfer_GetMatterPowerD

    subroutine Transfer_Get_SigmaR(State, MTrans, R, outvals, var1, var2, root)
    ! Calculate MTrans%sigma_8^2 = int dk/k win**2 T_k**2 P(k), where win is the FT of a spherical top hat
    ! of radius R h^{-1} Mpc, for all requested redshifts
    ! set va1, var2 e.g. to get the value from some combination of transfer functions rather than total
    class(CAMBdata) :: State
    type(MatterTransferData) :: MTrans
    real(dl), intent(in) :: R
    integer, intent(in), optional :: var1, var2
    logical, intent(in), optional :: root ! if true, give sigma8, otherwise sigma8^2
    real(dl), intent(out) :: outvals(:)
    real(dl) :: kh, k, h, x, win, lnk, dlnk, lnko, powers
    real(dl), dimension(State%CP%Transfer%PK_num_redshifts) :: dsig8, dsig8o, sig8, sig8o
    integer :: s1, s2, ik

    s1 = PresentDefault(transfer_power_var, var1)
    s2 = PresentDefault(transfer_power_var, var2)
    h = State%CP%H0/100._dl
    lnko = 0
    dsig8o = 0
    sig8 = 0
    sig8o = 0
    do ik = 1, MTrans%num_q_trans
        kh = MTrans%TransferData(Transfer_kh, ik, 1)
        if (kh == 0) cycle
        k = kh*h

        dsig8 = MTrans%TransferData(s1, ik, State%PK_redshifts_index(1:State%CP%Transfer%PK_num_redshifts))
        if (s1 == s2) then
            dsig8 = dsig8**2
        else
            dsig8 = dsig8*MTrans%TransferData(s2, ik, State%PK_redshifts_index(1:State%CP%Transfer%PK_num_redshifts))
        end if
        x = kh*R
        if (x < 1e-2_dl) then
            win = 1._dl - x**2/10
        else
            win = 3*(sin(x) - x*cos(x))/x**3
        end if
        lnk = log(k)
        if (ik == 1) then
            dlnk = 0.5_dl
            ! Approx for 2._dl/(Params%InitPower%an(in)+3)  [From int_0^k_1 dk/k k^4 P(k)]
            ! Contribution should be very small in any case
        else
            dlnk = lnk - lnko
        end if
        powers = State%CP%InitPower%ScalarPower(k)
        dsig8 = (win*k**2)**2*powers*dsig8
        sig8 = sig8 + (dsig8 + dsig8o)*dlnk/2
        dsig8o = dsig8
        lnko = lnk
    end do

    if (present(root)) then
        if (root) sig8 = sqrt(sig8)
    else
        sig8 = sqrt(sig8)
    end if
    outvals(1:State%CP%Transfer%PK_num_redshifts) = sig8

    end subroutine Transfer_Get_SigmaR

    subroutine Transfer_GetSigmaRArray(State, MTrans, R, SigmaR, redshift_ix, var1, var2)
    ! Get array of SigmaR at (by default) redshift zero, for all values of R (in h^{-1}Mpc units)
    class(CAMBdata), target :: State
    type(MatterTransferData) :: MTrans
    real(dl), intent(in) :: R(:)
    real(dl), intent(out) :: SigmaR(:)
    integer, intent(in), optional :: redshift_ix, var1, var2
    integer red_ix, ik, subk
    real(dl) kh, k, h, dkh, k_step
    real(dl) lnk, dlnk, lnko, minR, maxR
    real(dl), dimension(size(R)) :: x, win, dsig8, dsig8o, sig8, sig8o
    type(MatterPowerData), target :: PKspline
    type(MatterPowerData), pointer :: PK
    integer PK_ix
    integer :: nsub
    integer index_cache, nextra, s1, s2

    index_cache = 1
    nsub = 5 ! interpolation steps
    h = State%CP%H0/100._dl
    minR = minval(R)/h
    maxR = maxval(R)
    red_ix = PresentDefault(State%PK_redshifts_index(State%CP%Transfer%PK_num_redshifts), redshift_ix)
    s1 = PresentDefault(transfer_power_var, var1)
    s2 = PresentDefault(transfer_power_var, var2)

    if (Transfer_HasCachedPower(State, s1, s2)) then
        PK => State%CAMB_PK
        PK_ix = red_ix
    else
        call Transfer_GetMatterPowerData(State, MTrans, PKspline, red_ix, s1, s2)
        if (global_error_flag /= 0) then
            ! No spline to use, e.g. if there was already an error for another redshift
            SigmaR = 0
            return
        end if
        PK => PKspline
        PK_ix = 1
    end if
    dkh = 0._dl
    lnko = 0
    dsig8o = 0
    sig8 = 0
    sig8o = 0
    if (MTrans%TransferData(Transfer_kh, 1, 1) == 0) call MpiStop('Transfer_GetSigmaRArray kh zero')

    ! Steps to extrapolate beyond kmax for tail [could do analytically]
    nextra = (10/minR - State%CP%Transfer%kmax)/h/ &
        (MTrans%TransferData(Transfer_kh, MTrans%num_q_trans, 1) - &
        MTrans%TransferData(Transfer_kh, MTrans%num_q_trans - 1, 1))
    do ik = 1, MTrans%num_q_trans + max(2, nextra)
        if (ik < MTrans%num_q_trans) then
            k_step = MTrans%TransferData(Transfer_kh, ik + 1, 1) - MTrans%TransferData(Transfer_kh, ik, 1)
            kh = MTrans%TransferData(Transfer_kh, ik, 1)
            nsub = max(1, nint(k_step*min(maxR, 4/(kh*h))/0.5))
        else
            ! after last step just extrapolate with previous size
            nsub = max(1, nint(k_step*min(maxR, 4/(kh*h))))
        end if
        nsub = max(1, nint(nsub*State%CP%Accuracy%AccuracyBoost))
        dkh = k_step/nsub
        do subk = 1, nsub
            k = kh*h
            lnk = log(k)

            x = kh*R
            where (x < 1e-2_dl)
                win = 1._dl - x**2/5
            else where
                win = (3*(sin(x) - x*cos(x))/x**3)**2
            end where
            if (ik == 1 .and. subk == 1) then
                dlnk = 0.5_dl
                ! Approx for 2._dl/(Params%InitPower%an(in)+3)  [From int_0^k_1 dk/k k^4 P(k)]
                ! Contribution should be very small in any case
            else
                dlnk = lnk - lnko
            end if
            dsig8 = win*(MatterPowerData_k(PK, kh, PK_ix, index_cache)*k**3)
            sig8 = sig8 + (dsig8 + dsig8o)*dlnk/2
            dsig8o = dsig8
            lnko = lnk
            kh = kh + dkh
        end do
    end do

    SigmaR = sqrt(sig8/(const_pi*const_twopi*h**3))

    end subroutine Transfer_GetSigmaRArray

    subroutine Transfer_Get_sigma8(State, MTrans, R, var1, var2)
    ! Calculate MTrans%sigma_8^2 = int dk/k win**2 T_k**2 P(k), where win is the FT of a spherical top hat
    ! of radius R h^{-1} Mpc
    ! set va1, var2 e.g. to get the value from some combination of transfer functions rather than total
    class(CAMBdata) :: State
    type(MatterTransferData) :: MTrans
    real(dl), intent(in), optional :: R
    integer, intent(in), optional :: var1, var2
    real(dl) :: radius

    if (global_error_flag /= 0) return

    radius = PresentDefault (8._dl, R)

    call Transfer_Get_SigmaR(State, MTrans, radius, MTrans%sigma_8, var1, var2)

    end subroutine Transfer_Get_sigma8

    subroutine Transfer_Get_sigmas(State, MTrans, R, var_delta, var_v)
    ! Get sigma8 and sigma_{delta v} (for growth, like f sigma8 in LCDM)
    class(CAMBdata) :: State
    type(MatterTransferData) :: MTrans
    real(dl), intent(in), optional :: R
    integer, intent(in), optional :: var_delta, var_v
    real(dl) :: radius, kh, k, h, x, win, lnk, dlnk, lnko, powers
    real(dl), dimension(State%CP%Transfer%PK_num_redshifts) :: delta, dsig8, dsig8o, sig8, dsigv, dsigvo, sigv
    integer, dimension(State%CP%Transfer%PK_num_redshifts) :: redshifts_index
    integer :: s1, s2, ik, nred
    logical :: do_growth

    if (global_error_flag /= 0) return

    radius = PresentDefault (8._dl, R)
    s1 = PresentDefault (transfer_power_var, var_delta)
    s2 = PresentDefault (Transfer_Newt_vel_cdm, var_v)

    nred = State%CP%Transfer%PK_num_redshifts
    h = State%CP%H0/100._dl
    lnko = 0
    dsig8o = 0
    sig8 = 0
    dsigvo = 0
    sigv = 0
    redshifts_index = State%PK_redshifts_index(1:nred)
    do_growth = State%get_growth_sigma8

    do ik = 1, MTrans%num_q_trans
        kh = MTrans%TransferData(Transfer_kh, ik, 1)
        if (kh == 0) cycle
        k = kh*h

        delta = MTrans%TransferData(s1, ik, redshifts_index)
        dsig8 = delta**2
        if (do_growth) dsigv = delta*MTrans%TransferData(s2, ik, redshifts_index)

        x = kh*radius
        if (x < 1e-2_dl) then
            win = 1._dl - x**2/10
        else
            win = 3*(sin(x) - x*cos(x))/x**3
        end if
        lnk = log(k)
        if (ik == 1) then
            dlnk = 0.5_dl
            ! Approx for 2._dl/(Params%InitPower%an(in)+3)  [From int_0^k_1 dk/k k^4 P(k)]
            ! Contribution should be very small in any case
        else
            dlnk = lnk - lnko
        end if
        powers = (win*k**2)**2*State%CP%InitPower%ScalarPower(k)

        dsig8 = powers*dsig8
        sig8 = sig8 + (dsig8 + dsig8o)*dlnk/2
        dsig8o = dsig8
        if (do_growth) then
            dsigv = powers*dsigv
            sigv = sigv + (dsigv + dsigvo)*dlnk/2
            dsigvo = dsigv
        end if
        lnko = lnk
    end do

    MTrans%sigma_8(1:nred) = sqrt(sig8)
    if (do_growth) MTrans%sigma2_vdelta_8(1:nred) = sigv

    end subroutine Transfer_Get_sigmas

    subroutine Transfer_output_Sig8(MTrans, State)
    type(MatterTransferData), intent(in) :: MTrans
    type(CAMBdata), intent(in) :: State
    integer j_PK

    do j_PK = 1, State%CP%Transfer%PK_num_redshifts
        write(*, '("at z =",f7.3," sigma8 (all matter) = ",f7.4)') &
            State%CP%Transfer%PK_redshifts(j_PK), MTrans%sigma_8(j_PK)
    end do
    if (State%get_growth_sigma8) then
        do j_PK = 1, State%CP%Transfer%PK_num_redshifts
            write(*, '("at z =",f7.3," sigma8^2_vd/sigma8  = ",f7.4)') &
                State%CP%Transfer%PK_redshifts(j_PK), MTrans%sigma2_vdelta_8(j_PK)/MTrans%sigma_8(j_PK)
        end do
    end if

    end subroutine Transfer_output_Sig8

    subroutine Transfer_Allocate(MTrans, State)
    type(MatterTransferData) :: MTrans
    class(CAMBdata) :: State

    call MTrans%Free()
    allocate(MTrans%q_trans(MTrans%num_q_trans))
    allocate(MTrans%TransferData(Transfer_max, MTrans%num_q_trans, State%num_transfer_redshifts))
    allocate(MTrans%sigma_8(State%CP%Transfer%PK_num_redshifts))
    if (State%get_growth_sigma8) allocate(MTrans%sigma2_vdelta_8(State%CP%Transfer%PK_num_redshifts))

    end subroutine Transfer_Allocate

    subroutine Transfer_SaveToFiles(MTrans, State, FileNames)
    use constants
    type(MatterTransferData), intent(in) :: MTrans
    class(CAMBdata) :: State
    integer i, ik
    character(len=Ini_max_string_len), intent(in) :: FileNames(*)
    integer i_PK
    integer unit

    do i_PK = 1, State%CP%Transfer%PK_num_redshifts
        if (FileNames(i_PK) /= '') then
            i = State%PK_redshifts_index(i_PK)
            if (State%CP%Do21cm) then
                unit = open_file_header(FileNames(i_PK), 'k/h', Transfer21cm_name_tags, 14)
            else
                unit = open_file_header(FileNames(i_PK), 'k/h', Transfer_name_tags, 14)
            end if
            do ik = 1, MTrans%num_q_trans
                if (MTrans%TransferData(Transfer_kh, ik, i) /= 0) then
                    write(unit, '(*(E15.6))') MTrans%TransferData(Transfer_kh:Transfer_max, ik, i)
                end if
            end do
            close(unit)
        end if
    end do

    end subroutine Transfer_SaveToFiles

    subroutine Transfer_SaveMatterPower(MTrans, State, FileNames, all21cm)
    use constants
    ! Export files of total  matter power spectra in h^{-1} Mpc units, against k/h.
    type(MatterTransferData), intent(in) :: MTrans
    type(CAMBdata), target :: State
    character(len=Ini_max_string_len), intent(in) :: FileNames(*)
    character(len=name_tag_len) :: columns(3)
    real(dl), pointer :: ratio(:, :)
    integer itf, i, unit
    integer points
    real, dimension(:, :), allocatable :: outpower
    real minkh, dlnkh
    type(MatterPowerData) :: PK_data
    integer ncol
    logical, intent(in), optional :: all21cm
    logical all21
    ! JD 08/13 Changes in here to PK arrays and variables
    integer itf_PK

    all21 = DefaultFalse(all21cm)
    if (all21) then
        ncol = 3
    else
        ncol = 1
    end if

    do itf = 1, State%CP%Transfer%PK_num_redshifts
        if (FileNames(itf) /= '') then
            if (.not. transfer_interp_matterpower) then
                itf_PK = State%PK_redshifts_index(itf)

                points = MTrans%num_q_trans
                allocate(outpower(points, ncol))

                ! Sources
                if (all21) then
                    call Transfer_Get21cmPowerData(MTrans, State, PK_data, itf_PK)
                    if (global_error_flag /= 0) return
                else
                    call Transfer_GetMatterPowerData(State, MTrans, PK_data, itf_PK)
                    ! JD 08/13 for nonlinear lensing of CMB + LSS compatibility
                    ! Changed (CP%NonLinear/=NonLinear_None) to CP%NonLinear/=NonLinear_none
                    ! .and. CP%NonLinear/=NonLinear_Lens)
                    if (State%CP%NonLinear /= NonLinear_none .and. State%CP%NonLinear /= NonLinear_Lens) then
                        ratio => Transfer_GetNonLinRatios(State, transfer_power_var, transfer_power_var)
                        if (global_error_flag /= 0) return
                        PK_data%matpower(:, 1) = PK_data%matpower(:, 1) + 2*log(ratio(:, itf_PK))
                        call MatterPowerdata_getsplines(PK_data)
                    end if
                end if

                outpower(:, 1) = exp(PK_data%matpower(:, 1))
                ! Sources
                if (all21) then
                    outpower(:, 3) = exp(PK_data%vvpower(:, 1))
                    outpower(:, 2) = exp(PK_data%vdpower(:, 1))

                    outpower(:, 1) = outpower(:, 1)/1d10*const_pi*const_twopi/MTrans%TransferData(Transfer_kh, :, 1)**3
                    outpower(:, 2) = outpower(:, 2)/1d10*const_pi*const_twopi/MTrans%TransferData(Transfer_kh, :, 1)**3
                    outpower(:, 3) = outpower(:, 3)/1d10*const_pi*const_twopi/MTrans%TransferData(Transfer_kh, :, 1)**3
                end if

                call MatterPowerdata_Free(PK_data)
                columns = ['P   ', 'P_vd', 'P_vv']
                unit = open_file_header(FileNames(itf), 'k/h', columns(:ncol), 15)
                do i = 1, points
                    write(unit, '(*(E15.6))') MTrans%TransferData(Transfer_kh, i, 1), outpower(i, :)
                end do
                close(unit)
            else
                if (all21) stop 'Transfer_SaveMatterPower: if output all assume not interpolated'
                minkh = 1e-4
                dlnkh = 0.02
                points = log(MTrans%TransferData(Transfer_kh, MTrans%num_q_trans, itf)/minkh)/dlnkh + 1
                ! dlnkh = log(MTrans%TransferData(Transfer_kh,MTrans%num_q_trans,itf)/minkh)/(points-0.999)
                allocate(outpower(points, 1))
                call Transfer_GetMatterPowerS(State, MTrans, outpower(1, 1), itf, minkh, dlnkh, points)
                if (global_error_flag /= 0) return

                columns(1) = 'P'
                unit = open_file_header(FileNames(itf), 'k/h', columns(:1), 15)

                do i = 1, points
                    write(unit, '(*(E15.6))') minkh*exp((i - 1)*dlnkh), outpower(i, 1)
                end do
                close(unit)
            end if

            deallocate(outpower)
        end if
    end do

    end subroutine Transfer_SaveMatterPower

    subroutine Transfer_Get21cmPowerData(MTrans, State, PK_data, z_ix)
    ! In terms of k, not k/h, and k^3 P_k /2pi rather than P_k
    type(MatterTransferData), intent(in) :: MTrans
    type(CAMBdata) :: State
    type(MatterPowerData) :: PK_data
    real(dl) h, k, pow
    integer ik
    integer z_ix, nz
    logical nonlinear

    nonlinear = State%CP%NonLinear /= NonLinear_none .and. State%CP%NonLinear /= NonLinear_Lens
    if (nonlinear) then
        call Transfer_CacheNonLinRatios(State, velocities=.true.)
        if (global_error_flag /= 0) return
    end if

    nz = 1
    PK_data%num_k = MTrans%num_q_trans
    PK_data%num_z = nz

    allocate(PK_data%matpower(PK_data%num_k, nz))
    allocate(PK_data%ddmat(PK_data%num_k, nz))
    allocate(PK_data%vvpower(PK_data%num_k, nz))
    allocate(PK_data%ddvvpower(PK_data%num_k, nz))
    allocate(PK_data%vdpower(PK_data%num_k, nz))
    allocate(PK_data%ddvdpower(PK_data%num_k, nz))
    allocate(PK_data%log_k(PK_data%num_k))
    allocate(PK_data%redshifts(nz))

    PK_data%redshifts = State%transfer_redshifts(z_ix)

    h = State%CP%H0/100

    do ik = 1, MTrans%num_q_trans
        k = MTrans%TransferData(Transfer_kh, ik, z_ix)*h
        PK_data%log_k(ik) = log(k)
        pow = State%CP%InitPower%ScalarPower(k)*1d10

        PK_data%matpower(ik, 1) = &
            log((MTrans%TransferData(Transfer_monopole, ik, z_ix)*k**2)**2*pow)
        PK_data%vvpower(ik, 1) = &
            log((MTrans%TransferData(Transfer_vnewt, ik, z_ix)*k**2)**2*pow)
        PK_data%vdpower(ik, 1) = &
            log(abs((MTrans%TransferData(Transfer_vnewt, ik, z_ix)*k**2)* &
            (MTrans%TransferData(Transfer_monopole, ik, z_ix)*k**2))*pow)

        if (nonlinear) then
            PK_data%matpower(ik, 1) = PK_data%matpower(ik, 1) + 2*log(State%CAMB_PK%nonlin_ratio(ik, z_ix))
            PK_data%vvpower(ik, 1) = PK_data%vvpower(ik, 1) + 2*log(State%CAMB_PK%nonlin_ratio_vv(ik, z_ix))
            PK_data%vdpower(ik, 1) = PK_data%vdpower(ik, 1) + 2*log(State%CAMB_PK%nonlin_ratio_vd(ik, z_ix))
        end if

    end do

    call MatterPowerdata_getsplines21cm(PK_data)

    end subroutine Transfer_Get21cmPowerData

    function Get21cmCl_l(obj, kin)
    ! Direct integration with j^2/r, etc.
    class(*) :: obj
    real(dl), intent(in) :: kin
    real(dl) x, jl, ddJl, k, jlm1
    real(dl) Get21cmCl_l
    real(dl) monopole, vv, vd
    external BJL_external

    select type (Vars => obj)
    class is (Cl21cmVars)
        if (Vars%logs) then
            k = exp(kin)
        else
            k = kin
        end if
        x = Vars%chi*k

        call MatterPower21cm_k(Vars%PK, k, Vars%itf, monopole, vv, vd)
        call BJL_external(Vars%l, x, jl)
        call BJL_external(Vars%l - 1, x, jlm1)
        ddJl = -(2/x*jlm1 - (Vars%l + 2)*real(Vars%l + 1, dl)/x**2*jl + jl)

        Get21cmCl_l = jl**2*monopole + ddJl**2*vv - 2._dl*ddJl*jl*vd
        if (.not. Vars%logs) Get21cmCl_l = Get21cmCl_l/k
    class default
        error stop 'Get21cmCl_l: expected Cl21cmVars'
    end select

    end function Get21cmCl_l

    function Get21cmCl_l_avg(obj, kin)
    ! Asymptotic results where we take <cos^2>=1/2 assuming smooth power spectrum
    class(*) :: obj
    real(dl), intent(in) :: kin
    real(dl) x, jl, ddJl, cross, k
    real(dl) Get21cmCl_l_avg
    real(dl) monopole, vv, vd, lphalf

    select type (Vars => obj)
    class is (Cl21cmVars)
        if (Vars%logs) then
            k = exp(kin)
        else
            k = kin
        end if
        x = Vars%chi*k

        call MatterPower21cm_k(Vars%PK, k, Vars%itf, monopole, vv, vd)
        lphalf = Vars%l + 0.5_dl

        jl = 1/(2*x**2)/sqrt(1 - (lphalf/x)**2)

        !  ddjl = (4/x**4 + 1)/(2*x**2)
        !
        ddJl = (x**4 - 2*x**2*lphalf**2 + lphalf**4)/(x**4*sqrt(x**2 - lphalf**2)*x)/2

        ! cross = (2-x**2)/(2*x**4)

        cross = (-x**2 + lphalf**2)/(x**2*sqrt(x**2 - lphalf**2)*x)/2

        Get21cmCl_l_avg = jl*monopole + ddJl*vv - 2._dl*cross*vd
        if (.not. Vars%logs) Get21cmCl_l_avg = Get21cmCl_l_avg/k
    class default
        error stop 'Get21cmCl_l_avg: expected Cl21cmVars'
    end select

    end function Get21cmCl_l_avg

    subroutine Transfer_Get21cmCls(MTrans, State, FileNames)
    use constants
    ! Get 21cm C_l from sharp shell, using only monopole source and redshift distortions
    type(MatterTransferData), intent(in) :: MTrans
    type(CAMBdata), target :: State
    character(len=Ini_max_string_len), intent(in) :: FileNames(*)
    integer itf, ik, itf_PK
    integer points
    character(len=name_tag_len), dimension(3), parameter :: Transfer_21cm_name_tags = &
        ['CL  ', 'P   ', 'P_vv']
    type(MatterPowerData), target :: PK_data
    real(dl) tol, atol, chi, Cl
    integer l, lastl, unit
    real(dl) k_min, k_max, k, avg_fac, monopole, vv, vd
    type(Cl21cmVars) vars
    type(CAMBParams), pointer :: CP

    CP => State%CP

    tol = 1e-5/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
    do itf_PK = 1, CP%Transfer%PK_num_redshifts
        itf = State%PK_redshifts_index(itf_PK)
        if (FileNames(itf_PK) /= '') then
            chi = State%tau0 - State%TimeOfz(CP%Transfer%PK_redshifts(itf_PK))

            points = MTrans%num_q_trans

            lastl = 0

            call Transfer_Get21cmPowerData(MTrans, State, PK_data, itf)
            if (global_error_flag /= 0) return

            unit = open_file_header(FileNames(itf_PK), 'L', Transfer_21cm_name_tags, 8)

            do ik = 1, points - 1
                k = exp(PK_data%log_k(ik))
                l = nint(k*chi)
                ! This is not an approximation, we are just choosing to sample l at values around (k samples)*chi

                if (l > 1 .and. l /= lastl) then
                    lastl = l
                    vars%l = l
                    vars%chi = chi
                    vars%PK => PK_data
                    vars%itf = 1
                    Cl = 0
                    atol = tol
                    avg_fac = 200
                    k_min = max(exp(PK_data%log_k(1)), k*(1 - 20*CP%Accuracy%AccuracyBoost/chi))
                    k_max = CP%Accuracy%AccuracyBoost*max(k*(1 + avg_fac/chi), k*(1._dl + real(l, dl)**(-0.666_dl)))

                    if (k_max*chi < l + 10) k_max = (l + 10)/chi

                    vars%logs = .false.
                    if (k_max < exp(PK_data%log_k(points))) then
                        ! Integrate bessels properly
                        Cl = Integrate_Romberg(vars, Get21cmCl_l, k_min, k_max, atol, 25)

                        vars%logs = .true.
                        k_min = log(k_max)

                        if (l > 2e6) then
                            ! In baryon damping
                            !                     Vars%logs = .false.
                            !                     atol = tol/10
                            !                     k_min = max(exp(PK_data%log_k(1)), k*(1-10/chi) )
                            !                     k_max = k*(1 + 100/chi)

                            k_max = min(log(5*k), PK_data%log_k(points))

                        else if (l > 1e4) then
                            vars%logs = .false.
                            k_min = k_max

                            k_max = min(k*35*CP%Accuracy%AccuracyBoost, exp(PK_data%log_k(points)))
                        else
                            ! In white noise regime
                            k_max = min(log(max(0.3_dl, k)*18*CP%Accuracy%AccuracyBoost), PK_data%log_k(points))
                        end if

                        Cl = Cl + Integrate_Romberg(vars, Get21cmCl_l_avg, k_min, k_max, atol, 25)
                    else
                        k_max = exp(PK_data%log_k(points))
                        Cl = Integrate_Romberg(vars, Get21cmCl_l, k_min, k_max, atol, 25)
                    end if

                    Cl = exp(-2*State%optical_depths_for21cm(itf_PK))*const_fourpi*Cl* &
                        real(l, dl)*(l + 1)/const_twopi/1d10

                    ! Dimensionless power at k = l/chi, so results do not depend on the k sampling
                    call MatterPower21cm_k(PK_data, l/chi, 1, monopole, vv, vd)
                    write(unit, '(1I8,3E15.5)') l, Cl, monopole/1d10, vv/1d10
                end if
            end do

            close(unit)

            call MatterPowerdata_Free(PK_data)
        end if
    end do

    end subroutine Transfer_Get21cmCls

    end module Transfer
