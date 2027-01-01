    ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ! The `halofit' code models the nonlinear evolution of cold matter
    ! cosmological power spectra. The full details of the way in which
    ! this is done are presented in Smith et al. (2003), MNRAS, 341, 4
    !
    ! The code `halofit' was written by R. E. Smith & J. A. Peacock.
    ! See http://www.astro.upenn.edu/~res
    !
    ! Subsequent updates as below
    ! Only tested for basic models with power law initial power spectra
    ! References for variant versions are
    !   halofit_original: astro-ph/0207664
    !   halofit_peacock: http://www.roe.ac.uk/~jap/haloes/
    !   halofit_bird: arXiv: 1109.4416
    !   halofit_takahashi: arXiv: 1208.2701
    !   halofit_mead: arXiv:1505.07833,1602.02154
    !   halofit_casarini: arXiv:0810.0190, arXiv:1601.07230

    ! Adapted for F90 and CAMB, AL March 2005
    !!BR09 Oct 09: generalized expressions for om(z) and ol(z) to include w

    ! RT12 Oct: update some fitting parameters in the code to enhance
    !           the power spectrum at small scales (arXiv:1208.2701)

    !!JD 08/13: generalized expressions for om(z) and ol(z) to include
    !           w_0 and w_a
    ! SPB14 Feb: update the fitting parameters for neutrinos to work with RT12
    !           modifications
    ! AL Sept 14: added halofit_version parameter to change approximation used;
    !   separate halofit.f90 is no longer needed as equations.f90 defined fixed wa_ppf
    ! Jan 15: Suggested change from Simeon Bird to avoid issues with very large Omm and neutrinos
    ! AM Mar 16: Added in HMcode
    ! AM May 16: Fixed some small bugs and added better neutrino approximations
    ! AL Jun16: put in partial openmp for HMcode (needs restructure to do properly)
    ! AM Sep 16: Attempted fix of strange bug. No more modules with unallocated arrays as inputs
    ! LC Oct 16: extended Halofit from w=const. models to w=w(a) with PKequal
    ! AM May 17: Made the baryon feedback parameters more obvious in HMcode
    ! AL Jul 17: fixed undefined z calling Tcb_Tcbnu_ratio
    ! AM Jul 17: sped-up HMcode integration routines
    ! AM May 18: Fixed bug in Dolag correction to c(M) power
    ! AM Jul 19: Upgraded accuracy and bug fix for massive-neutrino models
    ! AL Jul 19: Speedups, use linear interpolation for pk; find index using fixed spacing; precompute growth(z)
    ! AL Sep 19: Propagate errors rather than stop, decrease jmax for integration time out (prevent very slow error)
    ! AM Sep 20: Added HMcode-2020 model
    ! AM Jan 23: Fixed HMcode-2020 feedback low-k predictions
    ! AL Jul 26: Code optimizations and cleanups
    ! AL Jul 26: Fixed halofit_casarini; PKequal had been a no-op since w_lam/wa_ppf stopped
    !           being global variables, so it silently returned the takahashi result
    ! AL Aug 26: Only extract the HMcode BAO wiggle for the 2020 versions that use it, and only once
    !           (growth-scaled from z=0) for cosmologies with nearly scale-independent growth
    !           (see HMcode_wiggle_max_fnu, DarkEnergy%assume_scale_indep_lowz_growth); non-linear ratios
    !           for all matter power redshifts are now obtained in one call
    ! AL Aug 26: Parallelize over redshift rather than inside each redshift (no per-redshift state is
    !           kept on THalofit any more, so the loops are re-entrant); re-use the redshift set-up
    !           between the passes of the HMcode-2020 feedback response. Results are unchanged.
    ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    module NonLinear
    use results
    use DarkEnergyInterface
    use classes
    use Transfer
    use constants
    use config
    use MathUtils, only: Gauss_Legendre
    implicit none
    private

    integer, parameter :: halofit_original = 1, halofit_bird = 2, halofit_peacock = 3, halofit_takahashi = 4
    integer, parameter :: halofit_casarini = 7
    integer, parameter :: halofit_mead2016 = 5, halofit_halomodel = 6, halofit_mead2015 = 8, halofit_mead2020 = 9
    integer, parameter :: halofit_mead2020_feedback = 10
    integer, parameter :: halofit_mead = halofit_mead2016 ! AM Kept for backwards compatibility
    integer, parameter :: halofit_default = halofit_mead2020

    ! Number of points used for the (Gaussian-filtered) sigma(R) integral in standard halofit
    integer, parameter :: nint_wint = 3000
    ! The integral is done in t=1/(1+k), sampled at the mid-points of nint_wint equal intervals
    ! in t; the wavenumbers are therefore fixed, and shared by wint_pk_table and wint
    integer :: i_wint ! only used to fill wint_k below
    real(dl), parameter :: wint_k(nint_wint) = [(nint_wint/(i_wint - 0.5_dl) - 1, i_wint=1, nint_wint)]
    ! Tolerance on sigma(R_nl)=1 defining the standard halofit non-linear scale. Older versions
    ! used 1e-3, which left R_nl (and hence P_nl at the 0.3% level) dependent on the solver's iterates
    real(dl), parameter :: tol_r_nl = 1e-4_dl

    type :: THalofit_zparams
        ! Per-redshift background quantities used by the standard halofit fitting formulae.
        ! Held in a local variable (not on THalofit) so that redshifts can be done in parallel.
        real(dl) :: om_m = 1._dl, om_v = 0._dl, fnu = 0._dl, acur = 1._dl
        real(dl) :: w_hf = -1._dl, wa_hf = 0._dl
    end type THalofit_zparams

    type :: TEquivalent_wCDM
        ! Workspace for PKequal (halofit_casarini); describes a trial model with constant dark
        ! energy equation of state w, but otherwise the same densities as State.
        class(CAMBdata), pointer :: State => null()
        real(dl) :: w = -1._dl ! equation of state of the trial model
        real(dl) :: a_star = 0._dl, a_z = 0._dl ! integration limits (last scattering, redshift of interest)
        real(dl) :: dlsb = 0._dl ! comoving distance between them in the actual model
        real(dl) :: tol = 1e-7_dl ! relative tolerance of the distance integrals
    end type TEquivalent_wCDM

    type, extends(TNonLinearModel) :: THalofit
        integer :: halofit_version = halofit_default
        !!TT - These are the baryon parameters of HMCode
        real(dl) :: HMcode_A_baryon = 3.13_dl
        real(dl) :: HMcode_eta_baryon = 0.603_dl
        real(dl) :: HMcode_logT_AGN = 7.8_dl
        ! Condition for extracting the HMcode-2020 BAO wiggle only once (see init_HM_cosmology);
        ! relaxing it is faster, at the cost of assuming growth is more nearly scale-independent
        real(dl) :: HMcode_wiggle_max_fnu = 0.01_dl ! largest neutrino fraction for which the wiggle is re-used
        ! Note THalofit holds no per-redshift state: it is read-only while GetNonLinRatios runs, so
        ! that the loop over redshifts can be parallelized (HMcode's imead lives in HM_tables%imead,
        ! and the standard halofit background quantities in a local THalofit_zparams).
    contains
    procedure :: ReadParams => THalofit_ReadParams
    procedure :: GetNonLinRatios => THalofit_GetNonLinRatios
    procedure :: HasBaryonicFeedback => THalofit_HasBaryonicFeedback
    procedure :: GetRatiosWithAndWithoutFeedback => THalofit_GetRatiosWithAndWithoutFeedback
    procedure :: halofit
    procedure :: HMcode
    procedure, nopass :: PythonClass => THalofit_PythonClass
    procedure, nopass :: SelfPointer => THalofit_SelfPointer
    end type

    public THalofit
    public halofit_default, halofit_original, halofit_bird, halofit_peacock, halofit_takahashi
    public halofit_mead2016, halofit_mead2015, halofit_mead2020, halofit_halomodel, halofit_casarini
    public halofit_mead2020_feedback
    public halofit_mead ! AM for backwards compatibility

    ! HMcode tables. The linear power spectrum is interpolated from equally spaced points in log(k), for k in h/Mpc
    ! AM: Dec 20: Calculation time and accuracy are especially sensitive to these parameters
    real(dl), parameter :: kmin_plin = 1e-3_dl, kmax_plin = 1e2_dl
    integer, parameter :: nk_plin = 512
    integer, parameter :: all_matter = 1, cold_matter = 2 ! types of linear power spectrum

    ! Grid for separating the BAO wiggles from the linear power
    real(dl), parameter :: kmin_wiggle = 5e-3_dl, kmax_wiggle = 5._dl
    integer, parameter :: nk_wiggle = 512
    real(dl), parameter :: wiggle_sigma = 0.25_dl ! Gaussian smoothing width in log(k)

    ! Growth factor table, equally spaced in the scale factor
    integer, parameter :: n_growth = 64
    real(dl), parameter :: amin_growth = 1e-3_dl
    real(dl), parameter :: aini_growth_ODE = 1e-4_dl ! Initial scale factor for growth ODE
    integer, parameter :: nsub_growth_ODE = 8 ! RK4 steps per output point of the growth table

    ! Table of sigma(R), for R in Mpc/h. sigma(R) is a sum over a uniform grid in ln k, with nk_per_r_sigma points per
    ! step of the table in ln R, from kmin_sigma to kR = kRmax_sigma (see fill_linear_power)
    integer, parameter :: n_sigma = 64
    real(dl), parameter :: rmin_sigma = 1e-4_dl, rmax_sigma = 1e3_dl
    integer, parameter :: nk_per_r_sigma = 12
    real(dl), parameter :: kmin_sigma = 1e-6_dl, kRmax_sigma = 50._dl
    real(dl), parameter :: dlnk_sigma = log(rmax_sigma/rmin_sigma)/((n_sigma - 1)*nk_per_r_sigma)
    integer, parameter :: nk_sigma = int(log(kRmax_sigma/rmin_sigma/kmin_sigma)/dlnk_sigma) + 1

    ! Halo masses, in M_sun/h
    integer, parameter :: n_mass = 256
    real(dl), parameter :: mass_min = 1._dl, mass_max = 1e18_dl

    real(dl), parameter :: zc_Dolag = 10._dl ! Halo collapse redshift for Dolag
    real(dl), parameter :: fdamp_min = 1e-3_dl, fdamp_max = 0.99_dl ! Limits for fdamp
    real(dl), parameter :: alpha_min = 0.5_dl, alpha_max = 2._dl ! Limits for alpha transition

    ! Massive species that follow the cold matter at this k (h/Mpc) are treated as cold matter (see GetColdMatter).
    ! This is about the scale of 10^12 M_sun haloes, and light neutrinos are unclustered as assumed by the models
    real(dl), parameter :: k_cold_clustering = 3._dl

    type HM_cosmology
        ! Cosmological parameters, tables that do not depend on redshift, and linear power tables for one redshift
        real(dl) :: om_m, om_b, om_v, w, wa, ns, h, Tcmb
        real(dl) :: rho_m ! z = 0 matter density, in M_sun/Mpc^3 with h factors included
        real(dl) :: m(n_mass), rr(n_mass) ! halo masses, and comoving radius with that mass at the mean density
        ! Scale-independent growth g(a), with g(a) = a at early times, and int_0^a g(a)/a da
        real(dl), dimension(n_growth) :: a_growth, growth, acc_growth
        real(dl) :: log_k_plin(nk_plin), log_r_sigma(n_sigma), k_sigma(nk_sigma)
        real(dl) :: sigma_kernel(nk_sigma) ! top-hat window squared at k*R = k_sigma*rmin_sigma
        logical :: wiggle_once ! extract the BAO wiggle once, at z=0
        logical :: wiggle_each_z ! extract the BAO wiggle separately at each redshift
        real(dl) :: log_k_wiggle(nk_wiggle), pk_wiggle(nk_wiggle)
        ! Results for one redshift. The power spectra are k^3 P(k)/(2 pi^2), scaled to z=0 using the growth factor
        integer :: plin_iz = 0 ! redshift index (0 if none)
        real(dl) :: f_nu ! Fraction of matter in unclustered neutrinos
        real(dl) :: grow_z ! growth factor relative to z=0
        real(dl) :: log_plin(nk_plin, 2) ! log of total and cold matter power at log_k_plin
        real(dl) :: plin_sigma(nk_sigma, 2) ! total and cold matter power at k_sigma
        integer :: sigma_type ! which power is used for the halo mass function
        real(dl) :: log_sigma(n_sigma)
    end type HM_cosmology

    type HM_tables
        ! Halo model for one redshift
        integer :: imead ! HMcode variant (see HMcode)
        real(dl) :: z
        real(dl) :: sig8 ! sigma_8(z), for all matter for HMcode 2015 and 2016, and cold matter for later versions
        real(dl) :: sigv, sigv100, neff
        real(dl) :: delta_c, Delta_v, dolag ! linear collapse density, virialised overdensity, concentration factor
        real(dl) :: As, eta, kstar, fdamp, kdamp, alpha ! parameters of the HMcode variant
        ! For each halo mass: peak height, collapse redshift, concentration, scale radius, quantities for its profile
        real(dl), dimension(n_mass) :: nu, zc, c, rs, nfw_norm, nfw_moment2, nu_eta
        ! Weight in the 1-halo sum, and the fraction of the mass that has the halo profile
        real(dl), dimension(n_mass) :: p1h_quad_weight, mass_fraction
        real(dl) :: f_star ! fraction of the mass in stars, at the centre of each halo
        integer :: n_p1h ! number of masses with non-negligible weight in the 1-halo sum
    end type HM_tables

    contains

    function THalofit_PythonClass()
    character(len=:), allocatable :: THalofit_PythonClass

    THalofit_PythonClass = 'Halofit'

    end function THalofit_PythonClass

    subroutine THalofit_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(THalofit), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine THalofit_SelfPointer

    subroutine THalofit_ReadParams(this, Ini)
    use IniObjects
    class(THalofit) :: this
    class(TIniFile), intent(in) :: Ini

    this%halofit_version = Ini%Read_Int('halofit_version', halofit_default)
    if (this%halofit_version == halofit_mead2015 .or. this%halofit_version == halofit_mead2016) then
        this%HMcode_A_baryon = Ini%Read_Double('HMcode_A_baryon', 3.13_dl)
        this%HMcode_eta_baryon = Ini%Read_Double('HMcode_eta_baryon', 0.603_dl)
    else if (this%halofit_version == halofit_mead2020_feedback) then
        this%HMcode_logT_AGN = Ini%Read_Double('HMcode_logT_AGN', 7.8_dl)
    end if
    this%HMcode_wiggle_max_fnu = Ini%Read_Double('HMcode_wiggle_max_fnu', this%HMcode_wiggle_max_fnu)

    end subroutine THalofit_ReadParams

    logical function THalofit_HasBaryonicFeedback(this)
    ! Whether the model includes suppression of small-scale power by baryonic feedback
    class(THalofit), intent(in) :: this
    type(THalofit) :: default_model

    select case (this%halofit_version)
    case (halofit_mead2020_feedback)
        THalofit_HasBaryonicFeedback = .true.
    case (halofit_mead2015, halofit_mead2016)
        THalofit_HasBaryonicFeedback = abs(this%HMcode_A_baryon - default_model%HMcode_A_baryon) > 1e-12_dl &
            .or. abs(this%HMcode_eta_baryon - default_model%HMcode_eta_baryon) > 1e-12_dl
    case default
        THalofit_HasBaryonicFeedback = .false.
    end select

    end function THalofit_HasBaryonicFeedback

    subroutine THalofit_GetRatiosWithAndWithoutFeedback(this, State, CAMB_Pk, ratio)
    ! Set ratio to the model's non-linear ratios, and CAMB_Pk%nonlin_ratio to those without baryonic feedback
    !$ use omp_lib, only: omp_set_num_threads
    class(THalofit) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    real(dl), allocatable, intent(out) :: ratio(:, :)
    type(THalofit) :: dark_matter_model
    real(dl), allocatable :: dark_matter_ratio(:, :)

    if (this%halofit_version == halofit_mead2020_feedback) then
        ! The feedback is a response relative to HMcode 2020, so both are calculated together
        !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)
        allocate(dark_matter_ratio, mold=CAMB_Pk%nonlin_ratio)
        select type (State)
        class is (CAMBdata)
            call this%HMcode(State, CAMB_Pk, dark_matter_ratio)
        end select
        if (global_error_flag /= 0) return
        ratio = CAMB_Pk%nonlin_ratio
        CAMB_Pk%nonlin_ratio = dark_matter_ratio
    else
        call this%GetNonLinRatios(State, CAMB_Pk)
        if (global_error_flag /= 0) return
        ratio = CAMB_Pk%nonlin_ratio
        if (this%HasBaryonicFeedback()) then
            ! HMcode 2015/2016: the same model with the default (no feedback) halo parameters
            dark_matter_model%Min_kh_nonlinear = this%Min_kh_nonlinear
            dark_matter_model%HMcode_wiggle_max_fnu = this%HMcode_wiggle_max_fnu
            dark_matter_model%halofit_version = this%halofit_version
            call dark_matter_model%GetNonLinRatios(State, CAMB_Pk)
        end if
    end if

    end subroutine THalofit_GetRatiosWithAndWithoutFeedback

    subroutine THalofit_GetNonLinRatios(this, State, CAMB_Pk)
    ! Fill the CAMB_Pk%nonlin_scaling array with sqrt(non-linear power/linear power)
    ! for each redshift and wavenumber
    ! This implementation uses Halofit
    !$ use omp_lib, only: omp_set_num_threads
    class(THalofit) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk
    integer itf
    real(dl) a, plin, pq, ph, pnl, rk
    real(dl) sig, rknl, rneff, rncur, d1, d2
    real(dl) diff, xlogr1, xlogr2, xlogr, step, last_step, rmid, h2
    real(dl) w_eff, wa_eff, omm0, zstar, E2
    real(dl), allocatable :: pk_fac(:)
    type(THalofit_zparams) :: hf
    integer i, index_cache
    logical found_nonlinear_scale

    !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)

    select type (State)
    class is (CAMBdata)
        associate(Params => State%CP)

            if (this%halofit_version == halofit_mead2016 .or. &
                this%halofit_version == halofit_halomodel .or. &
                this%halofit_version == halofit_mead2015 .or. &
                this%halofit_version == halofit_mead2020 .or. &
                this%halofit_version == halofit_mead2020_feedback) then
                call this%HMcode(State, CAMB_Pk)
            else

                !!BR09 putting neutrinos into the matter as well, not sure if this is correct, but at least one
                !!will get a consistent omk.
                h2 = (Params%H0/100)**2
                omm0 = (Params%omch2 + Params%ombh2 + Params%omnuh2)/h2

                CAMB_Pk%nonlin_ratio = 1

                call Params%DarkEnergy%Effective_w_wa(w_eff, wa_eff)
                if (this%halofit_version == halofit_casarini) then
                    zstar = State%ThermoData%z_star
                    if (zstar <= 0) zstar = State%get_zstar() ! not calculated if only transfers are wanted
                    if (global_error_flag /= 0) return
                end if

                ! Each redshift is independent; hf and pk_fac hold all the per-redshift state
                !$OMP PARALLEL DO IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), SCHEDULE(DYNAMIC) &
                !$OMP PRIVATE(itf, hf, pk_fac, a, i, rk, plin, pnl, pq, ph, index_cache), &
                !$OMP PRIVATE(sig, rknl, rneff, rncur, d1, d2, diff, xlogr1, xlogr2, xlogr, step, last_step), &
                !$OMP PRIVATE(rmid, found_nonlinear_scale, E2)
                do itf = 1, CAMB_Pk%num_z
                    if (global_error_flag /= 0) cycle
                    if (.not. allocated(pk_fac)) allocate(pk_fac(nint_wint))

                    call GetColdMatter(State, itf, hf%fnu)
                    hf%w_hf = w_eff
                    hf%wa_hf = wa_eff
                    if (this%halofit_version == halofit_casarini) then
                        ! calculate equivalent w-constant models (w_hf,0) for w_lam+wa_ppf(1-a) models
                        ! [Casarini+ (2009,2016)].
                        call PKequal(State, CAMB_Pk%redshifts(itf), zstar, w_eff, wa_eff, hf%w_hf, hf%wa_hf)
                        if (global_error_flag /= 0) cycle
                    end if

                    ! calculate nonlinear wavenumber (rknl), effective spectral index (rneff) and
                    ! curvature (rncur) of the power spectrum at the desired redshift, using method
                    ! described in Smith et al (2002).
                    a = 1/real(1 + CAMB_Pk%redshifts(itf), dl)
                    hf%om_v = State%Omega_de*X_de(a, hf%w_hf, hf%wa_hf)
                    hf%om_m = omm0/a**3
                    E2 = hf%om_m + hf%om_v + (1 - omm0 - State%Omega_de)/a**2
                    hf%om_m = hf%om_m/E2
                    hf%om_v = hf%om_v/E2
                    hf%acur = a
                    call wint_pk_table(CAMB_Pk, itf, pk_fac)

                    ! Solve sigma(R)=1 for the Gaussian filter scale R. wint already returns
                    ! d1 = dln sigma^2/dln R, so Newton's method on log10(sigma^2)=0 needs no extra
                    ! derivative (a log-derivative is the same in any base). The step is safeguarded
                    ! by the bracket [xlogr1,xlogr2] in log10(R), in which sigma crosses one.
                    xlogr1 = -2.0
                    xlogr2 = 3.5
                    xlogr = (xlogr1 + xlogr2)/2
                    step = xlogr2 - xlogr1
                    found_nonlinear_scale = .true.
                    do
                        rmid = 10**xlogr
                        call wint(pk_fac, rmid, sig, d1, d2)
                        diff = sig - 1.0
                        ! Stop once sigma=1 to tolerance, or if the bracket cannot be narrowed further
                        if (abs(diff) <= tol_r_nl .or. xlogr2 - xlogr1 < 1e-10) exit
                        if (diff > 0) then
                            xlogr1 = xlogr ! sigma>1, so the non-linear scale is at larger R
                        else
                            xlogr2 = xlogr
                        end if
                        if (xlogr2 < -1.9999) then
                            ! is still linear, exit
                            found_nonlinear_scale = .false.
                            exit
                        else if (xlogr1 > 3.4999) then
                            ! Totally crazy non-linear
                            call GlobalError('Error in halofit (xlogr1>3.4999)', error_nonlinear)
                            found_nonlinear_scale = .false.
                            exit
                        end if
                        ! Newton step, bisecting instead if it leaves the bracket or does not at
                        ! least halve the step size (which guarantees the bracket collapses)
                        last_step = step
                        step = -2*log10(sig)/d1
                        if (xlogr + step <= xlogr1 .or. xlogr + step >= xlogr2 .or. &
                            abs(step) > abs(last_step)/2) step = (xlogr1 + xlogr2)/2 - xlogr
                        xlogr = xlogr + step
                    end do

                    if (.not. found_nonlinear_scale) cycle
                    rknl = 1./rmid
                    rneff = -3 - d1
                    rncur = -d2

                    ! now calculate power spectra for a logarithmic range of wavenumbers (rk)

                    index_cache = 1
                    do i = 1, CAMB_Pk%num_k
                        rk = exp(CAMB_Pk%log_kh(i))

                        if (rk > this%Min_kh_nonlinear) then

                            ! linear power spectrum !! Remember => plin = k^3 * P(k) * constant
                            ! constant = 4*pi*V/(2*pi)^3

                            plin = MatterPowerData_k(CAMB_Pk, rk, itf, index_cache)*(rk**3/(2*const_pi**2))

                            ! calculate nonlinear power according to halofit: pnl = pq + ph,
                            ! where pq represents the quasi-linear (halo-halo) power and
                            ! where ph is represents the self-correlation halo term.

                            call this%halofit(hf, rk, rneff, rncur, rknl, plin, pnl, pq, ph) ! halo fitting formula
                            CAMB_Pk%nonlin_ratio(i, itf) = sqrt(pnl/plin)

                        end if

                    end do
                end do
                !$OMP END PARALLEL DO

            end if
        end associate
    end select

    end subroutine THalofit_GetNonLinRatios

    ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    subroutine halofit(this, hf, rk, rn, rncur, rknl, plin, pnl, pq, ph)
    class(THalofit) :: this
    type(THalofit_zparams), intent(in) :: hf
    real(dl) gam, a, b, c, xmu, xnu, alpha, beta, f1, f2, f3
    real(dl) rk, rn, plin, pnl, pq, ph, plinaa
    real(dl) rknl, y, rncur
    real(dl) f1a, f2a, f3a, f1b, f2b, f3b, frac
    real(dl) extragam, peacock_fudge

    if (this%halofit_version == halofit_original .or. this%halofit_version == halofit_bird &
        .or. this%halofit_version == halofit_peacock) then
        ! halo model nonlinear fitting formula as described in
        ! Appendix C of Smith et al. (2002)
        ! SPB11: Standard halofit underestimates the power on the smallest scales by a
        ! factor of two. Add an extra correction from the simulations in Bird, Viel,
        ! Haehnelt 2011 which partially accounts for this.
        if (this%halofit_version == halofit_bird) then
            extragam = 0.3159 - 0.0765*rn - 0.8350*rncur
            gam = extragam + 0.86485 + 0.2989*rn + 0.1631*rncur
        else
            gam = 0.86485 + 0.2989*rn + 0.1631*rncur
        end if
        a = 1.4861 + 1.83693*rn + 1.67618*rn*rn + 0.7940*rn*rn*rn + &
            0.1670756*rn*rn*rn*rn - 0.620695*rncur
        a = 10**a
        b = 10**(0.9463 + 0.9466*rn + 0.3084*rn*rn - 0.940*rncur)
        c = 10**(-0.2807 + 0.6669*rn + 0.3214*rn*rn - 0.0793*rncur)
        xmu = 10**(-3.54419 + 0.19086*rn)
        xnu = 10**(0.95897 + 1.2857*rn)
        alpha = 1.38848 + 0.3701*rn - 0.1452*rn*rn
        beta = 0.8291 + 0.9854*rn + 0.3400*rn**2 + hf%fnu*(-6.4868 + 1.4373*rn**2)
    else if (this%halofit_version == halofit_takahashi .or. this%halofit_version == halofit_casarini) then
        ! RT12 Oct: the halofit in Smith+ 2003 predicts a smaller power
        ! than latest N-body simulations at small scales.
        ! Update the following fitting parameters of gam,a,b,c,xmu,xnu,
        ! alpha & beta from the simulations in Takahashi+ 2012.
        ! The improved halofit accurately provide the power spectra for WMAP
        ! cosmological models with constant w.
        ! LC16 Jun: Casarini+ 2009,2016 extended constant w prediction for w(a).
        gam = 0.1971 - 0.0843*rn + 0.8460*rncur
        a = 1.5222 + 2.8553*rn + 2.3706*rn*rn + 0.9903*rn*rn*rn + &
            0.2250*rn*rn*rn*rn - 0.6038*rncur + 0.1749*hf%om_v*(1. + hf%w_hf + hf%wa_hf*(1 - hf%acur))
        a = 10**a
        b = 10**(-0.5642 + 0.5864*rn + 0.5716*rn*rn - 1.5474*rncur + &
            0.2279*hf%om_v*(1. + hf%w_hf + hf%wa_hf*(1 - hf%acur)))
        c = 10**(0.3698 + 2.0404*rn + 0.8161*rn*rn + 0.5869*rncur)
        xmu = 0.
        xnu = 10**(5.2105 + 3.6902*rn)
        alpha = abs(6.0835 + 1.3373*rn - 0.1959*rn*rn - 5.5274*rncur)
        beta = 2.0379 - 0.7354*rn + 0.3157*rn**2 + 1.2490*rn**3 + &
            0.3980*rn**4 - 0.1682*rncur + hf%fnu*(1.081 + 0.395*rn**2)
    else
        call MpiStop('Unknown halofit_version')
    end if

    if (abs(1 - hf%om_m) > 0.01) then ! omega evolution
        f1a = hf%om_m**(-0.0732)
        f2a = hf%om_m**(-0.1423)
        f3a = hf%om_m**(0.0725)
        f1b = hf%om_m**(-0.0307)
        f2b = hf%om_m**(-0.0585)
        f3b = hf%om_m**(0.0743)
        frac = hf%om_v/(1. - hf%om_m)
        f1 = frac*f1b + (1 - frac)*f1a
        f2 = frac*f2b + (1 - frac)*f2a
        f3 = frac*f3b + (1 - frac)*f3a
    else
        f1 = 1.0
        f2 = 1.
        f3 = 1.
    end if

    y = (rk/rknl)

    ph = a*y**(f1*3)/(1 + b*y**(f2) + (f3*c*y)**(3 - gam))
    ph = ph/(1 + xmu*y**(-1) + xnu*y**(-2))*(1 + hf%fnu*0.977)
    plinaa = plin*(1 + hf%fnu*47.48*rk**2/(1 + 1.5*rk**2))
    pq = plin*(1 + plinaa)**beta/(1 + plinaa*alpha)*exp(-y/4.0 - y**2/8.0)

    pnl = pq + ph

    if (this%halofit_version == halofit_peacock) then
        ! From http://www.roe.ac.uk/~jap/haloes/
        ! (P-P_linear) -> (P-P_linear) * (1+2y^2)/(1+y^2), where y = k/10 h Mpc^(-1).
        peacock_fudge = rk/10
        pnl = plin + (pnl - plin)*(1 + 2*peacock_fudge**2)/(1 + peacock_fudge**2)
    end if

    end subroutine halofit

    ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    ! The subroutine wint, finds the effective spectral quantities
    ! rknl, rneff & rncur. This it does by calculating the radius of
    ! the Gaussian filter at which the variance is unity = rknl.
    ! rneff is defined as the first derivative of the variance, calculated
    ! at the nonlinear wavenumber and similarly the rncur is the second
    ! derivative at the nonlinear wavenumber.

    subroutine wint_pk_table(CAMB_Pk, itf, fac)
    ! Tabulates the part of the wint integrand that does not depend on the filter scale r,
    ! so that the search for r_nl does not repeat the (expensive) power spectrum look-ups.
    ! With k=1/t-1 the measure dk/dt = (1+k)^2, so k^3 dk/(k dt^2) is k^2 (1+k)^2
    type(MatterPowerData) :: CAMB_Pk
    integer, intent(in) :: itf
    real(dl), intent(out) :: fac(nint_wint)
    real(dl) rk, anorm
    integer i, index_cache

    index_cache = 1
    anorm = 1/(2*const_pi**2)
    do i = 1, nint_wint
        rk = wint_k(i)
        fac(i) = MatterPowerData_k(CAMB_Pk, rk, itf, index_cache)*(anorm*(rk*(1 + rk))**2)
    end do

    end subroutine wint_pk_table

    subroutine wint(fac, r, sig, d1, d2)
    ! sigma(r) for a Gaussian filter, with d1 = dln sigma^2/dln r and d2 = d2ln sigma^2/dln r^2
    real(dl), intent(in) :: fac(nint_wint)
    real(dl), intent(in) :: r
    real(dl), intent(out) :: sig, d1, d2
    real(dl) sum1, sum2, sum3, x2, w1
    integer i

    sum1 = 0.d0
    sum2 = 0.d0
    sum3 = 0.d0
    !$OMP SIMD REDUCTION(+:sum1, sum2, sum3), PRIVATE(x2, w1)
    do i = 1, nint_wint
        x2 = (wint_k(i)*r)**2
        w1 = exp(-x2)*fac(i)
        sum1 = sum1 + w1
        sum2 = sum2 + x2*w1
        sum3 = sum3 + x2*(1 - x2)*w1
    end do
    sig = sqrt(sum1/nint_wint)
    d1 = -2*sum2/sum1
    d2 = -d1*d1 - 4*sum3/sum1

    end subroutine wint


    !!AM Below is for HMcode
    subroutine HMcode(this, State, CAMB_Pk, dark_matter_ratio)
    !!AM - A CAMB derived type that I need
    class(THalofit) :: this
    class(CAMBdata) :: State
    type(MatterPowerData) :: CAMB_Pk
    ! For the 2020 feedback model, also return the ratios of HMcode 2020 without feedback
    real(dl), intent(out), optional :: dark_matter_ratio(:, :)
    integer :: j
    integer, allocatable :: imead_pass(:)
    type(HM_cosmology) :: cosi, cosm

    ! HMcode developed by Alexander Mead (alexander.j.mead@googlemail.com)
    ! Please contact me if you have any questions whatsoever
    ! If you use this in your work please cite the original paper: http://arxiv.org/abs/1505.07833
    ! If you use the extensions (w(a) and massive neutrinos) then please cite: http://arxiv.org/abs/1602.02154
    ! Also consider citing the source code at ASCL: http://ascl.net/1508.001

    ! Use imead to switch between the standard and accurate halo-model calculation
    ! 0 - Standard (this is just a vanilla halo model calculation with no accuracy tweaks)
    ! 1 - Accurate from Mead et al. (2016; arXiv 1602.02154)
    ! 2 - Accurate from Mead et al. (2015; arXiv 1505.07833)
    ! 3 - Accurate from Mead et al. (2020; arXiv 2009.01858)
    ! 4 - Denominator for feedback reaction model from Mead et al. (2020; arXiv 2009.01858)
    ! 5 - Numerator for feedback reaction from Mead et al. (2020; arXiv 2009.01858)
    select case (this%halofit_version)
    case (halofit_halomodel)
        imead_pass = [0]
    case (halofit_mead2016)
        imead_pass = [1]
    case (halofit_mead2015)
        imead_pass = [2]
    case (halofit_mead2020)
        imead_pass = [3]
    case (halofit_mead2020_feedback)
        ! The 2020 feedback model is a response: HMcode 2020, then the denominator and numerator
        imead_pass = [3, 4, 5]
    end select

    call init_HM_cosmology(this, State, cosi)

    if (cosi%wiggle_once) then
        ! Extract the BAO wiggle from the available spectrum nearest z=0. The
        ! wiggle is stored at z=0 and scaled to each redshift in p_dewiggle.
        call fill_linear_power(minloc(abs(CAMB_Pk%redshifts), dim=1), cosi, State, CAMB_Pk)
        if (global_error_flag /= 0) return
        call init_wiggle(cosi)
    end if

    !$OMP PARALLEL IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), PRIVATE(cosm, j)
    cosm = cosi
    !$OMP DO SCHEDULE(DYNAMIC)
    do j = 1, CAMB_Pk%num_z
        if (global_error_flag == 0) call HMcode_redshift(this, State, CAMB_Pk, j, imead_pass, cosm, dark_matter_ratio)
    end do
    !$OMP END DO
    !$OMP END PARALLEL

    end subroutine HMcode

    subroutine HMcode_redshift(this, State, CAMB_Pk, j, imead_pass, cosm, dark_matter_ratio)
    ! Everything HMcode does for one redshift, using cosm as working space
    class(THalofit) :: this
    class(CAMBdata) :: State
    type(MatterPowerData) :: CAMB_Pk
    integer, intent(in) :: j, imead_pass(:)
    type(HM_cosmology) :: cosm
    real(dl), intent(inout), optional :: dark_matter_ratio(:, :)
    type(HM_tables) :: lut
    real(dl), dimension(CAMB_Pk%num_k) :: plin, pfull, p_den, one_halo
    integer :: i, ii

    ! The linear power is needed at each z mainly because of scale-dependent growth with neutrinos
    call fill_linear_power(j, cosm, State, CAMB_Pk)
    if (global_error_flag /= 0) return
    if (cosm%wiggle_each_z) call init_wiggle(cosm)

    ! Not interpolated from the tables of cosm, so that the ratio is relative to exactly the linear power used
    plin = exp(CAMB_Pk%matpower(:, j) + 3*CAMB_Pk%log_kh)/(2*const_pi**2)

    ! imead = 3,4,5 share everything except the parameters set by set_HMcode_version
    call fill_halo_tables(imead_pass(1), CAMB_Pk%redshifts(j), lut, cosm)
    do ii = 1, size(imead_pass)
        call set_HMcode_version(this, imead_pass(ii), lut, cosm)
        if (FeedbackLevel > 1 .and. j == 1) call write_parameters(lut)

        call one_halo_sums(CAMB_Pk%log_kh, lut, one_halo)
        do i = 1, CAMB_Pk%num_k
            pfull(i) = halomod(CAMB_Pk%log_kh(i), plin(i), one_halo(i), lut, cosm)
        end do

        select case (lut%imead)
        case (4)
            p_den = pfull
        case (5)
            ! Non-linear correction from the feedback response of HMcode 2020
            CAMB_Pk%nonlin_ratio(:, j) = CAMB_Pk%nonlin_ratio(:, j)*sqrt(pfull/p_den)
        case default
            CAMB_Pk%nonlin_ratio(:, j) = sqrt(pfull/plin)
            if (present(dark_matter_ratio)) dark_matter_ratio(:, j) = CAMB_Pk%nonlin_ratio(:, j)
        end select
    end do

    end subroutine HMcode_redshift

    subroutine init_HM_cosmology(this, State, cosm)
    ! Set the internal HMcode cosmological parameters, and tables that do not depend on redshift
    class(THalofit) :: this
    class(CAMBdata) :: State
    type(HM_cosmology) :: cosm
    real(dl) h2
    logical use_wiggle
    integer i

    associate(CP => State%CP)
        h2 = (CP%H0/100)**2
        cosm%om_m = (CP%omch2 + CP%ombh2 + CP%omnuh2)/h2
        cosm%om_b = CP%ombh2/h2
        cosm%om_v = State%Omega_de
        call CP%DarkEnergy%Effective_w_wa(cosm%w, cosm%wa)
        cosm%h = CP%H0/100
        cosm%Tcmb = CP%TCMB
        cosm%ns = CP%InitPower%Effective_ns()
        ! The de-wiggled spectrum is only used by the 2020 versions. The wiggle is stored at z=0 and
        ! scaled to other redshifts by the scale-independent growth factor, so it only needs extracting
        ! once when growth is nearly scale-independent (small neutrino fraction) and the dark energy
        ! model does not itself introduce scale-dependent growth. Otherwise re-extract it at each redshift.
        use_wiggle = this%halofit_version == halofit_mead2020 .or. this%halofit_version == halofit_mead2020_feedback
        cosm%wiggle_once = use_wiggle .and. &
            CP%omnuh2/h2/cosm%om_m < this%HMcode_wiggle_max_fnu .and. &
            CP%DarkEnergy%assume_scale_indep_lowz_growth()
        cosm%wiggle_each_z = use_wiggle .and. .not. cosm%wiggle_once
    end associate

    cosm%sigma_type = merge(all_matter, cold_matter, this%halofit_version == halofit_mead2015)
    cosm%rho_m = 2.775e11_dl*cosm%om_m
    cosm%m = exp(equal_spaced(log(mass_min), log(mass_max), n_mass))
    cosm%rr = (3*cosm%m/(4*const_pi*cosm%rho_m))**(1/3._dl)
    cosm%log_k_plin = equal_spaced(log(kmin_plin), log(kmax_plin), nk_plin)
    cosm%log_k_wiggle = equal_spaced(log(kmin_wiggle), log(kmax_wiggle), nk_wiggle)
    cosm%log_r_sigma = equal_spaced(log(rmin_sigma), log(rmax_sigma), n_sigma)
    do i = 1, nk_sigma
        cosm%k_sigma(i) = kmin_sigma*exp((i - 1)*dlnk_sigma)
        cosm%sigma_kernel(i) = wk_tophat(cosm%k_sigma(i)*rmin_sigma)**2
    end do
    call solve_growth_ODE(cosm)

    end subroutine init_HM_cosmology

    subroutine fill_linear_power(iz, cosm, State, CAMB_Pk)
    ! Fill tables of the linear power spectrum and sigma(R) at redshift index iz, and set the matter fractions
    ! that depend on which massive species are clustered at this redshift
    !
    ! sigma^2(R) = int dln k Delta^2(k) W^2(kR) is summed over a uniform grid in ln k whose step is that of the
    ! table in ln R divided by nk_per_r_sigma. Then ln k + ln R is on one uniform grid for every R in the table,
    ! so W^2 is a single kernel, computed once, and each sigma(R) is a dot product of a section of it with
    ! Delta^2. This is converged to about 1e-5 for R < 50 Mpc/h (1e-3 for 400), and much faster than integrating for each R.
    class(CAMBdata) :: State
    type(MatterPowerData), intent(in) :: CAMB_Pk
    integer, intent(in) :: iz
    type(HM_cosmology) :: cosm
    real(dl) :: log_norm, log_ratio(nk_plin), dlnk, sigma2
    integer :: i, j, nk, itype, index_cache

    ! The table for this redshift is already there (e.g. filled to extract the BAO wiggle)
    if (cosm%plin_iz == iz) return

    cosm%grow_z = growth_factor(CAMB_Pk%redshifts(iz), cosm)
    index_cache = 1
    log_norm = -log(2*const_pi**2*cosm%grow_z**2)
    do i = 1, nk_plin
        cosm%log_plin(i, all_matter) = MatterPowerData_logk(CAMB_Pk, cosm%log_k_plin(i), iz, index_cache) &
            + 3*cosm%log_k_plin(i) + log_norm
        if (global_error_flag /= 0) return
    end do
    call GetColdMatter(State, iz, cosm%f_nu, cosm%log_k_plin, log_ratio)
    cosm%log_plin(:, cold_matter) = cosm%log_plin(:, all_matter) + 2*log_ratio
    ! The last two points are used for extrapolation. Limit the slope, which can only be large from numerical errors if
    ! there is almost no power (as for warm dark matter), so that integrals converge.
    dlnk = cosm%log_k_plin(nk_plin) - cosm%log_k_plin(nk_plin - 1)
    cosm%log_plin(nk_plin, :) = min(cosm%log_plin(nk_plin, :), cosm%log_plin(nk_plin - 1, :) + dlnk)

    do itype = all_matter, cold_matter
        do i = 1, nk_sigma
            cosm%plin_sigma(i, itype) = find_log_pk(log(kmin_sigma) + (i - 1)*dlnk_sigma, itype, cosm)
        end do
        cosm%plin_sigma(:, itype) = exp(cosm%plin_sigma(:, itype))
    end do
    do i = 1, n_sigma
        nk = nk_sigma - (i - 1)*nk_per_r_sigma
        sigma2 = 0
        !$OMP SIMD REDUCTION(+:sigma2)
        do j = 1, nk
            sigma2 = sigma2 + cosm%plin_sigma(j, cosm%sigma_type)*cosm%sigma_kernel(nk_sigma - nk + j)
        end do
        cosm%log_sigma(i) = log(dlnk_sigma*sigma2)/2
    end do
    cosm%plin_iz = iz

    end subroutine fill_linear_power

    subroutine GetColdMatter(State, itf, f_unclustered, log_kh, log_ratio)
    ! Get the fraction of the matter that does not cluster on halo scales, and the log of the ratio of the cold to
    ! total linear transfer functions, at transfer redshift itf. Both are from the calculated transfer functions,
    ! so are valid for any combination of massive neutrinos, sterile neutrinos and warm dark matter.
    !
    ! With delta_tot = (1 - d) delta_cold, where delta_cold is what the total would be if everything except the baryons
    ! followed the CDM, d(k) is the fraction of the matter that is not clustered. It goes from zero on large scales to the
    ! total fraction in massive species when they are free streaming. Standard neutrinos are nearly all unclustered at
    ! k_cold_clustering. Species that are still clustered there are treated as cold matter, by keeping d fixed at larger
    ! k. The result is continuous in the masses, and heavy species are equivalent to CDM.
    ! (the CDM perturbation is evolved, as that of test particles, even if there is no CDM)
    ! If the transfer functions do not reach k_cold_clustering, d is extrapolated using that perturbations of species with
    ! free-streaming wavenumber k_fs are about 1/(1 + k/k_fs)^2 of the CDM, so (1 - d/f_nu)^(-1/2) is linear in k.
    class(CAMBdata), intent(in) :: State
    integer, intent(in) :: itf
    real(dl), intent(out) :: f_unclustered
    real(dl), intent(in), optional :: log_kh(:) ! must be increasing
    real(dl), intent(out), optional :: log_ratio(:)
    real(dl), allocatable :: log_k(:), d(:)
    real(dl) :: f_nu, f_b, ommh2, delta_cold, x, x_half
    integer :: i, ix

    f_unclustered = 0
    if (present(log_ratio)) log_ratio = 0
    associate(CP => State%CP, nk => State%MT%num_q_trans, T => State%MT%TransferData)
        if (CP%omnuh2 == 0 .or. CP%Num_Nu_massive == 0) return
        ommh2 = CP%omch2 + CP%ombh2 + CP%omnuh2
        f_nu = CP%omnuh2/ommh2
        f_b = CP%ombh2/ommh2
        allocate(log_k(nk), d(nk))
        do i = 1, nk
            log_k(i) = log(real(T(Transfer_kh, i, itf), dl))
            delta_cold = f_b*T(Transfer_b, i, itf) + (1 - f_b)*T(Transfer_cdm, i, itf)
            d(i) = 1 - T(Transfer_tot, i, itf)/delta_cold
            d(i) = min(max(d(i), 0._dl), f_nu)
        end do
        if (log_k(nk) < log(k_cold_clustering)) then
            ! use the slope over the last factor of two in k
            ix = 1
            x_half = 1/sqrt(max(1 - interp_d(log_k(nk) - log(2._dl))/f_nu, 1e-8_dl))
            x = 1/sqrt(max(1 - d(nk)/f_nu, 1e-8_dl))
            x = x + 2*max(x - x_half, 0._dl)*(k_cold_clustering/exp(log_k(nk)) - 1)
            log_k = [log_k, log(k_cold_clustering)]
            d = [d, f_nu*(1 - 1/x**2)]
        end if
    end associate

    ix = 1
    f_unclustered = interp_d(log(k_cold_clustering))
    if (present(log_ratio)) then
        ix = 1
        do i = 1, size(log_kh)
            log_ratio(i) = -log(1 - min(interp_d(log_kh(i)), f_unclustered))
        end do
    end if

    contains

    real(dl) function interp_d(x)
    ! Linear interpolation, constant outside the calculated range. Starts from ix, for calls with increasing x.
    real(dl), intent(in) :: x

    if (x <= log_k(1)) then
        interp_d = d(1)
    else if (x >= log_k(size(d))) then
        interp_d = d(size(d))
    else
        do while (log_k(ix + 1) < x)
            ix = ix + 1
        end do
        interp_d = d(ix) + (x - log_k(ix))/(log_k(ix + 1) - log_k(ix))*(d(ix + 1) - d(ix))
    end if

    end function interp_d

    end subroutine GetColdMatter

    subroutine fill_halo_tables(imead, z, lut, cosm)
    ! Fill the quantities for the halo model at redshift z that do not depend on the
    ! halo concentration amplitude and other parameters (see set_HMcode_version)
    integer, intent(in) :: imead
    real(dl), intent(in) :: z
    type(HM_cosmology), intent(in) :: cosm
    type(HM_tables) :: lut
    real(dl), dimension(n_mass) :: lnr
    real(dl), parameter :: log_f_Bullock = log(0.01_dl)/3
    real(dl) :: sigma2, dsigma2, rnl, g, a
    integer :: i

    lut%imead = imead
    lut%z = z

    lut%sigv = cosm%grow_z*sqrt(dlnk_sigma*sum(cosm%plin_sigma(:, all_matter)/cosm%k_sigma**2)/3)
    if (imead == 1) then
        call tophat_variance(100._dl, cosm%plin_sigma(:, all_matter)/cosm%k_sigma**2, cosm, sigma2, dsigma2)
        lut%sigv100 = cosm%grow_z*sqrt(sigma2/3)
    end if
    i = merge(all_matter, cold_matter, imead == 1 .or. imead == 2)
    call tophat_variance(8._dl, cosm%plin_sigma(:, i), cosm, sigma2, dsigma2)
    lut%sig8 = cosm%grow_z*sqrt(sigma2)

    call get_collapse(lut, cosm)

    lnr = log(cosm%rr)
    do i = 1, n_mass
        lut%nu(i) = lut%delta_c/(cosm%grow_z*sigma_z0(lnr(i), cosm))
        ! Collapse redshift according to the Bullock (2001) prescription, by inverting the growth table
        g = lut%delta_c/sigma_z0(lnr(i) + log_f_Bullock, cosm)
        if (g > cosm%grow_z) then
            ! halo forms in the future, in this case set formation redshift to current redshift
            lut%zc(i) = z
        else
            g = g*cosm%growth(n_growth)
            a = interp_cubic(g, cosm%growth, cosm%a_growth, table_interval(g, cosm%growth))
            lut%zc(i) = 1/a - 1
        end if
    end do

    ! Fold the trapezium-rule intervals into per-node weights once per redshift.
    associate(nu => lut%nu, w => lut%p1h_quad_weight)
        do i = 1, n_mass
            w(i) = gst(nu(i))*cosm%m(i)*(nu(min(i + 1, n_mass)) - nu(max(i - 1, 1)))/(2*cosm%rho_m)
        end do
        ! The mass function falls exponentially at high mass
        lut%n_p1h = n_mass
        do while (lut%n_p1h > 1 .and. w(lut%n_p1h) <= 1e-20_dl*maxval(w))
            lut%n_p1h = lut%n_p1h - 1
        end do

        ! Non-linear radius, defined by nu(rnl)=1
        if (nu(1) > 1) then
            ! This catches some very strange values that appear for odd cosmological models
            ! This is a terrible fudge, but I cannot think of a better solution
            rnl = cosm%rr(1)
        else
            rnl = exp(interp_cubic(0._dl, log(nu), lnr, table_interval(1._dl, nu)))
        end if
    end associate

    ! Effective spectral index at the collapse scale
    call tophat_variance(rnl, cosm%plin_sigma(:, cosm%sigma_type), cosm, sigma2, dsigma2)
    lut%neff = -3 - dsigma2/sigma2
    ! For some bizarre cosmological models r_nl is very small, so almost no collapse has occurred
    ! In this case the n_eff calculation goes mad and needs to be fixed using this fudge.
    lut%neff = min(cosm%ns, max(cosm%ns - 4, lut%neff))

    ! Dolag (2004) correction to the halo concentrations for dark energy, using the growth
    ! relative to that of a flat LCDM model with the same Omega_m
    lut%dolag = 1
    if (z < zc_Dolag) then
        ! This is approximately z=infinity
        lut%dolag = growth_factor(zc_Dolag, cosm)/growth_factor_LCDM(zc_Dolag, cosm%om_m)
        ! Mead et al. (2016) changed the power to 1.5 to better accommodate more extreme dark-energy models
        if (imead == 1) lut%dolag = lut%dolag**1.5_dl
        ! This is needed for the correction to make sense at high z
        if (imead >= 3) lut%dolag = lut%dolag*growth_factor_LCDM(z, cosm%om_m)/cosm%grow_z
    end if

    end subroutine fill_halo_tables

    subroutine get_collapse(lut, cosm)
    ! Linear collapse density delta_c and virialised overdensity Delta_v
    type(HM_tables) :: lut
    type(HM_cosmology), intent(in) :: cosm
    real(dl) :: a, Om_m, x, y

    a = 1/(1 + lut%z)
    Om_m = cosm%om_m/a**3/Hubble2(a, cosm)

    if (lut%imead == 1 .or. lut%imead == 2) then
        ! Mead et al. (2015; arXiv 1505.07833) values
        lut%delta_c = 1.59_dl + 0.0314_dl*log(lut%sig8)
        lut%Delta_v = 418*Om_m**(-0.352_dl)
        if (lut%imead == 1) then
            ! Nakamura & Suto (1997) fitting formula for LCDM
            lut%delta_c = lut%delta_c*(1 + 0.0123_dl*log10(Om_m))
            ! Mead et al. (2016; arXiv 1602.02154) neutrino addition
            lut%delta_c = lut%delta_c*(1 + 0.262_dl*cosm%f_nu)
            lut%Delta_v = lut%Delta_v*(1 + 0.916_dl*cosm%f_nu)
        end if
    else
        ! Fitting functions from Appendix A of Mead (2017; 1606.05345)
        x = cosm%grow_z*cosm%growth(n_growth)/a
        y = interp_cubic(a, cosm%a_growth, cosm%acc_growth, uniform_interval(a, cosm%a_growth))/a
        lut%delta_c = (3/20._dl)*(12*const_pi)**(2/3._dl)*(1 - 0.041_dl*cosm%f_nu)*(1 + &
            f_Mead([-0.0069_dl, -0.0208_dl, 0.0312_dl, 0.0021_dl])*log10(Om_m) + &
            f_Mead([0.0001_dl, -0.0647_dl, -0.0417_dl, 0.0646_dl]))
        lut%Delta_v = 18*const_pi**2*(1 + 0.763_dl*cosm%f_nu)*(1 + &
            f_Mead([-0.79_dl, -10.17_dl, 2.51_dl, 6.51_dl])*log10(Om_m) + &
            f_Mead([-1.89_dl, 0.38_dl, 18.8_dl, -15.87_dl])*log10(Om_m)**2)
    end if

    contains

    real(dl) function f_Mead(p)
    ! Equation A3 in Mead (2017)
    real(dl), intent(in) :: p(4)

    f_Mead = p(1) + p(2)*(1 - x) + p(3)*(1 - x)**2 + p(4)*(1 - y)

    end function f_Mead

    end subroutine get_collapse

    subroutine set_HMcode_version(this, imead, lut, cosm)
    ! Set the parameters that depend on the HMcode variant, and then halo concentrations and profiles
    class(THalofit) :: this
    integer, intent(in) :: imead
    type(HM_tables) :: lut
    type(HM_cosmology), intent(in) :: cosm
    real(dl) :: theta, m_baryon, f_baryon

    lut%imead = imead
    ! Values for the standard halo model
    lut%As = 4 ! Halo concentration pre-factor from Bullock et al. (2001) relation
    lut%eta = 0 ! puffs halo profiles
    lut%fdamp = 0 ! linear power damping
    lut%alpha = 1 ! two- to one-halo transition smoothing
    lut%mass_fraction = 1
    lut%f_star = 0

    select case (imead)
    case (1)
        ! Mead et al. (2016; arXiv 1602.02154)
        lut%As = this%HMcode_A_baryon
        lut%eta = this%HMcode_eta_baryon - 0.3_dl*lut%sig8
        lut%kstar = 0.584_dl/lut%sigv
        lut%fdamp = 0.0095_dl*lut%sigv100**1.37_dl
        lut%alpha = 3.24_dl*1.85_dl**lut%neff
    case (2)
        ! Mead et al. (2015; arXiv 1505.07833)
        lut%As = this%HMcode_A_baryon
        lut%eta = this%HMcode_eta_baryon - 0.3_dl*lut%sig8
        lut%kstar = 0.584_dl/lut%sigv
        lut%fdamp = 0.188_dl*lut%sig8**4.29_dl
        lut%alpha = 2.93_dl*1.77_dl**lut%neff
    case (3:5)
        ! Mead et al. (2020; arXiv 2009.01858)
        lut%kstar = 0.05618_dl*lut%sig8**(-1.013_dl)
        lut%mass_fraction = 1 - cosm%f_nu
    end select
    if (imead == 3) then
        lut%As = 5.196_dl
        lut%eta = 0.1281_dl*lut%sig8**(-0.3644_dl)
        lut%fdamp = 0.2696_dl*lut%sig8**0.9403_dl
        lut%kdamp = 0.05699_dl*lut%sig8**(-1.089_dl)
        lut%alpha = 1.875_dl*1.603_dl**lut%neff
    else if (imead == 5) then
        theta = this%HMcode_logT_AGN - 7.8_dl
        lut%As = (3.44_dl - 0.496_dl*theta)*10**(lut%z*(-0.0671_dl - 0.0371_dl*theta))
        m_baryon = 10**(13.87_dl + 1.81_dl*theta + lut%z*(-0.108_dl + 0.195_dl*theta))
        f_baryon = cosm%om_b/cosm%om_m
        lut%f_star = min(f_baryon, (0.0201_dl - 0.003_dl*theta)*10**(lut%z*(0.409_dl + 0.0224_dl*theta)))
        ! cold dark matter, and the gas that is not expelled
        lut%mass_fraction = 1 - cosm%f_nu - f_baryon + (f_baryon - lut%f_star)/(1 + (m_baryon/cosm%m)**2)
    end if
    ! Catch extreme values (only for the models that actually damp)
    if (lut%fdamp > 0) lut%fdamp = min(fdamp_max, max(fdamp_min, lut%fdamp))
    lut%alpha = min(alpha_max, max(alpha_min, lut%alpha))

    associate(c => lut%c)
        c = lut%As*lut%dolag*(1 + lut%zc)/(1 + lut%z)
        ! Scale radius (from the virial radius) and profile normalisation, cached since win() is called at every k
        lut%rs = cosm%rr/lut%Delta_v**(1/3._dl)/c
        lut%nfw_norm = 1/(log(1 + c) - c/(1 + c))
        lut%nfw_moment2 = 0.5_dl*c**2 - 2*c + 3*log(1 + c) - c/(1 + c)
    end associate
    lut%nu_eta = lut%nu**lut%eta

    end subroutine set_HMcode_version

    subroutine write_parameters(lut)
    ! Write out the halo model parameters at the current redshift
    type(HM_tables), intent(in) :: lut

    write(*, '(a, i0)') ' HMcode parameters for variant ', lut%imead
    write(*, '(a10, f10.5)') 'z:', lut%z, 'sigma_8:', lut%sig8, 'Dv:', lut%Delta_v, 'dc:', lut%delta_c, &
        'n_eff:', lut%neff, 'eta:', lut%eta, 'A:', lut%As, 'fdamp:', lut%fdamp, 'alpha:', lut%alpha
    if (lut%imead > 0) write(*, '(a10, f10.5)') 'k*:', lut%kstar

    end subroutine write_parameters

    subroutine one_halo_sums(lnk, lut, sums)
    ! Sums over halo mass for the 1-halo term at each (increasing) k. This is the slowest part of HMcode, but is
    ! very smooth in k, while the k values can be closely spaced to resolve the BAO. So only do the sums for a
    ! subset of the k values, at most dlnk apart where there are enough, with log-log cubic interpolation in between.
    real(dl), intent(in) :: lnk(:)
    type(HM_tables), intent(in) :: lut
    real(dl), intent(out) :: sums(:)
    real(dl), parameter :: dlnk = 0.15_dl
    ! The sum tends to a constant on scales much larger than any halo, so needs few points there
    real(dl), parameter :: log_k_large_scale = log(0.01_dl), dlnk_large_scale = 0.6_dl
    real(dl), dimension(size(lnk)) :: lnk_node, ln_sum
    integer :: node(size(lnk)), i, j, n, nk

    nk = size(lnk)
    n = 1
    node(1) = 1
    do i = 2, nk - 1
        if (lnk(i + 1) - lnk(node(n)) > merge(dlnk_large_scale, dlnk, lnk(i + 1) < log_k_large_scale)) then
            n = n + 1
            node(n) = i
        end if
    end do
    if (nk > 1) then
        n = n + 1
        node(n) = nk
    end if
    if (n < 4) then
        ! too few for cubic interpolation
        n = nk
        node = [(i, i=1, nk)]
    end if

    do j = 1, n
        sums(node(j)) = one_halo_sum(exp(lnk(node(j))), lut)
    end do
    if (n == nk) return

    lnk_node(1:n) = lnk(node(1:n))
    ln_sum(1:n) = log(max(sums(node(1:n)), tiny(1._dl))) ! can underflow to zero at very high redshift
    do j = 1, n - 1
        do i = node(j) + 1, node(j + 1) - 1
            sums(i) = exp(interp_cubic(lnk(i), lnk_node(1:n), ln_sum(1:n), j))
        end do
    end do

    end subroutine one_halo_sums

    real(dl) function one_halo_sum(k, lut)
    ! Trapezium rule over nu for the 1-halo term; the redshift-only node weights were cached by fill_halo_tables.
    real(dl), intent(in) :: k
    type(HM_tables), intent(in) :: lut
    real(dl) :: wk
    integer :: i

    one_halo_sum = 0
    do i = 1, lut%n_p1h
        wk = win(k*lut%nu_eta(i), lut%rs(i), lut%c(i), lut%nfw_norm(i), lut%nfw_moment2(i))
        wk = wk*lut%mass_fraction(i) + lut%f_star
        one_halo_sum = one_halo_sum + lut%p1h_quad_weight(i)*wk*wk
    end do

    end function one_halo_sum

    real(dl) function halomod(log_k, plin, one_halo, lut, cosm)
    ! Calculates 1-halo and 2-halo terms and combines them to form the full halomodel power
    ! one_halo is the sum over halo masses from one_halo_sums
    real(dl), intent(in) :: log_k, plin, one_halo
    type(HM_tables), intent(in) :: lut
    type(HM_cosmology), intent(in) :: cosm
    real(dl) :: k, x, p1h, p2h

    k = exp(log_k)
    p1h = one_halo*k**3/(2*const_pi**2)
    p2h = plin

    ! Damping of the one-halo term at very large scales, and of the two-halo term at small scales
    ! (frac=fdamp_min means the two-halo damping has been clamped to its minimum, i.e. it is negligible)
    associate(frac => lut%fdamp)
        select case (lut%imead)
        case (1, 2)
            p1h = p1h*(1 - exp(-(k/lut%kstar)**2))
            if (frac > fdamp_min) p2h = plin*(1 - frac*tanh(k*lut%sigv/sqrt(frac))**2)
        case (3:5)
            x = (k/lut%kstar)**4
            p1h = p1h*x/(1 + x)
            if (frac > fdamp_min) then
                x = (k/lut%kdamp)**2.85_dl
                p2h = p_dewiggle(log_k, plin, lut%sigv, cosm)*(1 - frac*x/(1 + x))
            end if
        end select
    end associate

    if (lut%alpha == 1) then
        halomod = p2h + p1h
    else
        halomod = (max(p2h, 0._dl)**lut%alpha + p1h**lut%alpha)**(1/lut%alpha)
    end if

    end function halomod

    real(dl) function p_dewiggle(log_k, p_linear, sigv, cosm)
    ! Call the dewiggled power spectrum, which is linear but with damped wiggles
    real(dl), intent(in) :: log_k, p_linear, sigv
    type(HM_cosmology), intent(in) :: cosm
    real(dl) :: p_wiggle

    p_dewiggle = p_linear
    if (log_k >= cosm%log_k_wiggle(1) .and. log_k <= cosm%log_k_wiggle(nk_wiggle)) then
        p_wiggle = interp_cubic(log_k, cosm%log_k_wiggle, cosm%pk_wiggle, uniform_interval(log_k, cosm%log_k_wiggle))
        p_dewiggle = p_linear + (exp(-(exp(log_k)*sigv)**2) - 1)*p_wiggle*cosm%grow_z**2
    end if

    end function p_dewiggle

    subroutine init_wiggle(cosm)
    ! Isolate the power spectrum wiggle (scaled to z=0), by Gaussian smoothing in log(k) of the ratio of the
    ! power to the no-wiggle approximation of Eisenstein & Hu: astro-ph:9709112
    type(HM_cosmology), intent(inout) :: cosm
    real(dl), dimension(nk_wiggle) :: Pk, Pk_nw, ratio
    real(dl) :: wm, wb, rb, s, alpha, k, q, L, C, Gamma, smooth, norm
    integer :: i, j, j1, j2
    real(dl), parameter :: dlnk = log(kmax_wiggle/kmin_wiggle)/(nk_wiggle - 1)
    integer, parameter :: half_width = ceiling(8*wiggle_sigma/dlnk) ! the kernel is < 2e-14 beyond 8 sigma
    integer, parameter :: n_edge = ceiling(3*wiggle_sigma/dlnk) ! no smoothing within 3 sigma of the ends
    real(dl), parameter :: kernel(-half_width:half_width) = &
        [(exp(-(i*dlnk/wiggle_sigma)**2/2), i=-half_width, half_width)]

    wm = cosm%om_m*cosm%h**2 ! Real matter density
    wb = cosm%om_b*cosm%h**2 ! Real baryon density
    rb = cosm%om_b/cosm%om_m ! Baryon ratio
    s = 44.5_dl*log(9.83_dl/wm)/sqrt(1 + 10*wb**0.75_dl) ! Equation (26)
    alpha = 1 - 0.328_dl*log(431*wm)*rb + 0.38_dl*log(22.3_dl*wm)*rb**2 ! Equation (31)

    do i = 1, nk_wiggle
        k = exp(cosm%log_k_wiggle(i))
        Pk(i) = exp(find_log_pk(cosm%log_k_wiggle(i), all_matter, cosm))
        Gamma = cosm%om_m*cosm%h*(alpha + (1 - alpha)/(1 + (0.43_dl*k*s*cosm%h)**4)) ! Equation (30)
        q = k*(cosm%Tcmb/2.7_dl)**2/Gamma ! Equation (28)
        L = log(2*exp(1._dl) + 1.8_dl*q) ! Equation (29)
        C = 14.2_dl + 731/(1 + 62.5_dl*q) ! Equation (29)
        Pk_nw(i) = k**(cosm%ns + 3)*(L/(L + C*q**2))**2 ! (normalisation cancels)
    end do

    ratio = Pk/Pk_nw
    cosm%pk_wiggle = 0
    do i = n_edge + 1, nk_wiggle - n_edge
        j1 = max(1 - i, -half_width)
        j2 = min(nk_wiggle - i, half_width)
        smooth = 0
        norm = 0
        !$OMP SIMD REDUCTION(+:smooth, norm)
        do j = j1, j2
            smooth = smooth + kernel(j)*ratio(i + j)
            norm = norm + kernel(j)
        end do
        cosm%pk_wiggle(i) = Pk(i) - Pk_nw(i)*smooth/norm
    end do

    end subroutine init_wiggle

    real(dl) function find_log_pk(log_k, itype, cosm)
    ! Log of the linear k^3 P(k)/(2 pi^2), scaled to z=0, by linear interpolation in log k (or extrapolation)
    real(dl), intent(in) :: log_k
    integer, intent(in) :: itype
    type(HM_cosmology), intent(in) :: cosm
    integer :: i

    i = uniform_interval(log_k, cosm%log_k_plin)
    find_log_pk = interp_linear(log_k, cosm%log_k_plin, cosm%log_plin(:, itype), i)

    end function find_log_pk

    real(dl) function sigma_z0(log_r, cosm)
    ! Look up sigma(R), scaled to z=0
    real(dl), intent(in) :: log_r
    type(HM_cosmology), intent(in) :: cosm

    sigma_z0 = exp(interp_cubic(log_r, cosm%log_r_sigma, cosm%log_sigma, uniform_interval(log_r, cosm%log_r_sigma)))

    end function sigma_z0

    subroutine tophat_variance(R, power, cosm, sigma2, dsigma2)
    ! Variance of a field with the given power at cosm%k_sigma, smoothed with a top-hat of radius R,
    ! and its derivative with respect to ln(R)
    real(dl), intent(in) :: R, power(nk_sigma)
    type(HM_cosmology), intent(in) :: cosm
    real(dl), intent(out) :: sigma2, dsigma2
    real(dl) :: kR, w, dw
    integer :: i

    sigma2 = 0
    dsigma2 = 0
    do i = 1, nk_sigma
        kR = cosm%k_sigma(i)*R
        if (kR > kRmax_sigma) exit
        w = wk_tophat(kR)
        if (kR < 1e-3_dl) then
            dw = -kR**2/5
        else
            dw = 3*(sin(kR)/kR - w)
        end if
        sigma2 = sigma2 + power(i)*w**2
        dsigma2 = dsigma2 + 2*power(i)*w*dw
    end do
    sigma2 = sigma2*dlnk_sigma
    dsigma2 = dsigma2*dlnk_sigma

    end subroutine tophat_variance

    pure real(dl) function wk_tophat(x)
    ! The normalised Fourier Transform of a top-hat
    real(dl), intent(in) :: x

    ! Taylor expansion used for low x to avoid cancellation problems
    if (x < 1e-3_dl) then
        wk_tophat = 1 - x**2/10
    else
        wk_tophat = 3*(sin(x) - x*cos(x))/x**3
    end if

    end function wk_tophat

    function win(k, rs, c, norm, moment2)
    ! The halo window function (k-space halo profile): the analytic Fourier transform of the
    ! NFW profile of scale radius rs and concentration c, normalised so that W(k->0)=1.
    ! norm is 1/(log(1+c)-c/(1+c)), the reciprocal of the halo mass in units of 4*pi*rho_n*rs^3,
    ! where rho_n is the profile normalisation [i.e. rho=rho_n/((r/rs)*(1+r/rs)^2]
    real(dl) :: win
    real(dl), intent(in) :: k, rs, c, norm, moment2
    real(dl) :: si1, si2, ci1, ci2, sin1, sin2, cos1, cos2, ks, ks2

    ks = k*rs
    ks2 = (1 + c)*ks

    ! The small-k expansion is the second radial moment of the NFW profile. Its
    ! parameter is k*r_vir=c*ks; below 0.2 the pointwise fourth-order remainder is
    ! bounded by (k*r_vir)^4/120 < 1.4e-5, safely below the HMcode accuracy target.
    if (c*ks < 0.2_dl) then
        win = 1._dl - ks*ks*moment2*norm/6._dl
        ! At large arguments SiCi already evaluates the sine and cosine needed below.
        ! Return those values and get sin(c*ks)=sin(ks2-ks) by angle subtraction, avoiding
        ! three otherwise redundant trigonometric calls in the common high-k branch.
    else if (ks2 > 4._dl) then
        sin1 = sin(ks); cos1 = cos(ks)
        sin2 = sin(ks2); cos2 = cos(ks2)
        call SiCi(ks, si1, ci1, sin1, cos1)
        call SiCi(ks2, si2, ci2, sin2, cos2)
        win = (cos1*(ci2 - ci1) + sin1*(si2 - si1) - (sin2*cos1 - cos2*sin1)/ks2)*norm
    else
        call SiCi(ks, si1, ci1)
        call SiCi(ks2, si2, ci2)
        win = (cos(ks)*(ci2 - ci1) + sin(ks)*(si2 - si1) - sin(c*ks)/ks2)*norm
    end if

    ! Correct for the case of disasters (a bit sloppy, not sure if this is ever used)
    if (win > 1._dl) win = 1._dl
    if (win < 0._dl) win = 0._dl

    end function win

    function gst(nu)
    ! Sheth & Tormen (1999) mass function!
    real(dl) :: gst
    real(dl), intent(in) :: nu
    real(dl), parameter :: p = 0.3
    real(dl), parameter :: a = 0.707
    real(dl), parameter :: bigA = 0.21616

    ! Note I use nu=dc/sigma whereas ST (1999) use nu=(dc/sigma)^2
    ! This accounts for the different pre-factor and slightly changed nu dependence
    ! f(nu^2)d(nu^2) = 2*nu*f(nu)dnu

    ! Full mass function. Note this is normalised such that integral f(nu)dnu = 1
    gst = bigA*(1 + ((a*nu*nu)**(-p)))*exp(-a*nu*nu/2)

    end function gst

    subroutine SiCi(x, Six, Cix, sinx, cosx)

    ! Calculates the 'sine integral' Si(x) and 'cosine integral' Ci(x) together
    ! The large-x expansions share the same auxiliary functions f and g, so are done once
    real(dl), intent(in) :: x
    real(dl), intent(out) :: Six, Cix
    real(dl), intent(in), optional :: sinx, cosx
    real(dl) :: x2, y, f, g, sin_x, cos_x
    real(dl), parameter :: em_const = 0.577215664901532861d0
    real(dl), parameter :: x0 = 4.d0 ! Transition between two different approximations

    ! Expansions for high and low x thieved from Wikipedia, two different expansions for above and below 4.
    if (abs(x) <= x0) then

        x2 = x*x

        Six = x*(1.d0 + x2*(-4.54393409816329991d-2 + x2*(1.15457225751016682d-3 &
            + x2*(-1.41018536821330254d-5 + x2*(9.43280809438713025d-8 + x2*(-3.53201978997168357d-10 &
            + x2*(7.08240282274875911d-13 + x2*(-6.05338212010422477d-16))))))))/ &
            (1. + x2*(1.01162145739225565d-2 + x2*(4.99175116169755106d-5 + &
            x2*(1.55654986308745614d-7 + x2*(3.28067571055789734d-10 + x2*(4.5049097575386581d-13 &
            + x2*(3.21107051193712168d-16)))))))

        Cix = em_const + log(x) + x2*(-0.25d0 + x2*(7.51851524438898291d-3 + x2*(-1.27528342240267686d-4 &
            + x2*(1.05297363846239184d-6 + x2*(-4.68889508144848019d-9 + x2*(1.06480802891189243d-11 &
            + x2*(-9.93728488857585407d-15)))))))/(1. + x2*(1.1592605689110735d-2 + &
            x2*(6.72126800814254432d-5 + x2*(2.55533277086129636d-7 + x2*(6.97071295760958946d-10 + &
            x2*(1.38536352772778619d-12 + x2*(1.89106054713059759d-15 + x2*(1.39759616731376855d-18))))))))

    else

        y = 1.d0/(x*x)

        f = (1.d0 + y*(7.44437068161936700618d2 + y*(1.96396372895146869801d5 + &
            y*(2.37750310125431834034d7 + y*(1.43073403821274636888d9 + y*(4.33736238870432522765d10 &
            + y*(6.40533830574022022911d11 + y*(4.20968180571076940208d12 + &
            y*(1.00795182980368574617d13 + y*(4.94816688199951963482d12 + &
            y*(-4.94701168645415959931d11)))))))))))/(x*(1. + y*(7.46437068161927678031d2 + &
            y*(1.97865247031583951450d5 + y*(2.41535670165126845144d7 + &
            y*(1.47478952192985464958d9 + y*(4.58595115847765779830d10 + &
            y*(7.08501308149515401563d11 + y*(5.06084464593475076774d12 + &
            y*(1.43468549171581016479d13 + y*(1.11535493509914254097d13)))))))))))

        g = y*(1.d0 + y*(8.1359520115168615d2 + y*(2.35239181626478200d5 + &
            y*(3.12557570795778731d7 + y*(2.06297595146763354d9 + y*(6.83052205423625007d10 + &
            y*(1.09049528450362786d12 + y*(7.57664583257834349d12 + y*(1.81004487464664575d13 + &
            y*(6.43291613143049485d12 + y*(-1.36517137670871689d12)))))))))))/ &
            (1. + y*(8.19595201151451564d2 + y*(2.40036752835578777d5 + y*(3.26026661647090822d7 &
            + y*(2.23355543278099360d9 + y*(7.87465017341829930d10 + y*(1.39866710696414565d12 &
            + y*(1.17164723371736605d13 + y*(4.01839087307656620d13 + y*(3.99653257887490811d13))))))))))

        if (present(sinx) .and. present(cosx)) then
            sin_x = sinx
            cos_x = cosx
        else
            sin_x = sin(x)
            cos_x = cos(x)
        end if

        Six = const_pi/2.d0 - f*cos_x - g*sin_x
        Cix = f*sin_x - g*cos_x

    end if

    end subroutine SiCi

    pure real(dl) function X_de(a, w, wa)
    ! The time evolution for w0-wa dark energy: rho_de=rho_de,0 * X(a)
    real(dl), intent(in) :: a, w, wa

    X_de = a**(-3*(1 + w + wa))*exp(-3*wa*(1 - a))

    end function X_de

    pure real(dl) function Hubble2(a, cosm)
    ! This calculates the dimensionless squared hubble parameter (H/H_0)^2
    ! Ignores contributions from radiation (not accurate at high z, but consistent with simulations)
    real(dl), intent(in) :: a
    type(HM_cosmology), intent(in) :: cosm

    Hubble2 = cosm%om_m/a**3 + cosm%om_v*X_de(a, cosm%w, cosm%wa) + (1 - cosm%om_m - cosm%om_v)/a**2

    end function Hubble2

    real(dl) function growth_factor(z, cosm)
    ! Scale-independent growth function at redshift z, relative to z=0
    real(dl), intent(in) :: z
    type(HM_cosmology), intent(in) :: cosm
    real(dl) :: a

    a = 1/(1 + z)
    growth_factor = interp_cubic(a, cosm%a_growth, cosm%growth, uniform_interval(a, cosm%a_growth)) &
        /cosm%growth(n_growth)

    end function growth_factor

    real(dl) function growth_factor_LCDM(z, om_m)
    ! Approximate growth relative to z=0 in flat LCDM, from integrating Omega_m(a)^0.55 dln(a)
    real(dl), intent(in) :: z, om_m
    integer, parameter :: n = 12
    real(dl), dimension(n) :: x, w, a3

    call Gauss_Legendre(x, w, n)
    a3 = (1 + z)**(-1.5_dl*(1 - x)) ! a^3, for ln(a) from -log(1+z) to 0
    growth_factor_LCDM = exp(-log(1 + z)/2*sum(w*(om_m/(om_m + (1 - om_m)*a3))**0.55_dl))

    end function growth_factor_LCDM

    subroutine solve_growth_ODE(cosm)
    ! Solves the linear growth ODE for g(a), and its integral int_0^a g(a)/a da, on a table equally spaced in a. Uses
    ! nsub_growth_ODE steps of RK4 per output interval. In matter domination g is proportional to a,
    ! which RK4 integrates exactly, so a fixed step in a is accurate even at early times.
    type(HM_cosmology) :: cosm
    real(dl), dimension(3) :: y, k1, k2, k3, k4 ! for g, dg/da and int g/a
    real(dl) :: a, h, p
    integer :: i, j

    cosm%a_growth = equal_spaced(amin_growth, 1._dl, n_growth)

    ! These set the initial conditions to be the Om_m=1. growing mode
    ! AM Sep 20: changed initial conditions to assume neutrinos cluster, but changed to take into account EDE
    a = aini_growth_ODE
    p = 1 - 3*(1 - cosm%om_m/a**3/Hubble2(a, cosm))/5
    y = [a**p, p*a**(p - 1), a**p/p]

    do i = 1, n_growth
        h = (cosm%a_growth(i) - a)/nsub_growth_ODE
        do j = 1, nsub_growth_ODE
            k1 = derivs(a, y)
            k2 = derivs(a + h/2, y + h/2*k1)
            k3 = derivs(a + h/2, y + h/2*k2)
            k4 = derivs(a + h, y + h*k3)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            a = a + h
        end do
        a = cosm%a_growth(i) ! the accumulated a can differ in the last bits
        cosm%growth(i) = y(1)
        cosm%acc_growth(i) = y(3)
    end do

    contains

    pure function derivs(a, y) result(dy)
    real(dl), intent(in) :: a, y(3)
    real(dl) :: dy(3), rho_m, H2, accel

    rho_m = cosm%om_m/a**3
    H2 = Hubble2(a, cosm)
    ! \ddot{a}/a
    accel = -(rho_m + cosm%om_v*(1 + 3*(cosm%w + (1 - a)*cosm%wa))*X_de(a, cosm%w, cosm%wa))/2
    dy = [y(2), 1.5_dl*rho_m/H2*y(1)/a**2 - (2 + accel/H2)*y(2)/a, y(1)/a]

    end function derivs

    end subroutine solve_growth_ODE

    pure function equal_spaced(xmin, xmax, n) result(x)
    integer, intent(in) :: n
    real(dl), intent(in) :: xmin, xmax
    real(dl) :: x(n)
    integer :: i

    do i = 1, n
        x(i) = xmin + (xmax - xmin)*(i - 1)/(n - 1)
    end do

    end function equal_spaced

    ! Interpolation in look-up tables that are in increasing order of x, where i is the interval containing x, or that
    ! at the end if x is off the table. Values off either end are extrapolated linearly from the two points at that end.
    ! Interpolate log(x) and/or log(y) where that gives better results.

    pure integer function uniform_interval(x, xtab)
    ! Interval for an equally spaced table
    real(dl), intent(in) :: x, xtab(:)
    integer :: n

    n = size(xtab)
    uniform_interval = 1 + int((n - 1)*(x - xtab(1))/(xtab(n) - xtab(1)))
    uniform_interval = max(1, min(n - 1, uniform_interval))

    end function uniform_interval

    pure integer function table_interval(x, xtab)
    ! Interval for any increasing table
    real(dl), intent(in) :: x, xtab(:)

    table_interval = max(1, min(size(xtab) - 1, count(xtab <= x)))

    end function table_interval

    pure real(dl) function interp_linear(x, xtab, ytab, i)
    real(dl), intent(in) :: x, xtab(:), ytab(:)
    integer, intent(in) :: i

    interp_linear = ytab(i) + (ytab(i + 1) - ytab(i))*(x - xtab(i))/(xtab(i + 1) - xtab(i))

    end function interp_linear

    pure real(dl) function interp_cubic(x, xtab, ytab, i)
    ! Cubic Lagrange polynomial through the four points around the interval starting at i,
    ! shifted at the ends of the table where the interval is not in the middle of the four
    real(dl), intent(in) :: x, xtab(:), ytab(:)
    integer, intent(in) :: i
    integer :: j, n
    real(dl) :: dx(4)

    n = size(xtab)
    if (x < xtab(1) .or. x > xtab(n)) then
        interp_cubic = interp_linear(x, xtab, ytab, i)
        return
    end if
    j = min(max(i - 1, 1), n - 3)
    associate(xv => xtab(j:j + 3), yv => ytab(j:j + 3))
        dx = x - xv
        interp_cubic = dx(2)*dx(3)*dx(4)/((xv(1) - xv(2))*(xv(1) - xv(3))*(xv(1) - xv(4)))*yv(1) &
            + dx(1)*dx(3)*dx(4)/((xv(2) - xv(1))*(xv(2) - xv(3))*(xv(2) - xv(4)))*yv(2) &
            + dx(1)*dx(2)*dx(4)/((xv(3) - xv(1))*(xv(3) - xv(2))*(xv(3) - xv(4)))*yv(3) &
            + dx(1)*dx(2)*dx(3)/((xv(4) - xv(1))*(xv(4) - xv(2))*(xv(4) - xv(3)))*yv(4)
    end associate

    end function interp_cubic

    !!AM End HMcode

    subroutine PKequal(State, redshift, zstar, w_eff, wa_eff, w_hf, wa_hf)
    ! used by halofit_casarini: arXiv:0810.0190, arXiv:1601.07230
    ! Solve for the constant-w model (w_hf, wa_hf=0) that has the same comoving distance
    ! between redshift and last scattering as the actual dark energy model, keeping all the
    ! other densities (and the present dark energy density) fixed. The Takahashi halofit
    ! fit is then evaluated for that equivalent constant-w model.
    ! w_eff, wa_eff are the effective w0-wa of the actual model, used only to bracket the root.
    class(CAMBdata), target :: State
    real(dl), intent(in) :: redshift, zstar, w_eff, wa_eff
    real(dl), intent(out) :: w_hf, wa_hf
    ! Range of constant w searched; the equivalent w need not be accelerating, but for w>=1/3
    ! the dark energy would no longer be subdominant at last scattering
    real(dl), parameter :: w_search_min = -20._dl, w_search_max = 0._dl
    integer, parameter :: max_widen = 20
    type(TEquivalent_wCDM) :: trial
    real(dl) :: w1, w2, f1, f2, fzero
    integer :: iflag, i

    wa_hf = 0._dl
    w_hf = w_eff
    trial%State => State
    trial%a_star = 1/(1 + zstar)
    trial%a_z = 1/(1 + redshift)
    trial%tol = base_tol/1000/exp(State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%IntTolBoost - 1)
    trial%dlsb = State%DeltaTime(trial%a_star, trial%a_z, trial%tol)

    ! distance_error decreases monotonically with w (more dark energy early on means a larger
    ! H and so a smaller distance), so widen the bracket in whichever direction is short
    w1 = min(w_eff, w_eff + wa_eff) - 0.1_dl
    w2 = max(w_eff, w_eff + wa_eff) + 0.1_dl
    f1 = distance_error(trial, w1)
    f2 = distance_error(trial, w2)
    do i = 1, max_widen
        if (f1*f2 <= 0 .or. global_error_flag /= 0) exit
        if (w1 <= w_search_min .and. w2 >= w_search_max) exit
        if (f1 < 0) then
            w1 = max(w_search_min, w1 - max(0.5_dl, w2 - w1))
            f1 = distance_error(trial, w1)
        else
            w2 = min(w_search_max, w2 + max(0.5_dl, w2 - w1))
            f2 = distance_error(trial, w2)
        end if
    end do

    if (global_error_flag == 0) then
        if (f1*f2 > 0) then
            call GlobalError('halofit_casarini: no equivalent constant-w model in ' // &
                'searched range; try another halofit_version', error_unsupported_params)
        else
            call brentq(trial, distance_error, w1, w2, 1e-6_dl, w_hf, fzero, iflag, f1, f2)
            if (iflag /= 0) call GlobalError('halofit_casarini: equivalent constant-w solve failed', &
                error_unsupported_params)
        end if
    end if
    if (FeedbackLevel > 1) write(*, '(a,f8.3,a,f9.5)') &
        ' PKequal: at z = ', redshift, ' equivalent w_const = ', w_hf

    end subroutine PKequal

    function distance_error(obj, w) result(error)
    ! Fractional difference between the comoving distance from a_z to a_star in a model with
    ! constant dark energy equation of state w and the same distance in the actual model
    class(*) :: obj
    real(dl), intent(in) :: w
    real(dl) :: error

    select type (this => obj)
    type is (TEquivalent_wCDM)
        this%w = w
        error = Integrate_Romberg(this, dtauda_wconst, this%a_star, this%a_z, this%tol)/this%dlsb - 1
    class default
        error stop 'distance_error: expected TEquivalent_wCDM'
    end select

    end function distance_error

    function dtauda_wconst(obj, a) result(dtauda_w)
    ! d tau/d a for a model with constant dark energy equation of state, and all other
    ! densities as in the actual model. Agrees with dtauda to the last bit when w is the
    ! actual (constant) equation of state.
    class(*) :: obj
    real(dl), intent(in) :: a
    real(dl) :: dtauda_w, grhoa2

    select type (this => obj)
    type is (TEquivalent_wCDM)
        ! 8*pi*G*rho*a**4, using 8*pi*G*rho_de*a**4 = grhov*a**(1-3w)
        grhoa2 = this%State%grho_no_de(a) + this%State%grhov*a**(1 - 3*this%w)
        if (grhoa2 <= 0) then
            call GlobalError('halofit_casarini: trial model stops expanding before today', &
                error_unsupported_params)
            dtauda_w = 0
        else
            dtauda_w = sqrt(3/grhoa2)
        end if
    class default
        error stop 'dtauda_wconst: expected TEquivalent_wCDM'
    end select

    end function dtauda_wconst

    end module NonLinear
