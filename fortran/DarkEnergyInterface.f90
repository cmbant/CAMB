    module DarkEnergyInterface
    use precision
    use Interpolation
    use classes
    implicit none

    private

    type, extends(TCambComponent) :: TDarkEnergyModel
        logical :: is_cosmological_constant = .true.
        integer :: num_perturb_equations = 0
    contains
    procedure :: Init
    procedure :: BackgroundDensityAndPressure
    procedure :: PerturbedStressEnergy ! Get density perturbation and heat flux for sources
    procedure :: diff_rhopi_Add_Term
    procedure :: PerturbationInitial
    procedure :: PerturbationEvolve
    ! Versions of PerturbedStressEnergy and PerturbationEvolve for several k modes at once (batched evolution);
    ! by default calling the single-mode procedures for each mode, but can be overridden for speed
    procedure :: PerturbedStressEnergyModes
    procedure :: PerturbationEvolveModes
    ! Whether the perturbations of several k modes can be evolved together (see SupportsBatchedEvolution)
    procedure :: SupportsBatchedEvolution
    ! Whether the density varies smoothly, so that long time steps can be used (except as needed for features of a
    ! tabulated w(a), see DarkEnergyTimeStep in results.f90)
    procedure :: SmoothEvolution => TDarkEnergyModel_SmoothEvolution
    ! Largest rate, relative to the expansion rate aH, at which any perturbation relaxes exponentially (zero if none).
    ! The integration time step must be short enough for this to be stable.
    procedure :: MaxRelaxationRate => TDarkEnergyModel_MaxRelaxationRate
    procedure :: PrintFeedback
    ! do not have to implement w_de or grho_de if BackgroundDensityAndPressure is inherited directly
    procedure :: w_de => TDarkEnergyModel_w_de
    procedure :: grho_de => TDarkEnergyModel_grho_de
    procedure :: Effective_w_wa ! Used as approximate values for non-linear corrections
    procedure :: assume_scale_indep_lowz_growth => TDarkEnergyModel_assume_scale_indep_lowz_growth
    end type TDarkEnergyModel

    type, extends(TDarkEnergyModel) :: TDarkEnergyEqnOfState
        ! Type supporting w, wa or general w(z) table
        real(dl) :: w_lam = -1_dl ! p/rho for the dark energy (an effective value, used e.g. for halofit)
        real(dl) :: wa = 0._dl ! may not be used, just for compatibility with e.g. halofit
        real(dl) :: cs2_lam = 1_dl ! rest-frame sound speed, though may not be used
        logical :: use_tabulated_w = .false. ! Use interpolated table
        logical :: no_perturbations = .false. ! Don't change this, no perturbations is unphysical
        ! Interpolations if use_tabulated_w=.true.
        type(TCubicSpline) :: equation_of_state, logdensity
    contains
    procedure :: ReadParams => TDarkEnergyEqnOfState_ReadParams
    procedure :: Init => TDarkEnergyEqnOfState_Init
    procedure :: SetwTable => TDarkEnergyEqnOfState_SetwTable
    procedure :: PrintFeedback => TDarkEnergyEqnOfState_PrintFeedback
    procedure :: w_de => TDarkEnergyEqnOfState_w_de
    procedure :: grho_de => TDarkEnergyEqnOfState_grho_de
    procedure :: Effective_w_wa => TDarkEnergyEqnOfState_Effective_w_wa
    procedure :: SmoothEvolution => TDarkEnergyEqnOfState_SmoothEvolution
    procedure :: assume_scale_indep_lowz_growth => TDarkEnergyEqnOfState_assume_scale_indep_lowz_growth
#if defined(__GFORTRAN__) && (( __GNUC__ < 15 ) || ( __GNUC__ == 15 && __GNUC_MINOR__ < 2 ))
    final :: TDarkEnergyEqnOfState_Free ! safer for gcc mem-leak bug
#endif
    end type TDarkEnergyEqnOfState

    ! Well inside the sound horizon fluid perturbations are negligible, but following the sound waves would need many
    ! short time steps. The sound speed c_s is limited so that c_s*k/(aH) is no larger than this, and they oscillate more
    ! slowly there (still quickly compared to the expansion rate). Set in GaugeInterface_Init; not limited if the dark
    ! energy perturbations themselves could be output, as they are then much too large (though still negligible in total)
    real(dl), parameter :: default_max_sound_k_aH = 200._dl, unlimited_sound_k_aH = 1e30_dl
    real(dl) :: max_sound_k_aH = default_max_sound_k_aH

    public TDarkEnergyModel, TDarkEnergyEqnOfState, max_sound_k_aH, default_max_sound_k_aH, unlimited_sound_k_aH

    contains

    function TDarkEnergyModel_w_de(this, a)
    class(TDarkEnergyModel) :: this
    real(dl) :: TDarkEnergyModel_w_de, al
    real(dl), intent(in) :: a

    TDarkEnergyModel_w_de = -1._dl

    end function TDarkEnergyModel_w_de ! equation of state of the PPF DE

    function TDarkEnergyModel_grho_de(this, a) ! relative density (8 pi G a^4 rho_de /grhov)
    class(TDarkEnergyModel) :: this
    real(dl) :: TDarkEnergyModel_grho_de, al, fint
    real(dl), intent(in) :: a

    TDarkEnergyModel_grho_de = 0._dl

    end function TDarkEnergyModel_grho_de

    logical function TDarkEnergyModel_SmoothEvolution(this)
    ! By default false unless a cosmological constant, e.g. as a scalar field could oscillate
    class(TDarkEnergyModel), intent(in) :: this

    TDarkEnergyModel_SmoothEvolution = this%is_cosmological_constant

    end function TDarkEnergyModel_SmoothEvolution

    real(dl) function TDarkEnergyModel_MaxRelaxationRate(this)
    class(TDarkEnergyModel), intent(in) :: this

    TDarkEnergyModel_MaxRelaxationRate = 0

    end function TDarkEnergyModel_MaxRelaxationRate

    logical function TDarkEnergyEqnOfState_SmoothEvolution(this)
    class(TDarkEnergyEqnOfState), intent(in) :: this

    TDarkEnergyEqnOfState_SmoothEvolution = .true.

    end function TDarkEnergyEqnOfState_SmoothEvolution

    subroutine PrintFeedback(this, FeedbackLevel)
    class(TDarkEnergyModel) :: this
    integer, intent(in) :: FeedbackLevel

    end subroutine PrintFeedback

    subroutine Init(this, State)
    use classes
    class(TDarkEnergyModel), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State

    end subroutine Init

    subroutine BackgroundDensityAndPressure(this, grhov, a, grhov_t, w)
    ! Get grhov_t = 8*pi*rho_de*a**2 and (optionally) equation of state at scale factor a
    class(TDarkEnergyModel), intent(inout) :: this
    real(dl), intent(in) :: grhov, a
    real(dl), intent(out) :: grhov_t
    real(dl), intent(out), optional :: w

    if (this%is_cosmological_constant) then
        grhov_t = grhov*a*a
        if (present(w)) w = -1_dl
    else
        ! Ensure a valid result
        if (a > 1e-10) then
            grhov_t = grhov*this%grho_de(a)/(a*a)
        else
            grhov_t = 0._dl
        end if
        if (present(w)) w = this%w_de(a)
    end if

    end subroutine BackgroundDensityAndPressure

    subroutine Effective_w_wa(this, w, wa)
    class(TDarkEnergyModel), intent(inout) :: this
    real(dl), intent(out) :: w, wa

    w = -1
    wa = 0

    end subroutine Effective_w_wa

    function TDarkEnergyModel_assume_scale_indep_lowz_growth(this)
    ! Whether growth of matter perturbations at the low redshifts relevant for late-time structure
    ! can be assumed scale-independent (as for LCDM), e.g. because dark energy does not cluster
    ! significantly on the scales of interest. Used by non-linear models (e.g. HMcode) to decide
    ! whether quantities computed from the shape of the z=0 spectrum can be re-used, rescaled by the
    ! growth factor, at other redshifts, rather than being recomputed at each redshift.
    ! Conservatively false by default; override in specific dark energy implementations.
    class(TDarkEnergyModel) :: this
    logical :: TDarkEnergyModel_assume_scale_indep_lowz_growth

    TDarkEnergyModel_assume_scale_indep_lowz_growth = .false.

    end function TDarkEnergyModel_assume_scale_indep_lowz_growth

    subroutine PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    ! Dark energy density and heat flux perturbations dgrhoe, dgqe of a mode, and optionally the derivatives of its
    ! own variables ayprime(w_ix:w_ix + num_perturb_equations - 1) (otherwise set in PerturbationEvolve).
    ! Only the dark energy variables ay(w_ix:w_ix + num_perturb_equations - 1) and ayprime(w_ix:...) may be used:
    ! when several modes are evolved together (batched evolution, see SupportsBatchedEvolution) this is called by
    ! PerturbedStressEnergyModes with copies of just those variables (so with w_ix = 1).
    ! A subclass of a class supporting batched evolution that overrides this or PerturbationEvolve must also
    ! override PerturbedStressEnergyModes and PerturbationEvolveModes if the parent class overrides them (as
    ! TQuintessence and TDarkEnergyPPF do), or else override SupportsBatchedEvolution to return false.
    class(TDarkEnergyModel), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    dgrhoe = 0
    dgqe = 0

    end subroutine PerturbedStressEnergy

    subroutine PerturbedStressEnergyModes(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    ! PerturbedStressEnergy for size(k) > 1 modes (only used if SupportsBatchedEvolution): arguments depending on k
    ! are arrays over the modes, ay(m, i) and ayprime(m, i) are variable i of mode m. PerturbedStressEnergy is given
    ! contiguous copies of just the dark energy variables of each mode (with w_ix = 1), so it must only use the
    ! elements w_ix:w_ix + num_perturb_equations - 1 of ay and ayprime. (A single mode calls PerturbedStressEnergy
    ! directly with all its variables.)
    class(TDarkEnergyModel), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe(:), dgqe(:)
    real(dl), intent(in) :: a, dgq(:), dgrho(:), grho, grhov_t, w, gpres_noDE, etak(:), adotoa, k(:), kf1(:)
    real(dl), intent(in) :: ay(:, :)
    real(dl), intent(inout) :: ayprime(:, :)
    integer, intent(in) :: w_ix
    real(dl) y(this%num_perturb_equations), yprime(this%num_perturb_equations)
    integer m, n

    n = this%num_perturb_equations
    do m = 1, size(k)
        y = ay(m, w_ix:w_ix + n - 1)
        yprime = ayprime(m, w_ix:w_ix + n - 1)
        call this%PerturbedStressEnergy(dgrhoe(m), dgqe(m), a, dgq(m), dgrho(m), grho, grhov_t, w, gpres_noDE, &
            etak(m), adotoa, k(m), kf1(m), y, yprime, 1)
        ayprime(m, w_ix:w_ix + n - 1) = yprime
    end do

    end subroutine PerturbedStressEnergyModes

    subroutine PerturbationEvolveModes(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    ! PerturbationEvolve for size(k) > 1 modes (only used if SupportsBatchedEvolution), ayprime(m, :), k(m), z(m),
    ! y(m, :) being those of mode m
    class(TDarkEnergyModel), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:, :)
    real(dl), intent(in) :: a, adotoa, k(:), z(:), y(:, :), w
    integer, intent(in) :: w_ix
    integer m

    do m = 1, size(k)
        call this%PerturbationEvolve(ayprime(m, :), w, w_ix, a, adotoa, k(m), z(m), y(m, :))
    end do

    end subroutine PerturbationEvolveModes

    function SupportsBatchedEvolution(this) result(OK)
    ! Whether the perturbations of groups of k modes can be evolved together, calling PerturbedStressEnergyModes
    ! and PerturbationEvolveModes (see PerturbedStressEnergy for the requirements). False by default so that
    ! other dark energy classes are evolved one mode at a time unless they are checked and opt in (CAMB's own
    ! classes override this to return true). Not used for a cosmological constant (no perturbations).
    class(TDarkEnergyModel), intent(in) :: this
    logical OK

    OK = .false.

    end function SupportsBatchedEvolution

    function diff_rhopi_Add_Term(this, dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, &
        Kf1, k, grhov_t, z, k2, yprime, y, w_ix) result(ppiedot)
    class(TDarkEnergyModel), intent(in) :: this
    real(dl), intent(in) :: dgrhoe, dgqe, grho, gpres, grhok, w, adotoa, &
        k, grhov_t, z, k2, yprime(:), y(:), Kf1
    integer, intent(in) :: w_ix
    real(dl) :: ppiedot

    ! Ensure, that the result is set, when the function is not implemented by
    ! subclasses
    ppiedot = 0._dl

    end function diff_rhopi_Add_Term

    subroutine PerturbationEvolve(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    ! Derivatives of the dark energy perturbation variables for one mode. Batched evolution calls
    ! PerturbationEvolveModes instead (see PerturbedStressEnergy and SupportsBatchedEvolution).
    class(TDarkEnergyModel), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, k, z, y(:), w
    integer, intent(in) :: w_ix

    end subroutine PerturbationEvolve

    subroutine PerturbationInitial(this, y, a, tau, k)
    class(TDarkEnergyModel), intent(in) :: this
    real(dl), intent(out) :: y(:)
    real(dl), intent(in) :: a, tau, k
    ! Get intinitial values for perturbations at a (or tau)
    ! For standard adiabatic perturbations can usually just set to zero to good accuracy

    y = 0

    end subroutine PerturbationInitial

    subroutine TDarkEnergyEqnOfState_SetwTable(this, a, w, n)
    class(TDarkEnergyEqnOfState) :: this
    integer, intent(in) :: n
    real(dl), intent(in) :: a(n), w(n)
    real(dl), allocatable :: integral(:)

    if (abs(a(size(a)) - 1) > 1e-5) error stop 'w table must end at a=1'

    this%use_tabulated_w = .true.
    call this%equation_of_state%Init(log(a), w)

    allocate(integral(this%equation_of_state%n))
    ! log (rho) = -3 int dlna (1 + w)
    call this%equation_of_state%IntegralArray(integral)
    integral = -3*((this%equation_of_state%X - this%equation_of_state%X(1)) + integral) + 4*this%equation_of_state%X
    integral = integral - integral(this%equation_of_state%n) ! log(a^4 rho_de)) normalized to 0 at a=1
    call this%logdensity%Init(this%equation_of_state%X, integral)
    ! Set w and wa to values today (e.g. as too simple first guess for approx fittings etc).
    this%w_lam = w(size(a))
    this%wa = -this%equation_of_state%Derivative(0._dl)

    end subroutine TDarkEnergyEqnOfState_SetwTable

    function TDarkEnergyEqnOfState_w_de(this, a)
    class(TDarkEnergyEqnOfState) :: this
    real(dl) :: TDarkEnergyEqnOfState_w_de, al
    real(dl), intent(in) :: a

    if (.not. this%use_tabulated_w) then
        TDarkEnergyEqnOfState_w_de = this%w_lam + this%wa*(1._dl - a)
    else
        al = dlog(a)
        if (al <= this%equation_of_state%Xmin_interp) then
            TDarkEnergyEqnOfState_w_de = this%equation_of_state%F(1)
        else if (al >= this%equation_of_state%Xmax_interp) then
            TDarkEnergyEqnOfState_w_de = this%equation_of_state%F(this%equation_of_state%n)
        else
            TDarkEnergyEqnOfState_w_de = this%equation_of_state%Value(al)
        end if
    end if

    end function TDarkEnergyEqnOfState_w_de

    subroutine TDarkEnergyEqnOfState_Effective_w_wa(this, w, wa)
    class(TDarkEnergyEqnOfState), intent(inout) :: this
    real(dl), intent(out) :: w, wa

    w = this%w_lam
    wa = this%wa

    end subroutine TDarkEnergyEqnOfState_Effective_w_wa

    function TDarkEnergyEqnOfState_assume_scale_indep_lowz_growth(this)
    ! w, wa (or tabulated w) dark energy with cs=1 is smooth on the sub-horizon scales relevant for late-time
    ! structure, so growth is scale-independent to good approximation regardless of the equation
    ! of state; see TDarkEnergyModel_assume_scale_indep_lowz_growth.
    class(TDarkEnergyEqnOfState) :: this
    logical :: TDarkEnergyEqnOfState_assume_scale_indep_lowz_growth

    TDarkEnergyEqnOfState_assume_scale_indep_lowz_growth = this%cs2_lam > 0.99_dl

    end function TDarkEnergyEqnOfState_assume_scale_indep_lowz_growth

    function TDarkEnergyEqnOfState_grho_de(this, a) result(grho_de) ! relative density (8 pi G a^4 rho_de /grhov)
    class(TDarkEnergyEqnOfState) :: this
    real(dl) :: grho_de, al, fint
    real(dl), intent(in) :: a

    if (.not. this%use_tabulated_w) then
        grho_de = a**(1._dl - 3.*this%w_lam - 3.*this%wa)
        if (this%wa /= 0) grho_de = grho_de*exp(-3.*this%wa*(1._dl - a))
    else
        if (a == 0.d0) then
            grho_de = 0.d0 ! assume rho_de*a^4-->0, when a-->0, OK if w_de always <0.
        else
            if (a >= 1) then
                fint = 1
            else
                al = dlog(a)
                if (al <= this%logdensity%X(1)) then
                    ! assume here w=w_de(a_min)
                    fint = exp(this%logdensity%F(1) + (1. - 3.*this%equation_of_state%F(1)) &
                        *(al - this%logdensity%X(1)))
                else
                    fint = exp(this%logdensity%Value(al))
                end if
            end if
            grho_de = fint
        end if
    end if

    end function TDarkEnergyEqnOfState_grho_de

    subroutine TDarkEnergyEqnOfState_PrintFeedback(this, FeedbackLevel)
    class(TDarkEnergyEqnOfState) :: this
    integer, intent(in) :: FeedbackLevel

    if (FeedbackLevel > 0) write(*, '("(w0, wa) = (", f8.5,", ", f8.5, ")")') &
        this%w_lam, this%wa

    end subroutine TDarkEnergyEqnOfState_PrintFeedback

    subroutine TDarkEnergyEqnOfState_ReadParams(this, Ini)
    use IniObjects
    use FileUtils
    class(TDarkEnergyEqnOfState) :: this
    class(TIniFile), intent(in) :: Ini
    real(dl), allocatable :: table(:, :)

    this%use_tabulated_w = Ini%Read_Logical('use_tabulated_w', .false.)
    if (.not. this%use_tabulated_w) then
        this%w_lam = Ini%Read_Double('w', -1.d0)
        this%wa = Ini%Read_Double('wa', 0.d0)
        ! trap dark energy becoming important at high redshift
        ! (will still work if this test is removed in some cases)
        if (this%w_lam + this%wa > 0) &
            error stop 'w + wa > 0, giving w>0 at high redshift'
    else
        call File%LoadTxt(Ini%Read_String('wafile'), table)
        call this%SetwTable(table(:, 1), table(:, 2), size(table(:, 1)))
    end if

    end subroutine TDarkEnergyEqnOfState_ReadParams

    subroutine TDarkEnergyEqnOfState_Init(this, State)
    use classes
    use config, only: GlobalError, error_darkenergy
    class(TDarkEnergyEqnOfState), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State

    if (this%use_tabulated_w) then
        if (.not. allocated(this%equation_of_state%F)) then
            call GlobalError('Dark energy use_tabulated_w is set, but there is no w(a) table', error_darkenergy)
            return
        end if
        if (.not. all(abs(this%equation_of_state%F) < huge(1._dl))) then
            call GlobalError('Dark energy w(a) table must be finite', error_darkenergy)
            return
        end if
    else if (.not. (abs(this%w_lam) < huge(1._dl) .and. abs(this%wa) < huge(1._dl))) then
        call GlobalError('Dark energy w and wa must be finite', error_darkenergy)
        return
    end if
    if (.not. (this%cs2_lam >= 0 .and. this%cs2_lam < huge(1._dl))) then
        call GlobalError('Dark energy cs2 must be finite and non-negative', error_darkenergy)
        return
    end if
    this%is_cosmological_constant = .not. this%use_tabulated_w .and. &
        abs(this%w_lam + 1._dl) < 1.e-6_dl .and. this%wa == 0._dl

    end subroutine TDarkEnergyEqnOfState_Init

#if defined(__GFORTRAN__) && defined(__GNUC__) && (( __GNUC__ < 15 ) || ( __GNUC__ == 15 && __GNUC_MINOR__ < 2 ))
    subroutine TDarkEnergyEqnOfState_Free(this)
    type(TDarkEnergyEqnOfState), intent(inout) :: this

    call this%equation_of_state%Clear()
    call this%logdensity%Clear()

    end subroutine TDarkEnergyEqnOfState_Free
#endif

    end module DarkEnergyInterface
