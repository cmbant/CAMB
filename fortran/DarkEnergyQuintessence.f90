    ! Equations module allowing for fairly general quintessence models
    !
    ! by Antony Lewis (http://cosmologist.info/)

    !!FIX March 2005: corrected update to next treatment of tight coupling
    !!Fix Oct 2011: a^2 factor in ayprime(EV%w_ix+1) [thanks Raphael Flauger]
    ! Oct 2013: update for latest CAMB, thanks Nelson Lima, Martina Schwind
    ! May 2020: updated for CAMB 1.x+

    ! Notes at http://antonylewis.com/notes/CAMB.pdf

    ! This module is not well tested, use at your own risk!

    ! Need to specify VofPhi function, and also initial_phi
    ! You may also need to change other things to get it to work with different types of quintessence model

    ! It works backwards, in that it assumes Omega_de is Omega_Q today, then does a binary search on the
    ! initial conditions to find what is required to give that Omega_Q today after evolution.

    module Quintessence
    use DarkEnergyInterface
    use results
    use constants
    use classes
    use Interpolation
    use RungeKutta75Module, only: TRungeKutta75, TClassRungeKutta75, rk75_nwork
    implicit none
    private

    real(dl), parameter :: Tpl = sqrt(kappa*hbar/c**5) ! sqrt(8 pi G hbar/c^5), reduced planck time
    real(dl), parameter :: V_units = MPC_in_sec**2/Tpl**2 ! convert potential to units of 1/Mpc^2
    ! Early dark energy remaining today is added to the cosmological constant, so it makes H(z=0) larger than
    ! the input H0: warn, or for larger changes stop, if the fractional change exceeds these
    real(dl), parameter :: ede_H0_shift_warn = 1e-4_dl, ede_H0_shift_error = 1e-2_dl
    ! Range of |n-2| for the warning about resonant perturbations
    real(dl), parameter :: ede_resonance_width = 0.15_dl
    ! Errors in the background field evolution are relative to at least this fraction of the oscillation amplitude
    real(dl), parameter :: error_floor_fac = 0.1_dl

    ! Options for treating the field perturbations, see LatePerturbationApprox
    integer, parameter :: perturb_evolve = 0, perturb_subhorizon = 1, perturb_neglect = 2

    ! General base class. Specific implementations should inherit, defining VofPhi and setting up
    ! initial conditions and interpolation tables
    type, extends(TDarkEnergyModel) :: TQuintessence
        integer :: DebugLevel = 0 ! higher then zero for some debug output to console
        real(dl) :: astart = 1e-7_dl
        real(dl) :: integrate_tol = 1e-6_dl
        real(dl), dimension(:), allocatable :: sampled_a, phi_a, phidot_a
        ! sampled_a has nbins equal steps in log a between astart and 1 (set by Init); each can be subdivided
        ! into equal steps in a where the field varies quickly. bin_start(i) is the index of the start of
        ! log step i in the sampled arrays, bin_start(nbins + 1) the index of a = 1.
        integer, private :: nbins = 0
        real(dl), private :: dloga, log_astart
        integer, private, dimension(:), allocatable :: bin_start
        real(dl), private, dimension(:), allocatable :: ddphi_a, ddphidot_a
        real(dl), private :: grhov = 0._dl ! total dark energy density today, as State%grhov
        class(CAMBdata), pointer, private :: State ! only for use in Init: not valid if the results are copied
    contains
    procedure :: VofPhi ! V(phi) potential [+ any cosmological constant]
    procedure :: ValsAta ! get phi and phi' at scale factor a, e.g. by interpolation in precomputed table
    procedure :: Init => TQuintessence_Init
    procedure :: PerturbedStressEnergy => TQuintessence_PerturbedStressEnergy
    procedure :: PerturbationEvolve => TQuintessence_PerturbationEvolve
    procedure :: PerturbedStressEnergyModes => TQuintessence_PerturbedStressEnergyModes
    procedure :: PerturbationEvolveModes => TQuintessence_PerturbationEvolveModes
    procedure :: BackgroundDensityAndPressure => TQuintessence_BackgroundDensityAndPressure
    procedure :: EvolveBackground
    procedure :: EvolveBackgroundLog
    procedure, private :: phidot_start => TQuintessence_phidot_start
    procedure, private :: SetSplines => TQuintessence_SetSplines
    procedure :: LatePerturbationApprox => TQuintessence_LatePerturbationApprox
    procedure :: LatePerturbationApproxModes => TQuintessence_LatePerturbationApproxModes
    procedure :: assume_scale_indep_lowz_growth => TQuintessence_assume_scale_indep_lowz_growth
    procedure :: SupportsBatchedEvolution => TQuintessence_SupportsBatchedEvolution
    end type TQuintessence

    ! Specific implementation for early quintessence + cosmologial constant, assuming the early component
    ! energy density fraction is negligible at z=0.
    ! The specific parameterization of the potential implemented is the axion model of arXiv:1908.06995
    type, extends(TQuintessence) :: TEarlyQuintessence
        real(dl) :: n = 3._dl
        real(dl) :: f = 0.05 ! sqrt(8*pi*G)*f
        real(dl) :: m = 5d-54 ! m in reduced Planck mass units
        real(dl) :: theta_i = 3.1_dl ! initial value of phi/f
        real(dl) :: frac_lambda0 = 1._dl ! fraction of dark energy density that is cosmological constant today
        logical :: use_zc = .true. ! adjust m, f to fit zc and fde_zc
        ! redshift for (first) peak of f_de, and f_de at that redshift. Inputs if use_zc, otherwise set by Init
        real(dl) :: zc = 0._dl, fde_zc = 0._dl
        integer :: npoints = 5000 ! baseline number of log a steps; steps are subdivided where needed
        ! when there are oscillations, with at least min_steps_per_osc steps between field turning points
        integer :: min_steps_per_osc = 10
        real(dl), dimension(:), allocatable :: fde ! early dark energy density fraction at sampled_a
        ! The field perturbations oscillate with frequency > k, so are slow to evolve. In matter domination they stop
        ! being evolved once the estimated fractional error in the total perturbations from using the sub-horizon
        ! solution (or neglecting them) is below late_perturbation_tol/AccuracyBoost. Zero to always evolve them.
        real(dl) :: late_perturbation_tol = 1e-6_dl
        integer, private :: int_n = 0
        logical, private :: n_is_int = .false.
        ! For scale factor in each log a step, the sub-horizon solution is used for k^2 > k2_perturb_off
        ! (perturbations entirely neglected where this is zero)
        real(dl), private :: a_perturb_off = 2._dl ! always evolved before this
        real(dl), private, dimension(:), allocatable :: k2_perturb_off
    contains
    procedure :: VofPhi => TEarlyQuintessence_VofPhi
    procedure :: Init => TEarlyQuintessence_Init
    procedure :: ReadParams => TEarlyQuintessence_ReadParams
    procedure, nopass :: PythonClass => TEarlyQuintessence_PythonClass
    procedure, nopass :: SelfPointer => TEarlyQuintessence_SelfPointer
    procedure, private :: V_early
    procedure, private :: fdeOf
    procedure, private :: Evolve
    procedure, private :: fde_peak
    procedure, private :: MatchZcFde
    procedure, private :: ZcFdeResidual
    procedure, private :: SetPerturbationSwitch
    procedure :: LatePerturbationApprox => TEarlyQuintessence_LatePerturbationApprox
    procedure :: LatePerturbationApproxModes => TEarlyQuintessence_LatePerturbationApproxModes
    procedure :: assume_scale_indep_lowz_growth => TEarlyQuintessence_assume_scale_indep_lowz_growth

    end type TEarlyQuintessence

    public TQuintessence, TEarlyQuintessence
    procedure(TClassRungeKutta75) :: RungeKutta75

    contains

    function VofPhi(this, phi, deriv)
    ! Get the quintessence potential as function of phi
    ! The input variable phi is sqrt(8*Pi*G)*psi, where psi is the field
    ! Returns (8*Pi*G)^(1-deriv/2)*d^{deriv}V(psi)/d^{deriv}psi evaluated at psi
    ! return result is in 1/Mpc^2 units [so times (Mpc/c)^2 to get units in 1/Mpc^2]
    class(TQuintessence) :: this
    real(dl) phi, VofPhi
    integer deriv

    call MpiStop('Quintessence classes must override to provide VofPhi')
    VofPhi = 0
    ! if (deriv==0) then
    !    VofPhi = norm*this%m*exp(-this%sigma_model*phi)
    ! else if (deriv ==1) then
    !    VofPhi = -norm*this%m*sigma_model*exp(-this%sigma_model*phi)
    ! else if (deriv ==2) then
    !    VofPhi = norm*this%m*sigma_model**2*exp(-this%sigma_model*phi)
    ! else
    !    stop 'Invalid deriv in VofPhi'
    ! end if
    ! VofPhi = VofPhi* MPC_in_sec**2 /Tpl**2  !convert to units of 1/Mpc^2

    end function VofPhi

    subroutine TQuintessence_Init(this, State)
    class(TQuintessence), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State

    ! Make interpolation table, etc,
    ! At this point massive neutrinos have been initialized
    ! so grho_no_de can be used to get density and pressure of other components at scale factor a

    select type (State)
    class is (CAMBdata)
        this%State => State
        this%grhov = State%grhov
    end select

    this%is_cosmological_constant = .false.
    this%num_perturb_equations = 2

    this%log_astart = log(this%astart)

    end subroutine TQuintessence_Init

    subroutine TQuintessence_BackgroundDensityAndPressure(this, grhov, a, grhov_t, w)
    ! Get grhov_t = 8*pi*rho_de*a**2 and (optionally) equation of state at scale factor a
    ! The field is taken to be frozen before astart
    class(TQuintessence), intent(inout) :: this
    real(dl), intent(in) :: grhov, a
    real(dl), intent(out) :: grhov_t
    real(dl), intent(out), optional :: w
    real(dl) a2V, kin, phi, phidot

    if (this%is_cosmological_constant) then
        grhov_t = grhov*a*a
        if (present(w)) w = -1_dl
    else
        call this%ValsAta(a, phi, phidot)
        a2V = a**2*this%VofPhi(phi, 0)
        kin = phidot**2/2
        grhov_t = kin + a2V
        if (present(w)) then
            if (grhov_t > 0) then
                w = (kin - a2V)/grhov_t
            else
                w = -1
            end if
        end if
        ! The field values are in physical units; allow for different normalization (e.g. grhov=1 for relative density)
        if (grhov /= this%grhov .and. this%grhov /= 0) grhov_t = grhov_t*(grhov/this%grhov)
    end if

    end subroutine TQuintessence_BackgroundDensityAndPressure

    subroutine EvolveBackgroundLog(this, num, loga, y, yprime)
    ! Evolve the background equation in terms of loga.
    ! Variables are phi=y(1), a^2 phi' = y(2)
    ! Assume otherwise standard background components
    class(TQuintessence) :: this
    integer num
    real(dl) y(num), yprime(num)
    real(dl) loga, a

    a = exp(loga)
    call this%EvolveBackground(num, a, y, yprime)
    yprime = yprime*a

    end subroutine EvolveBackgroundLog

    subroutine EvolveBackground(this, num, a, y, yprime)
    ! Evolve the background equation in terms of a.
    ! Variables are phi=y(1), a^2 phi' = y(2)
    ! Assume otherwise standard background components
    class(TQuintessence) :: this
    integer num
    real(dl) y(num), yprime(num)
    real(dl) a, a2, tot
    real(dl) phi, grhode, phidot, adot

    a2 = a**2
    phi = y(1)
    phidot = y(2)/a2

    grhode = a2*(0.5d0*phidot**2 + a2*this%VofPhi(phi, 0))
    tot = this%State%grho_no_de(a) + grhode

    adot = sqrt(tot/3.0d0)
    yprime(1) = phidot/adot ! d phi /d a
    yprime(2) = -a2**2*this%VofPhi(phi, 1)/adot

    end subroutine EvolveBackground

    real(dl) function TQuintessence_phidot_start(this, phi)
    class(TQuintessence) :: this
    real(dl) :: phi

    TQuintessence_phidot_start = 0

    end function TQuintessence_phidot_start

    subroutine ValsAta(this, a, aphi, aphidot)
    class(TQuintessence) :: this
    ! Do interpolation for background phi and phidot at a (precomputed in Init)
    real(dl) a, aphi, aphidot
    real(dl) a0, b0, ho2o6, da
    integer ix, bin, nsub

    if (a >= 0.9999999d0) then
        ix = this%bin_start(this%nbins + 1)
        aphi = this%phi_a(ix)
        aphidot = this%phidot_a(ix)
        return
    else if (a < this%astart) then
        aphi = this%phi_a(1)
        aphidot = 0
        return
    end if
    bin = min(int((log(a) - this%log_astart)/this%dloga) + 1, this%nbins)
    ix = this%bin_start(bin)
    nsub = this%bin_start(bin + 1) - ix
    if (nsub > 1) ix = ix + max(0, min(nsub - 1, &
        int((a - this%sampled_a(ix))/(this%sampled_a(ix + nsub) - this%sampled_a(ix))*nsub)))
    da = this%sampled_a(ix + 1) - this%sampled_a(ix)
    a0 = (this%sampled_a(ix + 1) - a)/da
    b0 = 1 - a0
    ho2o6 = da**2/6._dl
    aphi = b0*this%phi_a(ix + 1) + &
        a0*(this%phi_a(ix) - b0*((a0 + 1)*this%ddphi_a(ix) + (2 - a0)*this%ddphi_a(ix + 1))*ho2o6)
    aphidot = b0*this%phidot_a(ix + 1) + a0*(this%phidot_a(ix) &
        - b0*((a0 + 1)*this%ddphidot_a(ix) + (2 - a0)*this%ddphidot_a(ix + 1))*ho2o6)

    end subroutine ValsAta

    subroutine TQuintessence_SetSplines(this)
    ! Set up the splines in a for phi_a and phidot_a, using the evolution equations for the end point derivatives
    class(TQuintessence) :: this
    integer, parameter :: NumEqs = 2
    real(dl) y(NumEqs), yprime(NumEqs), dphi(2), dphidot(2), a
    integer i, ix, n

    n = size(this%sampled_a)
    do i = 1, 2
        ix = merge(1, n, i == 1)
        a = this%sampled_a(ix)
        y(1) = this%phi_a(ix)
        y(2) = this%phidot_a(ix)*a**2
        call this%EvolveBackground(NumEqs, a, y, yprime)
        dphi(i) = yprime(1)
        dphidot(i) = (yprime(2) - 2*y(2)/a)/a**2
    end do
    if (allocated(this%ddphi_a)) deallocate(this%ddphi_a, this%ddphidot_a)
    allocate(this%ddphi_a(n), this%ddphidot_a(n))
    call spline(this%sampled_a, this%phi_a, n, dphi(1), dphi(2), this%ddphi_a)
    call spline(this%sampled_a, this%phidot_a, n, dphidot(1), dphidot(2), this%ddphidot_a)

    end subroutine TQuintessence_SetSplines

    subroutine TQuintessence_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    ! Get density perturbation and heat flux, and conformal time derivatives of the field perturbation
    ! and its derivative (set here rather than in PerturbationEvolve to avoid repeating the interpolation)
    class(TQuintessence), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix
    real(dl) phi, phidot, V1, V2
    integer approx

    phidot = 0
    V1 = 0
    V2 = 0
    approx = this%LatePerturbationApprox(a, k)
    if (approx /= perturb_neglect) call this%ValsAta(a, phi, phidot)
    if (approx == perturb_evolve) then
        V1 = this%VofPhi(phi, 1)
        V2 = this%VofPhi(phi, 2)
    end if
    call QuintessenceModePerturbation(approx, phidot, V1, V2, a, dgrho, etak, adotoa, k, &
        ay(w_ix:w_ix + 1), ayprime(w_ix:w_ix + 1), dgrhoe, dgqe)

    end subroutine TQuintessence_PerturbedStressEnergy

    subroutine TQuintessence_PerturbedStressEnergyModes(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    ! As TQuintessence_PerturbedStressEnergy for several modes, with the background field values only
    ! calculated once. (A subclass overriding PerturbedStressEnergy must also override this, see
    ! TDarkEnergyModel's PerturbedStressEnergy.)
    class(TQuintessence), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe(:), dgqe(:)
    real(dl), intent(in) :: a, dgq(:), dgrho(:), grho, grhov_t, w, gpres_noDE, etak(:), adotoa, k(:), kf1(:)
    real(dl), intent(in) :: ay(:, :)
    real(dl), intent(inout) :: ayprime(:, :)
    integer, intent(in) :: w_ix
    real(dl) phi, phidot, V1, V2, y(2), yprime(2)
    integer m, approx(size(k))

    phidot = 0
    V1 = 0
    V2 = 0
    call this%LatePerturbationApproxModes(a, k, approx)
    if (any(approx /= perturb_neglect)) call this%ValsAta(a, phi, phidot)
    if (any(approx == perturb_evolve)) then
        V1 = this%VofPhi(phi, 1)
        V2 = this%VofPhi(phi, 2)
    end if
    do m = 1, size(k)
        y = ay(m, w_ix:w_ix + 1)
        call QuintessenceModePerturbation(approx(m), phidot, V1, V2, a, dgrho(m), etak(m), adotoa, k(m), &
            y, yprime, dgrhoe(m), dgqe(m))
        ayprime(m, w_ix:w_ix + 1) = yprime
    end do

    end subroutine TQuintessence_PerturbedStressEnergyModes

    subroutine QuintessenceModePerturbation(approx, phidot, V1, V2, a, dgrho, etak, adotoa, k, y, yprime, &
        dgrhoe, dgqe)
    ! Field perturbation equations for one mode: y = (clxq, vq) and their derivatives yprime. phidot is the
    ! background field derivative (unless approx is perturb_neglect), V1, V2 the first and second derivatives of
    ! the potential (if approx is perturb_evolve).
    integer, intent(in) :: approx
    real(dl), intent(in) :: phidot, V1, V2, a, dgrho, etak, adotoa, k, y(2)
    real(dl), intent(out) :: yprime(2), dgrhoe, dgqe
    real(dl) clxq, vq, z, a2

    select case (approx)
    case (perturb_neglect)
        dgrhoe = 0
        dgqe = 0
        yprime = 0
        return
    case (perturb_subhorizon)
        ! Stop evolving the field perturbation, which oscillates rapidly for large k, and use the solution
        ! k^2 clxq = -k*z*phidot sourced by the metric, valid for k much larger than the expansion and background
        ! field oscillation rates. This neglects the (decaying) freely oscillating part of the perturbation.
        ! The density perturbation follows from the time derivative of this solution, using the background field
        ! equation and z' = -adotoa*z - dgrho/(2k) in matter domination.
        z = (0.5_dl*dgrho/k + etak)/adotoa
        dgqe = -phidot**2*z
        dgrhoe = phidot**2*(3*adotoa*z + 0.5_dl*dgrho/k)/k
        yprime = 0
        return
    end select
    a2 = a**2
    clxq = y(1)
    vq = y(2)
    dgrhoe = phidot*vq + clxq*a2*V1
    dgqe = k*phidot*clxq
    ! z = h'/(2k) from the constraint equation, including the field
    z = (0.5_dl*(dgrho + dgrhoe)/k + etak)/adotoa
    yprime(1) = vq
    yprime(2) = -2*adotoa*vq - k*z*phidot - k**2*clxq - a2*clxq*V2

    end subroutine QuintessenceModePerturbation

    subroutine TQuintessence_PerturbationEvolve(this, ayprime, w, w_ix, &
        a, adotoa, k, z, y)
    ! Conformal time derivatives are set in PerturbedStressEnergy
    class(TQuintessence), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, w, k, z, y(:)
    integer, intent(in) :: w_ix

    end subroutine TQuintessence_PerturbationEvolve

    subroutine TQuintessence_PerturbationEvolveModes(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    ! Nothing to do (as TQuintessence_PerturbationEvolve)
    class(TQuintessence), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:, :)
    real(dl), intent(in) :: a, adotoa, k(:), z(:), y(:, :), w
    integer, intent(in) :: w_ix

    end subroutine TQuintessence_PerturbationEvolveModes

    function TQuintessence_LatePerturbationApprox(this, a, k) result(approx)
    ! How to treat the field perturbations for wavenumber k at scale factor a:
    ! perturb_evolve to evolve them, perturb_subhorizon to use the sub-horizon solution, or perturb_neglect
    ! if they can be neglected. Once not perturb_evolve must not change back at larger a for the same k.
    class(TQuintessence), intent(in) :: this
    real(dl), intent(in) :: a, k
    integer :: approx

    approx = perturb_evolve

    end function TQuintessence_LatePerturbationApprox

    subroutine TQuintessence_LatePerturbationApproxModes(this, a, k, approx)
    ! LatePerturbationApprox for each of the wavenumbers k (used by batched evolution). A subclass overriding
    ! LatePerturbationApprox must also override this if its parent class does (as TEarlyQuintessence does).
    class(TQuintessence), intent(in) :: this
    real(dl), intent(in) :: a, k(:)
    integer, intent(out) :: approx(:)
    integer m

    do m = 1, size(k)
        approx(m) = this%LatePerturbationApprox(a, k(m))
    end do

    end subroutine TQuintessence_LatePerturbationApproxModes

    function TQuintessence_SupportsBatchedEvolution(this) result(OK)
    ! Batched evolution uses PerturbedStressEnergyModes, PerturbationEvolveModes and LatePerturbationApproxModes
    class(TQuintessence), intent(in) :: this
    logical OK

    OK = .true.

    end function TQuintessence_SupportsBatchedEvolution

    function TQuintessence_assume_scale_indep_lowz_growth(this)
    ! The canonical field perturbation equation above has unit rest-frame sound speed, so
    ! perturbations are Jeans-suppressed on sub-horizon scales provided the effective mass
    ! a^2*V'' stays well below k^2 there, as for a slowly-rolling potential; see
    ! TDarkEnergyModel_assume_scale_indep_lowz_growth. Subclasses may need to test.
    class(TQuintessence) :: this
    logical :: TQuintessence_assume_scale_indep_lowz_growth

    TQuintessence_assume_scale_indep_lowz_growth = .true.

    end function TQuintessence_assume_scale_indep_lowz_growth

    ! Early Quintessence example, axion potential from e.g. arXiv: 1908.06995

    function TEarlyQuintessence_VofPhi(this, phi, deriv) result(V)
    ! The input variable phi is sqrt(8*Pi*G)*psi
    ! Returns (8*Pi*G)^(1-deriv/2)*d^{deriv}V(psi)/d^{deriv}psi evaluated at psi
    ! return result is in 1/Mpc^2 units [so times (Mpc/c)^2 to get units in 1/Mpc^2]
    class(TEarlyQuintessence) :: this
    real(dl) phi, V
    integer deriv
    real(dl) theta, x, xpow

    ! Assume f = sqrt(kappa)*f_theory = f_theory/M_pl
    ! m = m_theory/M_Pl
    if (deriv == 0) then
        V = this%V_early(phi) + this%frac_lambda0*this%grhov
    else
        theta = phi/this%f
        x = 2*sin(theta/2)**2 ! 1 - cos(theta)
        if (this%n_is_int) then
            xpow = x**(this%int_n - 1)
        else
            xpow = x**(this%n - 1)
        end if
        if (deriv == 1) then
            V = V_units*this%m**2*this%f*this%n*xpow*sin(theta)
        else ! deriv==2
            V = V_units*this%m**2*this%n*xpow*(this%n*(2 - x) - 1)
        end if
    end if

    end function TEarlyQuintessence_VofPhi

    function V_early(this, phi) result(V)
    ! The early dark energy part of the potential, without the cosmological constant (units as VofPhi)
    class(TEarlyQuintessence) :: this
    real(dl), intent(in) :: phi
    real(dl) V, x

    x = 2*sin(phi/(2*this%f))**2 ! 1 - cos(phi/f)
    if (this%n_is_int) then
        V = x**this%int_n
    else
        V = x**this%n
    end if
    V = V_units*this%m**2*this%f**2*V

    end function V_early

    function fdeOf(this, a, phi, phidot) result(fde)
    ! Ratio of early dark energy density (excluding the cosmological constant) to total density at a
    class(TEarlyQuintessence) :: this
    real(dl), intent(in) :: a, phi, phidot
    real(dl) fde, a2, grho_early

    a2 = a**2
    grho_early = a2*(0.5d0*phidot**2 + a2*this%V_early(phi)) ! 8*pi*G*rho*a^4
    fde = grho_early/(this%State%grho_no_de(a) + this%frac_lambda0*this%grhov*a2**2 + grho_early)

    end function fdeOf

    subroutine TEarlyQuintessence_Init(this, State)
    class(TEarlyQuintessence), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State
    real(dl) a_c, fde_c, f_in, m_in, phi0, phidot0, H0_shift
    logical has_peak, OK
    type(TTimer) :: Timer
    character(len=256) :: msg

    ! Make interpolation table, etc,
    ! At this point massive neutrinos have been initialized
    ! so grho_no_de can be used to get density and pressure of other components at scale factor a

    call this%TQuintessence%Init(State)

    ! (written so that NaN values fail)
    if (.not. (this%n >= 1 .and. this%f > 0 .and. this%m > 0 .and. this%npoints >= 10 .and. &
        this%min_steps_per_osc >= 1 .and. this%astart > 0 .and. this%astart < 1 .and. this%integrate_tol > 0)) then
        call GlobalError('TEarlyQuintessence: invalid parameters (need n >= 1, f > 0, m > 0)', error_darkenergy)
        return
    end if
    this%int_n = nint(this%n)
    this%n_is_int = abs(this%n - this%int_n) < 1.e-12_dl

    if (this%use_zc) then
        if (.not. (this%zc > 0 .and. this%zc < 1/this%astart - 1)) then
            ! cannot find a peak before the start of integration
            call GlobalError('TEarlyQuintessence: zc must be positive and less than 1/astart - 1', error_darkenergy)
            return
        end if
        if (.not. (this%fde_zc > 0 .and. this%fde_zc < 1)) then
            call GlobalError('TEarlyQuintessence: fde_zc must be between 0 and 1', error_darkenergy)
            return
        end if
        ! Find underlying parameters m,f to give specified zc and fde_zc (peak early dark energy fraction)
        ! Input m,f are used as starting values for search
        if (this%DebugLevel > 0) call Timer%Start()
        f_in = this%f
        m_in = this%m
        call this%MatchZcFde(OK)
        if (.not. OK) then
            ! leave the input values, not those of the last trial
            this%f = f_in
            this%m = m_in
            call GlobalError('TEarlyQuintessence ERROR finding solution for fde, zc', error_darkenergy)
            return
        end if
        if (this%DebugLevel > 0) call Timer%WriteTime('Timing for parameter fitting')
    end if

    call this%Evolve(.true., has_peak, a_c, fde_c, OK)
    if (.not. OK) then
        if (global_error_flag == 0) &
            call GlobalError('TEarlyQuintessence: error evolving the background field', error_darkenergy)
        return
    end if
    call this%SetSplines()
    call this%SetPerturbationSwitch()

    ! The input H0 fixes the cosmological constant as if all the dark energy today were in it. Early dark energy
    ! remaining today (e.g. zc of order 1, or n = 1 where it dilutes like matter), and frac_lambda0 /= 1 (which
    ! can be used to compensate), change H(z=0) from the input H0
    call this%ValsAta(1._dl, phi0, phidot0)
    H0_shift = 1 + (0.5_dl*phidot0**2 + this%V_early(phi0) + (this%frac_lambda0 - 1)*this%grhov) &
        /this%State%grhocrit
    if (H0_shift > 0) then
        H0_shift = sqrt(H0_shift) - 1
    else if (H0_shift <= 0) then
        H0_shift = -1 ! no positive H(z=0) (NaN is left to fail the check below)
    end if
    if (.not. (abs(H0_shift) <= ede_H0_shift_error)) then
        write(msg, '(a, es10.2, a)') 'TEarlyQuintessence: the dark energy density today changes H(z=0) by', &
            H0_shift, ' relative to the input H0'
        call GlobalError(trim(msg), error_darkenergy)
        return
    else if (abs(H0_shift) > ede_H0_shift_warn .and. print_fortran_warnings) then
        write(*, '(a, es10.2, a)') 'Warning: the dark energy density today changes H(z=0) by', H0_shift, &
            ' relative to the input H0'
    end if

    if (abs(this%n - 2) < ede_resonance_width .and. print_fortran_warnings) then
        ! The field oscillates with constant conformal frequency omega in a quartic potential, so perturbations with
        ! k close to 1.5*omega grow exponentially until today
        write(*, '(a)') 'Warning: EarlyQuintessence with n close to 2 can have resonant growth of perturbations, ' // &
            'so linear results (including C_l at L < 300) may be unreliable'
    end if

    if (.not. this%use_zc) then
        ! Outputs: redshift and early dark energy fraction of the (first) peak
        if (has_peak) then
            this%zc = 1/a_c - 1
            this%fde_zc = fde_c
        else
            if (this%DebugLevel > 0) write(*, *) 'TEarlyQuintessence: NO PEAK '
            this%zc = -1
            this%fde_zc = 0
        end if
    end if
    if (this%DebugLevel > 0) then
        write(*, *) 'TEarlyQuintessence f, m = ', this%f, this%m
        if (has_peak) write(*, *) 'TEarlyQuintessence zc, fde peak', 1/a_c - 1, fde_c
        write(*, *) 'TEarlyQuintessence background table size', size(this%sampled_a)
    end if

    end subroutine TEarlyQuintessence_Init

    subroutine Evolve(this, make_table, has_peak, a_c, fde_c, OK)
    ! Evolve the background field from astart, in nbins equal steps in log a.
    ! If make_table, evolve to a=1 and set the sampled arrays for interpolation; each log step is then split into
    ! equal steps in a where needed to have at least min_steps_per_osc steps between field turning points.
    ! Otherwise just evolve until the (first) peak of the early dark energy density fraction is found.
    ! The peak is at scale factor a_c with density fraction fde_c if has_peak.
    class(TEarlyQuintessence), intent(inout) :: this
    logical, intent(in) :: make_table
    logical, intent(out) :: has_peak, OK
    real(dl), intent(out) :: a_c, fde_c
    integer, parameter :: NumEqs = 2
    integer, parameter :: max_points = 5000000 ! needing more than this is much too slow to use in practice
    type(TRungeKutta75) :: rk
    real(dl) w(NumEqs, rk75_nwork), y(NumEqs), y_last(NumEqs), y_last2(NumEqs)
    real(dl) loga, loga_hi, loga_end, loga_last, loga_last2, a, a_lo, a_hi
    real(dl) fde, fde_last, da_osc, last_turn_a, lastsign, nsteps
    real(dl), allocatable :: table(:, :), tmp(:, :)
    integer ind, bin, j, nsub, ix

    OK = .false.
    has_peak = .false.
    a_c = 0
    fde_c = 0

    this%log_astart = log(this%astart)
    this%nbins = this%npoints - 1
    this%dloga = -this%log_astart/this%nbins

    a = this%astart
    loga = this%log_astart
    y(1) = this%theta_i*this%f
    y(2) = this%astart**3*this%phidot_start(y(1))
    fde = this%fdeOf(a, y(1), y(2)/a**2)
    ix = 1
    if (make_table) then
        if (allocated(this%bin_start)) deallocate(this%bin_start)
        allocate(this%bin_start(this%nbins + 1))
        allocate(table(4, this%nbins + 1))
        table(:, 1) = [a, y(1), y(2)/a**2, fde]
    end if

    ! Steps can be longer than the spacing of the table, which is then interpolated. Errors are relative to the size of
    ! the field, or once oscillating to its amplitude, which can decrease by orders of magnitude.
    rk%dense_limit = 0
    rk%max_step_size = 0.5_dl
    rk%error_floor = error_floor_fac*abs(y(1))
    ind = 1
    da_osc = 0 ! separation in a of the last two turning points of the field; zero if not started oscillating
    last_turn_a = a
    lastsign = 0
    y_last = y
    y_last2 = y
    loga_last = loga
    loga_last2 = loga
    fde_last = fde

    do bin = 1, this%nbins
        a_lo = a
        if (bin == this%nbins) then
            loga_hi = 0
        else
            loga_hi = this%log_astart + bin*this%dloga
        end if
        a_hi = exp(loga_hi)
        nsub = 1
        if (make_table) then
            this%bin_start(bin) = ix
            if (da_osc > 0) then
                ! Step size getting too big to sample oscillations well
                nsteps = (a_hi - a_lo)*this%min_steps_per_osc/da_osc
                if (ix + nsteps > max_points) then
                    call GlobalError('TEarlyQuintessence: field oscillations are too fast to sample', error_darkenergy)
                    return
                end if
                nsub = max(1, ceiling(nsteps))
            end if
            if (ix + nsub > size(table, 2)) then
                allocate(tmp(4, 2*(ix + nsub)))
                tmp(:, 1:ix) = table(:, 1:ix)
                call move_alloc(tmp, table)
            end if
        end if
        do j = 1, nsub
            if (j == nsub) then
                a = a_hi
                loga_end = loga_hi
            else
                a = a_lo + (a_hi - a_lo)*j/nsub
                loga_end = log(a)
            end if
            call RungeKutta75(this, NumEqs, EvolveBackgroundLog, loga, y, loga_end, this%integrate_tol, ind, &
                rk, NumEqs, w)
            if (ind < 0 .or. global_error_flag /= 0) return
            fde = this%fdeOf(a, y(1), y(2)/a**2)
            ix = ix + 1
            if (make_table) table(:, ix) = [a, y(1), y(2)/a**2, fde]
            if (y(2)*lastsign < 0) then
                ! derivative has changed sign. Use to probe any oscillation scale:
                da_osc = a - last_turn_a
                last_turn_a = a
                rk%error_floor = error_floor_fac*abs(y(1))
            end if
            if (y(2) /= 0) lastsign = y(2)
            if (.not. has_peak .and. ix > 2 .and. fde < fde_last) then
                ! Peak is somewhere in the last two steps
                has_peak = this%fde_peak(loga_last2, y_last2, loga, a_c, fde_c)
                if (.not. has_peak) return
                if (.not. make_table) then
                    OK = .true.
                    return
                end if
            end if
            y_last2 = y_last
            loga_last2 = loga_last
            y_last = y
            loga_last = loga
            fde_last = fde
        end do
    end do

    if (make_table) then
        this%bin_start(this%nbins + 1) = ix
        if (allocated(this%sampled_a)) deallocate(this%sampled_a)
        if (allocated(this%phi_a)) deallocate(this%phi_a)
        if (allocated(this%phidot_a)) deallocate(this%phidot_a)
        if (allocated(this%fde)) deallocate(this%fde)
        allocate(this%sampled_a(ix), this%phi_a(ix), this%phidot_a(ix), this%fde(ix))
        this%sampled_a = table(1, 1:ix)
        this%phi_a = table(2, 1:ix)
        this%phidot_a = table(3, 1:ix)
        this%fde = table(4, 1:ix)
    end if
    OK = .true.

    end subroutine Evolve

    subroutine SetPerturbationSwitch(this)
    ! Set when evolving the field perturbations can be stopped (in matter domination, where the early dark energy
    ! density fraction fde is small).
    ! The sub-horizon solution has fractional errors of order (rate/k)^2, for rate the larger of the expansion
    ! and background field oscillation rates, giving errors of order fde*(rate/k)^2 in the total perturbations.
    ! Neglecting the field perturbations entirely gives errors of order fde.
    ! Uses the largest value of the estimates at later times, so that perturbations are never turned back on.
    class(TEarlyQuintessence), intent(inout) :: this
    ! Safety factor for the sub-horizon error estimate: the errors in the matter and CMB power spectra accumulate over
    ! time, and for steep potentials (n >= 4) are up to 100 times the instantaneous estimate
    real(dl), parameter :: rate_fac = 300._dl
    real(dl), parameter :: neglect_fac = 0.01_dl ! safety factor for neglecting perturbations entirely
    real(dl), parameter :: min_a_over_aeq = 10._dl
    real(dl) tol, a, a_eq, fde_max, err_max, grhov_t, rate2
    integer bin, ix

    if (allocated(this%k2_perturb_off)) deallocate(this%k2_perturb_off)
    allocate(this%k2_perturb_off(this%nbins))
    this%a_perturb_off = 2._dl
    tol = this%late_perturbation_tol/this%State%CP%Accuracy%AccuracyBoost
    if (tol <= 0) return

    a_eq = (this%State%grhog + this%State%grhornomass + sum(this%State%grhormass))/ &
        (this%State%grhoc + this%State%grhob)
    fde_max = 0
    err_max = 0
    ix = size(this%fde)
    do bin = this%nbins, 1, -1
        ! maximum from start of this log step onwards
        do while (ix >= this%bin_start(bin))
            a = this%sampled_a(ix)
            fde_max = max(fde_max, this%fde(ix))
            ! (as BackgroundDensityAndPressure, at a table point)
            grhov_t = this%phidot_a(ix)**2/2 + a**2*this%VofPhi(this%phi_a(ix), 0)
            ! adotoa^2 and mass^2 of the field perturbation
            rate2 = (this%State%grho_no_de(a)/a**2 + grhov_t)/3 + a**2*abs(this%VofPhi(this%phi_a(ix), 2))
            err_max = max(err_max, fde_max*rate2)
            ix = ix - 1
        end do
        if (fde_max < tol*neglect_fac) then
            this%k2_perturb_off(bin) = 0
        else if (a > min_a_over_aeq*a_eq) then
            this%k2_perturb_off(bin) = rate_fac*err_max/tol
        else
            this%k2_perturb_off(bin) = huge(1._dl)
        end if
        if (this%k2_perturb_off(bin) < huge(1._dl)) this%a_perturb_off = a
    end do

    end subroutine SetPerturbationSwitch

    function TEarlyQuintessence_LatePerturbationApprox(this, a, k) result(approx)
    class(TEarlyQuintessence), intent(in) :: this
    real(dl), intent(in) :: a, k
    integer :: approx
    integer bin

    approx = perturb_evolve
    if (a > this%a_perturb_off) then
        bin = min(int((log(a) - this%log_astart)/this%dloga) + 1, this%nbins)
        if (this%k2_perturb_off(bin) == 0) then
            approx = perturb_neglect
        else if (k**2 > this%k2_perturb_off(bin)) then
            approx = perturb_subhorizon
        end if
    end if

    end function TEarlyQuintessence_LatePerturbationApprox

    subroutine TEarlyQuintessence_LatePerturbationApproxModes(this, a, k, approx)
    ! As TEarlyQuintessence_LatePerturbationApprox for each k, finding the log a bin once
    class(TEarlyQuintessence), intent(in) :: this
    real(dl), intent(in) :: a, k(:)
    integer, intent(out) :: approx(:)
    integer bin

    approx = perturb_evolve
    if (a > this%a_perturb_off) then
        bin = min(int((log(a) - this%log_astart)/this%dloga) + 1, this%nbins)
        if (this%k2_perturb_off(bin) == 0) then
            approx = perturb_neglect
        else
            where (k**2 > this%k2_perturb_off(bin)) approx = perturb_subhorizon
        end if
    end if

    end subroutine TEarlyQuintessence_LatePerturbationApproxModes

    logical function fde_peak(this, loga_lo, y_lo, loga_hi, a_c, fde_c)
    ! Find the peak of the early dark energy density fraction between loga_lo, where the field variables are y_lo,
    ! and loga_hi. Golden section search for the maximum, evolving the field from loga_lo (usually in one step, which is
    ! then interpolated).
    class(TEarlyQuintessence) :: this
    real(dl), intent(in) :: loga_lo, y_lo(2), loga_hi
    real(dl), intent(out) :: a_c, fde_c
    real(dl), parameter :: golden = 0.381966011250105_dl, tol = 1e-9_dl
    real(dl) xa, xb, x1, x2, f1, f2
    integer, parameter :: NumEqs = 2
    type(TRungeKutta75) :: rk
    real(dl) w(NumEqs, rk75_nwork), x, y(NumEqs)
    integer ind

    fde_peak = .false.
    xa = loga_lo
    xb = loga_hi
    x1 = xa + golden*(xb - xa)
    x2 = xb - golden*(xb - xa)
    if (.not. fde_at(x1, f1)) return
    if (.not. fde_at(x2, f2)) return
    do while (xb - xa > tol)
        if (f1 > f2) then
            xb = x2
            x2 = x1
            f2 = f1
            x1 = xa + golden*(xb - xa)
            if (.not. fde_at(x1, f1)) return
        else
            xa = x1
            x1 = x2
            f1 = f2
            x2 = xb - golden*(xb - xa)
            if (.not. fde_at(x2, f2)) return
        end if
    end do
    if (f1 > f2) then
        a_c = exp(x1)
        fde_c = f1
    else
        a_c = exp(x2)
        fde_c = f2
    end if
    fde_peak = .true.

    contains

    logical function fde_at(loga, fde)
    real(dl), intent(in) :: loga
    real(dl), intent(out) :: fde
    real(dl) a

    if (.not. rk%step_valid .or. loga < rk%step_x0) then
        rk = TRungeKutta75(dense_limit=loga_hi, step=loga_hi - loga_lo, error_floor=error_floor_fac*abs(y_lo(1)))
        y = y_lo
        x = loga_lo
        ind = 1
    end if
    call RungeKutta75(this, NumEqs, EvolveBackgroundLog, x, y, loga, this%integrate_tol, ind, rk, NumEqs, w)
    fde_at = ind >= 0 .and. global_error_flag == 0
    a = exp(loga)
    fde = this%fdeOf(a, y(1), y(2)/a**2)

    end function fde_at

    end function fde_peak

    subroutine MatchZcFde(this, OK)
    ! Find the m and f that give the required zc and fde_zc (redshift and value of the peak early dark energy
    ! density fraction), starting from the input values.
    ! Newton iteration for log(fde_zc/(1-fde_zc)), log(1+zc) as function of log(f), log(m), using a
    ! finite-difference Jacobian with Broyden updates. Does not assume anything about the form of the potential,
    ! except for an alternative starting guess if the input values are not close.
    class(TEarlyQuintessence), intent(inout) :: this
    logical, intent(out) :: OK
    real(dl), parameter :: tol = 1e-7_dl, fd_step = 1e-2_dl, max_step = 20._dl
    real(dl), parameter :: max_start_err = 2._dl ! use the starting guess if input values are further off than this
    integer, parameter :: max_evals = 100
    real(dl) x(2), xnew(2), F(2), Fnew(2), J(2, 2), dx(2), dF(2), det, step, a, H, V, scale
    integer i, nevals
    logical has_J, fresh_J, improved, start_OK

    OK = .false.
    nevals = 0
    x = [log(this%f), log(this%m)]
    start_OK = this%ZcFdeResidual(x, F, nevals)
    if (.not. start_OK .or. maxval(abs(F)) > max_start_err) then
        ! No peak using the input values, or it is far from that required. Try a guess with mass scale from the
        ! expansion rate H at zc (when the field starts to roll), and f to give the required density at zc
        a = 1/(1 + this%zc)
        H = sqrt(this%State%grho_no_de(a)/3)/a**2
        xnew = x
        xnew(2) = log(3*H*Tpl/MPC_in_sec)
        this%f = 1
        this%m = exp(xnew(2))
        V = this%V_early(this%theta_i)
        if (V > 0) then
            ! scale m so that the effective mass^2, 2V/phi^2, is (3H)^2: much less than m^2 for small theta_i
            scale = 2*V/(V_units*(this%m*this%theta_i)**2)
            xnew(2) = xnew(2) - log(scale)/2
            xnew(1) = log(H*sqrt(3*this%fde_zc/(1 - this%fde_zc)/(V/scale)))
        end if
        if (this%ZcFdeResidual(xnew, Fnew, nevals)) then
            if (.not. start_OK .or. maxval(abs(Fnew)) < maxval(abs(F))) then
                x = xnew
                F = Fnew
                start_OK = .true.
            end if
        end if
        if (.not. start_OK) return
    end if
    has_J = .false.
    fresh_J = .false.
    do while (maxval(abs(F)) > tol)
        if (nevals > max_evals) return
        if (.not. has_J) then
            do i = 1, 2
                xnew = x
                xnew(i) = x(i) + fd_step
                if (.not. this%ZcFdeResidual(xnew, Fnew, nevals)) then
                    xnew(i) = x(i) - fd_step
                    if (.not. this%ZcFdeResidual(xnew, Fnew, nevals)) return
                end if
                J(:, i) = (Fnew - F)/(xnew(i) - x(i))
            end do
            has_J = .true.
            fresh_J = .true.
        end if
        det = J(1, 1)*J(2, 2) - J(1, 2)*J(2, 1)
        improved = .false.
        if (abs(det) > 1e-30_dl) then
            dx(1) = -(J(2, 2)*F(1) - J(1, 2)*F(2))/det
            dx(2) = -(J(1, 1)*F(2) - J(2, 1)*F(1))/det
            step = min(1._dl, max_step/maxval(abs(dx)))
            do while (step > 1e-3_dl)
                ! Reduce the step if there is no peak or the match gets worse
                xnew = x + step*dx
                if (this%ZcFdeResidual(xnew, Fnew, nevals)) then
                    improved = maxval(abs(Fnew)) < maxval(abs(F))
                    if (improved) exit
                end if
                step = step/4
            end do
        end if
        if (improved) then
            dx = xnew - x
            dF = Fnew - F - matmul(J, dx)
            do i = 1, 2
                J(:, i) = J(:, i) + dF*dx(i)/sum(dx**2)
            end do
            x = xnew
            F = Fnew
            fresh_J = .false.
        else if (fresh_J) then
            return
        else
            ! Broyden approximation may have become inaccurate, recalculate
            has_J = .false.
        end if
    end do
    this%f = exp(x(1))
    this%m = exp(x(2))
    if (this%DebugLevel > 0) write(*, *) 'TEarlyQuintessence: matched zc, fde_zc; evolutions used: ', nevals
    OK = .true.

    end subroutine MatchZcFde

    logical function ZcFdeResidual(this, x, F, nevals)
    ! Differences F of log(fde_zc/(1-fde_zc)) and log(1+zc) from the required values, for log(f) = x(1),
    ! log(m) = x(2). False if there is no peak
    class(TEarlyQuintessence), intent(inout) :: this
    real(dl), intent(in) :: x(2)
    real(dl), intent(out) :: F(2)
    integer, intent(inout) :: nevals
    real(dl) a_c, fde_c
    logical has_peak, OK

    nevals = nevals + 1
    this%f = exp(x(1))
    this%m = exp(x(2))
    call this%Evolve(.false., has_peak, a_c, fde_c, OK)
    ZcFdeResidual = has_peak .and. OK
    if (ZcFdeResidual) ZcFdeResidual = fde_c > 0 .and. fde_c < 1 .and. a_c > 0
    if (ZcFdeResidual) then
        ! ratio to the density of the other components, which also behaves well when fde_zc is close to one
        F(1) = log(fde_c/(1 - fde_c)*(1 - this%fde_zc)/this%fde_zc)
        F(2) = -log(a_c*(1 + this%zc))
        if (this%DebugLevel > 1) write(*, *) 'search f, m, zc, fde_zc', this%f, this%m, 1/a_c - 1, fde_c
    else
        F = 0
    end if

    end function ZcFdeResidual

    subroutine TEarlyQuintessence_ReadParams(this, Ini)
    use IniObjects
    class(TEarlyQuintessence) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyModel%ReadParams(Ini)
    call Ini%Read('EarlyQuintessence_n', this%n)
    call Ini%Read('EarlyQuintessence_f', this%f)
    call Ini%Read('EarlyQuintessence_m', this%m)
    call Ini%Read('EarlyQuintessence_theta_i', this%theta_i)
    call Ini%Read('EarlyQuintessence_frac_lambda0', this%frac_lambda0)
    call Ini%Read('EarlyQuintessence_use_zc', this%use_zc)
    ! zc and fde_zc must be set if use_zc (checked in Init)
    call Ini%Read('EarlyQuintessence_zc', this%zc)
    call Ini%Read('EarlyQuintessence_fde_zc', this%fde_zc)
    call Ini%Read('EarlyQuintessence_astart', this%astart)
    call Ini%Read('EarlyQuintessence_integrate_tol', this%integrate_tol)
    call Ini%Read('EarlyQuintessence_npoints', this%npoints)
    call Ini%Read('EarlyQuintessence_min_steps_per_osc', this%min_steps_per_osc)
    call Ini%Read('EarlyQuintessence_late_perturbation_tol', this%late_perturbation_tol)
    call Ini%Read('EarlyQuintessence_DebugLevel', this%DebugLevel)

    end subroutine TEarlyQuintessence_ReadParams

    function TEarlyQuintessence_PythonClass()
    character(len=:), allocatable :: TEarlyQuintessence_PythonClass

    TEarlyQuintessence_PythonClass = 'EarlyQuintessence'

    end function TEarlyQuintessence_PythonClass

    subroutine TEarlyQuintessence_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TEarlyQuintessence), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TEarlyQuintessence_SelfPointer

    function TEarlyQuintessence_assume_scale_indep_lowz_growth(this)
    ! Unlike a generic slowly-rolling TQuintessence, this field oscillates near zc, where the
    ! effective mass a^2*V'' can be comparable to or exceed k^2 for matter-power-relevant scales
    ! (the same physics that gives TAxionEffectiveFluid's fluid approximation a scale-dependent
    ! effective sound speed). For the intended models the early component's density fraction is
    ! only significant close to zc and negligible by z=0 (frac_lambda0 ~ 1), and this method only
    ! has to hold for the low redshifts relevant for late-time structure (see
    ! TDarkEnergyModel_assume_scale_indep_lowz_growth), well below zc for the intended use of this
    ! class. So scale-independent low-z growth applies for high zc (input, or found from the background
    ! evolution if use_zc is false), but not for n < 2, where the field redshifts no faster than radiation
    ! (n=1 like matter), leaving percent-level early dark energy at low z.
    ! (Not tested on the density itself, to avoid a switch inside a usual parameter range.)
    class(TEarlyQuintessence) :: this
    logical :: TEarlyQuintessence_assume_scale_indep_lowz_growth

    TEarlyQuintessence_assume_scale_indep_lowz_growth = this%zc > 50._dl .and. this%n >= 2

    end function TEarlyQuintessence_assume_scale_indep_lowz_growth

    ! Old example code for models that need to search for initial conditions giving the required Omega_de today:
    !
    ! initial_phi = 10  !  0.3*grhom/m**3
    ! initial_phi2 = 100 !   6*grhom/m**3
    !
    !!           initial_phi  = 65 !  0.3*grhom/m**3
    !!           initial_phi2 = 65 !   6*grhom/m**3
    !
    ! astart = 1d-9
    !
    !!See if initial conditions are giving correct omega_de now
    ! atol = 1d-8
    ! initial_phidot = astart*this%phidot_start(this%initial_phi)
    ! om1 = this%GetOmegaFromInitial(astart,initial_phi,initial_phidot, atol)
    !
    ! print*, State%omega_de, 'first trial:', om1
    ! if (abs(om1-State%omega_de > this%omega_tol)) then
    !    !if not, do binary search in the interval
    !    OK = .false.
    !    initial_phidot = astart*this%phidot_start(initial_phi2)
    !    om2 = this%GetOmegaFromInitial(astart,initial_phi2,initial_phidot, atol)
    !    if (om1 > State%omega_de .or. om2 < State%omega_de) then
    !        write (*,*) 'initial phi values must bracket required value.  '
    !        write (*,*) 'om1, om2 = ', real(om1), real(om2)
    !        stop
    !    end if
    !    do iter=1,100
    !        deltaphi = initial_phi2-initial_phi
    !        phi = initial_phi + deltaphi/2
    !        initial_phidot = astart*Quint_phidot_start(phi)
    !        om = this%GetOmegaFromInitial(astart,phi,initial_phidot,atol)
    !        if (om < State%omega_de) then
    !            om1 = om
    !            initial_phi = phi
    !        else
    !            om2 = om
    !            initial_phi2 = phi
    !        end if
    !        if (om2-om1 < 1d-3) then
    !            OK = .true.
    !            initial_phi = (initial_phi2 + initial_phi)/2
    !            if (FeedbackLevel > 0) write(*,*) 'phi_initial = ',initial_phi
    !            exit
    !        end if
    !
    !    end do !iterations
    !    if (.not. OK) stop 'Search for good initial conditions did not converge' !this shouldn't happen
    !
    ! end if !Find initial
    !
    ! real(dl) function GetOmegaFromInitial(this, astart,phi,phidot,atol)
    !!Get omega_de today given particular conditions phi and phidot at a=astart
    ! class(TQuintessence) :: this
    ! real(dl), intent(IN) :: astart, phi,phidot, atol
    ! integer, parameter ::  NumEqs=2
    ! type(TRungeKutta75) :: rk
    ! real(dl) w(NumEqs, rk75_nwork), y(NumEqs), ast
    ! integer ind, i
    !
    ! ast = astart
    ! ind = 1
    ! y(1) = phi
    ! y(2) = phidot*astart**2
    ! call RungeKutta75(this, NumEqs, EvolveBackground, ast, y, 1._dl, atol, ind, rk, NumEqs, w)
    ! call EvolveBackground(this,NumEqs,1._dl,y,w(:,1))
    !
    ! GetOmegaFromInitial = (0.5d0*y(2)**2 + VofPhi(y(1),0))/this%State%grhocrit !(3*adot**2)
    !
    ! end function GetOmegaFromInitial

    end module Quintessence
