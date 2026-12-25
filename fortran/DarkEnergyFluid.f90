
    module DarkEnergyFluid
    use DarkEnergyInterface
    use results
    use constants
    use classes
    implicit none

    type, extends(TDarkEnergyEqnOfState) :: TDarkEnergyFluid
        ! comoving sound speed is always exactly 1 for quintessence
        ! (otherwise assumed constant, though this is almost certainly unrealistic)
    contains
    procedure :: ReadParams => TDarkEnergyFluid_ReadParams
    procedure, nopass :: PythonClass => TDarkEnergyFluid_PythonClass
    procedure, nopass :: SelfPointer => TDarkEnergyFluid_SelfPointer
    procedure :: Init => TDarkEnergyFluid_Init
    procedure :: PerturbedStressEnergy => TDarkEnergyFluid_PerturbedStressEnergy
    procedure :: PerturbedStressEnergyModes => TDarkEnergyFluid_PerturbedStressEnergyModes
    procedure :: PerturbationEvolve => TDarkEnergyFluid_PerturbationEvolve
    procedure :: PerturbationEvolveModes => TDarkEnergyFluid_PerturbationEvolveModes
    procedure :: SupportsBatchedEvolution => TDarkEnergyFluid_SupportsBatchedEvolution
    end type TDarkEnergyFluid

    ! Example implementation of fluid model using specific analytic form
    ! (approximate effective axion fluid model from arXiv:1806.10608, with c_s^2=1 if n=infinity (w_n=1))
    ! This is an example, it's not supposed to be a rigorous model!  (not very well tested)
    type, extends(TDarkEnergyModel) :: TAxionEffectiveFluid
        real(dl) :: w_n = 1._dl ! Effective equation of state when oscillating
        real(dl) :: fde_zc = 0._dl ! energy density fraction at a_c (not the same as peak dark energy fraction)
        real(dl) :: zc = 0._dl ! transition redshift (scale factor a_c)
        real(dl) :: theta_i = const_pi/2 ! Initial value
        ! om is Omega of the early DE component today (assumed to be negligible compared to omega_lambda)
        ! omL is the lambda component of the total dark energy omega
        real(dl), private :: a_c, pow, om, omL, acpow, freq, n ! cached internally
    contains
    procedure :: ReadParams => TAxionEffectiveFluid_ReadParams
    procedure, nopass :: PythonClass => TAxionEffectiveFluid_PythonClass
    procedure, nopass :: SelfPointer => TAxionEffectiveFluid_SelfPointer
    procedure :: Init => TAxionEffectiveFluid_Init
    procedure :: w_de => TAxionEffectiveFluid_w_de
    procedure :: grho_de => TAxionEffectiveFluid_grho_de
    procedure :: PerturbedStressEnergy => TAxionEffectiveFluid_PerturbedStressEnergy
    procedure :: PerturbedStressEnergyModes => TAxionEffectiveFluid_PerturbedStressEnergyModes
    procedure :: PerturbationEvolve => TAxionEffectiveFluid_PerturbationEvolve
    procedure :: PerturbationEvolveModes => TAxionEffectiveFluid_PerturbationEvolveModes
    procedure, private :: PerturbationCoefficients => TAxionEffectiveFluid_PerturbationCoefficients
    procedure :: assume_scale_indep_lowz_growth => TAxionEffectiveFluid_assume_scale_indep_lowz_growth
    procedure :: SupportsBatchedEvolution => TAxionEffectiveFluid_SupportsBatchedEvolution
    procedure :: SmoothEvolution => TAxionEffectiveFluid_SmoothEvolution
    end type TAxionEffectiveFluid

    contains

    subroutine TDarkEnergyFluid_ReadParams(this, Ini)
    use IniObjects
    class(TDarkEnergyFluid) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyEqnOfState%ReadParams(Ini)
    this%cs2_lam = Ini%Read_Double('cs2_lam', 1.d0)

    end subroutine TDarkEnergyFluid_ReadParams

    function TDarkEnergyFluid_PythonClass()
    character(len=:), allocatable :: TDarkEnergyFluid_PythonClass

    TDarkEnergyFluid_PythonClass = 'DarkEnergyFluid'

    end function TDarkEnergyFluid_PythonClass

    subroutine TDarkEnergyFluid_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TDarkEnergyFluid), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TDarkEnergyFluid_SelfPointer

    subroutine TDarkEnergyFluid_Init(this, State)
    use classes
    class(TDarkEnergyFluid), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State

    call this%TDarkEnergyEqnOfState%Init(State)
    if (global_error_flag /= 0) return

    if (this%is_cosmological_constant) then
        this%num_perturb_equations = 0
    else
        if (this%use_tabulated_w) then
            if (any(this%equation_of_state%F < -1) .and. any(this%equation_of_state%F > -1)) then
                call GlobalError('Fluid dark energy model does not allow w crossing -1', error_darkenergy)
                return
            end if
        else if (this%wa /= 0 .and. ((1 + this%w_lam < -1.e-6_dl .and. 1 + this%w_lam + this%wa > 1.e-6_dl) .or. &
            (1 + this%w_lam > 1.e-6_dl .and. 1 + this%w_lam + this%wa < -1.e-6_dl))) then
            ! w(a) = w + wa(1-a) is monotonic, so crosses -1 only if its values at a = 1 and a = 0 are either side
            call GlobalError('Fluid dark energy model does not allow w crossing -1', error_darkenergy)
            return
        end if
        this%num_perturb_equations = 2
    end if

    end subroutine TDarkEnergyFluid_Init

    subroutine TDarkEnergyFluid_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TDarkEnergyFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    if (this%no_perturbations) then
        dgrhoe = 0
        dgqe = 0
    else
        dgrhoe = ay(w_ix)*grhov_t
        dgqe = ay(w_ix + 1)*grhov_t*(1 + w)
    end if

    end subroutine TDarkEnergyFluid_PerturbedStressEnergy

    subroutine TDarkEnergyFluid_PerturbedStressEnergyModes(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TDarkEnergyFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe(:), dgqe(:)
    real(dl), intent(in) :: a, dgq(:), dgrho(:), grho, grhov_t, w, gpres_noDE, etak(:), adotoa, k(:), kf1(:)
    real(dl), intent(in) :: ay(:, :)
    real(dl), intent(inout) :: ayprime(:, :)
    integer, intent(in) :: w_ix

    if (this%no_perturbations) then
        dgrhoe = 0
        dgqe = 0
    else
        dgrhoe = ay(:, w_ix)*grhov_t
        dgqe = ay(:, w_ix + 1)*(grhov_t*(1 + w))
    end if

    end subroutine TDarkEnergyFluid_PerturbedStressEnergyModes

    subroutine TDarkEnergyFluid_PerturbationEvolve(this, ayprime, w, w_ix, &
        a, adotoa, k, z, y)
    class(TDarkEnergyFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, w, k, z, y(:)
    integer, intent(in) :: w_ix
    real(dl) :: dw_dloga

    dw_dloga = Fluid_dw_dloga(this, a)
    call FluidPerturbationEvolve(this%cs2_lam, w, dw_dloga, adotoa, k, z, &
        y(w_ix), y(w_ix + 1), ayprime(w_ix), ayprime(w_ix + 1))

    end subroutine TDarkEnergyFluid_PerturbationEvolve

    subroutine TDarkEnergyFluid_PerturbationEvolveModes(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    class(TDarkEnergyFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:, :)
    real(dl), intent(in) :: a, adotoa, k(:), z(:), y(:, :), w
    integer, intent(in) :: w_ix
    real(dl) :: dw_dloga

    dw_dloga = Fluid_dw_dloga(this, a)
    call FluidPerturbationEvolve(this%cs2_lam, w, dw_dloga, adotoa, k, z, &
        y(:, w_ix), y(:, w_ix + 1), ayprime(:, w_ix), ayprime(:, w_ix + 1))

    end subroutine TDarkEnergyFluid_PerturbationEvolveModes

    real(dl) function Fluid_dw_dloga(this, a) result(dw_dloga)
    class(TDarkEnergyFluid), intent(in) :: this
    real(dl), intent(in) :: a
    real(dl) :: loga

    dw_dloga = 0._dl
    if (this%use_tabulated_w) then
        loga = log(a)
        if (loga > this%equation_of_state%Xmin_interp .and. loga < this%equation_of_state%Xmax_interp) then
            dw_dloga = this%equation_of_state%Derivative(loga)
        end if
    else if (this%wa /= 0) then
        dw_dloga = -this%wa*a
    end if

    end function Fluid_dw_dloga

    elemental subroutine FluidPerturbationEvolve(cs2_lam, w, dw_dloga, adotoa, k, z, &
        clx, v, clxdot, vdot)
    ! Derivatives of the density and velocity perturbations, for one or an array of modes
    real(dl), intent(in) :: cs2_lam, w, dw_dloga, adotoa, k, z, clx, v
    real(dl), intent(out) :: clxdot, vdot
    real(dl) :: Hv3_over_k, one_plus_w, ramp, cs2
    real(dl), parameter :: w_freeze = 1e-6_dl

    ! The limited sound speed must be used in all terms: the oscillations are only stable for any cs2 as terms cancel
    cs2 = min(cs2_lam, (max_sound_k_aH*adotoa/k)**2)
    one_plus_w = 1 + w
    Hv3_over_k = 3*adotoa*v/k
    ! density perturbation
    clxdot = -3*adotoa*(cs2 - w)*(clx + one_plus_w*Hv3_over_k) &
        - one_plus_w*k*(v + z) - adotoa*dw_dloga*Hv3_over_k
    ! velocity: the equation is singular as 1 + w -> 0, so the velocity is frozen for abs(1 + w) <= w_freeze/2.
    ! Between w_freeze/2 and w_freeze it is switched on continuously (cubic smoothstep): a jump in the derivatives
    ! where w(a) crosses the threshold stops the integrator (error -3) at tight tolerances.
    ramp = (abs(one_plus_w) - w_freeze/2)/(w_freeze/2)
    if (ramp > 0) then
        vdot = -adotoa*(1 - 3*cs2)*v + k*cs2*clx/one_plus_w
        if (ramp < 1) vdot = ramp**2*(3 - 2*ramp)*vdot
    else
        vdot = 0
    end if

    end subroutine FluidPerturbationEvolve

    function TDarkEnergyFluid_SupportsBatchedEvolution(this) result(OK)
    class(TDarkEnergyFluid), intent(in) :: this
    logical OK

    OK = .true.

    end function TDarkEnergyFluid_SupportsBatchedEvolution

    subroutine TAxionEffectiveFluid_ReadParams(this, Ini)
    use IniObjects
    class(TAxionEffectiveFluid) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyModel%ReadParams(Ini)
    if (Ini%HasKey('AxionEffectiveFluid_a_c')) then
        error stop 'AxionEffectiveFluid inputs changed to AxionEffectiveFluid_fde_zc and AxionEffectiveFluid_zc'
    end if
    this%w_n = Ini%Read_Double('AxionEffectiveFluid_w_n')
    this%fde_zc = Ini%Read_Double('AxionEffectiveFluid_fde_zc')
    this%zc = Ini%Read_Double('AxionEffectiveFluid_zc')
    call Ini%Read('AxionEffectiveFluid_theta_i', this%theta_i)

    end subroutine TAxionEffectiveFluid_ReadParams

    function TAxionEffectiveFluid_PythonClass()
    character(len=:), allocatable :: TAxionEffectiveFluid_PythonClass

    TAxionEffectiveFluid_PythonClass = 'AxionEffectiveFluid'

    end function TAxionEffectiveFluid_PythonClass

    subroutine TAxionEffectiveFluid_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TAxionEffectiveFluid), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TAxionEffectiveFluid_SelfPointer

    subroutine TAxionEffectiveFluid_Init(this, State)
    use classes
    class(TAxionEffectiveFluid), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State
    real(dl) :: grho_rad, F, p, mu, xc, n

    select type (State)
    class is (CAMBdata)
        if (.not. (this%fde_zc >= 0 .and. this%fde_zc < 1 .and. this%zc > 0 .and. this%zc < huge(1._dl))) then
            call GlobalError('AxionEffectiveFluid: need 0 <= fde_zc < 1 and finite zc > 0', error_darkenergy)
            return
        end if
        if (.not. (this%w_n >= 0 .and. this%w_n <= 1)) then
            call GlobalError('AxionEffectiveFluid: need 0 <= w_n <= 1', error_darkenergy)
            return
        end if
        this%is_cosmological_constant = this%fde_zc == 0
        this%pow = 3*(1 + this%w_n)
        this%a_c = 1/(1 + this%zc)
        this%acpow = this%a_c**this%pow
        ! Omega in early de at z=0
        this%om = 2*this%fde_zc/(1 - this%fde_zc)* &
            (State%grho_no_de(this%a_c)/this%a_c**4/State%grhocrit + State%Omega_de)/(1 + 1/this%acpow)
        this%omL = State%Omega_de - this%om ! Omega_de is total dark energy density today
        if (this%is_cosmological_constant) then
            ! no perturbation variables are allocated in this case
            this%num_perturb_equations = 0
            return
        end if
        this%num_perturb_equations = 2
        this%freq = 0
        this%n = 0 ! (not used if w_n = 1)
        if (this%w_n < 0.9999) then
            ! n <> infinity
            if (.not. (this%theta_i > 0 .and. this%theta_i < const_pi)) then
                call GlobalError('AxionEffectiveFluid: theta_i must be between zero and pi', error_darkenergy)
                return
            end if
            ! get (very) approximate result for sound speed parameter; arXiv:1806.10608 Eq 30
            ! (but mu may not exactly agree with what they used)
            n = nint((1 + this%w_n)/(1 - this%w_n))
            if (.not. n >= 1) then
                call GlobalError('AxionEffectiveFluid: w_n must give n = (1+w_n)/(1-w_n) >= 1', error_darkenergy)
                return
            end if
            ! Assume radiation domination, standard neutrino model; H0 factors cancel
            grho_rad = (kappa/c**2*4*sigma_boltz/c**3*State%CP%tcmb**4*Mpc**2 &
                *(1 + default_nnu*7._dl/8*(4._dl/11)**(4._dl/3)))
            xc = this%a_c**2/2/sqrt(grho_rad/3)
            F = 7./8
            p = 1./2
            ! mu = 1/xc*(1 - cos(theta_i))**((1 - n)/2)*sqrt(...); the (1 - cos(theta_i)) powers cancel in freq,
            ! and can overflow separately for large n
            mu = 1/xc*sqrt((1 - F)*(6*p + 2)*this%theta_i/n/sin(this%theta_i))
            this%freq = mu* &
                sqrt(const_pi)*gamma((n + 1)/(2.*n))/gamma(1 + 0.5/n)*2.**(-(n**2 + 1)/(2.*n)) &
                *3.**((1./n - 1)/2)*this%a_c**(-6./(n + 1) + 3) &
                *(this%a_c**(6*n/(n + 1.)) + 1)**(0.5*(1./n - 1))
            this%n = n
        end if
    end select

    end subroutine TAxionEffectiveFluid_Init

    function TAxionEffectiveFluid_w_de(this, a)
    class(TAxionEffectiveFluid) :: this
    real(dl) :: TAxionEffectiveFluid_w_de
    real(dl), intent(in) :: a
    real(dl) :: om_t, apow, apc

    apow = a**this%pow
    apc = apow + this%acpow
    om_t = this%om*(1 + this%acpow)/apc ! early DE contribution to relative density
    TAxionEffectiveFluid_w_de = om_t*(1 + this%w_n)*apow/(apc*(this%omL + om_t)) - 1

    end function TAxionEffectiveFluid_w_de

    function TAxionEffectiveFluid_grho_de(this, a) ! relative density (8 pi G a^4 rho_de /grhov)
    class(TAxionEffectiveFluid) :: this
    real(dl) :: TAxionEffectiveFluid_grho_de, apc
    real(dl), intent(in) :: a

    if (a == 0.d0) then
        TAxionEffectiveFluid_grho_de = 0.d0
    else
        apc = a**this%pow + this%acpow
        TAxionEffectiveFluid_grho_de = (this%omL*apc + this%om*(1 + this%acpow))*a**4 &
            /(apc*(this%omL + this%om))
    end if

    end function TAxionEffectiveFluid_grho_de

    subroutine TAxionEffectiveFluid_PerturbationEvolve(this, ayprime, w, w_ix, &
        a, adotoa, k, z, y)
    class(TAxionEffectiveFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:)
    real(dl), intent(in) :: a, adotoa, w, k, z, y(:)
    integer, intent(in) :: w_ix
    real(dl) :: k2_osc, dlogw_dloga

    call this%PerturbationCoefficients(a, k2_osc, dlogw_dloga)
    call AxionPerturbationEvolve(this%n, k2_osc, dlogw_dloga, w, adotoa, k, z, &
        y(w_ix), y(w_ix + 1), ayprime(w_ix), ayprime(w_ix + 1))

    end subroutine TAxionEffectiveFluid_PerturbationEvolve

    subroutine TAxionEffectiveFluid_PerturbationEvolveModes(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    class(TAxionEffectiveFluid), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:, :)
    real(dl), intent(in) :: a, adotoa, k(:), z(:), y(:, :), w
    integer, intent(in) :: w_ix
    real(dl) :: k2_osc, dlogw_dloga

    call this%PerturbationCoefficients(a, k2_osc, dlogw_dloga)
    call AxionPerturbationEvolve(this%n, k2_osc, dlogw_dloga, w, adotoa, k, z, &
        y(:, w_ix), y(:, w_ix + 1), ayprime(:, w_ix), ayprime(:, w_ix + 1))

    end subroutine TAxionEffectiveFluid_PerturbationEvolveModes

    subroutine TAxionEffectiveFluid_PerturbationCoefficients(this, a, k2_osc, dlogw_dloga)
    ! Time-dependent coefficients of the perturbation equations: k2_osc = 2*(a*omega)^2 for field oscillation
    ! frequency omega (zero if w_n = 1, where the sound speed is one), and dw/dlog a/(1+w)
    class(TAxionEffectiveFluid), intent(in) :: this
    real(dl), intent(in) :: a
    real(dl), intent(out) :: k2_osc, dlogw_dloga
    real(dl) :: apow, apc

    apow = a**this%pow
    apc = apow + this%acpow
    k2_osc = 0
    ! a**(2-6*this%w_n) = a**8/apow**2 since pow = 3*(1+w_n)
    if (this%w_n < 0.9999) k2_osc = 2*this%freq**2*a**8/apow**2
    dlogw_dloga = (this%acpow**2*(this%om + this%omL) + this%om*this%acpow - apow**2*this%omL)*this%pow &
        /(apc*(this%omL*apc + this%om*(1 + this%acpow)))

    end subroutine TAxionEffectiveFluid_PerturbationCoefficients

    elemental subroutine AxionPerturbationEvolve(n, k2_osc, dlogw_dloga, w, adotoa, k, z, clx, u, clxdot, udot)
    ! Derivatives of the density perturbation clx and u=(1+w)v, for one or an array of modes
    real(dl), intent(in) :: n, k2_osc, dlogw_dloga, w, adotoa, k, z, clx, u
    real(dl), intent(out) :: clxdot, udot
    real(dl) :: Hv3_over_k, cs2

    cs2 = 1
    if (k2_osc > 0) cs2 = (k2_osc*(n - 1) + k**2)/(k2_osc*(n + 1) + k**2)
    cs2 = min(cs2, (max_sound_k_aH*adotoa/k)**2)
    Hv3_over_k = 3*adotoa*u/k
    clxdot = -3*adotoa*(cs2 - w)*(clx + Hv3_over_k) - k*u - (1 + w)*k*z - adotoa*dlogw_dloga*Hv3_over_k
    udot = -adotoa*(1 - 3*cs2 - dlogw_dloga)*u + k*cs2*clx

    end subroutine AxionPerturbationEvolve

    subroutine TAxionEffectiveFluid_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TAxionEffectiveFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    dgrhoe = ay(w_ix)*grhov_t
    dgqe = ay(w_ix + 1)*grhov_t

    end subroutine TAxionEffectiveFluid_PerturbedStressEnergy

    subroutine TAxionEffectiveFluid_PerturbedStressEnergyModes(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TAxionEffectiveFluid), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe(:), dgqe(:)
    real(dl), intent(in) :: a, dgq(:), dgrho(:), grho, grhov_t, w, gpres_noDE, etak(:), adotoa, k(:), kf1(:)
    real(dl), intent(in) :: ay(:, :)
    real(dl), intent(inout) :: ayprime(:, :)
    integer, intent(in) :: w_ix

    dgrhoe = ay(:, w_ix)*grhov_t
    dgqe = ay(:, w_ix + 1)*grhov_t

    end subroutine TAxionEffectiveFluid_PerturbedStressEnergyModes

    function TAxionEffectiveFluid_SupportsBatchedEvolution(this) result(OK)
    class(TAxionEffectiveFluid), intent(in) :: this
    logical OK

    OK = .true.

    end function TAxionEffectiveFluid_SupportsBatchedEvolution

    logical function TAxionEffectiveFluid_SmoothEvolution(this)
    ! w(a) and the sound speed are averages over the field oscillations, so only vary on the expansion time scale
    class(TAxionEffectiveFluid), intent(in) :: this

    TAxionEffectiveFluid_SmoothEvolution = .true.

    end function TAxionEffectiveFluid_SmoothEvolution

    function TAxionEffectiveFluid_assume_scale_indep_lowz_growth(this)
    ! cs2 in TAxionEffectiveFluid_PerturbationEvolve is genuinely scale-dependent while the
    ! component oscillates, but that is confined to high redshift.
    class(TAxionEffectiveFluid) :: this
    logical :: TAxionEffectiveFluid_assume_scale_indep_lowz_growth

    TAxionEffectiveFluid_assume_scale_indep_lowz_growth = this%zc > 50._dl

    end function TAxionEffectiveFluid_assume_scale_indep_lowz_growth

    end module DarkEnergyFluid
