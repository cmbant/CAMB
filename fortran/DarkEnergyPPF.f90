    module DarkEnergyPPF
    use DarkEnergyInterface
    use classes
    implicit none

    private

    type, extends(TDarkEnergyEqnOfState) :: TDarkEnergyPPF
        real(dl) :: c_Gamma_ppf = 0.4_dl
    contains
    procedure :: ReadParams => TDarkEnergyPPF_ReadParams
    procedure, nopass :: PythonClass => TDarkEnergyPPF_PythonClass
    procedure :: Init => TDarkEnergyPPF_Init
    procedure :: PerturbedStressEnergy => TDarkEnergyPPF_PerturbedStressEnergy
    procedure :: PerturbedStressEnergyModes => TDarkEnergyPPF_PerturbedStressEnergyModes
    procedure :: diff_rhopi_Add_Term => TDarkEnergyPPF_diff_rhopi_Add_Term
    procedure :: PerturbationEvolveModes => TDarkEnergyPPF_PerturbationEvolveModes
    procedure :: SupportsBatchedEvolution => TDarkEnergyPPF_SupportsBatchedEvolution
    procedure :: MaxRelaxationRate => TDarkEnergyPPF_MaxRelaxationRate
    procedure, nopass :: SelfPointer => TDarkEnergyPPF_SelfPointer
    procedure, private :: setcgammappf
    end type TDarkEnergyPPF

    ! (c_Gamma k/aH)**2 above which Gamma relaxes to its quasi-static value at a fixed rate relative to aH
    real(dl), parameter :: quasi_static_ckH2 = 30._dl

    public TDarkEnergyPPF

    contains

    subroutine TDarkEnergyPPF_ReadParams(this, Ini)
    use IniObjects
    class(TDarkEnergyPPF) :: this
    class(TIniFile), intent(in) :: Ini

    call this%TDarkEnergyEqnOfState%ReadParams(Ini)
    this%cs2_lam = Ini%Read_Double('cs2_lam', 1.d0)
    if (this%cs2_lam /= 1._dl) error stop 'cs2_lam not supported by PPF model'
    call this%setcgammappf

    end subroutine TDarkEnergyPPF_ReadParams

    function TDarkEnergyPPF_PythonClass()
    character(len=:), allocatable :: TDarkEnergyPPF_PythonClass

    TDarkEnergyPPF_PythonClass = 'DarkEnergyPPF'

    end function TDarkEnergyPPF_PythonClass

    subroutine TDarkEnergyPPF_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TDarkEnergyPPF), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TDarkEnergyPPF_SelfPointer

    subroutine TDarkEnergyPPF_Init(this, State)
    use classes
    use config
    class(TDarkEnergyPPF), intent(inout) :: this
    class(TCAMBdata), intent(in), target :: State

    call this%TDarkEnergyEqnOfState%Init(State)
    if (global_error_flag /= 0) return
    if (this%is_cosmological_constant) then
        this%num_perturb_equations = 0
    else
        this%num_perturb_equations = 1
    end if
    if (this%cs2_lam /= 1._dl) &
        call GlobalError('DarkEnergyPPF does not support varying sound speed', error_unsupported_params)

    end subroutine TDarkEnergyPPF_Init

    subroutine setcgammappf(this)
    class(TDarkEnergyPPF) :: this

    this%c_Gamma_ppf = 0.4_dl*sqrt(this%cs2_lam)

    end subroutine setcgammappf

    function TDarkEnergyPPF_diff_rhopi_Add_Term(this, dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, &
        Kf1, k, grhov_t, z, k2, yprime, y, w_ix) result(ppiedot)
    ! Get derivative of anisotropic stress
    class(TDarkEnergyPPF), intent(in) :: this
    real(dl), intent(in) :: dgrhoe, dgqe, grho, gpres, w, grhok, adotoa, &
        k, grhov_t, z, k2, yprime(:), y(:), Kf1
    integer, intent(in) :: w_ix
    real(dl) :: ppiedot, hdotoh, adotoa_rec, k_rec

    if (this%is_cosmological_constant .or. this%no_perturbations) then
        ppiedot = 0
    else
        adotoa_rec = 1._dl/adotoa
        k_rec = 1._dl/k
        hdotoh = (-3._dl*grho - 3._dl*gpres - 2._dl*grhok)/6._dl*adotoa_rec
        ppiedot = 3._dl*dgrhoe + dgqe* &
            (12._dl*k_rec*adotoa + k*adotoa_rec - 3._dl*k_rec*(adotoa + hdotoh)) + &
            grhov_t*(1 + w)*k*z*adotoa_rec - 2._dl*k2*Kf1* &
            (yprime(w_ix)*adotoa_rec - 2._dl*y(w_ix))
        ppiedot = ppiedot*adotoa/Kf1
    end if

    end function TDarkEnergyPPF_diff_rhopi_Add_Term

    subroutine TDarkEnergyPPF_PerturbedStressEnergy(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TDarkEnergyPPF), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe, dgqe
    real(dl), intent(in) :: a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1
    real(dl), intent(in) :: ay(*)
    real(dl), intent(inout) :: ayprime(*)
    integer, intent(in) :: w_ix

    if (this%no_perturbations) then
        dgrhoe = 0
        dgqe = 0
        ayprime(w_ix) = 0
    else
        ! (the derivative is set here, not in PerturbationEvolve)
        call PPFStressEnergy(this%c_Gamma_ppf, dgrhoe, dgqe, dgq, dgrho, grho, grhov_t, w, gpres_noDE, &
            etak, adotoa, k, kf1, ay(w_ix), ayprime(w_ix))
    end if

    end subroutine TDarkEnergyPPF_PerturbedStressEnergy

    subroutine TDarkEnergyPPF_PerturbedStressEnergyModes(this, dgrhoe, dgqe, &
        a, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, ay, ayprime, w_ix)
    class(TDarkEnergyPPF), intent(inout) :: this
    real(dl), intent(out) :: dgrhoe(:), dgqe(:)
    real(dl), intent(in) :: a, dgq(:), dgrho(:), grho, grhov_t, w, gpres_noDE, etak(:), adotoa, k(:), kf1(:)
    real(dl), intent(in) :: ay(:, :)
    real(dl), intent(inout) :: ayprime(:, :)
    integer, intent(in) :: w_ix

    if (this%no_perturbations) then
        dgrhoe = 0
        dgqe = 0
        ayprime(:, w_ix) = 0
    else
        call PPFStressEnergy(this%c_Gamma_ppf, dgrhoe, dgqe, dgq, dgrho, grho, grhov_t, w, gpres_noDE, &
            etak, adotoa, k, kf1, ay(:, w_ix), ayprime(:, w_ix))
    end if

    end subroutine TDarkEnergyPPF_PerturbedStressEnergyModes

    elemental subroutine PPFStressEnergy(c_Gamma_ppf, dgrhoe, dgqe, dgq, dgrho, grho, grhov_t, w, gpres_noDE, &
        etak, adotoa, k, kf1, Gamma, Gammadot)
    ! Dark energy perturbations and derivative of Gamma, for one or an array of modes
    real(dl), intent(in) :: c_Gamma_ppf, dgq, dgrho, grho, grhov_t, w, gpres_noDE, etak, adotoa, k, kf1, Gamma
    real(dl), intent(out) :: dgrhoe, dgqe, Gammadot
    real(dl) :: S_Gamma, S_Gamma_relax, ckH2, relax, Fa_num, sigma, vT, grhoT, k_rec, kf1_rec, adotoa_rec
    ! (Written to need few divisions, and with merge rather than a branch so that it vectorizes)

    k_rec = 1/(k*kf1)
    kf1_rec = k_rec*k
    k_rec = k_rec*kf1
    adotoa_rec = 1._dl/adotoa
    ! ppf
    grhoT = grho - grhov_t
    vT = dgq*(1/(grhoT + gpres_noDE))

    ! sigma for ppf
    sigma = ((etak + (dgrho + 3*adotoa*k_rec*dgq)*(k_rec/2))*kf1_rec - k*Gamma)*adotoa_rec

    S_Gamma = grhov_t*(1 + w)*(vT + sigma)*adotoa_rec*(k_rec/2)
    ckH2 = (c_Gamma_ppf*k*adotoa_rec)**2

    ! The equation is Gammadot = adotoa*(S_Gamma/(1 + ckH2) - (1 + ckH2)*Gamma)
    ! For larger ckH2 relax to its algebraic quasi-static fixed point, but cap relaxation speed

    ! Had Gamma = 0 historically, but need to allow non-zero to higher ckH2 for some extreme models
    ! to stay closish to fluid and well behaved (thanks Yanhui Yang, Simeon Bird 2024)
    ! However Gamma = 0 at ckH2 > 1000 was more unstable on near-LCDM models (needs finer integration tol)
    relax = 1/(1 + ckH2)
    S_Gamma_relax = S_Gamma*relax*merge((1 + quasi_static_ckH2)*relax, 1._dl, ckH2 > quasi_static_ckH2)
    Gammadot = adotoa*(S_Gamma_relax - (1 + min(ckH2, quasi_static_ckH2))*Gamma)

    ! 1/Fa, where Fa = 1 + 3*(grhoT + gpres_noDE)/(2*k**2*kf1)
    Fa_num = 2*k**2*kf1
    dgqe = S_Gamma - Gammadot*adotoa_rec - Gamma
    dgqe = -dgqe*(Fa_num/(Fa_num + 3*(grhoT + gpres_noDE)))*2*k*adotoa + vT*grhov_t*(1 + w)
    dgrhoe = -Fa_num*Gamma - 3*adotoa*k_rec*dgqe

    end subroutine PPFStressEnergy

    subroutine TDarkEnergyPPF_PerturbationEvolveModes(this, ayprime, w, w_ix, a, adotoa, k, z, y)
    ! Nothing to do: the derivative is set in PerturbedStressEnergy (PerturbationEvolve is not overridden)
    class(TDarkEnergyPPF), intent(in) :: this
    real(dl), intent(inout) :: ayprime(:, :)
    real(dl), intent(in) :: a, adotoa, k(:), z(:), y(:, :), w
    integer, intent(in) :: w_ix

    end subroutine TDarkEnergyPPF_PerturbationEvolveModes

    function TDarkEnergyPPF_SupportsBatchedEvolution(this) result(OK)
    class(TDarkEnergyPPF), intent(in) :: this
    logical OK

    OK = .true.

    end function TDarkEnergyPPF_SupportsBatchedEvolution

    real(dl) function TDarkEnergyPPF_MaxRelaxationRate(this)
    class(TDarkEnergyPPF), intent(in) :: this

    TDarkEnergyPPF_MaxRelaxationRate = 0
    if (.not. this%no_perturbations) TDarkEnergyPPF_MaxRelaxationRate = 1 + quasi_static_ckH2

    end function TDarkEnergyPPF_MaxRelaxationRate

    end module DarkEnergyPPF
