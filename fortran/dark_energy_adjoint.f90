    ! Transposes of the dark energy perturbation routines, for the transposed equations (equations_adjoint.f90), and the
    ! dependence of those routines on the parameters.
    !
    ! The routines of the class are linear in the perturbations, so their coefficients are found by calling them with
    ! unit inputs, and no equation is written again here. For neighbouring models ("responses") with other arguments
    ! (a, adotoa, densities, pressure), or another dark energy object (other w, wa), the routines are also called with
    ! the perturbations of the base model, and the change of their outputs is weighted by the output cotangents.
    !
    ! The cotangent of Kf(1) is not given, as it is identically one in the flat models that gradients support.
    module DarkEnergyAdjoint
    use precision
    use classes
    use DarkEnergyInterface
    use DarkEnergyFluid
    use DarkEnergyPPF
    use results
    use GaugeInterface, only: State
    implicit none
    private

    ! Which routine
    integer, parameter :: stress_energy = 1, evolve = 2, aniso_stress = 3
    integer, parameter :: max_responses = 64
    real(dl), parameter :: eps_k = 1e-5_dl

    type TResponse
        class(TDarkEnergyModel), pointer :: model => null()
        ! Change from the base model of (a, adotoa, grho, gpres_noDE, grhov_t) at the nodes of the background grid
        real(dl), allocatable :: change(:, :)
    end type TResponse

    type(TResponse) :: responses(max_responses)
    integer :: nresponse = 0
    real(dl) :: sums(max_responses) = 0 ! sum of cotangent*(change of outputs) of each response, for one thread
    real(dl) :: change_now(5, max_responses) = 0 ! changes at the current time
    !$OMP THREADPRIVATE(sums, change_now)
    real(dl) :: total(max_responses) = 0

    public DarkEnergyAdjointSupported, ClearDarkEnergyResponses, AddDarkEnergyResponse, DarkEnergyResponseCount, &
        SetDarkEnergyResponseTime, ResetDarkEnergySums, ReduceDarkEnergySums, DarkEnergyResponseValue, &
        DarkEnergyStressEnergyAdjoint, DarkEnergyEvolveAdjoint, DarkEnergyAnisoStressAdjoint

    contains

    logical function DarkEnergyAdjointSupported(model)
    ! The classes for which the gradients are tested (the method only needs linear routines)
    class(TDarkEnergyModel), intent(in) :: model

    select type (model)
    type is (TDarkEnergyFluid)
        DarkEnergyAdjointSupported = .true.
    type is (TDarkEnergyPPF)
        DarkEnergyAdjointSupported = .true.
    class default
        DarkEnergyAdjointSupported = model%is_cosmological_constant
    end select

    end function DarkEnergyAdjointSupported

    subroutine ClearDarkEnergyResponses
    integer i

    do i = 1, nresponse
        responses(i)%model => null()
        deallocate(responses(i)%change)
    end do
    nresponse = 0
    total = 0

    end subroutine ClearDarkEnergyResponses

    subroutine AddDarkEnergyResponse(model, change)
    class(TDarkEnergyModel), intent(in), target :: model
    real(dl), intent(in) :: change(:, :)

    if (nresponse == max_responses) then
        call GlobalError('Adjoint: too many dark energy models', error_unsupported_params)
        return
    end if
    nresponse = nresponse + 1
    responses(nresponse)%model => model
    responses(nresponse)%change = change

    end subroutine AddDarkEnergyResponse

    integer function DarkEnergyResponseCount()

    DarkEnergyResponseCount = nresponse

    end function DarkEnergyResponseCount

    subroutine SetDarkEnergyResponseTime(i, weights)
    ! The arguments of the responses at the current time: cubic interpolation from the nodes i to i+3
    integer, intent(in) :: i
    real(dl), intent(in) :: weights(4)
    integer n

    do n = 1, nresponse
        change_now(:, n) = matmul(responses(n)%change(:, i:i + 3), weights)
    end do

    end subroutine SetDarkEnergyResponseTime

    subroutine ResetDarkEnergySums
    ! (for each thread)
    sums = 0

    end subroutine ResetDarkEnergySums

    subroutine ReduceDarkEnergySums
    ! (for each thread, within a critical section)
    total = total + sums

    end subroutine ReduceDarkEnergySums

    real(dl) function DarkEnergyResponseValue(n)
    integer, intent(in) :: n

    DarkEnergyResponseValue = total(n)

    end function DarkEnergyResponseValue

    subroutine Outputs(which, model, args, k, k2, Kf1, u, v)
    ! The routine of model for inputs u of each mode, the linear inputs being
    !   stress_energy: dgq, dgrho, etak, y(1:n) -> dgrho_de, dgq_de, yprime(1:n)
    !   evolve: z, y(1:n) -> yprime(1:n)
    !   aniso_stress: dgrho_de, dgq_de, z, y(1:n), yprime(1:n) -> diff_rhopi
    ! args = (a, adotoa, grho, gpres_noDE, grhov_t, grhok)
    integer, intent(in) :: which
    class(TDarkEnergyModel), intent(inout) :: model
    real(dl), intent(in) :: args(6), k(:), k2(:), Kf1(:), u(:, :)
    real(dl), intent(out) :: v(:, :)
    real(dl) w, y(size(k), model%num_perturb_equations), yprime(size(k), model%num_perturb_equations)
    real(dl) y1(model%num_perturb_equations), yprime1(model%num_perturb_equations), de(size(k)), dq(size(k))
    integer m, n

    n = size(y, 2)
    w = model%w_de(args(1))
    if (which == aniso_stress) then
        ! (also uses the derivatives, which the PPF model sets in PerturbedStressEnergy)
        y = u(:, 4:3 + n)
        yprime = u(:, 4 + n:)
    else
        y = u(:, size(u, 2) - n + 1:)
        yprime = 0
    end if
    associate(a => args(1), adotoa => args(2), grho => args(3), gpres_noDE => args(4), grhov_t => args(5))
        select case (which)
        case (stress_energy)
            if (size(k) > 1) then
                call model%PerturbedStressEnergyModes(de, dq, a, u(:, 1), u(:, 2), grho, grhov_t, w, gpres_noDE, &
                    u(:, 3), adotoa, k, Kf1, y, yprime, 1)
            else
                y1 = y(1, :)
                yprime1 = 0
                call model%PerturbedStressEnergy(de(1), dq(1), a, u(1, 1), u(1, 2), grho, grhov_t, w, gpres_noDE, &
                    u(1, 3), adotoa, k(1), Kf1(1), y1, yprime1, 1)
                yprime(1, :) = yprime1
            end if
            v(:, 1) = de
            v(:, 2) = dq
            v(:, 3:) = yprime
        case (evolve)
            if (size(k) > 1) then
                call model%PerturbationEvolveModes(yprime, w, 1, a, adotoa, k, u(:, 1), y)
            else
                y1 = y(1, :)
                yprime1 = 0
                call model%PerturbationEvolve(yprime1, w, 1, a, adotoa, k(1), u(1, 1), y1)
                yprime(1, :) = yprime1
            end if
            v = yprime
        case (aniso_stress)
            do m = 1, size(k)
                y1 = y(m, :)
                yprime1 = yprime(m, :)
                v(m, 1) = model%diff_rhopi_Add_Term(u(m, 1), u(m, 2), grho, gpres_noDE + w*grhov_t, w, args(6), &
                    adotoa, Kf1(m), k(m), grhov_t, u(m, 3), k2(m), yprime1, y1, 1)
            end do
        end select
    end associate

    end subroutine Outputs

    subroutine Transpose(which, args, k, k2, Kf1, u, vbar, ubar, kbar, k2bar)
    ! The cotangents ubar of the inputs u for cotangents vbar of the outputs, and the terms of the responses
    integer, intent(in) :: which
    real(dl), intent(in) :: args(6), k(:), k2(:), Kf1(:), u(:, :), vbar(:, :)
    real(dl), intent(out) :: ubar(:, :)
    real(dl), intent(inout) :: kbar(:), k2bar(:)
    real(dl) v(size(vbar, 1), size(vbar, 2)), v0(size(vbar, 1), size(vbar, 2)), unit(size(u, 1), size(u, 2))
    real(dl) args_n(6)
    integer j, n

    ubar = 0
    if (all(vbar == 0)) return
    associate(base => State%CP%DarkEnergy)
        do j = 1, size(u, 2)
            unit = 0
            unit(:, j) = 1
            call Outputs(which, base, args, k, k2, Kf1, unit, v)
            ubar(:, j) = sum(v*vbar, dim=2)
        end do
        ! Dependence on the wavenumber
        call Outputs(which, base, args, k*(1 + eps_k), k2, Kf1, u, v)
        call Outputs(which, base, args, k*(1 - eps_k), k2, Kf1, u, v0)
        kbar = kbar + sum((v - v0)*vbar, dim=2)/(2*eps_k*k)
        if (which == aniso_stress) then
            call Outputs(which, base, args, k, k2*(1 + eps_k), Kf1, u, v)
            call Outputs(which, base, args, k, k2*(1 - eps_k), Kf1, u, v0)
            k2bar = k2bar + sum((v - v0)*vbar, dim=2)/(2*eps_k*k2)
        end if
        if (nresponse == 0) return
        call Outputs(which, base, args, k, k2, Kf1, u, v0)
    end associate
    do n = 1, nresponse
        args_n = args
        args_n(1:5) = args(1:5) + change_now(:, n)
        call Outputs(which, responses(n)%model, args_n, k, k2, Kf1, u, v)
        sums(n) = sums(n) + sum((v - v0)*vbar)
    end do

    end subroutine Transpose

    ! The transposes of the calls in the equations. Their arguments are those of the forward routine, the cotangents
    ! of its outputs, then of its linear inputs, and apbar, aybar, kbar, k2bar of the kernel. The cotangents apbar of
    ! the dark energy derivatives are not cleared: no other statement sets or uses those variables.

    subroutine DarkEnergyStressEnergyAdjoint(a, dgq, dgrho, grho, grhov_t, w_de, gpres_noDE, etak, adotoa, k, Kf1, &
        y, yprime, nvar, w_ix, dgrho_de_b, dgq_de_b, dgq_b, dgrho_b, etak_b, apbar, aybar, kbar, k2bar)
    integer, intent(in) :: nvar, w_ix
    real(dl), intent(in) :: a, grho, grhov_t, w_de, gpres_noDE, adotoa
    real(dl), intent(in) :: dgq(:), dgrho(:), etak(:), k(:), Kf1(:), y(size(k), nvar), yprime(size(k), nvar)
    real(dl), intent(in) :: dgrho_de_b(:), dgq_de_b(:), apbar(size(k), nvar)
    real(dl), intent(inout) :: dgq_b(:), dgrho_b(:), etak_b(:), aybar(size(k), nvar), kbar(:), k2bar(:)
    integer n
    real(dl), allocatable :: u(:, :), ubar(:, :), vbar(:, :)

    n = State%CP%DarkEnergy%num_perturb_equations
    allocate(u(size(k), 3 + n), ubar(size(k), 3 + n), vbar(size(k), 2 + n))
    u(:, 1) = dgq
    u(:, 2) = dgrho
    u(:, 3) = etak
    u(:, 4:) = y(:, w_ix:w_ix + n - 1)
    vbar(:, 1) = dgrho_de_b
    vbar(:, 2) = dgq_de_b
    vbar(:, 3:) = apbar(:, w_ix:w_ix + n - 1)
    call Transpose(stress_energy, [a, adotoa, grho, gpres_noDE, grhov_t, State%grhok], k, k**2, Kf1, u, vbar, &
        ubar, kbar, k2bar)
    dgq_b = dgq_b + ubar(:, 1)
    dgrho_b = dgrho_b + ubar(:, 2)
    etak_b = etak_b + ubar(:, 3)
    aybar(:, w_ix:w_ix + n - 1) = aybar(:, w_ix:w_ix + n - 1) + ubar(:, 4:)

    end subroutine DarkEnergyStressEnergyAdjoint

    subroutine DarkEnergyEvolveAdjoint(w_de, w_ix, a, adotoa, k, z, y, yprime, nvar, z_b, apbar, aybar, kbar, k2bar)
    integer, intent(in) :: w_ix, nvar
    real(dl), intent(in) :: w_de, a, adotoa
    real(dl), intent(in) :: k(:), z(:), y(size(k), nvar), yprime(size(k), nvar), apbar(size(k), nvar)
    real(dl), intent(inout) :: z_b(:), aybar(size(k), nvar), kbar(:), k2bar(:)
    integer n
    real(dl), allocatable :: u(:, :), ubar(:, :)
    real(dl) Kf1(size(k))

    n = State%CP%DarkEnergy%num_perturb_equations
    allocate(u(size(k), 1 + n), ubar(size(k), 1 + n))
    u(:, 1) = z
    u(:, 2:) = y(:, w_ix:w_ix + n - 1)
    Kf1 = 1
    ! (the evolution does not use the densities)
    call Transpose(evolve, [a, adotoa, 0._dl, 0._dl, 0._dl, State%grhok], k, k**2, Kf1, u, &
        apbar(:, w_ix:w_ix + n - 1), ubar, kbar, k2bar)
    z_b = z_b + ubar(:, 1)
    aybar(:, w_ix:w_ix + n - 1) = aybar(:, w_ix:w_ix + n - 1) + ubar(:, 2:)

    end subroutine DarkEnergyEvolveAdjoint

    subroutine DarkEnergyAnisoStressAdjoint(a, dgrho_de, dgq_de, grho, gpres, w_de, grhok, adotoa, Kf1, k, grhov_t, &
        z, k2, yprime, y, nvar, w_ix, diff_rhopi_b, dgrho_de_b, dgq_de_b, z_b, apbar, aybar, kbar, k2bar)
    integer, intent(in) :: nvar, w_ix
    real(dl), intent(in) :: grho, gpres, w_de, grhok, adotoa, grhov_t, a
    real(dl), intent(in) :: dgrho_de(:), dgq_de(:), Kf1(:), k(:), z(:), k2(:), diff_rhopi_b(:)
    real(dl), intent(in) :: y(size(k), nvar), yprime(size(k), nvar)
    real(dl), intent(inout) :: dgrho_de_b(:), dgq_de_b(:), z_b(:), apbar(size(k), nvar), aybar(size(k), nvar), &
        kbar(:), k2bar(:)
    integer n
    real(dl), allocatable :: u(:, :), ubar(:, :), vbar(:, :)

    n = State%CP%DarkEnergy%num_perturb_equations
    allocate(u(size(k), 3 + 2*n), ubar(size(k), 3 + 2*n), vbar(size(k), 1))
    u(:, 1) = dgrho_de
    u(:, 2) = dgq_de
    u(:, 3) = z
    u(:, 4:3 + n) = y(:, w_ix:w_ix + n - 1)
    u(:, 4 + n:) = yprime(:, w_ix:w_ix + n - 1)
    vbar(:, 1) = diff_rhopi_b
    call Transpose(aniso_stress, [a, adotoa, grho, gpres - w_de*grhov_t, grhov_t, grhok], k, k2, Kf1, u, vbar, ubar, &
        kbar, k2bar)
    dgrho_de_b = dgrho_de_b + ubar(:, 1)
    dgq_de_b = dgq_de_b + ubar(:, 2)
    z_b = z_b + ubar(:, 3)
    aybar(:, w_ix:w_ix + n - 1) = aybar(:, w_ix:w_ix + n - 1) + ubar(:, 4:3 + n)
    apbar(:, w_ix:w_ix + n - 1) = apbar(:, w_ix:w_ix + n - 1) + ubar(:, 4 + n:)

    end subroutine DarkEnergyAnisoStressAdjoint

    end module DarkEnergyAdjoint
