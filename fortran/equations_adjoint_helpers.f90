    ! Handwritten procedures of the module ScalarAdjointKernels (equations_adjoint.f90, generated from
    ! equations/scalar.eqs), which includes this file. y(m, i) is variable i of mode m.

    subroutine HierarchyTailAdjoint(nmode, all_modes, kv, scatter, coupling, y, apbar, aybar, speed_b, &
        scatter_b, coupling_b)
    ! Transpose of HierarchyTail (equations_scalar_helpers.f90). apbar(:, 0:2*nmode) is the cotangent of its
    ! yprime: apbar(:, 1:) is used up (set to zero), apbar(:, 0) is left as yprime(:, 0) is only added to.
    ! Accumulates the cotangents of y, and of kv, scatter and coupling for each mode (speed_b, scatter_b,
    ! coupling_b).
    integer, intent(in) :: nmode
    real(dl), intent(in) :: all_modes(4, *), kv(W), scatter, coupling(W)
    real(dl), intent(in) :: y(W, 0:2*nmode)
    real(dl), intent(inout) :: apbar(W, 0:2*nmode)
    real(dl), intent(inout) :: aybar(W, 0:2*nmode)
    real(dl), intent(inout), dimension(W) :: speed_b, scatter_b, coupling_b
    real(dl), dimension(W) :: sum_u, y0_bar, damp, freq, u_re, u_im, p_re, p_im, coupling_p
    integer j

    sum_u = 0
    y0_bar = 0
    coupling_p = coupling*apbar(:, 0)
    associate(modes => all_modes(:, nmode*(nmode - 1)/2:(nmode + 2)*(nmode - 1)/2))
        do j = 1, nmode
            u_re = y(:, 2*j - 1)
            u_im = y(:, 2*j)
            p_re = apbar(:, 2*j - 1)
            p_im = apbar(:, 2*j)
            sum_u = sum_u + u_re
            damp = kv*modes(1, j) - scatter
            freq = kv*modes(2, j)
            aybar(:, 2*j - 1) = aybar(:, 2*j - 1) + damp*p_re + freq*p_im - coupling_p
            aybar(:, 2*j) = aybar(:, 2*j) - freq*p_re + damp*p_im
            y0_bar = y0_bar + modes(3, j)*p_re + modes(4, j)*p_im
            speed_b = speed_b + p_re*(modes(1, j)*u_re - modes(2, j)*u_im + modes(3, j)*y(:, 0)) &
                + p_im*(modes(1, j)*u_im + modes(2, j)*u_re + modes(4, j)*y(:, 0))
            scatter_b = scatter_b - p_re*u_re - p_im*u_im
            apbar(:, 2*j - 1) = 0
            apbar(:, 2*j) = 0
        end do
    end associate
    aybar(:, 0) = aybar(:, 0) + kv*y0_bar
    coupling_b = coupling_b - apbar(:, 0)*sum_u

    end subroutine HierarchyTailAdjoint

    subroutine TestScalarAdjoint(q, taus, ntau, nrepeat, err_dot, err_inputs, err_background, regimes, times, &
        batchable)
    ! Testing: the transposed equations against derivs_batch for the modes q(1:W) (as TestBatchedDerivs), on the
    ! states found by batched evolution to each of taus (states that are not uniform are skipped, errors zero).
    ! Errors are relative to the sum of the magnitudes of the terms of the dot products, with cotangents weighted
    ! so that all outputs contribute.
    ! err_dot(1:2, i): max over modes of |<aybar, y> - <apbar, ayprime> - <sbar, src> - <pigbar, pig>|, without
    !     and with the sources.
    ! err_inputs(1:6, i): derivatives with respect to k, k2, denlk, denlk2, polfack and Kf against central
    !     differences of derivs_batch.
    ! err_background(i): derivative with respect to each time-only quantity (times its value) against central
    !     differences of the transposed equations themselves, relative to the terms of <aybar, y>.
    ! times: seconds for nrepeat calls of derivs_batch, ScalarAdjointKernel (both with sources) and
    !     ScalarBackground, summed over taus (only measured if nrepeat > 0).
    use, intrinsic :: iso_fortran_env, only: int64
    use RungeKutta75Module, only: TRungeKutta75
    real(dl), intent(in) :: q(W)
    integer, intent(in) :: ntau, nrepeat
    real(dl), intent(in) :: taus(ntau)
    real(dl), intent(out) :: err_dot(2, ntau), err_inputs(6, ntau), err_background(ntau), times(3)
    integer, intent(out) :: regimes(test_num_regimes, ntau)
    logical, intent(out) :: batchable
    real(dl), parameter :: eps_input = 3e-5_dl, eps_background = 1e-5_dl
    type(TEvolutionBatch), allocatable :: B
    type(TRungeKutta75) :: rk
    type(TScalarBackground) :: background, perturbed, background_bar
    real(dl), allocatable :: y(:, :), rkwork(:, :), yprime(:, :), apbar(:, :), work(:, :), aybar(:, :), &
        direction(:, :), values(:), values_bar(:), shifted(:), saved_input(:, :)
    real(dl), target :: src(W, 3)
    real(dl) tau, sbar(W, 3), pig_tcbar(W), pigdot_tcbar(W), g(2), eps, analytic, scale(W), rhs(W)
    real(dl) kbar(W), k2bar(W), floor_value, g_scale
    real(dl), allocatable, dimension(:, :) :: denlkbar, denlk2bar, polfackbar, Kfbar
    real(dl), allocatable :: input_bar(:, :), input(:, :)
    integer m, i, it, ind, neq, nvar, group, side, num_values
    integer(int64) :: t0, t1, rate
    logical sources

    err_dot = 0
    err_inputs = 0
    err_background = 0
    times = 0
    regimes = 0
    allocate(B)
    call TestBatchSetup(B, q, taus, y, rkwork, tau, batchable)
    if (global_error_flag /= 0 .or. .not. batchable) return
    nvar = B%lane(1)%nvar
    B%lane(:)%tau_dense_limit = 0
    allocate(yprime(W, nvar), apbar(W, nvar), work(W, nvar), aybar(W, nvar), direction(W, max_l_evolve))
    allocate(denlkbar(W, max_l_evolve), denlk2bar(W, max_l_evolve), polfackbar(W, max_l_evolve), &
        Kfbar(W, max_l_evolve))
    num_values = ScalarBackgroundSize(max_nu, max_nq)
    allocate(values(num_values), values_bar(num_values), shifted(num_values))
    call system_clock(count_rate=rate)
    ind = 1
    do it = 1, ntau
        call GaugeInterface_EvolveScalBatch(B, tau, y, taus(it), base_tol, ind, rk, rkwork)
        if (global_error_flag /= 0) return
        regimes(:, it) = BatchRegimes(B)
        if (.not. B%uniform) cycle
        neq = maxval(B%lane(:)%ScalEqsToPropagate)

        do side = 1, 2
            sources = side == 2
            call Forward(sources)
            call SetCotangents()
            call ScalarBackground(B%lane(1), tau, sources, background)
            call Transpose(sources, background)
            rhs = 0
            scale = 0
            do i = 1, neq
                rhs = rhs + apbar(:, i)*yprime(:, i)
                scale = scale + abs(apbar(:, i)*yprime(:, i))
            end do
            if (sources) then
                rhs = rhs + sum(sbar*src, dim=2)
                scale = scale + sum(abs(sbar*src), dim=2)
            end if
            rhs = rhs + merge(pig_tcbar*B%pig + pigdot_tcbar*B%pigdot, 0._dl, B%tight)
            scale = scale + merge(abs(pig_tcbar*B%pig) + abs(pigdot_tcbar*B%pigdot), 0._dl, B%tight)
            do m = 1, W
                err_dot(side, it) = max(err_dot(side, it), abs(sum(aybar(m, 1:neq)*y(m, 1:neq)) - rhs(m)) &
                    /(scale(m) + sum(abs(aybar(m, 1:neq)*y(m, 1:neq)))))
            end do
        end do
        ! below with the sources, and the cotangents and transpose of the last pass
        floor_value = 1e-3_dl*sum(scale)

        do group = 1, 6
            select case (group)
            case (1)
                input = reshape(B%k, [W, 1])
                input_bar = reshape(kbar, [W, 1])
            case (2)
                input = reshape(B%k2, [W, 1])
                input_bar = reshape(k2bar, [W, 1])
            case (3)
                input = B%denlk
                input_bar = denlkbar
            case (4)
                input = B%denlk2
                input_bar = denlk2bar
            case (5)
                input = B%polfack
                input_bar = polfackbar
            case (6)
                input = B%Kf
                input_bar = Kfbar
            end select
            do i = 1, size(input, 2)
                do m = 1, W
                    direction(m, i) = Pseudo(m + W*i + 7*group)
                end do
            end do
            saved_input = input
            do side = 1, 2
                eps = merge(eps_input, -eps_input, side == 1)
                input = saved_input*(1 + eps*direction(:, 1:size(input, 2)))
                call SetInput(group, input)
                call Forward(.true.)
                g(side) = Product()
            end do
            call SetInput(group, saved_input)
            ! (entries of the coefficient arrays beyond those in use are not set)
            analytic = sum(input_bar*saved_input*direction(:, 1:size(input, 2)), mask=input_bar /= 0)
            err_inputs(group, it) = abs((g(1) - g(2))/(2*eps_input) - analytic) &
                /(sum(abs(input_bar*saved_input), mask=input_bar /= 0) + floor_value)
        end do

        ! the magnitude of the terms of g, the dot product differenced below
        g_scale = sum(scale) + sum(abs(aybar(:, 1:neq)*y(:, 1:neq)))
        call ScalarBackgroundToArray(background, max_nu, max_nq, values)
        call ScalarBackgroundToArray(background_bar, max_nu, max_nq, values_bar)
        do i = 1, num_values
            if (values(i) == 0) cycle
            do side = 1, 2
                shifted = values
                shifted(i) = values(i)*(1 + merge(eps_background, -eps_background, side == 1))
                call ArrayToScalarBackground(perturbed, max_nu, max_nq, shifted)
                call Transpose(.true., perturbed, keep=.false.)
                g(side) = sum(work(:, 1:neq)*y(:, 1:neq))
            end do
            err_background(it) = max(err_background(it), &
                abs((g(1) - g(2))/(2*eps_background) - values_bar(i)*values(i))/g_scale)
        end do

        if (nrepeat > 0) then
            call system_clock(t0)
            do i = 1, nrepeat
                call Forward(.true.)
            end do
            call system_clock(t1)
            times(1) = times(1) + real(t1 - t0, dl)/rate
            call TimeTranspose()
            times(2) = times(2) + real(t1 - t0, dl)/rate
            call system_clock(t0)
            do i = 1, nrepeat
                call ScalarBackground(B%lane(1), tau, .true., perturbed)
            end do
            call system_clock(t1)
            times(3) = times(3) + real(t1 - t0, dl)/rate
        end if
    end do

    contains

    real(dl) function Pseudo(i)
    ! A fixed irregular sequence in (-1, 1)
    integer, intent(in) :: i

    Pseudo = sin(12.9898_dl*i + 0.1_dl*i*i)

    end function Pseudo

    subroutine Forward(with_sources)
    logical, intent(in) :: with_sources

    yprime = 0
    src = 0
    if (with_sources) B%OutputSources => src
    call derivs_batch(B, W*neq, tau, y, yprime)
    nullify(B%OutputSources)

    end subroutine Forward

    subroutine SetCotangents
    ! Cotangents of the outputs of the last Forward, each weighted by the inverse of the size of its output
    integer m, i

    apbar = 0
    do m = 1, W
        floor_value = 1e-6_dl*maxval(abs(yprime(m, 1:neq))) + tiny(1._dl)
        do i = 1, neq
            apbar(m, i) = Pseudo(m + W*i)/(abs(yprime(m, i)) + floor_value)
        end do
        do i = 1, 3
            sbar(m, i) = Pseudo(3*m + i)/(abs(src(m, i)) + 1e-6_dl*maxval(abs(src(m, :))) + 1e-30_dl)
        end do
        pig_tcbar(m) = merge(Pseudo(5*m)/(abs(B%pig(m)) + 1e-30_dl), 0._dl, B%tight(m))
        pigdot_tcbar(m) = merge(Pseudo(11*m)/(abs(B%pigdot(m)) + 1e-30_dl), 0._dl, B%tight(m))
    end do

    end subroutine SetCotangents

    subroutine Transpose(with_sources, bg, keep)
    ! keep = .false.: the result only in work (the transposed state), else also aybar and the input cotangents
    logical, intent(in) :: with_sources
    type(TScalarBackground), intent(in) :: bg
    logical, intent(in), optional :: keep
    type(TScalarBackground) :: discard
    real(dl) :: apwork(W, neq), lane_bar(W, 2), array_bar(W, max_l_evolve, 4)
    logical store

    store = .true.
    if (present(keep)) store = keep
    apwork = apbar(:, 1:neq)
    work(:, 1:neq) = 0
    lane_bar = 0
    array_bar = 0
    call ScalarAdjointKernel(B%lane(1), W*neq, tau, bg, B%k, B%k2, B%denlk, B%denlk2, B%polfack, B%Kf, B%tight, &
        with_sources, y, apwork, sbar, pig_tcbar, pigdot_tcbar, work, discard, lane_bar(:, 1), lane_bar(:, 2), &
        array_bar(:, :, 1), array_bar(:, :, 2), array_bar(:, :, 3), array_bar(:, :, 4))
    if (store) then
        aybar = work
        background_bar = discard
        kbar = lane_bar(:, 1)
        k2bar = lane_bar(:, 2)
        denlkbar = array_bar(:, :, 1)
        denlk2bar = array_bar(:, :, 2)
        polfackbar = array_bar(:, :, 3)
        Kfbar = array_bar(:, :, 4)
    end if

    end subroutine Transpose

    subroutine TimeTranspose
    ! nrepeat calls of the kernel alone, with the cotangents of the inputs accumulating from call to call
    type(TScalarBackground), save :: total_bar
    real(dl) :: apwork(W, neq), lane_bar(W, 2), array_bar(W, max_l_evolve, 4)
    integer i

    work(:, 1:neq) = 0
    lane_bar = 0
    array_bar = 0
    call system_clock(t0)
    do i = 1, nrepeat
        apwork = apbar(:, 1:neq)
        call ScalarAdjointKernel(B%lane(1), W*neq, tau, background, B%k, B%k2, B%denlk, B%denlk2, B%polfack, B%Kf, &
            B%tight, .true., y, apwork, sbar, pig_tcbar, pigdot_tcbar, work, total_bar, lane_bar(:, 1), &
            lane_bar(:, 2), array_bar(:, :, 1), array_bar(:, :, 2), array_bar(:, :, 3), array_bar(:, :, 4))
    end do
    call system_clock(t1)

    end subroutine TimeTranspose

    real(dl) function Product()
    ! <cotangents, outputs> of the last Forward, summed over the modes
    integer i

    Product = sum(sbar*src) + sum(merge(pig_tcbar*B%pig + pigdot_tcbar*B%pigdot, 0._dl, B%tight))
    do i = 1, neq
        Product = Product + sum(apbar(:, i)*yprime(:, i))
    end do

    end function Product

    subroutine SetInput(group, values)
    integer, intent(in) :: group
    real(dl), intent(in) :: values(:, :)

    select case (group)
    case (1)
        B%k = values(:, 1)
    case (2)
        B%k2 = values(:, 1)
    case (3)
        B%denlk = values
    case (4)
        B%denlk2 = values
    case (5)
        B%polfack = values
    case (6)
        B%Kf = values
    end select

    end subroutine SetInput

    end subroutine TestScalarAdjoint
