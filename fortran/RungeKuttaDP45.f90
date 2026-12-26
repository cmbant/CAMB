    module RungeKuttaDP45Module
    ! Dormand-Prince RK5(4)7M (DOPRI5 / MATLAB ode45): 7-stage FSAL embedded Runge-Kutta.
    ! The 5th-order solution (dp_b*) is propagated; the 4th-order estimate only feeds the error term (dp_e* = b5 - b4).
    ! Used for recombination, which has at least one step for each row of its table, so that six evaluations a step are better
    ! than nine. Everything else uses RungeKutta75.
    use precision
    implicit none
    private

    type, public :: RungeKuttaDP45Settings
        ! Solver state kept between calls
        ! The derivative at the returned x, y is in w(:, 1) (from the last stage) and used by the next call. Callers that
        ! modify x, y, n or the equations between calls must set this to false, or set ind = 1.
        logical :: first_derivative_valid = .false.
        real(dl) :: current_step_size = 0._dl
        real(dl) :: estimated_error = 0._dl
        real(dl) :: previous_xend = 0._dl
        logical :: xend_reached = .false.
        integer :: successive_failures = 0
    end type RungeKuttaDP45Settings

    public :: TClassRungeKuttaDP45
    abstract interface
    subroutine TClassRungeKuttaDP45(this, n, fcn, x, y, xend, tol, ind, settings, nw, w)
    use precision
    use classes, only: TCambComponent
    import :: RungeKuttaDP45Settings
    class(TCambComponent), target :: this
    integer, intent(in) :: n, nw
    integer, intent(inout) :: ind
    real(dl), intent(inout) :: x, y(n), w(nw, 9)
    real(dl), intent(in) :: xend, tol
    type(RungeKuttaDP45Settings), intent(inout) :: settings
    external fcn
    end subroutine TClassRungeKuttaDP45
    end interface

    end module RungeKuttaDP45Module


    subroutine RungeKuttaDP45(EV, n, fcn, x, y, xend, tol, ind, settings, nw, w)
    ! Integrate y' = fcn(x, y) from x to xend (which can be larger or smaller than x), where fcn is called as
    ! fcn(EV, n, x, y, yprime). The estimated error of each step is less than tol*max(1, abs(y(i))).
    ! ind = 1 starts a new integration, and ind = 3 continues from the previous xend.
    ! On return ind = 3, or -3 if the error is too large even for the smallest possible step.
    use precision
    use config, only: GlobalError, error_evolution
    use RungeKuttaDP45Module, only: RungeKuttaDP45Settings
    implicit none
    integer, intent(in) :: n, nw
    integer, intent(inout) :: ind
    real(dl), intent(inout) :: x, y(n), w(nw, 9)
    real(dl), intent(in) :: xend, tol
    type(RungeKuttaDP45Settings), intent(inout) :: settings
    real :: EV ! Not used here, can be any type
    external fcn

    real(dl), parameter :: one_fifth = 1._dl/5._dl
    real(dl), parameter :: max_step_size = 20._dl
    real(dl), parameter :: xend_stretch = 1.2_dl
    real(dl), parameter :: dp_a21 = 1._dl/5._dl
    real(dl), parameter :: dp_a31 = 3._dl/40._dl
    real(dl), parameter :: dp_a32 = 9._dl/40._dl
    real(dl), parameter :: dp_a41 = 44._dl/45._dl
    real(dl), parameter :: dp_a42 = -56._dl/15._dl
    real(dl), parameter :: dp_a43 = 32._dl/9._dl
    real(dl), parameter :: dp_a51 = 19372._dl/6561._dl
    real(dl), parameter :: dp_a52 = -25360._dl/2187._dl
    real(dl), parameter :: dp_a53 = 64448._dl/6561._dl
    real(dl), parameter :: dp_a54 = -212._dl/729._dl
    real(dl), parameter :: dp_a61 = 9017._dl/3168._dl
    real(dl), parameter :: dp_a62 = -355._dl/33._dl
    real(dl), parameter :: dp_a63 = 46732._dl/5247._dl
    real(dl), parameter :: dp_a64 = 49._dl/176._dl
    real(dl), parameter :: dp_a65 = -5103._dl/18656._dl
    real(dl), parameter :: dp_b1 = 35._dl/384._dl
    real(dl), parameter :: dp_b3 = 500._dl/1113._dl
    real(dl), parameter :: dp_b4 = 125._dl/192._dl
    real(dl), parameter :: dp_b5 = -2187._dl/6784._dl
    real(dl), parameter :: dp_b6 = 11._dl/84._dl
    real(dl), parameter :: dp_e1 = 71._dl/57600._dl
    real(dl), parameter :: dp_e3 = -71._dl/16695._dl
    real(dl), parameter :: dp_e4 = 71._dl/1920._dl
    real(dl), parameter :: dp_e5 = -17253._dl/339200._dl
    real(dl), parameter :: dp_e6 = 22._dl/525._dl
    real(dl), parameter :: dp_e7 = -1._dl/40._dl
    real(dl), parameter :: machine_roundoff = epsilon(1._dl)
    real(dl), parameter :: machine_tiny = tiny(1._dl)

    real(dl) :: temp, h, min_step, trial_x, trial_step
    integer :: i
    logical :: first_step

    select case (ind)
    case (1)
        if (n > nw .or. tol <= 0._dl) then
            call abort_runge_kutta_dp45()
            return
        end if
        settings = RungeKuttaDP45Settings()
        settings%previous_xend = x
        first_step = .true.
    case (3)
        if (settings%xend_reached .and. (x /= settings%previous_xend .or. xend == settings%previous_xend)) then
            call abort_runge_kutta_dp45()
            return
        end if
        settings%xend_reached = .false.
        first_step = .false.
    case default
        call abort_runge_kutta_dp45()
        return
    end select

    if (.not. settings%first_derivative_valid) call fcn(EV, n, x, y, w(1, 1))
    settings%first_derivative_valid = .false.

    step_loop: do
        min_step = 10._dl*max(machine_tiny, machine_roundoff*max(min(1._dl, maxval(abs(y(1:n))))/tol, abs(x)))

        if (first_step) then
            h = max_step_size*tol**one_fifth
            first_step = .false.
        else if (settings%successive_failures <= 1) then
            temp = 2._dl*settings%current_step_size
            if (tol < (2._dl/0.9_dl)**5*settings%estimated_error) then
                temp = 0.9_dl*(tol/settings%estimated_error)**one_fifth*settings%current_step_size
            end if
            h = max(temp, 0.5_dl*settings%current_step_size)
        else
            h = 0.5_dl*settings%current_step_size
        end if

        h = max(min(h, max_step_size), min_step)

        temp = abs(xend - x)
        if (h < temp .and. (temp > xend_stretch*h .or. temp > max_step_size)) then
            h = min(h, 0.5_dl*temp)
            trial_x = x + sign(h, xend - x)
        else
            h = temp
            trial_x = xend
        end if

        settings%current_step_size = h
        trial_step = trial_x - x

        w(1:n, 9) = y(1:n) + trial_step*dp_a21*w(1:n, 1)
        call fcn(EV, n, x + trial_step/5._dl, w(1, 9), w(1, 2))

        w(1:n, 9) = y(1:n) + trial_step*(dp_a31*w(1:n, 1) + dp_a32*w(1:n, 2))
        call fcn(EV, n, x + trial_step*(3._dl/10._dl), w(1, 9), w(1, 3))

        w(1:n, 9) = y(1:n) + trial_step*(dp_a41*w(1:n, 1) + dp_a42*w(1:n, 2) + dp_a43*w(1:n, 3))
        call fcn(EV, n, x + trial_step*(4._dl/5._dl), w(1, 9), w(1, 4))

        w(1:n, 9) = y(1:n) + trial_step*(dp_a51*w(1:n, 1) + dp_a52*w(1:n, 2) + dp_a53*w(1:n, 3) + &
            dp_a54*w(1:n, 4))
        call fcn(EV, n, x + trial_step*(8._dl/9._dl), w(1, 9), w(1, 5))

        w(1:n, 9) = y(1:n) + trial_step*(dp_a61*w(1:n, 1) + dp_a62*w(1:n, 2) + dp_a63*w(1:n, 3) + &
            dp_a64*w(1:n, 4) + dp_a65*w(1:n, 5))
        call fcn(EV, n, x + trial_step, w(1, 9), w(1, 6))

        w(1:n, 9) = y(1:n) + trial_step*(dp_b1*w(1:n, 1) + dp_b3*w(1:n, 3) + dp_b4*w(1:n, 4) + &
            dp_b5*w(1:n, 5) + dp_b6*w(1:n, 6))
        call fcn(EV, n, x + trial_step, w(1, 9), w(1, 7))

        temp = 0
        do i = 1, n
            temp = max(temp, abs(dp_e1*w(i, 1) + dp_e3*w(i, 3) + dp_e4*w(i, 4) + &
                dp_e5*w(i, 5) + dp_e6*w(i, 6) + dp_e7*w(i, 7))/max(1._dl, abs(y(i))))
        end do
        settings%estimated_error = temp*h

        if (settings%estimated_error <= tol) then
            x = trial_x
            y(1:n) = w(1:n, 9)
            settings%successive_failures = 0
            w(1:n, 1) = w(1:n, 7)

            if (x == xend) then
                ind = 3
                settings%previous_xend = xend
                settings%xend_reached = .true.
                settings%first_derivative_valid = .true.
                return
            end if
        else
            settings%successive_failures = settings%successive_failures + 1
            if (h <= xend_stretch*min_step) then
                ind = -3
                return
            end if
        end if
    end do step_loop

    contains

    subroutine abort_runge_kutta_dp45
    write(*, *) 'Error in RungeKuttaDP45, x =', x, ' xend =', xend
    call GlobalError('RungeKuttaDP45 error', error_evolution)

    end subroutine abort_runge_kutta_dp45

    end subroutine RungeKuttaDP45
