    module RungeKutta75Module
    ! Runge-Kutta 7(5) pair of Calvo, Franco, Montijano and Randez (J. Comput. Appl. Math. 76, 195 (1996)): nine stages,
    ! order seven, with error estimate of order five. Its free coefficients were chosen to reduce the dispersion and
    ! dissipation errors for oscillating solutions (orders 10 and 9), and it is stable for real negative h*lambda >
    ! -4.7. For the scalar perturbations it needs about half of the derivative evaluations of Dormand-Prince 5(4) for
    ! the same accuracy where the photon-baryon fluid or radiation multipoles oscillate, and has similar cost where the
    ! step size is limited by stability. See docs/changelog/2026-12-25-low-dispersion-integrator.md
    use precision
    implicit none
    private

    ! Number of columns of the workspace w(nw, rk75_nwork)
    integer, parameter, public :: rk75_nwork = 12

    ! The tableau: stage i is evaluated at x + rk75_c(i)*h and y + h*sum_j rk75_a(i, j)*f_j, and the step is
    ! y + h*sum_i rk75_b(i)*f_i
    real(dl), parameter, public :: rk75_c(9) = [ &
        0._dl, 4._dl/63, 2._dl/21, 1._dl/7, 7._dl/17, 13._dl/24, 7._dl/9, 91._dl/100, 1._dl]
    real(dl), parameter, public :: rk75_a(9, 9) = reshape([ &
        0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 4._dl/63, 0._dl, 0._dl, 0._dl, 0._dl, &
        0._dl, 0._dl, 0._dl, 0._dl, 1._dl/42, 1._dl/14, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, &
        1._dl/28, 0._dl, 3._dl/28, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, 12551._dl/19652, 0._dl, &
        -48363._dl/19652, 10976._dl/4913, 0._dl, 0._dl, 0._dl, 0._dl, 0._dl, -36616931._dl/27869184, 0._dl, &
        2370277._dl/442368, -255519173._dl/63700992, 226798819._dl/445906944, 0._dl, 0._dl, 0._dl, 0._dl, &
        -10401401._dl/7164612, 0._dl, 47383._dl/8748, -4914455._dl/1318761, -1498465._dl/7302393, &
        2785280._dl/3739203, 0._dl, 0._dl, 0._dl, 181002080831._dl/17500000000._dl, 0._dl, &
        -14827049601._dl/400000000, 23296401527134463._dl/857600000000000._dl, &
        2937811552328081._dl/949760000000000._dl, -243874470411._dl/69355468750._dl, &
        2857867601589._dl/3200000000000._dl, 0._dl, 0._dl, -228380759._dl/19257212, 0._dl, 4828803._dl/113948, &
        -331062132205._dl/10932626912._dl, -12727101935._dl/3720174304._dl, 22627205314560._dl/4940625496417._dl, &
        -268403949._dl/461033608, 3600000000000._dl/19176750553961._dl, 0._dl], [9, 9], order=[2, 1])
    real(dl), parameter, public :: rk75_b(9) = [ &
        95._dl/2366, 0._dl, 0._dl, 3822231133._dl/16579123200._dl, 555164087._dl/2298419200._dl, &
        1279328256._dl/9538891505._dl, 5963949._dl/25894400, 50000000000._dl/599799373173._dl, 28487._dl/712800]
    ! Fifth order interpolation, as in the Python package extensisq (CFMR7osc):
    !   y(x0 + theta*h) = y0 + h*sum_i theta**i sum_j interp(i, j)*f_j
    ! with f_j the derivatives for stages 1, 4-9 and at the end of the step
    real(dl), parameter, public :: rk75_interp(6, 8) = reshape([ &
        1._dl, -6248._dl/1183, 12056._dl/1183, -1345._dl/182, 97._dl/169, 160._dl/169, &
        0._dl, 661103345._dl/110527488, -12471420661._dl/828956160, 11535693337._dl/1105274880, &
        2373818279._dl/1381593600, -823543._dl/287832, &
        0._dl, 39338391._dl/20894720, -975441759._dl/114920960, 9504105153._dl/459683840._dl, &
        -1803301911._dl/82086400, 417605._dl/51304, &
        0._dl, -7599771648._dl/1907778301, 41855533056._dl/1907778301, -5870997504._dl/146752177, &
        295068082176._dl/9538891505._dl, -1517322240._dl/173434391, &
        0._dl, 684531._dl/517888, -11632653._dl/1294720, 14012109._dl/739840, -13714677._dl/924800, 2187._dl/578, &
        0._dl, 16000000000._dl/18175738581._dl, -2410000000000._dl/599799373173._dl, &
        10000000000._dl/2197067301._dl, -2000000000._dl/28561874913._dl, -4000000000._dl/3173541657._dl, &
        0._dl, 28487._dl/23760, -199409._dl/35640, 370331._dl/47520, -199409._dl/59400, 0._dl, &
        0._dl, -2._dl, 10._dl, -15._dl, 7._dl, 0._dl], [6, 8])

    ! The accepted steps of an integration, as needed to repeat them: from x with y (kept in single precision) by h
    ! to xend. y of step i is y(first(i) + 1:first(i) + n(i))
    type, public :: TStepRecord
        integer :: nstep = 0
        integer :: ny = 0
        integer, allocatable :: n(:), first(:)
        real(dl), allocatable :: x(:), h(:), xend(:)
        real, allocatable :: y(:)
    contains
    procedure :: Add => TStepRecord_Add
    end type TStepRecord

    type, public :: TRungeKutta75
        ! Settings, which can be changed between calls
        real(dl) :: max_step_size = 20._dl
        ! Largest step relative to x if non-zero, e.g. for stability of relaxation at a rate proportional to 1/x
        real(dl) :: max_relative_step = 0._dl
        ! The estimated error of each step is less than the tolerance times max(floor, abs(y(i))), where
        !   floor = min(1, max(error_floor_min, 0.3*(error_floor_k*x)**2))
        ! This is for perturbations that are of order one inside the horizon (k*x > 1), but of order (k*x)**2 outside
        ! it. If error_floor_k = 0, the floor is error_floor.
        real(dl) :: error_floor = 1._dl
        real(dl) :: error_floor_k = 0._dl
        real(dl) :: error_floor_min = 1.e-4_dl
        ! If greater than xend, steps can go past xend as far as dense_limit. The solution at xend is then interpolated,
        ! and later calls with xend inside the same step need no derivative evaluations. On return x, y are the
        ! interpolated values, while the solver is ahead of them.
        real(dl) :: dense_limit = 0._dl

        ! State kept between calls
        real(dl) :: step = 0._dl ! next step size
        ! w(:, 1) is the derivative at the current x, y
        logical :: first_derivative_valid = .false.
        ! The last step, from step_x0 to step_x1, is in w, with xend inside it
        logical :: step_valid = .false.
        real(dl) :: step_x0 = 0._dl, step_x1 = 0._dl
        ! If associated, each accepted step is added to it
        type(TStepRecord), pointer :: record => null()
    contains
    procedure :: Restart => TRungeKutta75_Restart
    end type TRungeKutta75

    public :: TClassRungeKutta75
    abstract interface
    subroutine TClassRungeKutta75(this, n, fcn, x, y, xend, tol, ind, rk, nw, w)
    use precision
    use classes, only: TCambComponent
    import :: TRungeKutta75, rk75_nwork
    class(TCambComponent), target :: this
    integer, intent(in) :: n, nw
    integer, intent(inout) :: ind
    real(dl), intent(inout) :: x, y(n), w(nw, rk75_nwork)
    real(dl), intent(in) :: xend, tol
    type(TRungeKutta75), intent(inout) :: rk
    external fcn
    end subroutine TClassRungeKutta75
    end interface

    contains

    subroutine TRungeKutta75_Restart(this)
    ! Must be called if x, y, the number of variables or the equations are changed between calls. The next step is tried
    ! with the same size as before.
    class(TRungeKutta75) :: this

    this%first_derivative_valid = .false.
    this%step_valid = .false.

    end subroutine TRungeKutta75_Restart

    subroutine TStepRecord_Add(this, x, h, xend, n, y)
    class(TStepRecord) :: this
    real(dl), intent(in) :: x, h, xend
    integer, intent(in) :: n
    real(dl), intent(in) :: y(n)
    integer, allocatable :: itmp(:)
    real(dl), allocatable :: rtmp(:)
    real, allocatable :: ytmp(:)
    integer size_steps, size_y

    if (.not. allocated(this%x)) then
        allocate(this%x(256), this%h(256), this%xend(256), this%n(256), this%first(256), this%y(256*n))
    end if
    size_steps = size(this%x)
    if (this%nstep == size_steps) then
        call Grow(this%x)
        call Grow(this%h)
        call Grow(this%xend)
        allocate(itmp(2*size_steps))
        itmp(1:size_steps) = this%n
        call move_alloc(itmp, this%n)
        allocate(itmp(2*size_steps))
        itmp(1:size_steps) = this%first
        call move_alloc(itmp, this%first)
    end if
    size_y = size(this%y)
    if (this%ny + n > size_y) then
        allocate(ytmp(max(2*size_y, this%ny + n)))
        ytmp(1:this%ny) = this%y(1:this%ny)
        call move_alloc(ytmp, this%y)
    end if
    this%nstep = this%nstep + 1
    this%x(this%nstep) = x
    this%h(this%nstep) = h
    this%xend(this%nstep) = xend
    this%n(this%nstep) = n
    this%first(this%nstep) = this%ny
    this%y(this%ny + 1:this%ny + n) = real(y)
    this%ny = this%ny + n

    contains

    subroutine Grow(values)
    real(dl), allocatable, intent(inout) :: values(:)

    allocate(rtmp(2*size_steps))
    rtmp(1:size_steps) = values
    call move_alloc(rtmp, values)

    end subroutine Grow

    end subroutine TStepRecord_Add

    end module RungeKutta75Module


    subroutine RungeKutta75(EV, n, fcn, x, y, xend, tol, ind, rk, nw, w)
    ! Integrate y' = fcn(x, y) from x to xend > x, where fcn is called as fcn(EV, n, x, y, yprime). Continues from the
    ! previous call with the same rk and w.
    ! On return ind = 3, or -3 if the error is too large even for the smallest possible step.
    use precision
    use RungeKutta75Module
    implicit none
    real :: EV ! Not used here, can be any type
    integer, intent(in) :: n, nw
    integer, intent(inout) :: ind
    real(dl), intent(inout) :: x, y(n), w(nw, rk75_nwork)
    real(dl), intent(in) :: xend, tol
    type(TRungeKutta75), intent(inout) :: rk
    external fcn
    ! Columns of w: derivatives for stages 1-9 (first index 1-9), derivative at the end of the step, and y at the start
    ! and end. The derivative at the end is only used for interpolation and as stage 1 of the next step, so interpolating
    ! needs no more evaluations than not interpolating (nine a step)
    integer, parameter :: ix_end = 10, ix_y0 = 11, ix_y = 12
    real(dl) max_step
    real(dl), parameter :: safety = 0.8_dl, max_increase = 2._dl
    ! A step this much larger than the expected size is allowed if it then ends at the limit. Must have stretch*safety < 1,
    ! as otherwise a rejected step ending at the limit could be repeated with the same size for ever
    real(dl), parameter :: stretch = 1.2_dl
    real(dl), parameter :: err_power = 1._dl/6, min_err = 1.e-9_dl
    real(dl), parameter :: c2 = rk75_c(2), c3 = rk75_c(3), c4 = rk75_c(4), c5 = rk75_c(5), c6 = rk75_c(6), &
        c7 = rk75_c(7), c8 = rk75_c(8)
    real(dl), parameter :: a21 = rk75_a(2, 1)
    real(dl), parameter :: a31 = rk75_a(3, 1), a32 = rk75_a(3, 2)
    real(dl), parameter :: a41 = rk75_a(4, 1), a43 = rk75_a(4, 3)
    real(dl), parameter :: a51 = rk75_a(5, 1), a53 = rk75_a(5, 3), a54 = rk75_a(5, 4)
    real(dl), parameter :: a61 = rk75_a(6, 1), a63 = rk75_a(6, 3), a64 = rk75_a(6, 4), a65 = rk75_a(6, 5)
    real(dl), parameter :: a71 = rk75_a(7, 1), a73 = rk75_a(7, 3), a74 = rk75_a(7, 4), a75 = rk75_a(7, 5), &
        a76 = rk75_a(7, 6)
    real(dl), parameter :: a81 = rk75_a(8, 1), a83 = rk75_a(8, 3), a84 = rk75_a(8, 4), a85 = rk75_a(8, 5), &
        a86 = rk75_a(8, 6), a87 = rk75_a(8, 7)
    real(dl), parameter :: a91 = rk75_a(9, 1), a93 = rk75_a(9, 3), a94 = rk75_a(9, 4), a95 = rk75_a(9, 5), &
        a96 = rk75_a(9, 6), a97 = rk75_a(9, 7), a98 = rk75_a(9, 8)
    real(dl), parameter :: b1 = rk75_b(1), b4 = rk75_b(4), b5 = rk75_b(5), b6 = rk75_b(6), b7 = rk75_b(7), &
        b8 = rk75_b(8), b9 = rk75_b(9)
    ! Difference of the fifth and seventh order solutions (zero for the last stage)
    real(dl), parameter :: e1 = 1689248233._dl/50104356120._dl - b1, e4 = 1._dl/4 - b4, &
        e5 = 28320758959727._dl/152103780259200._dl - b5, e6 = 66180849792._dl/341834007515._dl - b6, &
        e7 = 31163653341._dl/152322513280._dl - b7, e8 = 36241511875000._dl/394222326561063._dl - b8
    real(dl) h, err, err_i, err_sum, err_floor, limit, x_new, h_min
    integer i

    ind = 3
    if (rk%step_valid) then
        if (xend < rk%step_x1) then
            call Interpolate
            return
        end if
        ! Continue from the end of the stored step
        x = rk%step_x1
        y = w(1:n, ix_y)
        w(1:n, 1) = w(1:n, ix_end)
        rk%step_valid = .false.
        rk%first_derivative_valid = .true.
    end if
    if (rk%step <= 0) rk%step = merge(x/2, xend - x, x > 0)

    do while (x < xend)
        if (.not. rk%first_derivative_valid) then
            call fcn(EV, n, x, y, w(1, 1))
            rk%first_derivative_valid = .true.
        end if

        max_step = rk%max_step_size
        if (x > 0 .and. rk%max_relative_step > 0) max_step = min(max_step, rk%max_relative_step*x)
        h = min(rk%step, max_step)
        limit = max(xend, rk%dense_limit)
        if (limit - x <= min(stretch*h, max_step)) then
            h = limit - x
            x_new = limit
        else
            ! Not leaving a very short step for the next one
            h = min(h, (limit - x)/2)
            x_new = x + h
        end if

        w(1:n, ix_y) = y + h*a21*w(1:n, 1)
        call fcn(EV, n, x + c2*h, w(1, ix_y), w(1, 2))
        w(1:n, ix_y) = y + h*(a31*w(1:n, 1) + a32*w(1:n, 2))
        call fcn(EV, n, x + c3*h, w(1, ix_y), w(1, 3))
        w(1:n, ix_y) = y + h*(a41*w(1:n, 1) + a43*w(1:n, 3))
        call fcn(EV, n, x + c4*h, w(1, ix_y), w(1, 4))
        w(1:n, ix_y) = y + h*(a51*w(1:n, 1) + a53*w(1:n, 3) + a54*w(1:n, 4))
        call fcn(EV, n, x + c5*h, w(1, ix_y), w(1, 5))
        w(1:n, ix_y) = y + h*(a61*w(1:n, 1) + a63*w(1:n, 3) + a64*w(1:n, 4) + a65*w(1:n, 5))
        call fcn(EV, n, x + c6*h, w(1, ix_y), w(1, 6))
        w(1:n, ix_y) = y + h*(a71*w(1:n, 1) + a73*w(1:n, 3) + a74*w(1:n, 4) + a75*w(1:n, 5) + a76*w(1:n, 6))
        call fcn(EV, n, x + c7*h, w(1, ix_y), w(1, 7))
        w(1:n, ix_y) = y + h*(a81*w(1:n, 1) + a83*w(1:n, 3) + a84*w(1:n, 4) + a85*w(1:n, 5) + a86*w(1:n, 6) &
            + a87*w(1:n, 7))
        call fcn(EV, n, x + c8*h, w(1, ix_y), w(1, 8))

        ! The error estimate does not use the last stage, so it is not needed if the step is rejected
        err_floor = rk%error_floor
        if (rk%error_floor_k > 0) &
            err_floor = min(1._dl, max(rk%error_floor_min, 0.3_dl*(rk%error_floor_k*x)**2))
        err = 0
        err_sum = 0
        do i = 1, n
            err_i = abs(e1*w(i, 1) + e4*w(i, 4) + e5*w(i, 5) + e6*w(i, 6) + e7*w(i, 7) + e8*w(i, 8)) &
                /max(err_floor, abs(y(i)))
            err = max(err, err_i)
            err_sum = err_sum + err_i
        end do
        err = err*h/tol
        ! max can ignore NaN, but a trial step that is too long can give an invalid state, and must then be rejected
        if (.not. err_sum <= huge(1._dl)) err = huge(1._dl)
        if (err > 1) then
            ! Rejected. A step of h_min can have been stretched
            h_min = 10*max(tiny(1._dl), epsilon(1._dl)*abs(x))
            if (h <= stretch*h_min) then
                ind = -3
                return
            end if
            rk%step = max(h_min, h*max(0.2_dl, safety/err**err_power))
            cycle
        end if

        w(1:n, ix_y) = y + h*(a91*w(1:n, 1) + a93*w(1:n, 3) + a94*w(1:n, 4) + a95*w(1:n, 5) + a96*w(1:n, 6) &
            + a97*w(1:n, 7) + a98*w(1:n, 8))
        call fcn(EV, n, x_new, w(1, ix_y), w(1, 9))

        ! Size for the next step. This one may have been shortened, so do not limit to an increase from its size, or use
        ! its error if that would be extrapolating a long way.
        if (err > min_err) then
            rk%step = min(h*safety/err**err_power, max(rk%step, max_increase*h))
        else
            rk%step = max(rk%step, max_increase*h)
        end if

        if (associated(rk%record)) call rk%record%Add(x, h, x_new, n, y)

        if (x_new > xend) then
            w(1:n, ix_y0) = y
            w(1:n, ix_y) = y + h*(b1*w(1:n, 1) + b4*w(1:n, 4) + b5*w(1:n, 5) + b6*w(1:n, 6) + b7*w(1:n, 7) &
                + b8*w(1:n, 8) + b9*w(1:n, 9))
            call fcn(EV, n, x_new, w(1, ix_y), w(1, ix_end))
            rk%step_x0 = x
            rk%step_x1 = x_new
            rk%step_valid = .true.
            call Interpolate
            return
        end if
        y = y + h*(b1*w(1:n, 1) + b4*w(1:n, 4) + b5*w(1:n, 5) + b6*w(1:n, 6) + b7*w(1:n, 7) &
            + b8*w(1:n, 8) + b9*w(1:n, 9))
        x = x_new
        ! Done at xend if not stepping beyond it (dense_limit = 0), as the last call of fcn can then be used to set
        ! quantities in EV at the end point
        call fcn(EV, n, x, y, w(1, 1))
    end do

    contains

    subroutine Interpolate
    ! Set x, y to xend and the solution there, from the stored step
    real(dl) h, theta, b(size(rk75_interp, 2))
    integer j

    h = rk%step_x1 - rk%step_x0
    theta = (xend - rk%step_x0)/h
    do j = 1, size(b)
        b(j) = h*theta*(rk75_interp(1, j) + theta*(rk75_interp(2, j) + theta*(rk75_interp(3, j) &
            + theta*(rk75_interp(4, j) + theta*(rk75_interp(5, j) + theta*rk75_interp(6, j))))))
    end do
    !$OMP SIMD
    do j = 1, n
        y(j) = w(j, ix_y0) + b(1)*w(j, 1) + b(2)*w(j, 4) + b(3)*w(j, 5) + b(4)*w(j, 6) + b(5)*w(j, 7) &
            + b(6)*w(j, 8) + b(7)*w(j, 9) + b(8)*w(j, ix_end)
    end do
    x = xend

    end subroutine Interpolate

    end subroutine RungeKutta75
