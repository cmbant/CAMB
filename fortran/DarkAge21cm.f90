    module DarkAge21cm
    use constants
    use Interpolation, only: TCubicSpline
    ! Functions for collision rates.
    implicit none

    contains

    function kappa_HH_21cm(T, deriv)
    ! Interpolation of Hydrogen-Hydrogen collision rate as function of Tmatter, from astro-ph/0608032
    ! if deriv return d log kappa / d log T
    real(dl), intent(in) :: T
    logical, intent(in) :: deriv
    integer, parameter :: n_table = 27
    integer, dimension(n_table), parameter :: Temps = [1, 2, 4, 6, 8, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, &
        200, 300, 500, 700, 1000, 2000, 3000, 5000, 7000, 10000]
    real, dimension(n_table), parameter :: rates = &
        [1.38e-13, 1.43e-13, 2.71e-13, 6.60e-13, 1.47e-12, 2.88e-12, 9.10e-12, 1.78e-11, 2.73e-11, &
        3.67e-11, 5.38e-11, 6.86e-11, 8.14e-11, 9.25e-11, &
        1.02e-10, 1.11e-10, 1.19e-10, 1.75e-10, 2.09e-10, 2.56e-10, 2.91e-10, 3.31e-10, 4.27e-10, &
        4.97e-10, 6.03e-10, 6.87e-10, 7.87e-10]

    type(TCubicSpline), save :: log_rate
    real(dl) kappa_HH_21cm

    if (log_rate%n == 0) call log_rate%Init(log(real(Temps, dl)), log(real(rates, dl)*0.01**3))

    if (deriv) then
        kappa_HH_21cm = 0
        if (T > Temps(1) .and. T < Temps(n_table)) kappa_HH_21cm = log_rate%Derivative(log(T))
    else
        kappa_HH_21cm = exp(log_rate%Value(log(min(max(T, real(Temps(1), dl)), real(Temps(n_table), dl)))))
    end if

    end function kappa_HH_21cm

    function kappa_eH_21cm(T, deriv)
    ! Polynomail fit to electron-Hydrogen collision rate as function of Tmatter; from astro-ph/0608032
    ! if deriv return d log kappa / d log T
    ! from astro-ph/0608032
    !    1 2.39e-10
    !    2 3.37e-10
    !    5 5.3e-10
    !    10 7.46e-10
    !    20 1.05e-9
    !    50 1.63e-9
    !    100 2.26e-9
    !    200 3.11e-9
    !    500 4.59e-9
    !    1000 5.92e-9
    !    2000 7.15e-9
    !    5000 8.17e-9
    !    10000 8.37e-9
    !    15000 8.29e-9
    !    20000 8.11e-9
    real(dl), intent(in) :: T
    logical, intent(in) :: deriv
    real(dl), dimension(6), parameter :: fit = &
        [5.86236d-005, -0.00171375_dl, 0.0137303_dl, -0.0435277_dl, 0.540905_dl, -22.1596_dl]
    real(dl) kappa_eH_21cm, logT

    logT = log(T)
    if (deriv) then
        kappa_eH_21cm = derivpolevl(logT, fit, 5)
    else
        kappa_eH_21cm = exp(polevl(logT, fit, 5))*0.01**3
    end if

    end function kappa_eH_21cm

    function polevl(x, coef, N)
    integer N
    real(dl) polevl
    real(dl) x, ans
    real(dl) coef(N + 1)
    integer i

    ans = coef(1)
    do i = 2, N + 1
        ans = ans*x + coef(i)
    end do
    polevl = ans

    end function polevl

    function derivpolevl(x, coef, N)
    integer N
    real(dl) derivpolevl
    real(dl) x, ans
    real(dl) coef(N + 1)
    integer i

    ans = coef(1)*N
    do i = 2, N
        ans = ans*x + coef(i)*(N - i + 1)
    end do
    derivpolevl = ans

    end function derivpolevl

    end module DarkAge21cm
