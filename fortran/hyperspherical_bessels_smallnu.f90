! Open-universe (K=-1) hyperspherical Bessel functions for nu << l.
!
! For sinh(chi) >> 1 the reduced equation u'' = [l(l+1)/sinh(chi)**2 - nu**2] u
! has the potential 4 Lambda**2 exp(-2 chi), and x = 2 Lambda exp(-chi) turns it
! into the modified Bessel equation of imaginary order. Normalizing to the
! large-chi oscillation sin(nu chi - delta)/nu (amplitude 1/nu),
!
!   u_l^nu(chi) ~= sqrt(sinh(pi nu)/(pi nu)) K_{i nu}(x),
!   x = 2 Lambda exp(-chi) (1 - exp(-2 chi))**(-1/3),
!   log Lambda = Im log Gamma(l+1+i nu)/nu.
!
! The factor (1 - exp(-2 chi))**(-1/3) cancels the first exp(-2 chi) correction
! to the potential. For nu <= 0.02 l, nu < 7 and l >= 100 the error is below 5e-5 of the
! peak of phi, decreasing as 1/l**2 at fixed nu; where the form is poor, at small chi, u is
! exponentially small. K_{i nu} is evaluated from
! int_0^inf exp(-x cosh t) cos(nu t) dt by the trapezoid rule, which converges
! geometrically for this analytic integrand.
!
! open_tail_u is the outgoing-wave series in exp(-2 chi), valid at all l
! beyond the turning point. Assume inputs all pre-validated.

    module HypersphericalBesselSmallNu
    use, intrinsic :: iso_fortran_env, only: real64
    use constants, only: pi_dp => const_pi
    implicit none
    private

    integer, parameter :: dp = real64

    real(dp), parameter :: euler_gamma = 0.577215664901532860606512090082402431043_dp
    real(dp), parameter :: nu_zero = 1.0e-8_dp
    integer, parameter :: smallnu_l_min = 100
    real(dp), parameter :: smallnu_alpha_max = 0.02_dp
    ! Validated range; at larger nu the e**(pi nu/2) normalization times the tiny
    ! K_{i nu} makes the quadrature cancellation-limited (and sinh overflows).
    ! The Airy fallback covers nu >= 7.
    real(dp), parameter :: smallnu_nu_max = 7.0_dp
    ! Truncate the K integral where exp(-x (cosh t - 1)) < exp(-ki_tail).
    real(dp), parameter :: ki_tail = 40.0_dp
    ! exp(-x) underflows; u is then negligible relative to the peak.
    real(dp), parameter :: ki_x_max = 700.0_dp

    public :: open_smallnu_u, open_tail_u

    contains

    function open_tail_u(l, nu, chi, ok) result(u)
    ! Outgoing-wave series in z=exp(-2*chi). Store imaginary parts
    ! divided by nu to include the continuous zero-frequency limit.
    integer, intent(in) :: l
    real(dp), intent(in) :: nu, chi
    logical, intent(out) :: ok
    real(dp) :: u, ell, z, nu2, d, theta, sin_phase, a, b, fac, ar, ai, tr, ti, sr, si, next
    integer :: j

    ok = .false.
    u = 0.0_dp
    ell = real(l, dp)
    z = exp(-2*chi)
    nu2 = nu*nu
    ! Bound the first term ratio and the external factor (1-z)**(-l).
    if (z > 0.125_dp .or. (z*ell)**2*(ell*ell + nu2) > 4*(1 + nu2)) return

    d = chi - open_smallnu_loglambda(l, nu)
    if (nu < nu_zero) then
        d = d - euler_gamma
        theta = nu*d
        sin_phase = d
    else
        theta = nu*d + arg_gamma_1_plus_i(nu)
        sin_phase = sin(theta)/nu
    end if
    tr = 1.0_dp
    ti = 0.0_dp
    sr = tr
    si = ti
    do j = 1, min(l, 20)
        a = ell - j + 1
        b = real(j, dp)
        fac = z*(a/b)/(b*b + nu2)
        ar = fac*(a*b - nu2)
        ai = fac*(ell + 1)
        next = tr*ar - nu2*ti*ai
        ti = tr*ai + ti*ar
        tr = next
        sr = sr + tr
        si = si + ti
        ! The modulus of the next term ratio is at most 2/(j+1).
        if (j >= 2 .and. abs(tr) + abs(ti) < 1.0e-9_dp) exit
    end do
    u = (sin_phase*sr + cos(theta)*si)*(1 - z)**(-l)
    ok = .true.

    end function open_tail_u


    function open_smallnu_u(l, nu, chi, ok) result(u)
    integer, intent(in) :: l
    real(dp), intent(in) :: nu, chi
    logical, intent(out) :: ok
    real(dp) :: u, x, a, norm

    ok = l >= smallnu_l_min .and. nu >= 0.0_dp .and. nu < smallnu_nu_max .and. nu <= smallnu_alpha_max*l
    u = 0.0_dp
    if (.not. ok) return
    x = 2*exp(open_smallnu_loglambda(l, nu) - chi - log(1 - exp(-2*chi))/3)
    if (x > ki_x_max) return
    a = pi_dp*nu
    if (a < 1.0e-3_dp) then
        norm = sqrt(1 + a*a/6)
    else
        norm = sqrt(sinh(a)/a)
    end if
    u = norm*ki_nu_integral(nu, x)

    end function open_smallnu_u

    function ki_nu_integral(nu, x) result(val)
    ! K_{i nu}(x) = int_0^inf exp(-x cosh t) cos(nu t) dt by the trapezoid rule.
    ! The integrand is analytic in |Im t| < pi/2, so the absolute error in the
    ! normalized u is roughly exp(pi nu - pi**2/h); the step keeps this tiny.
    ! When routed after open_tail_u, x >~ 2.8 and the floor of 16 applies.
    real(dp), intent(in) :: nu, x
    real(dp) :: val, t_max, h, ch1, cs1, ch, ch_prev, cs, cs_prev, next
    integer :: n, k

    ! The tail series normally handles small x; the floor only keeps n finite.
    t_max = acosh(1 + ki_tail/max(x, 1.0e-300_dp))
    n = max(16, ceiling(t_max*(pi_dp*nu + 25)/pi_dp**2))
    h = t_max/n
    ch1 = cosh(h)
    cs1 = cos(nu*h)
    val = 0.5_dp*exp(-x)
    ch_prev = 1.0_dp
    cs_prev = 1.0_dp
    ch = ch1
    cs = cs1
    do k = 1, n
        val = val + exp(-x*ch)*cs
        next = 2*ch1*ch - ch_prev
        ch_prev = ch
        ch = next
        next = 2*cs1*cs - cs_prev
        cs_prev = cs
        cs = next
    end do
    val = val*h

    end function ki_nu_integral

    function open_smallnu_loglambda(l, nu) result(loglambda)
    ! Im log Gamma(l+1+i*nu)/nu on the branch continuous from nu=0.
    integer, intent(in) :: l
    real(dp), intent(in) :: nu
    real(dp) :: loglambda, b, a, abs_z_sq, inv_z_sq
    integer :: j

    b = abs(nu)
    if (l >= 8) then
        ! Stirling expansion at z=l+i*b, with Im divided by b analytically.
        a = real(l, dp)
        abs_z_sq = a*a + b*b
        inv_z_sq = 1/abs_z_sq
        if (b < nu_zero) then
            loglambda = log(a) + 0.5_dp/a - inv_z_sq*(1.0_dp/12 - inv_z_sq/120)
        else
            loglambda = 0.5_dp*log(abs_z_sq) + (a + 0.5_dp)*atan(b/a)/b - 1 - inv_z_sq/12 &
                + (3*a*a - b*b)*inv_z_sq**3/360
        end if
    else if (b < nu_zero) then
        loglambda = -euler_gamma
        do j = 1, l
            loglambda = loglambda + 1.0_dp/j
        end do
    else
        loglambda = arg_gamma_1_plus_i(b)
        do j = 1, l
            loglambda = loglambda + atan(b/j)
        end do
        loglambda = loglambda/b
    end if

    end function open_smallnu_loglambda

    function arg_gamma_1_plus_i(nu) result(arg)
    ! Imaginary part of log Gamma(1+i nu), evaluated with the same
    ! g = 7, n = 9 Lanczos approximation using real arithmetic specialized to z = 1 + i nu.
    real(dp), intent(in) :: nu
    real(dp) :: arg, b, t_re, logabs_t, theta_t, x_re, x_im
    real(dp) :: a, den
    integer :: i
    real(dp), parameter :: g = 7.0_dp
    real(dp), parameter :: p(9) = [ &
        0.99999999999980993227684700473478_dp, &
        676.520368121885098567009190444019_dp, &
        -1259.13921672240287047156078755283_dp, &
        771.3234287776530788486528258894_dp, &
        -176.61502916214059906584551354_dp, &
        12.507343278686904814458936853_dp, &
        -0.13857109526572011689554707_dp, &
        0.000009984369578019570859563e0_dp, &
        0.000000150563273514931155834e0_dp]

    b = abs(nu)
    t_re = g + 0.5_dp
    logabs_t = 0.5_dp*log(t_re*t_re + b*b)
    theta_t = atan2(b, t_re)

    x_re = p(1)
    x_im = 0.0_dp
    do i = 2, 9
        a = real(i - 1, dp)
        den = a*a + b*b
        x_re = x_re + p(i)*a/den
        x_im = x_im - p(i)*b/den
    end do

    arg = 0.5_dp*theta_t + b*logabs_t - b + atan2(x_im, x_re)

    end function arg_gamma_1_plus_i

    end module HypersphericalBesselSmallNu
