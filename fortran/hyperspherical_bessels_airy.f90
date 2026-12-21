    module HypersphericalBesselUtils
    use iso_fortran_env, only: real64
    use constants, only: const_pi
    implicit none
    private

    integer, parameter :: dp = real64
    real(dp), parameter :: CACHE_EPS = 1.0e-12_dp

    public :: dp, CACHE_EPS
    public :: normalize_chi, turning_point, curved_radius, qintegral_exact, qintegral_osc_block

    contains

    elemental subroutine normalize_chi(l, K, nu, chi, achi, symm)
    ! Fold a nonnegative radial coordinate chi into the fundamental domain.
    ! Open/flat retain chi unchanged; closed space additionally uses the pi-
    ! and pi/2-reflection symmetries of phi_l^nu to reduce achi to [0, pi/2]
    ! and returns the corresponding parity sign symm.
    integer, intent(in) :: l, K
    real(dp), intent(in) :: nu, chi
    real(dp), intent(out) :: achi, symm
    integer :: inu

    achi = abs(chi)
    symm = 1.0_dp

    if (K /= 1) return

    inu = nint(nu)
    ! modulo is exact, so skip it (it can be relatively slow) when achi is already in range
    if (achi >= 2.0_dp*const_pi) achi = modulo(achi, 2.0_dp*const_pi)
    if (achi > const_pi) then
        achi = 2.0_dp*const_pi - achi
        if (mod(l, 2) /= 0) symm = -symm
    end if
    if (achi > const_pi/2.0_dp) then
        achi = const_pi - achi
        if (mod(inu - l - 1, 2) /= 0) symm = -symm
    end if

    end subroutine normalize_chi

    elemental real(dp) function turning_point(ell, nu, K)
    ! Classical turning point chi_t, where S_K(chi_t) = ell/nu and the
    ! centrifugal term ell^2/S_K^2 balances nu^2.  Callers must supply
    ! ell < nu for K=1.
    real(dp), intent(in) :: ell, nu
    integer, intent(in) :: K

    select case (K)
    case (-1)
        turning_point = asinh(ell/nu)
    case (0)
        turning_point = ell/nu
    case (1)
        turning_point = asin(ell/nu)
    case default
        turning_point = 0.0_dp
    end select

    end function turning_point

    elemental real(dp) function curved_radius(K, chi)
    ! Comoving angular-diameter distance S_K(chi): sinh, chi, sin for K=-1,0,1.
    integer, intent(in) :: K
    real(dp), intent(in) :: chi

    select case (K)
    case (-1)
        curved_radius = sinh(chi)
    case (1)
        curved_radius = sin(chi)
    case default
        curved_radius = chi
    end select

    end function curved_radius

    elemental real(dp) function qintegral_exact(sin_K, alpha, K) result(q)
    ! Closed-form Liouville-Green action |int_chi^chi_t sqrt(|1/S_K^2 - alpha^2|) dchi'|
    ! between chi (with sin_K = S_K(chi)) and the turning point, for alpha = nu/ell.
    ! The x = alpha*S_K > 1 branch is the oscillatory side, x < 1 the evanescent side.
    real(dp), intent(in) :: sin_K, alpha
    integer, intent(in) :: K

    real(dp), parameter :: zero = 0.0_dp, one = 1.0_dp, two = 2.0_dp, half = 0.5_dp
    real(dp) :: x, x2, a2, ha, r1, r2, u, m

    x = alpha*sin_K
    x2 = x*x
    a2 = alpha*alpha
    ha = half*alpha

    select case (K)

    case (0)
        if (x > one) then
            r1 = sqrt(x2 - one)
            q = self_minus_atan(r1)
        else
            r1 = sqrt(max(zero, one - x2))
            q = atanh_minus_self(r1, x)
        end if

    case (-1)
        if (x > one) then
            q = qintegral_osc(sin_K, alpha, K)
        else
            u = sqrt(max(zero, one - x2))
            r2 = sqrt(x2 + a2)
            r1 = u*r2
            q = ha*atan2(-two*r1, two*x2 + a2 - one) &
                + asinh(alpha*u/max(x*sqrt(one + a2), CACHE_EPS))
        end if

    case default
        if (x > one) then
            q = qintegral_osc(sin_K, alpha, K)
        else
            m = a2 - one
            if (m > CACHE_EPS) then
                u = sqrt(max(zero, one - x2))
                q = asinh(alpha*u/max(x*sqrt(m), CACHE_EPS)) - alpha*asinh(u/sqrt(m))
            else
                q = -half*log(max(x2, CACHE_EPS))
            end if
        end if
    end select

    end function qintegral_exact

    elemental real(dp) function qintegral_osc(sin_K, alpha, K) result(q)
    ! qintegral_exact for K = +-1 on the oscillatory side x = alpha*sin_K > 1
    real(dp), intent(in) :: sin_K, alpha
    integer, intent(in) :: K
    real(dp), parameter :: zero = 0.0_dp, one = 1.0_dp, two = 2.0_dp, half = 0.5_dp
    real(dp) :: x, x2, a2, r1, r2

    x = alpha*sin_K
    x2 = x*x
    a2 = alpha*alpha
    r1 = sqrt(x2 - one)
    if (K == -1) then
        r2 = sqrt(x2 + a2)
        q = alpha*asinh(r1/sqrt(one + a2)) - atan2(alpha*r1, r2)
    else
        r2 = sqrt(max(zero, a2 - x2))
        q = half*alpha*atan2(two*r1*r2, a2 + one - two*x2) &
            - atan2(alpha*r1, r2)
    end if

    end function qintegral_osc

    pure subroutine qintegral_osc_block(n, sin_K, alpha, K, q)
    ! q(i) = qintegral_exact(sin_K(i), alpha, K) for K = +-1 and alpha*sin_K(i) > 1, in a loop the
    ! compiler can vectorize
    integer, intent(in) :: n, K
    real(dp), intent(in) :: sin_K(n), alpha
    real(dp), intent(out) :: q(n)
    integer :: i

    do i = 1, n
        q(i) = qintegral_osc(sin_K(i), alpha, K)
    end do

    end subroutine qintegral_osc_block

    elemental real(dp) function atanh_minus_self(y, x) result(res)
    ! atanh(y) - y for y = sqrt(1 - x^2) with x > 0.  Since (1 + y)(1-y) = x^2,
    ! atanh(y) = log((1 + y)/x); using that identity instead of atanh avoids the
    ! cancellation in 1 - y, which otherwise destroys the result as x -> 0
    ! (about 0.4 absolute error at x = 1e-8).  Small y still needs the series.
    real(dp), intent(in) :: y, x

    real(dp), parameter :: one = 1.0_dp
    real(dp), parameter :: small_cut = 1.0e-3_dp
    real(dp) :: y2

    if (abs(y) < small_cut) then
        y2 = y*y
        res = y*y2*(one/3.0_dp + y2*(one/5.0_dp + y2*(one/7.0_dp)))
    else
        res = log((one + y)/max(x, tiny(one))) - y
    end if

    end function atanh_minus_self

    elemental real(dp) function self_minus_atan(y) result(res)
    ! y - atan(y), series-summed for small |y| where the two terms cancel.
    real(dp), intent(in) :: y

    real(dp), parameter :: one = 1.0_dp
    real(dp), parameter :: small_cut = 1.0e-3_dp
    real(dp) :: y2

    if (abs(y) < small_cut) then
        y2 = y*y
        res = y*y2*(one/3.0_dp + y2*(-one/5.0_dp + y2*(one/7.0_dp)))
    else
        res = y - atan(y)
    end if

    end function self_minus_atan

    end module HypersphericalBesselUtils


    module HypersphericalBesselAiry
    ! One-point second-order Airy/Olver approximation for open hyperspherical Bessel functions.
    ! It solves the reduced equation u'' = lambda^2 q(chi) u + r(chi) u with
    ! u = S_K(chi) phi_l^nu(chi), normalized to the exact origin amplitude.
    ! The local second-order correction is calibrated to about 1e-4 peak-relative
    ! accuracy in its gate against phi_recurs.
    use constants, only: const_pi
    use HypersphericalBesselUtils, only: dp, qintegral_exact
    use MathUtils, only: airy_fast
    implicit none
    private

    real(dp), parameter :: AIRY_SECOND_TAIL_ZERO_X = 25.77_dp
    real(dp), parameter :: AIRY_SECOND_LOCAL_Y = 0.05_dp

    public :: open_airy_u

    contains

    pure real(dp) function airy_b0_prime_turn(kappa) result(bp)
    ! Derivative with respect to zeta at the turning point (kappa=K/beta^2).
    real(dp), intent(in) :: kappa

    bp = (1.0_dp + kappa)*(8.0_dp*kappa*kappa - 9.0_dp*kappa + 8.0_dp) &
        /(900.0_dp*(1.0_dp - kappa)**2)

    end function airy_b0_prime_turn

    pure subroutine airy_zeta_ratio(beta, s, zeta, ratio, ct)
    ! Action and Liouville amplitude ratio, without constructing chi_t.
    ! Near the turn use the analytic series in y, also used by the B0
    ! expansion.  Form zeta/q without dividing two small quantities.
    real(dp), intent(in) :: beta, s
    real(dp), intent(out) :: zeta, ratio, ct
    real(dp) :: s2, b2, kappa, c2, delta, y, w, p, r, h2, h3, h4, h5, f, zscale

    s2 = s*s
    b2 = beta*beta
    kappa = -1.0_dp/b2
    c2 = 1.0_dp + s2
    delta = 1.0_dp - b2*s2
    ct = 0.0_dp
    if (abs(delta)*max(1.0_dp, abs(kappa)) <= AIRY_SECOND_LOCAL_Y*c2) then
        y = delta/c2
        w = kappa*y
        p = y + w
        r = y*w
        ! h_j = sum_{i = 0}^j y^(j-i) w^i; F = sum 3 h_j/(2j + 3).
        h2 = p*p - r
        h3 = p*h2 - r*p
        h4 = p*h3 - r*h2
        h5 = p*h4 - r*h3
        f = 1.0_dp + 0.6_dp*p + (3.0_dp/7.0_dp)*h2 + h3/3.0_dp &
            + (3.0_dp/11.0_dp)*h4 + (3.0_dp/13.0_dp)*h5
        ct = ((1.0_dp - kappa)/2.0_dp)**(2.0_dp/3.0_dp)
        zscale = ct*f**(2.0_dp/3.0_dp)
        zeta = y*zscale
        ratio = zscale*s2/c2
    else
        zeta = sign((1.5_dp*max(0.0_dp, qintegral_exact(s, beta, -1)))**(2.0_dp/3.0_dp), delta)
        ratio = abs(zeta*s2/delta)
    end if

    end subroutine airy_zeta_ratio

    pure real(dp) function open_airy_u(l, nu, sinh_chi) result(u)
    ! Reduced u = sinh(chi)*phi, for l >= 100, nu >= 7 and chi > 0.
    integer, intent(in) :: l
    real(dp), intent(in) :: nu, sinh_chi
    real(dp) :: lambda, beta, zeta, ratio, ct, lc, lc2
    real(dp) :: xairy, ai, aip, b0, a1, bp0, series, norm, inv_l2

    lambda = real(l, dp) + 0.5_dp
    beta = nu/lambda
    call airy_zeta_ratio(beta, sinh_chi, zeta, ratio, ct)
    lc = lambda**(1.0_dp/3.0_dp)
    lc2 = lc*lc
    xairy = lc2*zeta
    u = 0.0_dp
    if (xairy > AIRY_SECOND_TAIL_ZERO_X) return

    call second_coeffs_onepoint_fast(beta, sinh_chi, zeta, ct, b0, a1, bp0)
    call airy_fast(xairy, ai, aip)

    inv_l2 = 1.0_dp/(lambda*lambda)
    series = ai*(1.0_dp + a1*inv_l2) + b0*aip*(lc2*inv_l2)
    ! The open origin normalization reduces to this after cancellation of
    ! gamma and action terms. The omitted corrections are below the error target.
    norm = sqrt(const_pi/nu)/lc*(1.0_dp - 0.5_dp*bp0*inv_l2)
    u = norm*sqrt(sqrt(ratio))*series

    end function open_airy_u

    pure subroutine second_coeffs_onepoint_fast(beta, s, zeta, ct, b0, a1, bp0)
    ! B0+2*zeta*B0'=psi and 2*A1'=psi*B0-B0'' give
    ! A1 = (zeta*B0**2-B0'+B0'(0))/2.  The B0 integral has an
    ! elementary primitive for q=1/S_K**2-beta**2 and r=-1/(4*S_K**2).
    ! Use the real formula on both sides of the turn.  A quadratic
    ! expansion in y is sufficient for the peak-relative accuracy target
    ! near the turn, where the separate closed-form terms cancel.
    real(dp), intent(in) :: beta, s, zeta, ct
    real(dp), intent(out) :: b0, a1, bp0

    real(dp) :: kappa, k2, s2, c2, delta, b2, scale, y, p0, p1, p2
    real(dp) :: dydz, bp, sig, t, zinv

    b2 = beta*beta
    kappa = -1.0_dp/b2
    k2 = kappa*kappa
    s2 = s*s
    c2 = 1.0_dp + s2
    delta = 1.0_dp - b2*s2
    bp0 = airy_b0_prime_turn(kappa)

    if (ct > 0.0_dp) then
        y = delta/c2
        scale = 1.0_dp/(8.0_dp*(1.0_dp - kappa)*sqrt(ct))
        p0 = (kappa - 4.0_dp)*(4.0_dp*kappa - 1.0_dp)/35.0_dp
        p1 = (1.0_dp + kappa)*(8.0_dp*k2 - 9.0_dp*kappa + 8.0_dp)/225.0_dp
        p2 = (11108.0_dp*(k2*k2 + 1.0_dp) - 2543.0_dp*kappa*(k2 + 1.0_dp) &
            + 823.0_dp*k2)/606375.0_dp

        b0 = scale*(p0 + y*(p1 + y*p2))
        ! dy/dzeta from the action identity; at the turn use its finite limit.
        if (abs(y)*max(1.0_dp, abs(kappa)) <= 1.0e-7_dp) then
            dydz = 1.0_dp/ct
        else
            dydz = 2.0_dp*(1.0_dp - y)*(1.0_dp - kappa*y) &
                *sqrt(abs(zeta/y))/(1.0_dp - kappa)
        end if
        bp = scale*(p1 + 2.0_dp*y*p2)*dydz
    else
        sig = sign(1.0_dp, zeta)
        delta = abs(delta)
        t = sqrt(c2/delta)
        zinv = 1.0_dp/zeta
        b0 = ((5.0_dp/3.0_dp)*t*t - sig*(1.0_dp + kappa))*t &
            /(8.0_dp*(1.0_dp - kappa)*sqrt(abs(zeta))) - (5.0_dp/48.0_dp)*zinv*zinv
        bp = -sig*(5.0_dp*t*t - sig*(1.0_dp + kappa))*b2*s2/(8.0_dp*delta*delta) &
            - 0.5_dp*b0*zinv + (5.0_dp/32.0_dp)*zinv**3
    end if

    a1 = 0.5_dp*(zeta*b0*b0 - bp + bp0)

    end subroutine second_coeffs_onepoint_fast

    end module HypersphericalBesselAiry
