    module SpherBessels
    ! Accurate calculation of ultraspherical Bessel functions for non-flat universe
    ! (and imports from FlatBessels for standard approximate spherical Bessel bjl).

    ! Hyperspherical bessel routines assume arguments have been pre-validated to be valid.
    use precision, only: dl
    use constants, only: const_pi
    use MathUtils, only: brentq
    use MpiUtils, only: MpiStop
    use FlatBessels, only: bessel_block, bessel_horner, bessel_kind, BessRanges, InitSpherBessels, &
        BJL_pre_peak_start_factor, BJL, Bessels_Free, bessel_horner_by_l, MakeBesselHornerByL
    implicit none
    private

    public bessel_block, bessel_horner, bessel_kind, BessRanges, InitSpherBessels, BJL_pre_peak_start_factor
    public bessel_horner_by_l, MakeBesselHornerByL
    public phi_recurs, phi_derivative, phi_first_peak_chi, phi_first_peak_amplitude
    public closed_endpoint_u, closed_endpoint_log_norm, normalize_chi, turning_point, curved_radius
    public BJL, Bessels_Free

    type, private :: phi_derivative_root_params
        integer :: l, K
        real(dl) :: nu
    end type phi_derivative_root_params

    contains

    elemental subroutine normalize_chi(l, K, nu, chi, achi, symm)
    ! Fold a nonnegative radial coordinate chi into the fundamental domain.
    ! Open/flat retain chi unchanged; closed space additionally uses the pi-
    ! and pi/2-reflection symmetries of phi_l^nu to reduce achi to [0, pi/2]
    ! and returns the corresponding parity sign symm.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl), intent(out) :: achi, symm

    achi = chi
    symm = 1
    if (K /= 1) return

    ! modulo is exact, so skip it (it can be relatively slow) when achi is already in range
    if (achi >= 2*const_pi) achi = modulo(achi, 2*const_pi)
    if (achi > const_pi) then
        achi = 2*const_pi - achi
        if (mod(l, 2) /= 0) symm = -symm
    end if
    if (achi > const_pi/2) then
        achi = const_pi - achi
        if (mod(nint(nu) - l - 1, 2) /= 0) symm = -symm
    end if

    end subroutine normalize_chi

    elemental real(dl) function turning_point(l, K, nu)
    ! Classical turning point chi_t, where S_K(chi_t) = sqrt(l(l+1))/nu
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    real(dl) :: arg

    arg = sqrt(real(l, dl)*(l + 1))/nu
    select case (K)
    case (-1)
        turning_point = asinh(arg)
    case (1)
        turning_point = asin(min(arg, 1._dl))
    case default
        turning_point = arg
    end select

    end function turning_point

    elemental real(dl) function curved_radius(K, chi)
    ! Comoving angular-diameter distance S_K(chi): sinh, chi, sin for K=-1,0,1.
    integer, intent(in) :: K
    real(dl), intent(in) :: chi

    select case (K)
    case (-1)
        curved_radius = sinh(chi)
    case (1)
        curved_radius = sin(chi)
    case default
        curved_radius = chi
    end select

    end function curved_radius

    elemental real(dl) function cot_curvature(K, chi) result(cot_K)
    integer, intent(in) :: K
    real(dl), intent(in) :: chi

    select case (K)
    case (-1)
        cot_K = 1/tanh(chi)
    case (1)
        cot_K = 1/tan(chi)
    case default
        cot_K = 1/chi
    end select

    end function cot_curvature

    function phi_derivative(l, K, nu, chi) result(dphi)
    ! Derivative d phi_l^nu(K, chi) / d chi from the adjacent-l recurrence.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl) :: dphi

    if (l == 0) then
        dphi = -sqrt(nu**2 - K)*phi_recurs(1, K, nu, chi)
    else
        dphi = sqrt(nu**2 - K*real(l, dl)**2)*phi_recurs(l - 1, K, nu, chi) - &
            (l + 1)*cot_curvature(K, chi)*phi_recurs(l, K, nu, chi)
    end if

    end function phi_derivative

    function phi_first_peak_chi(l, K, nu, no_peak_found) result(chi_peak)
    ! First maximum at or after the classical turning point, matching the
    ! normalization convention used by the Python mathutils tests.
    !
    ! If the derivative is still positive when the finite search boundary is
    ! reached, no stationary peak has been found. In that case chi_peak is the
    ! search boundary and optional no_peak_found is returned true.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    logical, intent(out), optional :: no_peak_found
    real(dl) :: chi_peak

    type(phi_derivative_root_params) :: params
    integer :: iter, iflag
    real(dl) :: turn, upper, hi, delta, cot_t, fturn, fhi
    real(dl) :: froot
    real(dl), parameter :: ROOT_X = 1.0188_dl
    real(dl), parameter :: MIN_CHI = 1.0e-8_dl
    real(dl), parameter :: MAX_OPEN_CHI = 1.0e4_dl

    if (present(no_peak_found)) no_peak_found = .false.

    turn = turning_point(l, K, nu)
    if (K == 1) then
        upper = const_pi/2._dl
    else
        upper = MAX_OPEN_CHI
    end if
    turn = min(max(turn, MIN_CHI), upper)

    fturn = phi_derivative(l, K, nu, turn)
    if (fturn <= 0._dl .or. turn >= upper) then
        chi_peak = turn
        if (turn >= upper .and. present(no_peak_found)) no_peak_found = .true.
        return
    end if

    cot_t = cot_curvature(K, turn)
    delta = ROOT_X/max(2._dl*nu**2*abs(cot_t), 1.0e-30_dl)**(1._dl/3._dl)
    hi = min(turn + 2._dl*delta, upper)
    fhi = phi_derivative(l, K, nu, hi)
    do iter = 1, 100
        if (fhi <= 0._dl) exit
        if (hi >= upper) then
            chi_peak = upper
            if (present(no_peak_found)) no_peak_found = .true.
            return
        end if
        hi = min(turn + 2._dl*(hi - turn), upper)
        fhi = phi_derivative(l, K, nu, hi)
    end do

    if (fhi > 0._dl) then
        chi_peak = hi
        if (present(no_peak_found)) no_peak_found = .true.
    else
        params%l = l
        params%K = K
        params%nu = nu
        call brentq(params, phi_derivative_root, turn, hi, 1.0e-10_dl*max(1._dl, abs(hi)), &
            chi_peak, froot, iflag, fturn, fhi)
        if (iflag /= 0) call MpiStop("phi_first_peak_chi: brentq failed")
    end if

    end function phi_first_peak_chi

    function phi_first_peak_amplitude(l, K, nu) result(peak)
    ! Absolute amplitude at phi_first_peak_chi
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    real(dl) :: peak

    peak = abs(phi_recurs(l, K, nu, phi_first_peak_chi(l, K, nu)))

    end function phi_first_peak_amplitude

    function phi_derivative_root(obj, chi) result(dphi)
    class(*) :: obj
    real(dl), intent(in) :: chi
    real(dl) :: dphi

    select type (params => obj)
    type is (phi_derivative_root_params)
        dphi = phi_derivative(params%l, params%K, params%nu, chi)
    class default
        call MpiStop("phi_derivative_root: unexpected parameter type")
    end select

    end function phi_derivative_root

    function phi_recurs(l, K, nu, chi) result(phi)
    ! Regular hyperspherical Bessel function phi_l^nu(K,chi) for chi >= 0, from recurrence relations.
    !
    ! The recurrence and exact l=0,1 values follow Abbott & Schaefer (1986, ApJ 308, 546),
    !     b_(j+1) phi_(j+1) = (2j+1) cot_K(chi) phi_j - b_j phi_(j-1),    b_j = sqrt(nu^2 - K j^2).
    ! As in Tram (2017, arXiv:1311.0839) and Lesgourgues & Tram (2014, arXiv:1312.2697), upward recurrence is only
    ! used where phi oscillates, chi above the turning point. Otherwise it is downward, for K=1 starting from the end
    ! of the closed spectrum at j=nu-1, and for K=0,-1 from l using the ratio of phi_(l+1) to phi_l from a continued
    ! fraction, normalized to the exact values at j=0,1 (Miller's method).
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl) :: phi

    integer :: j
    logical :: ok, integer_nu
    real(dl) :: nu2, achi, symm, amp_arg, sin_K, cot_K, turning_ratio, phi0, phi1
    real(dl) :: phi_j, phi_above, phi_below, phi_top, b, bphi_above, cf
    real(dl), parameter :: BIG = 1.e100_dl
    real(dl), parameter :: UNDERFLOW_LOG = -744.4400719213812_dl
    real(dl), parameter :: LOW_NU_RATIO = 2.0e-3_dl

    nu2 = nu**2
    ! Closed modes have integer nu, but for l <= 2 the other values used for nearly flat models are also supported
    integer_nu = K == 1 .and. (l > 2 .or. abs(nu - nint(nu)) < 1e-5_dl)
    if (integer_nu) nu2 = real(nint(nu), dl)**2
    call normalize_chi(l, K, nu, chi, achi, symm)

    if (l > 0) then
        amp_arg = achi*nu
        if (K == -1) amp_arg = achi*(nu + l)
        phi = 0
        if (amp_arg == 0) return
        if (amp_arg < 1 .and. l*log(amp_arg) < UNDERFLOW_LOG) return
    else if (achi == 0) then
        phi = symm
        return
    end if

    sin_K = curved_radius(K, achi)
    turning_ratio = nu*sin_K/max(1, l)
    if (integer_nu .and. l > 1 .and. turning_ratio < 1) then
        phi = symm*sum(closed_endpoint_u(l, nint(nu), [achi], closed_endpoint_log_norm(l, nint(nu))))/sin_K
        return
    end if

    cot_K = cot_curvature(K, achi)
    call phi01_exact(phi0, phi1)
    if (l == 0) then
        phi = symm*phi0
        return
    end if

    ! Just below the turning point the continued fraction can converge slowly, but upward recurrence is still accurate.
    ! For very small nu/l this is so over a wider range.
    if (turning_ratio < merge(0.8_dl, 0.995_dl, nu <= LOW_NU_RATIO*l) .and. l > 1 .and. K /= 1) then
        call phi_logderiv(cf, ok)
        if (ok) then
            phi_j = 1
            phi_top = 1
            bphi_above = l*cot_K - cf
            do j = l, 1, -1
                b = sqrt(nu2 - K*real(j, dl)**2)
                phi_below = ((2*j + 1)*cot_K*phi_j - bphi_above)/b
                bphi_above = b*phi_j
                phi_above = phi_j
                phi_j = phi_below
                if (max(abs(phi_j), abs(bphi_above)) > BIG) then
                    phi_j = phi_j/BIG
                    phi_above = phi_above/BIG
                    bphi_above = bphi_above/BIG
                    phi_top = phi_top/BIG
                end if
            end do
            if (abs(phi0) >= abs(phi1)) then
                phi = phi0/phi_j*phi_top
            else
                phi = phi1/phi_above*phi_top
            end if
            return
        end if
        if (nu > LOW_NU_RATIO*l) call MpiStop("phi_recurs: failed to get log-derivative")
    end if

    phi_below = phi0
    phi = phi1
    bphi_above = sqrt(nu2 - K)
    do j = 2, l
        b = bphi_above
        bphi_above = sqrt(nu2 - K*real(j, dl)**2)
        phi_above = ((2*j - 1)*cot_K*phi - b*phi_below)/bphi_above
        phi_below = phi
        phi = phi_above
    end do
    phi = symm*phi

    contains

    subroutine phi01_exact(phi0, phi1)
    ! phi0 = sin(nu*chi)/(nu*S_K), phi1 = (cot_K*phi0 - cos(nu*chi)/S_K)/b_1, where terms cancel at small arguments
    real(dl), intent(out) :: phi0, phi1
    real(dl) :: arg, arg2, chi2, sinc, sinc_minus_cos, cot_minus_inv

    arg = sqrt(nu2)*achi
    arg2 = arg**2
    chi2 = achi**2
    sinc = 1
    if (arg > 0) sinc = sin(arg)/arg
    phi0 = sinc*achi/sin_K
    ! These two are both divided by chi, and have fractional errors below 1e-12
    if (arg < 0.1_dl) then
        sinc_minus_cos = nu2*achi*(1._dl/3 - arg2*(1._dl/30 - arg2*(1._dl/840 - arg2/45360)))
    else
        sinc_minus_cos = (sinc - cos(arg))/achi
    end if
    if (achi < 0.05_dl) then
        cot_minus_inv = -achi*(K*(1._dl/3 + chi2**2*(2._dl/945)) + chi2*(1._dl/45 + chi2**2/4725))
        if (K == 0) cot_minus_inv = 0
    else
        cot_minus_inv = cot_K - 1/achi
    end if
    phi1 = (achi/sin_K)*((sinc_minus_cos + sinc*cot_minus_inv)/sqrt(nu2 - K)) ! (brackets to prevent underflow)

    end subroutine phi01_exact

    subroutine phi_logderiv(cf, ok)
    ! Continued-fraction logarithmic derivative of phi used to start the downward recurrence
    ! for K=0,-1; this is the stable-recursion construction described by
    ! Tram (2017, arXiv:1311.0839) and used in the non-flat CLASS
    ! implementation of Lesgourgues & Tram (2014, arXiv:1312.2697).
    real(dl), intent(out) :: cf
    logical, intent(out) :: ok

    integer :: iter
    integer, parameter :: maxiter = 1000000
    real(dl) :: aj, bj, Cj, Dj, Delj, root_cur, root_next

    cf = l*cot_K
    Cj = cf
    Dj = 0
    root_cur = sqrt(nu2 - K*real(l + 1, dl)**2)
    do iter = 1, maxiter
        root_next = sqrt(nu2 - K*real(l + iter + 1, dl)**2)
        aj = -root_cur/root_next
        if (iter == 1) aj = root_cur*aj
        bj = (2*(l + iter) + 1)*cot_K/root_next
        Dj = 1/nonzero(bj + aj*Dj)
        Cj = nonzero(bj + aj/Cj)
        Delj = Cj*Dj
        cf = cf*Delj
        ok = abs(Delj - 1) < 10*epsilon(1._dl)
        if (ok) return
        root_cur = root_next
    end do

    end subroutine phi_logderiv

    elemental real(dl) function nonzero(x)
    real(dl), intent(in) :: x

    nonzero = x
    if (abs(x) < 1.e-100_dl) nonzero = 1.e-100_dl

    end function nonzero

    end function phi_recurs

    pure real(dl) function closed_endpoint_log_norm(l, inu) result(log_norm)
    ! Mode-dependent normalization for closed_endpoint_u: log(sqrt(pi/nu*(nu+l)!/(nu-l-1)!)/(2**nu*Gamma(nu+1/2)))
    integer, intent(in) :: l, inu
    real(dl) :: nu

    nu = inu
    log_norm = 0.5_dl*(log(const_pi/nu) + log_gamma(nu + l + 1) - log_gamma(nu - l)) &
        - nu*log(2._dl) - log_gamma(nu + 0.5_dl)

    end function closed_endpoint_log_norm

    pure function closed_endpoint_u(l, inu, chi, log_norm) result(u)
    ! Reduced function u = sin(chi)*phi_l^nu(chi) for K=1 and 0 < chi <= pi/2, using downward recurrence from l=nu-1 where
    ! phi is proportional to sin(chi)**(nu-1). Works with p = phi_j*(b_(j+1)*b_(j+2)*...*b_(nu-1))/sin(chi)**j
    ! so that no square roots are needed, with log_norm from closed_endpoint_log_norm(l, inu).
    integer, intent(in) :: l, inu
    real(dl), intent(in) :: chi(:), log_norm
    real(dl), dimension(size(chi)) :: u, x, s2, p_above, p, next, log_scale
    real(dl), parameter :: BIG = 1.e150_dl
    integer :: j

    s2 = sin(chi)**2
    x = cos(chi)
    p_above = 0
    p = 1
    log_scale = log_norm
    do j = inu - 1, l + 1, -1
        next = (2*j + 1)*x*p - real(inu - j - 1, dl)*(inu + j + 1)*s2*p_above
        p_above = p
        p = next
        if (mod(j, 8) == 0) then ! (p increases by less than a factor of about inu**2 each time)
            where (abs(p) > BIG)
                p = p/BIG
                p_above = p_above/BIG
                log_scale = log_scale + log(BIG)
            end where
        end if
    end do
    u = sign(exp((l + 1)*log(s2)/2 + log(max(abs(p), tiny(1._dl))) + log_scale), p)

    end function closed_endpoint_u

    end module SpherBessels
