    module HypersphericalBesselOlver
    ! Approximate calculation of ultraspherical Bessel functions for non-flat universe
    ! Uses the Olver approximation to relate to normal spherical bessels,
    ! with fallback where not reliable to next order Olver/Airy approx or recursion.
    ! Precision target 1e-4 of peak, with max error < 2e-4.
    use precision
    use constants, only: const_pi
    use FlatBessels, only: BJL, BJL_block
    use SpherBessels, only: phi_recurs
    use HypersphericalBesselUtils, only: normalize_chi, turning_point, curved_radius, qintegral_exact, &
        qintegral_osc_block, CACHE_EPS
    use HypersphericalBesselAiry, only: open_airy_u
    use HypersphericalBesselSmallNu, only: open_smallnu_u, open_tail_u
    implicit none
    private

    ! Pointwise raw-Olver gate calibrated to keep peak-normalized errors below
    ! about 1e-4 on the open/closed validation grid.
    real(dl), parameter :: OLVER_OPEN_ALPHA_FLOOR = 0.095_dl
    real(dl), parameter :: OLVER_OPEN_ALPHA_JOIN = 0.12_dl
    real(dl), parameter :: OLVER_OPEN_L_JOIN = 500._dl
    real(dl), parameter :: OLVER_OPEN_ALPHA_LOW_EXP = 0.70_dl
    real(dl), parameter :: OLVER_OPEN_ALPHA_HIGH_EXP = 0.14_dl
    real(dl), parameter :: OLVER_GATE_OPEN_EPS = 3.0e-3_dl
    real(dl), parameter :: OLVER_GATE_CLOSED_EPS = 7.0e-3_dl
    ! Leading Olver's error at chi=pi/2 is about E(l)/(nu-l), with E rising from
    ! 0.011 at l=500 to 0.02 for l >= 5000. Widen the endpoint band above l=500 to
    ! keep it below 1e-4 of peak.
    real(dl), parameter :: CLOSED_ENDPOINT_D_MIN = const_pi/(4*OLVER_GATE_CLOSED_EPS)
    real(dl), parameter :: CLOSED_ENDPOINT_D_MAX = 190._dl
    real(dl), parameter :: CLOSED_ENDPOINT_L_JOIN = 500._dl
    real(dl), parameter :: CLOSED_ENDPOINT_D_SLOPE = 36._dl
    real(dl), parameter :: SMALLCHI_GATE_ALPHA = 2.5_dl
    integer, parameter :: SMALLCHI_GATE_LOW_ALPHA_L_MIN = 50
    real(dl), parameter :: SMALLCHI_GATE_METRIC = 5.0e-2_dl
    integer, parameter :: AIRY_FALLBACK_OPEN_L_MIN = 100
    real(dl), parameter :: AIRY_FALLBACK_OPEN_NU_MIN = 7._dl
    ! invert_flat_action switch from the oscillatory near-turning fit to the asymptotic form
    real(dl), parameter :: Q_CUT_OSC_ACTION = 1.97_dl**3/3._dl

    ! Quantities that depend only on the mode (l, K, nu), for repeated evaluation of the same mode
    type, public :: OlverMode
        integer :: l = 0, K = 0
        real(dl) :: nu = 0._dl
        real(dl) :: alpha_gate = 0._dl ! nu/l
        real(dl) :: ell = 0._dl, alpha = 0._dl, turn_z = 0._dl, turn_chi = 0._dl ! sqrt(l(l+1)), nu/ell, 1/alpha
        logical :: closed_endpoint = .false. ! use_closed_endpoint_mode(l, K, nu)
        ! For closed_endpoint (see closed_endpoint_norm), the only fields set after closed_endpoint
        real(dl) :: endpoint_norm = 0._dl, endpoint_inv_b_scale_sq = 0._dl
        logical :: open_below_alpha_cut = .false. ! K = -1 and alpha_gate < open_alpha_cut(l)
    end type OlverMode

    public :: phi_olver, u_olver, use_closed_endpoint_mode
    public :: olver_mode, u_olver_mode, phi_olver_mode, phi_olver_mode_block

    ! Maximum number of points per phi_olver_mode_block call
    integer, parameter, public :: olver_block = 16

    contains

    elemental logical function use_closed_endpoint_mode(l, K, nu) result(use_endpoint)
    ! The maximum of the old closed radial metric on the folded domain is
    ! pi/[4(nu-l)]. Select the evaluator for the whole mode, including small chi:
    ! a radial switch can amplify errors in adjacent Numerov seed values.
    ! The recurrence takes at most nint(CLOSED_ENDPOINT_D_MAX)-1 steps.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    real(dl) :: d

    use_endpoint = .false.
    if (K /= 1) return
    d = nu - real(l, dl)
    if (d < CLOSED_ENDPOINT_D_MIN) then
        use_endpoint = .true.
    else if (d < CLOSED_ENDPOINT_D_MAX .and. l > CLOSED_ENDPOINT_L_JOIN) then
        use_endpoint = d < CLOSED_ENDPOINT_D_MIN + CLOSED_ENDPOINT_D_SLOPE*log(real(l, dl)/CLOSED_ENDPOINT_L_JOIN)
    end if

    end function use_closed_endpoint_mode

    function phi_olver(l, K, nu, chi) result(phi)
    ! phi_l^nu(chi).  Assumes l >= 0, chi >= 0, and for K=1 an integer nu > l
    ! (so nu > sqrt(l(l+1)) and the turning point asin(sqrt(l(l+1))/nu) exists);
    ! the Python wrapper validates both.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl) :: phi

    phi = olver_value(olver_mode(l, K, nu), chi, reduced=.false.)

    end function phi_olver

    function u_olver(l, K, nu, chi) result(u)
    ! Reduced function u = S_K(chi) phi_l^nu(chi).  Same input assumptions as phi_olver.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl) :: u

    u = olver_value(olver_mode(l, K, nu), chi, reduced=.true.)

    end function u_olver

    function phi_olver_mode(mode, chi, sin_k) result(phi)
    ! phi_olver for the mode set up by olver_mode; optional sin_k = |S_K(chi)| if already known
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi
    real(dl), intent(in), optional :: sin_k
    real(dl) :: phi

    phi = olver_value(mode, chi, reduced=.false., sin_k_in=sin_k)

    end function phi_olver_mode

    function u_olver_mode(mode, chi, sin_k) result(u)
    ! u_olver for the mode set up by olver_mode; optional sin_k = |S_K(chi)| if already known
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi
    real(dl), intent(in), optional :: sin_k
    real(dl) :: u

    u = olver_value(mode, chi, reduced=.true., sin_k_in=sin_k)

    end function u_olver_mode

    subroutine phi_olver_mode_block(mode, n, chi, sin_k, phi)
    ! phi(i) = phi_olver_mode(mode, chi(i), sin_k(i)) for i = 1..n <= olver_block, the same to rounding.
    ! The points using the small-chi map, and those on the oscillatory side of the turning point using the
    ! leading Olver map, are mapped in loops without branches (which the compiler can vectorize) and their
    ! j_l evaluated by BJL_block; other points are evaluated one by one.
    type(OlverMode), intent(in) :: mode
    integer, intent(in) :: n
    real(dl), intent(in) :: chi(n), sin_k(n)
    real(dl), intent(out) :: phi(n)
    real(dl), dimension(olver_block) :: x, amp_z, j_l, achi, symm, q, p2, z, amp, sin_osc
    logical :: fast(olver_block), amp_ok(olver_block), osc
    real(dl) :: rk, h, h2, F, D, symm_fold, flat_term, curved_term, alpha2, amp_tol
    integer :: i, j, ip, m, osc_ix(olver_block)
    logical :: fold, smallchi_mode

    associate(l => mode%l, K => mode%K, nu => mode%nu, alpha_gate => mode%alpha_gate, alpha => mode%alpha, &
        turn_z => mode%turn_z, turn_chi => mode%turn_chi)
        if (K == 0 .or. l <= 2 .or. mode%closed_endpoint .or. n > olver_block) then
            do i = 1, n
                phi(i) = phi_olver_mode(mode, chi(i), sin_k(i))
            end do
            return
        end if

        ! As olver_value: normalize_chi (for |chi| <= pi), then use_smallchi_map and compute_olver_z_amp_smallchi
        smallchi_mode = alpha_gate > SMALLCHI_GATE_ALPHA .or. &
            (l >= SMALLCHI_GATE_LOW_ALPHA_L_MIN .and. alpha_gate > 1._dl)
        rk = real(K, dl)
        h = rk*(real(l, dl)*real(l + 1, dl))/(nu*nu)
        h2 = h*h
        symm_fold = merge(-1._dl, 1._dl, mod(nint(nu) - l - 1, 2) /= 0)
        do i = 1, n
            achi(i) = abs(chi(i))
            fold = K == 1 .and. achi(i) > const_pi/2._dl
            achi(i) = merge(const_pi - achi(i), achi(i), fold)
            symm(i) = merge(symm_fold, 1._dl, fold)
            call smallchi_map_series(h, h2, rk*(achi(i)*achi(i)), F, D)
            fast(i) = smallchi_mode .and. (K /= 1 .or. abs(chi(i)) <= const_pi) .and. achi(i) > CACHE_EPS .and. &
                D >= tiny(D) .and. real(l, dl)**2*achi(i)**7/nu < SMALLCHI_GATE_METRIC
            x(i) = nu*(achi(i)*F)
            amp_z(i) = symm(i)*(1._dl/sqrt(max(D, tiny(D))))*(achi(i)*F)
        end do

        ! As compute_olver_z_amp for the other points on the oscillatory side, away from the turning point
        ! and from chi = 0 (and in open models, where the open fallback is not used)
        m = 0
        if (K == 1 .or. .not. mode%open_below_alpha_cut) then
            do i = 1, n
                osc = .not. fast(i) .and. (K /= 1 .or. abs(chi(i)) <= const_pi) .and. &
                    .not. use_smallchi_map(l, nu, achi(i), alpha_gate)
                osc = osc .and. achi(i) > CACHE_EPS .and. achi(i) >= turn_chi .and. alpha*sin_k(i) > 1._dl .and. &
                    achi(i) > min(1.0e-6_dl, 1.0e-4_dl*max(turn_chi, 1._dl)) .and. &
                    abs(achi(i) - turn_chi) > 1.0e-4_dl*max(turn_chi, turn_z)
                if (osc) then
                    m = m + 1
                    osc_ix(m) = i
                    sin_osc(m) = sin_k(i)
                end if
            end do
        end if
        if (m > 0) then
            ! As invert_flat_action and analytic_amplitude
            call qintegral_osc_block(m, sin_osc, alpha, K, q)
            do j = 1, m
                q(j) = max(q(j), 0._dl)
                p2(j) = (3._dl*q(j))**(2._dl/3._dl)
            end do
            alpha2 = alpha*alpha
            amp_tol = 100._dl*CACHE_EPS*max(1._dl, alpha2)
            do j = 1, m
                z(j) = turn_z*merge(osc_action_u_near(p2(j)), osc_action_u_far(q(j)), q(j) < Q_CUT_OSC_ACTION)
                call amplitude_terms(z(j), sin_osc(j), alpha2, flat_term, curved_term)
                amp(j) = sqrt(sqrt(abs(flat_term/curved_term)))
                ! Otherwise analytic_amplitude uses its turning-point value
                amp_ok(j) = z(j) > 1.0e-8_dl .and. abs(flat_term) + abs(curved_term) > amp_tol
            end do
            do j = 1, m
                i = osc_ix(j)
                if (amp_ok(j) .and. achi(i) > 1.0e-8_dl .and. &
                    abs(achi(i) - turn_chi) > 1.0e-10_dl*max(1._dl, turn_chi)) then
                    fast(i) = .true.
                    x(i) = nu*z(j)
                    amp_z(i) = symm(i)*amp(j)*z(j)
                end if
            end do
        end if

        i = 1
        do while (i <= n)
            j = i
            do while (j < n)
                if (fast(j + 1) .neqv. fast(i)) exit
                j = j + 1
            end do
            if (fast(i)) then
                call BJL_block(l, j - i + 1, x(i:j), j_l(i:j))
                do ip = i, j
                    phi(ip) = amp_z(ip)*j_l(ip)/sin_k(ip)
                end do
            else
                do ip = i, j
                    phi(ip) = phi_olver_mode(mode, chi(ip), sin_k(ip))
                end do
            end if
            i = j + 1
        end do
    end associate

    end subroutine phi_olver_mode_block

    pure function olver_mode(l, K, nu) result(mode)
    ! Set up the mode-dependent quantities used by olver_value
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    type(OlverMode) :: mode

    mode%l = l
    mode%K = K
    mode%nu = nu
    if (K == 0 .or. l <= 2) return
    mode%closed_endpoint = use_closed_endpoint_mode(l, K, nu)
    if (mode%closed_endpoint) then
        call closed_endpoint_norm(l, nint(nu), mode%endpoint_norm, mode%endpoint_inv_b_scale_sq)
        return
    end if
    mode%alpha_gate = nu/real(l, dl)
    mode%ell = sqrt(real(l, dl)*real(l + 1, dl))
    mode%alpha = nu/mode%ell
    mode%turn_z = mode%ell/nu
    if (K == -1 .or. mode%ell < nu) mode%turn_chi = turning_point(mode%ell, nu, K)
    if (K == -1) mode%open_below_alpha_cut = mode%alpha_gate < open_alpha_cut(l)

    end function olver_mode

    function olver_value(mode, chi, reduced, sin_k_in) result(val)
    ! Shared driver for phi_olver/u_olver: fold chi into the fundamental domain,
    ! dispatch the special cases, and convert between phi and u using the single
    ! S_K(achi) evaluation that the Olver map needs anyway (or sin_k_in if present).
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi
    logical, intent(in) :: reduced
    real(dl), intent(in), optional :: sin_k_in
    real(dl) :: val
    real(dl) :: achi, symm, sin_k, j_l

    associate(l => mode%l, K => mode%K, nu => mode%nu)
        call normalize_chi(l, K, nu, chi, achi, symm)

        if (K == 0) then
            call BJL(l, nu*achi, j_l)
            if (reduced) then
                val = achi*j_l
            else
                val = j_l
            end if
            return
        end if

        if (l <= 2) then
            val = symm*phi_recurs(l, K, nu, achi)
            if (reduced) val = val*curved_radius(K, achi)
            return
        end if

        if (achi <= CACHE_EPS) then
            val = 0._dl
            return
        end if

        if (present(sin_k_in)) then
            sin_k = sin_k_in
        else
            sin_k = curved_radius(K, achi)
        end if
        val = olver_reduced(mode, achi, sin_k, symm)
        if (.not. reduced) val = val/sin_k
    end associate

    end function olver_value

    function olver_reduced(mode, achi, sin_k, symm) result(u)
    ! Reduced u for K = +-1 and l >= 3: pick the near-flat small-chi map, the
    ! recurrence-class fallback, or the leading Olver map, then map the flat
    ! solution z j_l(nu z) back with the Liouville-Green amplitude.
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: achi, sin_k, symm
    real(dl) :: u
    real(dl) :: z, amp, j_l

    associate(l => mode%l, K => mode%K, nu => mode%nu, alpha_gate => mode%alpha_gate)
        if (mode%closed_endpoint) then
            u = symm*closed_endpoint_u(l, nint(nu), achi, sin_k, mode%endpoint_norm, mode%endpoint_inv_b_scale_sq)
            return
        end if

        if (use_smallchi_map(l, nu, achi, alpha_gate)) then
            call compute_olver_z_amp_smallchi(l, K, nu, achi, z, amp)
            if (amp <= 0._dl) then
                u = 0._dl
                return
            end if
        else
            ! Below the calibrated alpha cutoff, restrict leading Olver to
            ! chi/(2 nu) <= OLVER_GATE_OPEN_EPS. That is fine relative to the peak, but
            ! at low l and small chi the map can be wrong by O(1) relative to the tiny
            ! local value, which CAMB uses to seed outward Numerov integration. The
            ! low-l fallback there is the O(l) recurrence, so use it at all chi.
            ! The map also fails as nu -> 0, so modes below the Airy threshold use the
            ! fallback (mostly the small-nu K_{i nu} form) at all chi.
            if (K == -1) then
                if ((achi > 2*nu*OLVER_GATE_OPEN_EPS .or. l < AIRY_FALLBACK_OPEN_L_MIN .or. &
                    nu < AIRY_FALLBACK_OPEN_NU_MIN) .and. mode%open_below_alpha_cut) then
                    u = open_fallback_u(l, nu, achi, sin_k)
                    return
                end if
            end if

            call compute_olver_z_amp(mode, achi, sin_k, z, amp)
        end if

        call BJL(l, nu*z, j_l)
        u = symm*amp*z*j_l
    end associate

    end function olver_reduced

    function open_fallback_u(l, nu, chi, sinh_chi) result(u)
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, chi, sinh_chi
    real(dl) :: u
    logical :: ok

    if (l >= AIRY_FALLBACK_OPEN_L_MIN .and. nu >= AIRY_FALLBACK_OPEN_NU_MIN) then
        u = open_airy_u(l, nu, sinh_chi)
        return
    end if

    u = open_tail_u(l, nu, chi, ok)
    if (ok) return

    u = open_smallnu_u(l, nu, chi, ok)
    if (.not. ok) u = sinh_chi*phi_recurs(l, -1, nu, chi)

    end function open_fallback_u

    pure subroutine closed_endpoint_norm(l, inu, norm, inv_b_scale_sq)
    ! Mode-dependent constants for closed_endpoint_u: the sectoral normalization divided by
    ! the product of the scaled recurrence coefficients, and the coefficient scale.
    integer, intent(in) :: l, inu
    real(dl), intent(out) :: norm, inv_b_scale_sq
    real(dl) :: nu, inv_nu, gamma_ratio, p_norm_sq
    integer :: j, n

    nu = real(inu, dl)
    n = inu - l - 1
    inv_nu = 1._dl/nu
    ! The sectoral normalization contains Gamma(nu)/Gamma(nu+1/2).
    if (inu < 16) then
        gamma_ratio = exp(log_gamma(nu) - log_gamma(nu + 0.5_dl))
    else
        gamma_ratio = sqrt(inv_nu)*(1 + inv_nu*(1._dl/8 + inv_nu/128))
    end if
    norm = sqrt(sqrt(const_pi)*gamma_ratio/(2*nu))
    ! Absorb the product of the recurrence denominators into p, so
    ! the steps use squared b coefficients. Scaling b by sqrt(2*nu*n)
    ! keeps their squared product between n!/(2*n)**n and 1.
    inv_b_scale_sq = 0.5_dl*inv_nu/max(1, n)
    p_norm_sq = 1._dl
    do j = inu - 1, l + 1, -1
        p_norm_sq = p_norm_sq*((inu - j)*(nu + j)*inv_b_scale_sq)
    end do
    norm = norm/sqrt(p_norm_sq)

    end subroutine closed_endpoint_norm

    pure real(dl) function closed_endpoint_u(l, inu, chi, sin_k, norm, inv_b_scale_sq) result(u)
    ! Start at the normalized sectoral mode and step down only inu-l-1
    ! orders. Factor out sin(chi)**(j+1) at each order j so the starting
    ! value cannot underflow even when the requested result is representable.
    ! norm and inv_b_scale_sq are from closed_endpoint_norm(l, inu).
    integer, intent(in) :: l, inu
    real(dl), intent(in) :: chi, sin_k, norm, inv_b_scale_sq
    real(dl) :: nu, x, s2, p_hi, p, next, b_sq, b_hi_sq
    real(dl) :: log_scale, radius
    real(dl), parameter :: rescale = 1.e150_dl
    integer :: j

    nu = real(inu, dl)
    s2 = sin_k*sin_k
    x = cos(chi)*sqrt(inv_b_scale_sq)
    p_hi = 0._dl
    p = 1._dl
    b_hi_sq = 0._dl
    log_scale = 0._dl
    do j = inu - 1, l + 1, -1
        b_sq = (inu - j)*(nu + j)*inv_b_scale_sq
        next = (2._dl*j + 1)*x*p - b_hi_sq*s2*p_hi
        p_hi = p
        p = next
        b_hi_sq = b_sq
        if (abs(p) > rescale) then
            p = p/rescale
            p_hi = p_hi/rescale
            log_scale = log_scale + log(rescale)
        end if
    end do
    radius = sin_k**(l + 1)
    if (log_scale == 0._dl) then
        ! Without rescaling, |p| <= 1e150 and the normalization is below
        ! sqrt((2n)**n/n!) < 1e70 for n < 190, so an underflowed radius
        ! leaves |u| < 1e-88, negligible next to the peak.
        if (radius >= tiny(radius)) then
            u = radius*(norm*p)
        else
            u = 0._dl
        end if
    else if (p /= 0._dl) then
        u = sign(exp((l + 1)*log(sin_k) + log(norm*abs(p)) + log_scale), p)
    else
        u = 0._dl
    end if

    end function closed_endpoint_u

    elemental real(dl) function open_alpha_cut(l) result(alpha_cut)
    ! Smooth grid-calibrated cutoff in alpha = nu/l below which the raw open-space
    ! Olver map is not trusted pointwise; a broken power law in l with a floor.
    integer, intent(in) :: l
    real(dl) :: ell

    ell = real(l, dl)
    if (ell < OLVER_OPEN_L_JOIN) then
        alpha_cut = OLVER_OPEN_ALPHA_JOIN*(OLVER_OPEN_L_JOIN/ell)**OLVER_OPEN_ALPHA_LOW_EXP
    else
        alpha_cut = OLVER_OPEN_ALPHA_JOIN*(OLVER_OPEN_L_JOIN/ell)**OLVER_OPEN_ALPHA_HIGH_EXP
    end if
    alpha_cut = max(OLVER_OPEN_ALPHA_FLOOR, alpha_cut)

    end function open_alpha_cut

    elemental logical function use_smallchi_map(l, nu, achi, alpha_gate) result(use_smallchi)
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, achi, alpha_gate

    ! Pointwise version of the near-flat small-chi integration gate. The
    ! full integration uses 0.3 with chi_max; using the current achi as the
    ! local endpoint needs a smaller threshold to preserve the pointwise
    ! phi_olver envelope. The gate uses nu/l; the map below still uses the
    ! more accurate sqrt(l(l+1)) curvature scale.  Callers guarantee l >= 3.
    use_smallchi = (alpha_gate > SMALLCHI_GATE_ALPHA .or. &
        (l >= SMALLCHI_GATE_LOW_ALPHA_L_MIN .and. alpha_gate > 1._dl)) .and. &
        real(l, dl)**2*achi**7/nu < SMALLCHI_GATE_METRIC

    end function use_smallchi_map

    pure subroutine compute_olver_z_amp(mode, achi, sin_k, z, amp)
    ! Leading Olver map chi -> z: the flat coordinate whose Liouville-Green
    ! action from the turning point matches the curved one, with the amplitude
    ! amp = (dz/dchi)^(-1/2) so that u(chi) = amp * z j_l(nu z).
    ! sin_k = S_K(achi) is supplied by the caller, which needs it anyway.
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: achi, sin_k
    real(dl), intent(out) :: z
    real(dl), intent(out), optional :: amp

    real(dl) :: ell, alpha, turn_z, turn_chi, action, eps, c1, c2, turn_scale
    integer :: K

    K = mode%K
    if (K == 0) then
        z = achi
        if (present(amp)) amp = 1._dl
        return
    end if

    ell = mode%ell
    alpha = mode%alpha
    turn_z = mode%turn_z
    turn_chi = mode%turn_chi

    if (achi <= min(1.0e-6_dl, 1.0e-4_dl*max(turn_chi, 1._dl))) then
        ! z -> chi only up to a factor 1 + O(K/alpha^2); wherever that factor is
        ! not negligible alpha <~ 1, and then nu*achi <= 1e-6 nu << l makes phi
        ! utterly negligible compared with its peak.
        z = achi
    else if (abs(achi - turn_chi) <= 1.0e-4_dl*max(turn_chi, turn_z)) then
        ! Near the turning point analytic_amplitude below would be evaluated as a
        ! ratio of two quantities that both vanish there, so expand the map
        ! directly in eps = chi - chi_t instead.  Matching
        ! (dz/dchi)^2 (alpha^2 - 1/z^2) = alpha^2 - 1/S_K^2 order by order gives
        ! z = z_t + eps (c1 + c2 eps) with c1^3 = cos_K(chi_t); carrying c2 costs
        ! no transcendentals and cuts the amplitude error here by ~1e4.
        turn_scale = turning_scale(K, turn_z)
        c1 = turn_scale**(1._dl/3._dl)
        c2 = (3._dl*alpha**2*(c1**4 - turn_scale**2) - real(K, dl))/(10._dl*alpha*c1**2)
        eps = achi - turn_chi
        z = turn_z + eps*(c1 + c2*eps)
        if (present(amp)) amp = 1._dl/sqrt(c1 + 2._dl*c2*eps)
        return
    else
        action = qintegral_exact(sin_k, alpha, K)
        z = invert_flat_action(action, turn_z, achi < turn_chi)
    end if

    if (present(amp)) then
        amp = analytic_amplitude(achi, sin_k, z, K, alpha, turn_chi)
    end if

    end subroutine compute_olver_z_amp

    elemental real(dl) function turning_scale(K, turn_z) result(turn_scale)
    ! cos_K(chi_t) = sqrt(1 - K S_K(chi_t)^2) at the turning point S_K(chi_t) = turn_z;
    ! cos(asin(x)) and cosh(asinh(x)) both reduce to sqrt(1 - K x^2).
    integer, intent(in) :: K
    real(dl), intent(in) :: turn_z

    turn_scale = sqrt(1._dl - real(K, dl)*turn_z*turn_z)

    end function turning_scale

    elemental subroutine compute_olver_z_amp_smallchi(l, K, nu, chi, z, amp)
    ! Small-chi curvature expansion for the Olver action map.
    !
    ! This solves the differentiated Liouville-Green map perturbatively for
    ! small curvature across the interval,
    !
    !   (dz/dchi)^2 * (alpha^2 - 1/z^2)
    !       = alpha^2 - 1/S_K(chi)^2,
    !
    ! through O((K/alpha^2)^3), writing z = chi * F(alpha*chi,K/alpha^2).
    ! For this local curvature expansion the exact centrifugal coefficient
    ! sqrt(l(l+1)) is more accurate than the Langer parameter at low ell, and
    ! is indistinguishable from it at high ell. The full cached Olver map uses
    ! the same coefficient in compute_olver_z_amp.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl), intent(out) :: z, amp

    real(dl) :: ell2, nu2, chi2
    real(dl) :: rk, h, h2, a
    real(dl) :: F, D

    if (K == 0 .or. abs(chi) <= CACHE_EPS) then
        z = chi
        amp = 1._dl
        return
    end if

    rk = real(K, dl)

    ! ell^2 = l(l+1), avoiding sqrt(l(l+1))
    ell2 = real(l, dl)*real(l + 1, dl)

    nu2 = nu*nu
    chi2 = chi*chi

    ! h = K / alpha^2 = K * ell^2 / nu^2.
    h = rk*ell2/nu2

    ! a = h * t^2 = K * chi^2.
    a = rk*chi2

    h2 = h*h

    call smallchi_map_series(h, h2, a, F, D)

    z = chi*F

    if (D > 0._dl) then
        amp = 1._dl/sqrt(D)
    else
        amp = 0._dl
    end if

    end subroutine compute_olver_z_amp_smallchi

    elemental subroutine smallchi_map_series(h, h2, a, F, D)
    ! The series of compute_olver_z_amp_smallchi: z = chi*F and (dz/dchi)^(-1/2) = 1/sqrt(D),
    ! for h = K/alpha^2 (h2 = h^2) and a = K chi^2
    real(dl), intent(in) :: h, h2, a
    real(dl), intent(out) :: F, D
    real(dl) :: a2, ha

    real(dl), parameter :: c6 = 1._dl/6._dl
    real(dl), parameter :: c360 = 1._dl/360._dl
    real(dl), parameter :: c45360 = 1._dl/45360._dl

    a2 = a*a
    ha = h*a

    F = 1._dl - h*( &
        c6 &
        + c360*(4._dl*a + 13._dl*h) &
        + c45360*(48._dl*a2 + 148._dl*ha + 737._dl*h2))

    D = 1._dl - h*( &
        c6 &
        + c360*(12._dl*a + 13._dl*h) &
        + c45360*(240._dl*a2 + 444._dl*ha + 737._dl*h2))

    end subroutine smallchi_map_series

    elemental real(dl) function analytic_amplitude(chi, sin_k, z, K, alpha, turn_chi)
    ! Liouville-Green amplitude (dz/dchi)^(-1/2) = |(alpha^2 - 1/z^2)/(alpha^2 - 1/S_K^2)|^(1/4).
    ! Both terms vanish at the turning point, so the ratio is only used away from it;
    ! compute_olver_z_amp expands the map directly inside its near-turning window and
    ! the guards here are a backstop for the residual cancellation.
    real(dl), intent(in) :: chi, sin_k, z, alpha, turn_chi
    integer, intent(in) :: K

    real(dl) :: alpha2, flat_term, curved_term

    if (K == 0) then
        analytic_amplitude = 1._dl
        return
    end if

    if (chi <= 1.0e-8_dl .or. z <= 1.0e-8_dl) then
        analytic_amplitude = 1._dl
        return
    end if

    alpha2 = alpha*alpha
    if (abs(chi - turn_chi) <= 1.0e-10_dl*max(1._dl, turn_chi)) then
        analytic_amplitude = turning_scale(K, 1._dl/alpha)**(-1._dl/6._dl)
        return
    end if

    call amplitude_terms(z, sin_k, alpha2, flat_term, curved_term)

    if (abs(flat_term) + abs(curved_term) <= 100._dl*CACHE_EPS*max(1._dl, alpha2)) then
        analytic_amplitude = turning_scale(K, 1._dl/alpha)**(-1._dl/6._dl)
        return
    end if

    analytic_amplitude = sqrt(sqrt(abs(flat_term/curved_term)))

    end function analytic_amplitude

    elemental subroutine amplitude_terms(z, sin_k, alpha2, flat_term, curved_term)
    ! The two terms of the Liouville-Green amplitude ratio in analytic_amplitude
    real(dl), intent(in) :: z, sin_k, alpha2
    real(dl), intent(out) :: flat_term, curved_term

    flat_term = alpha2 - 1._dl/z**2
    curved_term = alpha2 - 1._dl/sin_k**2

    end subroutine amplitude_terms

    elemental real(dl) function invert_flat_action(action, z_turn, below_turn)
    ! Invert the flat action q for u = z/z_turn: q = t - tanh(t), u = sech(t) below
    ! the turning point, q = tan(theta) - theta, u = sec(theta) above it.
    real(dl), intent(in) :: action, z_turn
    logical, intent(in) :: below_turn

    real(dl) :: q, s, u
    real(dl) :: A, e
    real(dl) :: x

    ! Branch cuts in q equivalent to p = (3q)^(1/3) < 1.72 and < 1.97 (Q_CUT_OSC_ACTION), so the
    ! cube root is only taken on the near-turning polynomial branches.  Both are
    ! set where the polynomial fit and the asymptotic form have equal error
    ! against the exact inverse (worst 1.5e-6 evanescent, 8.5e-9 oscillatory).
    real(dl), parameter :: Q_CUT_EVAN = 1.72_dl**3/3._dl

    q = max(action, 0._dl)

    ! The near-turning coefficients below are numerical polynomial fits for u(p^2),
    ! not Taylor coefficients. This avoids a root solve in the hot Olver map path.
    if (below_turn) then

        ! Evanescent branch:
        !   q = t - tanh(t),  u = sech(t)
        !
        ! Near the turning point use a polynomial fit in p^2.
        ! Farther out use the large-q asymptotic inversion for sech(t).
        if (q < Q_CUT_EVAN) then
            s = (3._dl*q)**(2._dl/3._dl)

            u = (((((( &
                2.2687533176976695e-05_dl*s &
                - 1.7210470362266376e-04_dl)*s &
                - 3.1231653154203167e-04_dl)*s &
                + 2.1586618823186233e-04_dl)*s &
                + 7.5055874727872618e-02_dl)*s &
                - 5.0000720190143755e-01_dl)*s &
                + 1.0000000000000000_dl)

        else
            A = q + 1._dl
            x = exp(-A)
            e = x*x

            u = 2._dl*x*(1._dl + e*(1._dl + 3._dl*e))
        end if

    else

        ! oscillatory inverse:
        !
        !   q = tan(theta) - theta
        !   u = sec(theta)
        !
        ! Uses a polynomial fit in p^2 near the turning point and a high-order
        ! asymptotic expansion in q + pi/2 farther out.

        if (q < Q_CUT_OSC_ACTION) then
            u = osc_action_u_near((3._dl*q)**(2._dl/3._dl))
        else
            u = osc_action_u_far(q)
        end if

    end if

    invert_flat_action = z_turn*u

    end function invert_flat_action

    elemental real(dl) function osc_action_u_near(s) result(u)
    ! invert_flat_action oscillatory u for q < Q_CUT_OSC_ACTION: polynomial fit in s = p^2 = (3q)^(2/3)
    real(dl), intent(in) :: s

    u = ((((((( &
        3.4828644185221886e-07_dl*s &
        - 8.3097833638549810e-06_dl)*s &
        + 8.8500265224195657e-05_dl)*s &
        - 4.8620948599887724e-04_dl)*s &
        - 3.5056578112088423e-04_dl)*s &
        + 7.4998103457285289e-02_dl)*s &
        + 5.0000018483290443e-01_dl)*s &
        + 1.0000000000000000_dl)

    end function osc_action_u_near

    elemental real(dl) function osc_action_u_far(q) result(u)
    ! invert_flat_action oscillatory u for q >= Q_CUT_OSC_ACTION: asymptotic expansion in q + pi/2
    real(dl), intent(in) :: q
    real(dl) :: qplus, invqplus, invqplus2

    qplus = q + const_pi/2._dl
    invqplus = 1._dl/qplus
    invqplus2 = invqplus*invqplus

    u = qplus - invqplus*( &
        0.5_dl + invqplus2*( &
        7._dl/24._dl + invqplus2*( &
        83._dl/240._dl + invqplus2*( &
        6949._dl/13440._dl + invqplus2*( &
        23399._dl/26880._dl + invqplus2* &
        266317._dl/168960._dl)))))

    end function osc_action_u_far

    end module HypersphericalBesselOlver
