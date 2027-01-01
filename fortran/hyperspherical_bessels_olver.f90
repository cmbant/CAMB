    module HypersphericalBesselOlver
    ! Approximate calculation of ultraspherical Bessel functions for non-flat universe
    ! Uses the Olver approximation to relate to normal spherical bessels (see OlverMapTable for fast line of sight
    ! integrals, and phi_olver for single values), with recurrence where not reliable.
    ! Precision target 1e-4 of peak, with max error < 2e-4.
    use precision
    use constants, only: const_pi
    use SpherBessels, only: BJL, phi_recurs, closed_endpoint_u, closed_endpoint_log_norm, &
        normalize_chi, turning_point, curved_radius
    implicit none
    private

    ! Quantities that depend only on the mode (l, K, nu), for repeated evaluation of the same mode
    type, public :: OlverMode
        integer :: l = 0, K = 0
        real(dl) :: nu = 0._dl
        logical :: recurrence = .false., closed_endpoint = .false. ! modes for which the map is not used
        real(dl) :: endpoint_log_norm = 0._dl ! for closed_endpoint
        real(dl) :: alpha = 0._dl, turn_z = 0._dl, turn_chi = 0._dl ! nu/sqrt(l(l+1)), 1/alpha, S_K(turn_chi) = 1/alpha
    end type OlverMode

    ! Orders of the expansions in OlverMapTable
    integer, parameter, public :: olver_x_order = 7, olver_w_order = 5
    integer, parameter :: olver_c_order = 12

    ! Expansion of the leading Olver map of the hyperspherical Bessel functions to the flat ones, for all modes and
    ! chi <= chi_max with a given sign of the curvature K:
    !     phi_l^nu(chi) = (chi/S_K(chi))*W*j_l(nu*chi*F),
    ! where F = z/chi and W = F/sqrt(dz/dchi) are functions only of chi**2 and the turning point turn_chi. These are
    ! smooth, also through the turning point, so polynomials in chi**2 and in log(cos_K(turn_chi)) converge quickly, where
    ! cos_K(turn_chi)**2 = 1 - K*l(l+1)/nu**2 (the log moves the singularity at turn_chi = pi/2 for K=1 to infinity).
    ! The coefficients in chi**2 for each mode are then fast to calculate, and evaluating phi needs no special functions
    ! other than j_l, unlike compute_olver_z.
    type, public :: OlverMapTable
        integer :: K = 0
        real(dl) :: chi_max = 0._dl, turn_max = 0._dl ! largest chi and turn_chi (chi_max = 0 if not used)
        real(dl) :: log_c = 0._dl ! log(cos_K(turn_max))
        ! Coefficients of powers of chi**2 (first index) and y = 2*log(cos_K(turn_chi))/log_c - 1
        real(dl) :: F(olver_x_order, olver_c_order) = 0._dl, W(olver_w_order, olver_c_order) = 0._dl
    contains
    procedure :: Init => OlverMapTable_Init
    procedure :: ValidFor => OlverMapTable_ValidFor
    procedure :: Coefficients => OlverMapTable_Coefficients
    end type OlverMapTable

    public :: phi_olver, u_olver, olver_mode

    contains

    elemental logical function use_closed_endpoint(l, K, nu)
    ! Whether to use recurrence from the end of the closed spectrum rather than the leading Olver map, which has errors
    ! relative to the peak of up to about E(l)/(nu-l) (at chi=pi/2), where E rises from 0.011 at l=500 to 0.02 for l>=5000
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu

    use_closed_endpoint = .false.
    ! (nu is not always an integer at high k, where the map is accurate)
    if (K == 1 .and. abs(nu - nint(nu)) < 1e-5_dl) &
        use_closed_endpoint = nu - l < min(190._dl, 112.2_dl + 36*log(max(1._dl, l/500._dl)))

    end function use_closed_endpoint

    elemental real(dl) function open_alpha_cut(l)
    ! Smooth grid-calibrated cutoff in alpha = nu/l below which the raw open-space
    ! Olver map is not trusted pointwise; a broken power law in l with a floor.
    integer, intent(in) :: l

    open_alpha_cut = max(0.095_dl, 0.12_dl*(500._dl/l)**merge(0.70_dl, 0.14_dl, l < 500))

    end function open_alpha_cut

    pure function olver_mode(l, K, nu) result(mode)
    ! Set up the mode-dependent quantities used by u_olver, for K = +-1
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu
    type(OlverMode) :: mode

    mode%l = l
    mode%K = K
    mode%nu = nu
    mode%recurrence = l <= 2
    if (K == -1 .and. .not. mode%recurrence) mode%recurrence = nu < open_alpha_cut(l)*l
    if (mode%recurrence) return
    mode%closed_endpoint = use_closed_endpoint(l, K, nu)
    if (mode%closed_endpoint) then
        mode%endpoint_log_norm = closed_endpoint_log_norm(l, nint(nu))
    else
        mode%turn_z = sqrt(real(l, dl)*(l + 1))/nu
        mode%alpha = 1/mode%turn_z
        mode%turn_chi = turning_point(l, K, nu)
    end if

    end function olver_mode

    function phi_olver(l, K, nu, chi) result(phi)
    ! phi_l^nu(chi).  Assumes l >= 0, chi >= 0, and for K=1 an integer nu > l
    ! (so nu > sqrt(l(l+1)) and the turning point asin(sqrt(l(l+1))/nu) exists);
    ! the Python wrapper validates both.
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu, chi
    real(dl) :: phi
    type(OlverMode) :: mode

    if (K == 0) then
        call BJL(l, nu*chi, phi)
        return
    end if
    mode = olver_mode(l, K, nu)
    if (mode%recurrence) then
        phi = phi_recurs(l, K, nu, chi)
    else if (chi == 0) then
        phi = 0
    else
        phi = u_olver(mode, chi)/abs(curved_radius(K, chi))
    end if

    end function phi_olver

    function u_olver(mode, chi) result(u)
    ! Reduced function u = |S_K(chi)| phi_l^nu(chi) for the K = +-1 mode set up by olver_mode.
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi
    real(dl) :: u, achi, symm, sin_k, z, j_l, ratio

    associate(l => mode%l, K => mode%K, nu => mode%nu)
        call normalize_chi(l, K, nu, chi, achi, symm)
        sin_k = curved_radius(K, achi)
        if (mode%recurrence) then
            u = symm*sin_k*phi_recurs(l, K, nu, achi)
        else if (achi == 0) then
            u = 0
        else if (mode%closed_endpoint) then
            u = symm*sum(closed_endpoint_u(l, nint(nu), [achi], mode%endpoint_log_norm))
        else
            ! Leading Olver map, with the Liouville-Green amplitude 1/sqrt(dz/dchi) from differentiating the action.
            ! ratio = (dz/dchi)**2
            call compute_olver_z(mode, achi, sin_k, z, ratio)
            call BJL(l, nu*z, j_l)
            u = symm*z*j_l/sqrt(sqrt(ratio))
        end if
    end associate

    end function u_olver

    pure subroutine compute_olver_z(mode, achi, sin_k, z, dz2)
    ! Leading Olver map chi -> z: the flat coordinate whose Liouville-Green action from the turning point matches the
    ! curved one, and dz2 = (dz/dchi)^2, so that u(chi) = (dz/dchi)^(-1/2) * z j_l(nu z). sin_k = S_K(achi).
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: achi, sin_k
    real(dl), intent(out) :: z, dz2
    real(dl) :: cos_turn, c1, c2, eps

    associate(alpha => mode%alpha, turn_chi => mode%turn_chi)
        if (near_turn(mode, achi)) then
            ! dz2 below would be evaluated as a ratio of two quantities that both vanish at the turning point,
            ! so expand the map directly in eps = chi - chi_t instead.  Matching
            ! (dz/dchi)^2 (alpha^2 - 1/z^2) = alpha^2 - 1/S_K^2 order by order gives
            ! z = z_t + eps (c1 + c2 eps) with c1^3 = cos_K(chi_t).
            cos_turn = sqrt(1 - mode%K*mode%turn_z**2)
            c1 = cos_turn**(1._dl/3)
            c2 = (3*alpha**2*(c1**4 - cos_turn**2) - mode%K)/(10*alpha*c1**2)
            eps = achi - turn_chi
            z = mode%turn_z + eps*(c1 + c2*eps)
            dz2 = (c1 + 2*c2*eps)**2
        else
            z = invert_flat_action(curved_action(sin_k, alpha, mode%K), mode%turn_z, achi < turn_chi)
            dz2 = abs((alpha**2 - 1/sin_k**2)/(alpha**2 - 1/z**2))
        end if
    end associate

    end subroutine compute_olver_z

    pure logical function near_turn(mode, chi)
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi

    near_turn = abs(chi - mode%turn_chi) <= 1.0e-4_dl*max(mode%turn_chi, mode%turn_z)

    end function near_turn

    elemental real(dl) function curved_action(sin_K, alpha, K) result(q)
    ! Closed-form Liouville-Green action |int_chi^chi_t sqrt(|1/S_K^2 - alpha^2|) dchi'|
    ! between chi (with sin_K = S_K(chi)) and the turning point, for K = +-1.
    ! The x = alpha*S_K > 1 branch is the oscillatory side, x < 1 the evanescent side.
    real(dl), intent(in) :: sin_K, alpha
    integer, intent(in) :: K
    real(dl) :: x, x2, a2, r1, r2

    x = alpha*sin_K
    x2 = x**2
    a2 = alpha**2
    r1 = sqrt(abs(1 - x2))
    r2 = sqrt(max(0._dl, a2 - K*x2)) ! alpha*cos_K
    if (K == -1) then
        if (x > 1) then
            q = alpha*asinh(r1/sqrt(1 + a2)) - atan2(alpha*r1, r2)
        else
            q = asinh(alpha*r1/(x*sqrt(1 + a2))) - alpha/2*atan2(2*r1*r2, 2*x2 + a2 - 1)
        end if
    else
        if (x > 1) then
            q = alpha/2*atan2(2*r1*r2, a2 + 1 - 2*x2) - atan2(alpha*r1, r2)
        else
            q = asinh(alpha*r1/(x*sqrt(a2 - 1))) - alpha*asinh(r1/sqrt(a2 - 1))
        end if
    end if

    end function curved_action

    elemental real(dl) function invert_flat_action(action, z_turn, below_turn)
    ! Invert the flat action q for u = z/z_turn: q = t - tanh(t), u = sech(t) below
    ! the turning point, q = tan(theta) - theta, u = sec(theta) above it.
    real(dl), intent(in) :: action, z_turn
    logical, intent(in) :: below_turn

    real(dl) :: q, s, u
    real(dl) :: A, e
    real(dl) :: x, qplus, invqplus, invqplus2

    ! Branch cuts in q equivalent to p = (3q)^(1/3) < 1.72 and < 1.97, so the
    ! cube root is only taken on the near-turning polynomial branches.  Both are
    ! set where the polynomial fit and the asymptotic form have equal error
    ! against the exact inverse (worst 1.5e-6 evanescent, 8.5e-9 oscillatory).
    real(dl), parameter :: Q_CUT_EVAN = 1.72_dl**3/3._dl
    real(dl), parameter :: Q_CUT_OSC = 1.97_dl**3/3._dl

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

        if (q < Q_CUT_OSC) then
            s = (3._dl*q)**(2._dl/3._dl)

            u = ((((((( &
                3.4828644185221886e-07_dl*s &
                - 8.3097833638549810e-06_dl)*s &
                + 8.8500265224195657e-05_dl)*s &
                - 4.8620948599887724e-04_dl)*s &
                - 3.5056578112088423e-04_dl)*s &
                + 7.4998103457285289e-02_dl)*s &
                + 5.0000018483290443e-01_dl)*s &
                + 1.0000000000000000_dl)

        else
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
        end if

    end if

    invert_flat_action = z_turn*u

    end function invert_flat_action

    subroutine OlverMapTable_Init(this, K, chi_max)
    ! Set up the expansion for chi <= chi_max, by interpolation from Chebyshev nodes
    class(OlverMapTable), intent(inout) :: this
    integer, intent(in) :: K
    real(dl), intent(in) :: chi_max
    ! The maximum chi for which the expansions converge well. For K=1, F is singular where chi + turn_chi = pi, and
    ! larger chi are not needed using the symmetry about pi/2.
    real(dl), parameter :: chi_limit(-1:1) = [2.6_dl, 0._dl, const_pi/2]
    type(OlverMode) :: mode
    real(dl), dimension(olver_x_order) :: s_x, chi_x
    real(dl) :: s_w(olver_w_order), y(olver_c_order), F(olver_x_order, olver_c_order), W(olver_w_order, olver_c_order)
    real(dl) :: F_s, D_s
    integer :: i, j, m

    this%K = K
    this%chi_max = 0._dl
    if (K == 0 .or. chi_max > chi_limit(K)) return ! (not used)
    this%chi_max = chi_max

    ! Include modes with turning points a bit beyond chi_max (any wider range that converges is useful at low l)
    if (K == 1) then
        this%turn_max = min(1.4_dl, max(0.9_dl, 1.15_dl*chi_max))
        this%log_c = log(cos(this%turn_max))
    else
        this%turn_max = max(1.2_dl, 1.15_dl*chi_max)
        this%log_c = log(cosh(this%turn_max))
    end if

    s_x = 0.5_dl*(1 + chebyshev_nodes(olver_x_order))
    s_w = 0.5_dl*(1 + chebyshev_nodes(olver_w_order))
    y = chebyshev_nodes(olver_c_order)
    chi_x = chi_max*sqrt(s_x)
    mode%K = K
    do j = 1, olver_c_order
        mode%turn_z = sqrt(K*(1 - exp(this%log_c*(1 + y(j)))))
        mode%alpha = 1/mode%turn_z
        if (K == 1) then
            mode%turn_chi = asin(mode%turn_z)
        else
            mode%turn_chi = asinh(mode%turn_z)
        end if
        do i = 1, olver_x_order
            F(i, j) = accurate_olver_z(mode, chi_x(i))/chi_x(i)
        end do
        call nodes_to_powers(olver_x_order, s_x, F(:, j))
        ! W, from dz/dchi = F + 2*chi**2*dF/dchi**2
        do i = 1, olver_w_order
            F_s = 0._dl
            D_s = 0._dl
            do m = olver_x_order, 1, -1
                F_s = F_s*s_w(i) + F(m, j)
                D_s = D_s*s_w(i) + (2*m - 1)*F(m, j)
            end do
            W(i, j) = F_s/sqrt(D_s)
        end do
        call nodes_to_powers(olver_w_order, s_w, W(:, j))
    end do
    do i = 1, olver_x_order
        call nodes_to_powers(olver_c_order, y, F(i, :))
        this%F(i, :) = F(i, :)/chi_max**(2*(i - 1))
    end do
    do i = 1, olver_w_order
        call nodes_to_powers(olver_c_order, y, W(i, :))
        this%W(i, :) = W(i, :)/chi_max**(2*(i - 1))
    end do

    contains

    function chebyshev_nodes(n) result(x)
    integer, intent(in) :: n
    real(dl) :: x(n)
    integer :: i

    x = [(cos(const_pi*(i - 0.5_dl)/n), i=1, n)]

    end function chebyshev_nodes

    end subroutine OlverMapTable_Init

    pure subroutine nodes_to_powers(n, x, f)
    ! Replace the values f at n points x by the coefficients of powers of x of the interpolating polynomial
    integer, intent(in) :: n
    real(dl), intent(in) :: x(n)
    real(dl), intent(inout) :: f(n)
    integer :: i, m

    ! Newton divided differences, then expand
    do m = 1, n - 1
        do i = n, m + 1, -1
            f(i) = (f(i) - f(i - 1))/(x(i) - x(i - m))
        end do
    end do
    do m = n - 1, 1, -1
        do i = m, n - 1
            f(i) = f(i) - x(m)*f(i + 1)
        end do
    end do

    end subroutine nodes_to_powers

    real(dl) function accurate_olver_z(mode, chi) result(z)
    ! As compute_olver_z for z, with errors at rounding level rather than those of the fits in invert_flat_action
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chi
    real(dl) :: action, t, sin_k, dz2
    integer :: i

    sin_k = curved_radius(mode%K, chi)
    call compute_olver_z(mode, chi, sin_k, z, dz2)
    if (near_turn(mode, chi)) return
    action = curved_action(sin_k, mode%alpha, mode%K)
    if (chi < mode%turn_chi) then
        t = acosh(max(1._dl, mode%turn_z/z))
        do i = 1, 3
            t = t - (t - tanh(t) - action)/tanh(t)**2
        end do
        z = mode%turn_z/cosh(t)
    else
        t = acos(min(1._dl, mode%turn_z/z))
        do i = 1, 3
            t = t - (tan(t) - t - action)/tan(t)**2
        end do
        z = mode%turn_z/cos(t)
    end if

    end function accurate_olver_z

    pure logical function OlverMapTable_ValidFor(this, l, nu) result(valid)
    ! Whether the expansion can be used for this mode with errors below about 1e-4 of the peak
    class(OlverMapTable), intent(in) :: this
    integer, intent(in) :: l
    real(dl), intent(in) :: nu

    valid = .false.
    if (this%chi_max == 0._dl .or. l < 2) return
    if (real(l, dl)*(l + 1) > (curved_radius(this%K, this%turn_max)*nu)**2) return
    if (this%K == 1) then
        valid = .not. use_closed_endpoint(l, this%K, nu)
    else
        valid = nu > open_alpha_cut(l)*l
    end if
    ! At small chi the error of the leading map is much smaller
    if (.not. valid) valid = nu > merge(1._dl, 2.5_dl, l >= 50)*l .and. real(l, dl)**2*this%chi_max**7/nu < 0.1_dl

    end function OlverMapTable_ValidFor

    pure subroutine OlverMapTable_Coefficients(this, l, nu, x_coeff, w_coeff)
    ! Coefficients of powers of chi**2 for one mode, for phi = (chi/S_K(chi))*W*j_l(x):
    ! x = chi*sum_i x_coeff(i)*chi**(2*i-2), W = sum_i w_coeff(i)*chi**(2*i-2)
    class(OlverMapTable), intent(in) :: this
    integer, intent(in) :: l
    real(dl), intent(in) :: nu
    real(dl), intent(out) :: x_coeff(olver_x_order), w_coeff(olver_w_order)
    real(dl) :: y
    integer :: j

    y = log(1 - this%K*real(l, dl)*(l + 1)/nu**2)/this%log_c - 1
    x_coeff = this%F(:, olver_c_order)
    w_coeff = this%W(:, olver_c_order)
    do j = olver_c_order - 1, 1, -1
        x_coeff = x_coeff*y + this%F(:, j)
        w_coeff = w_coeff*y + this%W(:, j)
    end do
    x_coeff = nu*x_coeff

    end subroutine OlverMapTable_Coefficients

    end module HypersphericalBesselOlver
