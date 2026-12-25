
    module SecondOrderPK
    ! One-loop (third-order) Newtonian perturbation theory results for the non-linear correction
    ! See Appendix F of astro-ph/0702600 for equations and references (Einstein-de Sitter kernels)
    !
    ! TSecondOrderPK is standard perturbation theory, only intended for use at high redshift where corrections
    ! are perturbative. See PTHalofit for a model based on the same integrals that can be used at low redshift.
    !
    ! The one-loop power spectrum is calculated on an equally spaced grid in log(k). As the perturbation theory
    ! kernels only depend on ratios of wavenumbers, the double integral over cubic interpolated spectra is then
    !   P_loop(k_j) = k_j^3/(4 pi^2) sum_i P(j + i) [ sum_m W(m,i) P(j + m) + V(i) P(j) ]
    ! where the weights W and V (for P_22 and P_13) do not depend on cosmology, wavenumber or redshift, so are only
    ! calculated once. Here i is the offset for q, and m that for |k-q|; using symmetry only q < |k-q| is needed.
    ! There are only a few thousand non-zero W.
    ! Taking P_22 and P_13 together, the large but cancelling infrared contributions cancel for each q.
    use results
    use Transfer
    use MathUtils
    implicit none
    private

    integer, parameter :: term_dd = 1, term_vv = 2, term_dv = 3, num_terms = 3

    real(dl), parameter, public :: loop_dlnk = 0.025_dl ! spacing of the grid in log(k)
    integer, parameter :: stencil_lo = -1, stencil_hi = 2 ! cubic interpolation from points around an interval

    type TOneLoopWeights
        ! W(m,i) is non-zero for m1(i) <= m <= m2(i), and is stored in W(m - m1(i) + 1,i,term)
        integer :: imax = 0 ! -imax <= i <= imax
        integer, allocatable :: m1(:), m2(:)
        real(dl), allocatable :: W(:, :, :), V(:, :)
    end type TOneLoopWeights

    ! Largest table calculated so far. Tables do not change once set here, and are not deallocated when replaced by a
    ! larger one, as they could still be in use by another thread (sizes are rounded up so that there are only a few)
    type(TOneLoopWeights), save, pointer :: loop_weights => null()
    integer, parameter :: table_size_step = 256

    type, extends(TNonLinearModel) :: TSecondOrderPK
    contains
    procedure :: Init => TSecondOrderPK_Init
    procedure :: GetNonLinRatios => TSecondOrderPK_GetNonLinRatios
    procedure :: GetNonLinRatios_All => TSecondOrderPK_GetNonLinRatios_All
    procedure :: HasVelocities => TSecondOrderPK_HasVelocities
    procedure, private :: GetRatios
    procedure, nopass :: SelfPointer => TSecondOrderPK_SelfPointer
    end type TSecondOrderPK

    type TOneLoopGrid
        ! Points log(k/h) = log_k1 + (j-1)*loop_dlnk, j = 1..n, for the integrals; results are only needed on j1..j2,
        ! to interpolate to the wavenumbers CAMB_Pk%log_kh(ik1:ik2)
        real(dl) :: log_k1
        integer :: n, j1, j2, ik1, ik2
        integer, allocatable :: ix(:) ! j index for interpolation
        real(dl), allocatable :: w(:, :) ! cubic interpolation weights
        real(dl), allocatable :: k(:) ! k/h at j = 1..n
        type(TOneLoopWeights), pointer :: weights => null()
    contains
    procedure :: Init => TOneLoopGrid_Init
    procedure :: GetPower => TOneLoopGrid_GetPower
    procedure :: GetLoop => TOneLoopGrid_GetLoop
    procedure :: Interpolate => TOneLoopGrid_Interpolate
    procedure :: LastPoint => TOneLoopGrid_LastPoint
    procedure :: PointsUpTo => TOneLoopGrid_PointsUpTo
    end type TOneLoopGrid

    public TSecondOrderPK, TOneLoopGrid, term_dd, term_vv, term_dv, num_terms

    contains

    subroutine TSecondOrderPK_Init(this, State)
    class(TSecondOrderPK) :: this
    class(TCAMBdata), target :: State

    this%Min_kh_nonlinear = 0.001_dl

    end subroutine TSecondOrderPK_Init

    subroutine TSecondOrderPK_SelfPointer(cptr, P)
    use iso_c_binding
    type(c_ptr) :: cptr
    type(TSecondOrderPK), pointer :: PType
    class(TPythonInterfacedClass), pointer :: P

    call c_f_pointer(cptr, PType)
    P => PType

    end subroutine TSecondOrderPK_SelfPointer

    pure function cubic_weights(t) result(w)
    ! Weights for cubic interpolation at 0 <= t <= 1 from values at -1, 0, 1, 2
    real(dl), intent(in) :: t
    real(dl) w(stencil_lo:stencil_hi)

    w(-1) = -t*(t - 1)*(t - 2)/6
    w(0) = (t + 1)*(t - 1)*(t - 2)/2
    w(1) = -(t + 1)*t*(t - 2)/2
    w(2) = (t + 1)*t*(t - 1)/6

    end function cubic_weights

    pure function Kernel_13(r) result(K)
    ! P_13 = k^3/(4 pi^2) P(k) int dr K(r) P(kr), for each term, from Appendix F of astro-ph/0702600.
    ! Series expansions are used for small and large r, where there are large cancellations.
    real(dl), intent(in) :: r
    real(dl) K(num_terms), r2, x, logterm

    r2 = r**2
    if (r < 0.05_dl) then
        K = [-168 + r2*(928._dl/5 - r2*(4512._dl/35 - r2*416._dl/21)), &
            -56 - r2*(32._dl/5 + r2*(96._dl/7 - r2*352._dl/105)), &
            -168 + r2*(416._dl/5 - r2*(2976._dl/35 - r2*224._dl/15))]
    else if (r > 20) then
        x = 1/r2
        K = [-488._dl/5 + x*(96._dl/5 - x*(160._dl/21 + x*1376._dl/1155)), &
            -504._dl/5 + x*(1248._dl/35 - x*(608._dl/105 + x*160._dl/231)), &
            -200 + x*(2208._dl/35 - x*(1312._dl/105 + x*1888._dl/1155))]
    else
        logterm = 0
        if (abs(r - 1) > 1e-8_dl) logterm = 3*(r2 - 1)**3*log((1 + r)/abs(1 - r))/(r*r2)
        K = [12/r2 - 158 + r2*(100 - 42*r2) + (7*r2 + 2)*logterm, &
            12/r2 - 82 + r2*(4 - 6*r2) + (r2 + 2)*logterm, &
            24/r2 - 202 + r2*(56 - 30*r2) + (5*r2 + 4)*logterm]
    end if
    K = K/[252, 84, 252]

    end function Kernel_13

    subroutine OneLoop_Init(num_points, weights)
    ! Get weights for spectra on grids with num_points points (P_22 kernels from Appendix F of astro-ph/0702600)
    integer, intent(in) :: num_points
    type(TOneLoopWeights), pointer, intent(out) :: weights
    type(TOneLoopWeights), pointer :: new_weights
    integer, parameter :: ng = 4
    real(dl) xg(ng), wg(ng), edges(3), r, r_lo, r_hi, wr, v, v1, v2, va, vb, wv, x, y2, dens, vel
    real(dl) K(num_terms), li(stencil_lo:stencil_hi), lj(stencil_lo:stencil_hi)
    integer n, i, i_edge, n_edge, ig, jg, m, m_first, m_last, si, sm, term
    real(dl), parameter :: dx = loop_dlnk, log_half = log(0.5_dl)

    !$OMP CRITICAL (OneLoopInit)
    n = 0
    if (associated(loop_weights)) n = loop_weights%imax
    if (n < num_points) then
        n = table_size_step*((num_points - 1)/table_size_step + 1)
        allocate(new_weights)
        associate(T => new_weights, lo => stencil_lo, hi => stencil_hi)
            allocate(T%m1(-n:n), T%m2(-n:n))
            do i = -n, n
                ! range of log |k-q|/k, max(q,k-q) < |k-q| < k+q, for q in intervals that use point i
                r_lo = exp((i - hi)*dx)
                r_hi = exp((i - lo + 1)*dx)
                T%m1(i) = floor(log(max(r_lo, 1 - r_hi, 0.5_dl))/dx) + lo
                T%m2(i) = floor(log(1 + r_hi)/dx) + hi
            end do
            allocate(T%W(maxval(T%m2 - T%m1) + 1, -n:n, num_terms), T%V(-n:n, num_terms), source=0._dl)

            call Gauss_Legendre(xg, wg, ng)
            do i = -n - lo, n - hi
                ! q/k from exp(i*dx) to exp((i+1)*dx), split at q=k/2 where the range of |k-q| has a corner
                n_edge = 2
                edges(1) = i*dx
                edges(2) = (i + 1)*dx
                if (edges(1) < log_half .and. edges(2) > log_half) then
                    n_edge = 3
                    edges(3) = edges(2)
                    edges(2) = log_half
                end if
                do i_edge = 1, n_edge - 1
                    do ig = 1, ng
                        v = (edges(i_edge) + edges(i_edge + 1) + xg(ig)*(edges(i_edge + 1) - edges(i_edge)))/2
                        wr = wg(ig)*(edges(i_edge + 1) - edges(i_edge))/2
                        r = exp(v)
                        li = wr*cubic_weights(v/dx - i)
                        K = Kernel_13(r)*r
                        do si = lo, hi
                            T%V(i + si, :) = T%V(i + si, :) + li(si)*K
                        end do
                        ! integrate over log |k-q|/k = v
                        v1 = log(max(r, 1 - r))
                        v2 = log(1 + r)
                        m_first = floor(v1/dx)
                        m_last = floor(v2/dx)
                        do m = m_first, m_last
                            va = max(v1, m*dx)
                            vb = min(v2, (m + 1)*dx)
                            do jg = 1, ng
                                v = (va + vb + xg(jg)*(vb - va))/2
                                wv = wg(jg)*(vb - va)/2
                                y2 = exp(2*v)
                                ! cosine of angle between k and q
                                x = (r**2 - (y2 - 1))/(2*r)
                                dens = 3*r + x*(7 - 10*r*x)
                                vel = x*(7 - 6*r*x) - r
                                K = [dens**2, vel**2, dens*vel]*wv/(49*y2)
                                lj = cubic_weights(v/dx - m)
                                do term = 1, num_terms
                                    do si = lo, hi
                                        do sm = lo, hi
                                            associate(W => T%W(m + sm - T%m1(i + si) + 1, i + si, term))
                                                W = W + K(term)*li(si)*lj(sm)
                                            end associate
                                        end do
                                    end do
                                end do
                            end do
                        end do
                    end do
                end do
            end do
            T%imax = n
        end associate
        loop_weights => new_weights
    end if
    weights => loop_weights
    !$OMP END CRITICAL (OneLoopInit)

    end subroutine OneLoop_Init

    subroutine OneLoop_Power(T, term, n, log_k1, P, j1, j2, loop)
    ! Get one-loop correction P_22 + P_13 at points j1..j2 of the grid log(k) = log_k1 + (j-1)*loop_dlnk, j=1..n,
    ! from linear power P (which is taken to be zero outside the grid), using weights T from OneLoop_Init
    type(TOneLoopWeights), intent(in) :: T
    integer, intent(in) :: term, n, j1, j2
    real(dl), intent(in) :: log_k1, P(n)
    real(dl), intent(out) :: loop(j1:j2)
    integer, parameter :: block = 4
    real(dl) tmp(j1:j2), w1, w2, w3, w4
    real(dl), allocatable :: Pad(:)
    integer i, j, m, ja, jb, first, last

    ! |k-q| can be outside the grid even if q is not
    first = minval(T%m1(1 - j2:n - j1))
    last = n + T%m2(0) + block
    allocate(Pad(first:last), source=0._dl)
    Pad(1:n) = P
    loop = 0
    do i = 1 - j2, n - j1
        ja = max(j1, 1 - i)
        jb = min(j2, n - i)
        tmp(ja:jb) = T%V(i, term)*Pad(ja:jb)
        do m = T%m1(i), T%m2(i), block
            w1 = T%W(m - T%m1(i) + 1, i, term)
            w2 = 0
            w3 = 0
            w4 = 0
            if (m + 1 <= T%m2(i)) w2 = T%W(m - T%m1(i) + 2, i, term)
            if (m + 2 <= T%m2(i)) w3 = T%W(m - T%m1(i) + 3, i, term)
            if (m + 3 <= T%m2(i)) w4 = T%W(m - T%m1(i) + 4, i, term)
            !$OMP SIMD
            do j = ja, jb
                tmp(j) = tmp(j) + w1*Pad(j + m) + w2*Pad(j + m + 1) + w3*Pad(j + m + 2) + w4*Pad(j + m + 3)
            end do
        end do
        !$OMP SIMD
        do j = ja, jb
            loop(j) = loop(j) + Pad(j + i)*tmp(j)
        end do
    end do
    do j = j1, j2
        loop(j) = loop(j)*exp(3*(log_k1 + (j - 1)*loop_dlnk))/(4*const_pi**2)
    end do

    end subroutine OneLoop_Power

    subroutine TOneLoopGrid_Init(this, CAMB_Pk, kh_min, kh_max)
    ! Set up grid and interpolation for results between kh_min and kh_max (or where CAMB_Pk ends)
    class(TOneLoopGrid) :: this
    type(MatterPowerData), intent(in) :: CAMB_Pk
    real(dl), intent(in) :: kh_min, kh_max
    ! Extend power to larger k than calculated, to where it has negligible effect on the integrals
    real(dl), parameter :: k_extend = 20._dl
    real(dl) x
    integer ik, j, nk

    nk = CAMB_Pk%num_k
    this%log_k1 = CAMB_Pk%log_kh(1)
    this%n = ceiling((CAMB_Pk%log_kh(nk) + log(k_extend) - this%log_k1)/loop_dlnk) + 1
    this%ik1 = count(CAMB_Pk%log_kh(1:nk) <= log(kh_min)) + 1
    this%ik2 = count(CAMB_Pk%log_kh(1:nk) <= log(kh_max))
    allocate(this%k(this%n))
    do j = 1, this%n
        this%k(j) = exp(this%log_k1 + (j - 1)*loop_dlnk)
    end do
    if (this%ik1 > this%ik2) return

    allocate(this%ix(this%ik1:this%ik2), this%w(stencil_lo:stencil_hi, this%ik1:this%ik2))
    do ik = this%ik1, this%ik2
        x = (CAMB_Pk%log_kh(ik) - this%log_k1)/loop_dlnk
        this%ix(ik) = max(int(x), -stencil_lo)
        this%w(:, ik) = cubic_weights(x - this%ix(ik))
        this%ix(ik) = this%ix(ik) + 1
    end do
    this%j1 = this%ix(this%ik1) + stencil_lo
    this%j2 = this%ix(this%ik2) + stencil_hi
    call OneLoop_Init(this%n, this%weights)

    end subroutine TOneLoopGrid_Init

    subroutine TOneLoopGrid_GetPower(this, CAMB_Pk, itf, P)
    ! Linear power spectrum on the grid. Above the largest k calculated, extend using P proportional to
    ! k^{-3} log^2(k/k_0), as expected on small scales for close to scale-invariant initial power, where k_0 matches
    ! the slope (a power law would give too much power). The one-loop integrals are slightly sensitive to this.
    class(TOneLoopGrid), intent(in) :: this
    type(MatterPowerData), intent(in) :: CAMB_Pk
    integer, intent(in) :: itf
    real(dl), intent(out) :: P(this%n)
    real(dl) logk, dlogk, slope
    integer j, nk, index_cache

    nk = CAMB_Pk%num_k
    slope = (CAMB_Pk%matpower(nk, itf) - CAMB_Pk%matpower(nk - 1, itf))/ &
        (CAMB_Pk%log_kh(nk) - CAMB_Pk%log_kh(nk - 1))
    index_cache = 1
    do j = 1, this%n
        logk = this%log_k1 + (j - 1)*loop_dlnk
        dlogk = logk - CAMB_Pk%log_kh(nk)
        if (dlogk <= 0) then
            P(j) = exp(MatterPowerData_logk(CAMB_Pk, logk, itf, index_cache))
        else if (slope > -3) then
            P(j) = exp(CAMB_Pk%matpower(nk, itf) - 3*dlogk)*(1 + dlogk*(slope + 3)/2)**2
        else
            P(j) = exp(CAMB_Pk%matpower(nk, itf) + slope*dlogk)
        end if
    end do

    end subroutine TOneLoopGrid_GetPower

    subroutine TOneLoopGrid_GetLoop(this, term, P, j_max, loop)
    ! One-loop correction to the power spectrum on points j1..j_max of the grid, from linear power P
    class(TOneLoopGrid), intent(in) :: this
    integer, intent(in) :: term, j_max
    real(dl), intent(in) :: P(this%n)
    real(dl), intent(out) :: loop(this%j1:this%j2)

    call OneLoop_Power(this%weights, term, this%n, this%log_k1, P, this%j1, j_max, loop)

    end subroutine TOneLoopGrid_GetLoop

    pure function TOneLoopGrid_Interpolate(this, ik, y) result(res)
    ! Interpolate to CAMB_Pk%log_kh(ik)
    class(TOneLoopGrid), intent(in) :: this
    integer, intent(in) :: ik
    real(dl), intent(in) :: y(this%j1:this%j2)
    real(dl) res

    res = sum(this%w(:, ik)*y(this%ix(ik) + stencil_lo:this%ix(ik) + stencil_hi))

    end function TOneLoopGrid_Interpolate

    pure integer function TOneLoopGrid_LastPoint(this, ik)
    ! Last grid point used to interpolate to CAMB_Pk%log_kh(ik)
    class(TOneLoopGrid), intent(in) :: this
    integer, intent(in) :: ik

    TOneLoopGrid_LastPoint = this%ix(ik) + stencil_hi

    end function TOneLoopGrid_LastPoint

    pure integer function TOneLoopGrid_PointsUpTo(this, k)
    ! Last grid point needed to interpolate to all wavenumbers up to k
    class(TOneLoopGrid), intent(in) :: this
    real(dl), intent(in) :: k

    ! (the limit is to avoid integer overflow)
    TOneLoopGrid_PointsUpTo = floor((log(min(k, this%k(this%n))) - this%log_k1)/loop_dlnk) + 1 + stencil_hi

    end function TOneLoopGrid_PointsUpTo

    subroutine TSecondOrderPK_GetNonLinRatios(this, State, CAMB_Pk)
    ! Fill the CAMB_Pk%nonlin_ratio array with sqrt(non-linear power/linear power)
    ! for each redshift and wavenumber
    class(TSecondOrderPK) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk

    call this%GetRatios(CAMB_Pk, term_dd, CAMB_Pk%nonlin_ratio)

    end subroutine TSecondOrderPK_GetNonLinRatios

    subroutine TSecondOrderPK_GetNonLinRatios_All(this, State, CAMB_Pk)
    ! Get ratios for the velocity power spectra
    class(TSecondOrderPK) :: this
    class(TCAMBdata) :: State
    type(MatterPowerData), target :: CAMB_Pk

    allocate(CAMB_Pk%nonlin_ratio_vv(CAMB_Pk%num_k, CAMB_Pk%num_z))
    call this%GetRatios(CAMB_Pk, term_vv, CAMB_Pk%nonlin_ratio_vv)
    allocate(CAMB_Pk%nonlin_ratio_vd(CAMB_Pk%num_k, CAMB_Pk%num_z))
    call this%GetRatios(CAMB_Pk, term_dv, CAMB_Pk%nonlin_ratio_vd)

    end subroutine TSecondOrderPK_GetNonLinRatios_All

    logical function TSecondOrderPK_HasVelocities(this)
    class(TSecondOrderPK), intent(in) :: this

    TSecondOrderPK_HasVelocities = .true.

    end function TSecondOrderPK_HasVelocities

    subroutine GetRatios(this, CAMB_Pk, term, ratio)
    !$ use omp_lib, only: omp_set_num_threads
    class(TSecondOrderPK) :: this
    type(MatterPowerData), intent(in) :: CAMB_Pk
    integer, intent(in) :: term
    real(dl), intent(out) :: ratio(CAMB_Pk%num_k, CAMB_Pk%num_z)
    type(TOneLoopGrid) grid
    real(dl), allocatable :: P(:), loop(:)
    integer itf, ik

    !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)

    ratio = 1
    call grid%Init(CAMB_Pk, this%Min_kh_nonlinear, huge(1._dl))
    if (grid%ik1 > grid%ik2) return

    !$OMP PARALLEL DO IF(CAMB_Pk%num_z > 1), DEFAULT(SHARED), PRIVATE(itf, ik, P, loop)
    do itf = 1, CAMB_Pk%num_z
        if (.not. allocated(P)) allocate(P(grid%n), loop(grid%j1:grid%j2))
        call grid%GetPower(CAMB_Pk, itf, P)
        call grid%GetLoop(term, P, grid%j2, loop)
        do ik = grid%ik1, grid%ik2
            ! abs only matters where the perturbative expansion has broken down
            ratio(ik, itf) = sqrt(abs(1 + grid%Interpolate(ik, loop)/exp(CAMB_Pk%matpower(ik, itf))))
        end do
    end do
    !$OMP END PARALLEL DO

    end subroutine GetRatios

    end module SecondOrderPK
