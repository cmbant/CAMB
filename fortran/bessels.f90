    ! CAMB flat spherical Bessel function routines
    ! June 2026: updated bjl, accurate to peak-normalized fraction <7e-6 at L>=28
    !           (max ~9e-6 at BJL_RECURRENCE_MAX_L+1, ~1.5e-6 at high L), pre-splining.
    !           Spline table accurate to 2e-4 in tail, better round peak.
    ! Tolerance note: first positive peak of spherical Bessel function j_l(x), l >= 1:
    ! nu = l + 1/2
    ! x_peak ~ nu + 0.80861652*nu^(1/3) - 0.23669965*nu^(-1/3) - 0.20430105*nu^(-1)
    ! A_peak ~ 0.845843*nu^(-5/6)*(1 - 0.55424*nu^(-2/3) + 0.25865*nu^(-4/3))
    ! where A_peak = j_l(x_peak); max relative error < 0.7%, better at high l.
    module FlatBessels
    use precision
    use results
    use RangeUtils
    use MpiUtils
    use MathUtils, only: airy_fast
    use Interpolation, only: spline, SPLINE_DANGLE
    implicit none
    private

    ! Packed interval coefficients for the cubic Bessel interpolation in Horner form.
    ! bessel_horner(j, :, i) for multipole index j and interval i stores:
    !   1 -> base value y1
    !   2 -> Horner coefficient c1
    !   3 -> Horner coefficient c2
    !   4 -> Horner coefficient c3

    ! Single precision is ample for the cubic spline accuracy, and halves the memory and doubles the SIMD width
    integer, parameter :: bessel_kind = sp
    real(bessel_kind), dimension(:, :, :), allocatable :: bessel_horner
    ! Copy with the l index last, bessel_horner_by_l(:, i, j) = bessel_horner(j, :, i), made on request by
    ! MakeBesselHornerByL for loops over x at fixed l (non-flat near-flat integration), which would otherwise
    ! touch four widely separated cache lines per x interval
    real(bessel_kind), dimension(:, :, :), allocatable :: bessel_horner_by_l
    ! Incremented whenever bessel_horner changes, so bessel_horner_by_l is only remade when needed
    integer :: bessel_horner_version = 0, bessel_horner_by_l_version = -1

    integer num_xx, kmaxfile, max_ix
    type(lSamples), save :: file_l
    ! parameter for working out where the flat Bessel functions are small
    ! Should increase for higher accuracy
    ! For x = l-delta below the turning point, j_l is suppressed roughly as
    ! exp[-(2*sqrt(2)/3)*d**(3/2)/sqrt(l)].  Requiring ~1e-4 of peak
    ! gives delta ~ 4.2*l**(1/3), with a small safety margin.
    real(dl), parameter :: BJL_pre_peak_start_factor = 4.2_dl
    integer, parameter :: BJL_recurrence_MAX_L = 25
    real(dl) file_acc, file_bessel_boost
    real(dl) bessel_xmaxfile

    type(TRanges), save :: BessRanges

    public bessel_horner, bessel_kind, BessRanges, InitSpherBessels, BJL_pre_peak_start_factor
    public BJL, BJL_block, Bessels_Free, BJL_recurrence, bessel_horner_by_l, MakeBesselHornerByL

    ! Branches of BJL that BJL_block evaluates in vectorizable loops
    integer, parameter :: BJL_BRANCH_OTHER = 0, BJL_BRANCH_FAR_X = 1, BJL_BRANCH_DEBYE = 2

    contains

    elemental subroutine spline_horner_coeffs(y0, y1, d0, d1, h2over6, c1, c2, c3, c4)
    ! Pack one cubic-spline interval [x_i, x_i+1] (endpoint values y0,y1 and
    ! second derivatives d0,d1; h2over6 = (x_i+1 - x_i)**2/6) into the
    ! Horner-form coefficients stored in bessel_horner, evaluated elsewhere
    ! (e.g. cmbmain.f90) as jl = c1 + w*(c2 + w*(c3 + w*c4)) with
    ! w = (x_i + 1 - x)/(x_i + 1 - x_i) in [0,1] (so w = 0, jl=c1 = y1 at x_i + 1).
    real(dl), intent(in) :: y0, y1, d0, d1, h2over6
    real(bessel_kind), intent(out) :: c1, c2, c3, c4
    real(dl) :: dc1, dc2, dc3, dc4

    dc1 = y1
    dc2 = y0 - y1 - h2over6*(d0 + 2*d1)
    dc3 = 3*h2over6*d1
    dc4 = y0 - y1 - dc2 - dc3
    c1 = real(dc1, bessel_kind)
    c2 = real(dc2, bessel_kind)
    c3 = real(dc3, bessel_kind)
    c4 = real(dc4, bessel_kind)

    end subroutine spline_horner_coeffs

    subroutine InitSpherBessels(lSamp, CP, max_bessels_l_index, max_bessels_etak)
    ! Ensure the module-level bessel_horner spline table covers lSamp,
    ! max_bessels_l_index and the current accuracy settings, and reaches
    ! x = max_bessels_etak. Reuses the existing table if it already matches
    ! (extending it in x if only xmax has grown), otherwise regenerates it
    ! from scratch.
    type(lSamples) lSamp
    type(CAMBParams) :: CP
    integer, intent(in) :: max_bessels_l_index
    real(dl), intent(in) :: max_bessels_etak

    integer :: new_kmaxfile, old_num_xx
    real(dl) :: requested_xmax
    logical :: same_lsamp_and_acc

    new_kmaxfile = int(max_bessels_etak) + 1
    if (do_bispectrum) new_kmaxfile = 2*new_kmaxfile
    requested_xmax = real(new_kmaxfile, dl)

! See if already loaded with enough and correct lSamp%l values, accuracy,
! and l coverage.
    same_lsamp_and_acc = .false.
    if (allocated(bessel_horner) .and. lSamp%nl <= file_l%nl) then
        if (all(file_l%l(1:lSamp%nl) == lSamp%l(1:lSamp%nl)) .and. &
            max_bessels_l_index <= max_ix .and. &
            abs(CP%Accuracy%BesselBoost - file_bessel_boost) < 1d-2 .and. &
            abs(CP%Accuracy%BesselBoost*CP%Accuracy%AccuracyBoost - file_acc) < 1d-2) then
            same_lsamp_and_acc = .true.
        end if
    end if

    if (same_lsamp_and_acc) then
        if (requested_xmax <= bessel_xmaxfile) return

        old_num_xx = num_xx
        call ExtendBessels(CP, old_num_xx, requested_xmax)

        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'Extended Bessels'
        return
    end if

! Haven't made them before, or l/accuracy requirements changed.
    kmaxfile = new_kmaxfile
    max_ix = min(max_bessels_l_index, lSamp%nl)

    call GenerateBessels(lSamp, CP, requested_xmax)

    if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'Calculated Bessels'

    end subroutine InitSpherBessels

    elemental subroutine BJL_deriv(l, x, jl, djl)
    ! d(j_l)/dx via the standard recurrence dj_l/dx = j_{l-1}(x) - (l+1)*j_l(x)/x,
    ! given the already-computed jl = j_l(x); handles x=0 and l=0 as special cases.
    integer, intent(in) :: l
    real(dl), intent(in) :: x, jl
    real(dl), intent(out) :: djl

    real(dl) :: jm1

    if (x == 0._dl) then
        if (l == 1) then
            djl = 1._dl/3._dl
        else
            djl = 0._dl
        end if
    else if (l == 0) then
        call BJL(1, x, jm1)
        djl = -jm1
    else
        call BJL(l - 1, x, jm1)
        djl = jm1 - real(l + 1, dl)*jl/x
    end if

    end subroutine BJL_deriv

    subroutine GenerateBessels(lSamp, CP, requested_xmax)
    ! Build the bessel_horner spline table from scratch: set up the x sampling
    ! (BessRanges, denser at low x and coarsening above x=25), then for each
    ! sampled l evaluate bjl on the (small-x-truncated) grid and spline it into
    ! Horner-form coefficients used for fast evaluation elsewhere (cmbmain.f90).
    type(lSamples) lSamp
    type(CAMBParams) :: CP
    real(dl), intent(in) :: requested_xmax

    integer j
    integer, parameter :: cut_max_l = 25
    ! Minimum starting x for the table at low l (indexed by l, l=1..cut_max_l),
    ! used as a floor on xlim below since the bjl_pre_peak_start_factor formula
    ! is only a large-l asymptotic and can otherwise go negative/too small.
    real(dl), parameter :: cut(1:cut_max_l) = [ &
        0.000000_dl, 0.000000_dl, 0.063316_dl, 0.208916_dl, &
        0.448187_dl, 0.769530_dl, 1.158338_dl, 1.601506_dl, 2.088363_dl, &
        2.610505_dl, 3.161369_dl, 3.735827_dl, 4.329841_dl, 4.940211_dl, &
        5.564374_dl, 6.200262_dl, 6.846189_dl, 7.500771_dl, 8.162861_dl, &
        8.831502_dl, 9.505890_dl, 10.185346_dl, 10.869292_dl, 11.557230_dl, &
        12.248737_dl]

    if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'Generating flat Bessels...'
    ! The l-last copy is remade from the new table when needed; free it first to save peak memory
    if (allocated(bessel_horner_by_l)) deallocate(bessel_horner_by_l)

    file_l = lSamp

    if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'x_max bessels', requested_xmax

    call BessRanges%Init()

    call BessRanges%Add_delta(0._dl, 1._dl, 0.01_dl/CP%Accuracy%BesselBoost)
    call BessRanges%Add_delta(1._dl, 5._dl, 0.1_dl/CP%Accuracy%BesselBoost)
    call BessRanges%Add_delta(5._dl, 25._dl, 0.2_dl/CP%Accuracy%BesselBoost)

    file_bessel_boost = CP%Accuracy%BesselBoost
    file_acc = file_bessel_boost*CP%Accuracy%AccuracyBoost

    call BessRanges%Add_delta(25._dl, 150._dl, 0.5_dl/file_acc)
    call BessRanges%Add_delta(150._dl, requested_xmax, 0.7_dl/file_acc) ! 2e-4 accuracy

    call BessRanges%GetArray(.false.)
    num_xx = BessRanges%npoints

    bessel_xmaxfile = BessRanges%points(num_xx)
    kmaxfile = ceiling(bessel_xmaxfile)

    if (allocated(bessel_horner)) then
        if (any(ubound(bessel_horner) < [max_ix, 4, num_xx - 1])) deallocate(bessel_horner)
    end if
    if (.not. allocated(bessel_horner)) then
        allocate(bessel_horner(1:max_ix, 1:4, 1:num_xx - 1))
    end if

!$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do j = 1, max_ix
        block
            real(dl) :: h2over6, xlim, d_end
            ! allocatable, not automatic: num_xx can be ~1e5, and compilers such as
            ! flang put automatic arrays on the stack (gfortran heap-allocates them)
            real(dl), allocatable :: knot_vals(:), spline_y2(:)
            integer :: min_ix, i

            allocate(knot_vals(num_xx), spline_y2(num_xx))

            xlim = max(lSamp%l(j) - BJL_pre_peak_start_factor*lSamp%l(j)**(1._dl/3._dl) - 1, &
                cut(min(cut_max_l, lSamp%l(j))))

            min_ix = max(1, BessRanges%IndexOf(xlim) - 1)

            knot_vals(1:max(min_ix - 1, 1)) = 0
            do concurrent (i=min_ix:num_xx) ! concurrent for flang v21 workaround
                call BJL(lSamp%l(j), BessRanges%points(i), knot_vals(i))
            end do

            call BJL_deriv(lSamp%l(j), BessRanges%points(num_xx), knot_vals(num_xx), d_end)
            call spline(BessRanges%points, knot_vals, num_xx, SPLINE_DANGLE, d_end, spline_y2)

            bessel_horner(j, :, 1:max(min_ix - 1, 1)) = 0

            do concurrent (i=max(1, min_ix - 1):num_xx - 1)
                h2over6 = (BessRanges%points(i + 1) - BessRanges%points(i))**2/6
                call spline_horner_coeffs(knot_vals(i), knot_vals(i + 1), spline_y2(i), spline_y2(i + 1), h2over6, &
                    bessel_horner(j, 1, i), bessel_horner(j, 2, i), bessel_horner(j, 3, i), bessel_horner(j, 4, i))
            end do
        end block
    end do
!$OMP END PARALLEL DO
    bessel_horner_version = bessel_horner_version + 1

    end subroutine GenerateBessels

    subroutine ExtendBessels(CP, old_num_xx, requested_xmax)
! Extend bessel_horner to the new x range without invalidating the old
! Horner coefficients.
!
! The final [150, xmax] range is enlarged so that its endpoint is an integer
! multiple of the current final interval beyond 150.  Rebuilding BessRanges
! with this snapped endpoint gives the same final-range spacing as before,
! so the old grid remains a prefix of the new grid.
!
! We recompute an overlap window and overwrite the latter part of the old
! intervals in that window.  This avoids stitching a newly splined interval
! onto an old interval whose right endpoint was previously a spline boundary.
    type(CAMBParams) :: CP
    integer, intent(in) :: old_num_xx
    real(dl), intent(in) :: requested_xmax

    integer :: j, ext_start_ix, n_ext
    integer :: old_final_n, new_final_n
    integer, parameter :: JUNCTION_N = 10

    real(dl) :: old_xmax, old_dx, snapped_xmax
    real(dl), parameter :: final_range_start = 150._dl

    if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'Extending flat Bessels to x_max', requested_xmax
    if (allocated(bessel_horner_by_l)) deallocate(bessel_horner_by_l)

! Need a valid existing final interval to preserve.
    if (old_num_xx < 2) then
        call GenerateBessels(file_l, CP, requested_xmax)
        return
    end if

    old_xmax = BessRanges%points(old_num_xx)
    old_dx = BessRanges%points(old_num_xx) - BessRanges%points(old_num_xx - 1)

! This extension logic assumes the existing table already reaches the final
! sparse range.  If not, regenerate safely.
    if (old_xmax <= final_range_start .or. old_dx <= 0._dl) then
        call GenerateBessels(file_l, CP, requested_xmax)
        return
    end if

    old_final_n = nint((old_xmax - final_range_start)/old_dx)
    new_final_n = ceiling((requested_xmax - final_range_start)/old_dx)

    if (new_final_n <= old_final_n) new_final_n = old_final_n + 1

    snapped_xmax = final_range_start + real(new_final_n, dl)*old_dx

    call BessRanges%Init()

    call BessRanges%Add_delta(0._dl, 1._dl, 0.01_dl/CP%Accuracy%BesselBoost)
    call BessRanges%Add_delta(1._dl, 5._dl, 0.1_dl/CP%Accuracy%BesselBoost)
    call BessRanges%Add_delta(5._dl, 25._dl, 0.2_dl/CP%Accuracy%BesselBoost)
    call BessRanges%Add_delta(25._dl, final_range_start, 0.5_dl/file_acc)
    call BessRanges%Add_delta(final_range_start, snapped_xmax, old_dx)

    call BessRanges%GetArray(.false.)
    num_xx = BessRanges%npoints

    bessel_xmaxfile = BessRanges%points(num_xx)
    kmaxfile = ceiling(bessel_xmaxfile)

    ext_start_ix = max(1, old_num_xx - JUNCTION_N)
    n_ext = num_xx - ext_start_ix + 1

! Reallocate bessel_horner, keeping all old intervals initially intact.
    block
        real(bessel_kind), allocatable :: old_horner(:, :, :)

        call move_alloc(bessel_horner, old_horner)

        allocate(bessel_horner(1:max_ix, 1:4, 1:num_xx - 1))

        bessel_horner(1:max_ix, :, 1:old_num_xx - 1) = &
            old_horner(1:max_ix, :, 1:old_num_xx - 1)
    end block

!$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do j = 1, max_ix
        block
            real(dl), allocatable :: ext_x(:), ext_y(:), ext_y2(:)
            real(dl) :: h2over6, d_end
            integer :: i, store_ix, first_new_i, overwrite_start

            allocate(ext_x(n_ext), ext_y(n_ext), ext_y2(n_ext))

            do concurrent (i=1:n_ext)
                ext_x(i) = BessRanges%points(ext_start_ix + i - 1)
            end do

            do concurrent (i=1:n_ext)
                call BJL(file_l%l(j), ext_x(i), ext_y(i))
            end do

            call BJL_deriv(file_l%l(j), ext_x(n_ext), ext_y(n_ext), d_end)
            call spline(ext_x, ext_y, n_ext, SPLINE_DANGLE, d_end, ext_y2)

            ! Local index of the first strictly new interval.  Its global interval
            ! index is old_num_xx.
            first_new_i = old_num_xx - ext_start_ix + 1

            ! Move the stitch into the overlap, away from the old endpoint where
            ! the previous spline had a boundary condition.  This does not make the
            ! combined table exactly the same as a full re-spline, but it removes
            ! the large artificial kink at old_num_xx.
            overwrite_start = max(1, first_new_i - max(1, JUNCTION_N/2))

            do concurrent (i=overwrite_start:n_ext - 1)
                store_ix = ext_start_ix + i - 1

                h2over6 = (ext_x(i + 1) - ext_x(i))**2/6
                call spline_horner_coeffs(ext_y(i), ext_y(i + 1), ext_y2(i), ext_y2(i + 1), h2over6, &
                    bessel_horner(j, 1, store_ix), bessel_horner(j, 2, store_ix), &
                    bessel_horner(j, 3, store_ix), bessel_horner(j, 4, store_ix))
            end do
        end block
    end do
!$OMP END PARALLEL DO
    bessel_horner_version = bessel_horner_version + 1

    end subroutine ExtendBessels

    subroutine MakeBesselHornerByL
    ! Make (or keep, if bessel_horner is unchanged) the l-last copy bessel_horner_by_l of bessel_horner
    integer, parameter :: block_size = 64
    integer :: i, i_block, j

    if (.not. allocated(bessel_horner)) call MpiStop('MakeBesselHornerByL: bessel_horner not allocated')
    if (any(ubound(bessel_horner) < [max_ix, 4, num_xx - 1])) &
        call MpiStop('MakeBesselHornerByL: bessel_horner smaller than the current table')
    if (allocated(bessel_horner_by_l) .and. bessel_horner_by_l_version == bessel_horner_version) then
        if (all(ubound(bessel_horner_by_l) == [4, num_xx - 1, max_ix])) return
    end if
    if (allocated(bessel_horner_by_l)) deallocate(bessel_horner_by_l)
    allocate(bessel_horner_by_l(4, num_xx - 1, max_ix))
    ! Blocks of x intervals, so the cache lines read from bessel_horner are reused for all l
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(i, j)
    do i_block = 1, num_xx - 1, block_size
        do j = 1, max_ix
            do i = i_block, min(i_block + block_size - 1, num_xx - 1)
                bessel_horner_by_l(1, i, j) = bessel_horner(j, 1, i)
                bessel_horner_by_l(2, i, j) = bessel_horner(j, 2, i)
                bessel_horner_by_l(3, i, j) = bessel_horner(j, 3, i)
                bessel_horner_by_l(4, i, j) = bessel_horner(j, 4, i)
            end do
        end do
    end do
    !$OMP END PARALLEL DO
    bessel_horner_by_l_version = bessel_horner_version

    end subroutine MakeBesselHornerByL

    subroutine Bessels_Free
    ! Release the module-level bessel table so the next InitSpherBessels call
    ! regenerates it from scratch (used e.g. when freeing memory between runs).

    if (allocated(bessel_horner)) deallocate(bessel_horner)
    if (allocated(bessel_horner_by_l)) deallocate(bessel_horner_by_l)
    if (allocated(file_l%l)) deallocate(file_l%l)
    file_l%nl = 0

    call BessRanges%Free()

    end subroutine Bessels_Free

! Optimized spherical Bessel wrapper j_l(x): low l uses explicit closed forms,
! the moderate-l/x transition band uses a stable recurrence, and elsewhere
! fast asymptotic approximations (ascending series, oscillatory expansion,
! uniform Airy, or Debye) are used - see the branch order below.
!
! accurate to peak-normalized fraction <7e-6 at L>=28 (worst at the
! Airy/Debye band edges), max ~9e-6 at BJL_RECURRENCE_MAX_L+1.

    elemental subroutine BJL(L, X, JL)
    ! Branch order:
    !   low l           : explicit formulas/small-x series
    !   very small x    : zero for l >= 7
    !   deep pre-peak   : exponentially small ascending expansion
    !   far x           : large-x oscillatory expansion
    !   transition band : recurrence only for moderate l where needed;
    !                     otherwise Airy shoulders, peak polynomial,
    !                     or side asymptotics
    implicit none
    integer, intent(in) :: L
    real(dl), intent(in) :: X
    real(dl), intent(out) :: JL

    real(dl), parameter :: LN2 = 0.6931471805599453094_dl
    real(dl), parameter :: ONEMLN2 = 0.30685281944005469058277_dl
    real(dl), parameter :: PID2 = 1.5707963267948966192313217_dl
    real(dl), parameter :: ROOTPI12 = 21.269446210866192327578_dl
    real(dl), parameter :: GAMMA1 = 2.6789385347077476336556_dl
    real(dl), parameter :: GAMMA2 = 1.3541179394264004169452_dl

    real(dl) :: AX, AX2, NU, NU2, BETA, BETA2, COSB
    real(dl) :: SX, SX2, COTB, COT3B, COT6B, SECB, SEC2B
    real(dl) :: EXPTERM, L3, ETA, ETA_AIRY_LOW, ETA_AIRY_HIGH

    ! Gates below are in eta = (x - nu)/nu^(1/3) units (so tau ~ -1.26*eta
    ! in the Airy band, nearly independent of l).
    ! Note: bjl_uniform_airy_fast uses a polynomial turning-point mapping fitted
    ! for the shoulder bands below; widening BJL_AIRY_ETA_LOW/HIGH beyond
    ! [-2.4, 3.85] (or the u caps beyond [-0.26, 0.42]) requires refitting its
    ! zeta/u and correction coefficients.
    real(dl), parameter :: BJL_recurrence_ETA_LOW = -5.0_dl
    real(dl), parameter :: BJL_recurrence_ETA_HIGH = 5.6_dl
    real(dl), parameter :: BJL_AIRY_ETA_LOW = -2.4_dl
    real(dl), parameter :: BJL_PEAK_ETA_LOW = -0.65_dl
    real(dl), parameter :: BJL_PEAK_ETA_HIGH = 0.65_dl
    real(dl), parameter :: BJL_AIRY_ETA_HIGH = 3.85_dl
    ! Caps on u = x/nu - 1 so the Airy-branch zeta/u polynomial fit stays in
    ! range; they only bind for l <= 28 where the eta limits would exceed them.
    real(dl), parameter :: BJL_AIRY_U_LOW = 0.26_dl
    real(dl), parameter :: BJL_AIRY_U_HIGH = 0.42_dl
    if (L < 0) then
        error stop 'Can not evaluate Spherical Bessel Function with index l<0'
    end if

    AX = abs(X)
    AX2 = AX**2

    ! Low orders: explicit formulae, with small-x series to avoid cancellation.
    if (L < 7) then
        select case (L)
        case (0)
            if (AX < 1.0e-1_dl) then
                JL = 1.0_dl - AX2/6.0_dl*(1.0_dl - AX2/20.0_dl)
            else
                JL = sin(AX)/AX
            end if
        case (1)
            if (AX < 2.0e-1_dl) then
                JL = AX/3.0_dl*(1.0_dl - AX2/10.0_dl*(1.0_dl - AX2/28.0_dl))
            else
                JL = (sin(AX)/AX - cos(AX))/AX
            end if
        case (2)
            if (AX < 3.0e-1_dl) then
                JL = AX2/15.0_dl*(1.0_dl - AX2/14.0_dl*(1.0_dl - AX2/36.0_dl))
            else
                JL = (-3.0_dl*cos(AX)/AX - sin(AX)*(1.0_dl - 3.0_dl/AX2))/AX
            end if
        case (3)
            if (AX < 4.0e-1_dl) then
                JL = AX*AX2/105.0_dl*(1.0_dl - AX2/18.0_dl*(1.0_dl - AX2/44.0_dl))
            else
                JL = (cos(AX)*(1.0_dl - 15.0_dl/AX2) - sin(AX)*(6.0_dl - 15.0_dl/AX2)/AX)/AX
            end if
        case (4)
            if (AX < 6.0e-1_dl) then
                JL = AX2**2/945.0_dl*(1.0_dl - AX2/22.0_dl*(1.0_dl - AX2/52.0_dl))
            else
                JL = (sin(AX)*(1.0_dl - (45.0_dl - 105.0_dl/AX2)/AX2) &
                    + cos(AX)*(10.0_dl - 105.0_dl/AX2)/AX)/AX
            end if
        case (5)
            if (AX < 1.0_dl) then
                JL = AX2**2*AX/10395.0_dl*(1.0_dl - AX2/26.0_dl*(1.0_dl - AX2/60.0_dl))
            else
                JL = (sin(AX)*(15.0_dl - (420.0_dl - 945.0_dl/AX2)/AX2)/AX &
                    - cos(AX)*(1.0_dl - (105.0_dl - 945.0_dl/AX2)/AX2))/AX
            end if
        case default
            if (AX < 1.0_dl) then
                JL = AX2**3/135135.0_dl*(1.0_dl - AX2/30.0_dl*(1.0_dl - AX2/68.0_dl))
            else
                JL = (sin(AX)*(-1.0_dl + (210.0_dl - (4725.0_dl - 10395.0_dl/AX2)/AX2)/AX2) &
                    + cos(AX)*(-21.0_dl + (1260.0_dl - 10395.0_dl/AX2)/AX2)/AX)/AX
            end if
        end select

        if (X < 0.0_dl .and. mod(L, 2) /= 0) JL = -JL
        return
    end if

    NU = real(L, dl) + 0.5_dl
    NU2 = NU**2

    if (AX < 1.0e-40_dl) then
        ! Very small x: j_l(x) is negligible here for l >= 7.
        JL = 0.0_dl
    else if ((AX2/real(L, dl)) < 5.0e-1_dl) then
        ! Deep pre-peak: exponentially small ascending expansion.
        JL = exp(real(L, dl)*log(AX/NU) - LN2 + NU*ONEMLN2 &
            - (1.0_dl - (1.0_dl - 3.5_dl/NU2)/NU2/30.0_dl)/12.0_dl/NU) &
            /NU*(1.0_dl - AX2/(4.0_dl*NU + 4.0_dl)*(1.0_dl - AX2/(8.0_dl*NU + 16.0_dl) &
            *(1.0_dl - AX2/(12.0_dl*NU + 36.0_dl))))
    else if ((real(L, dl)**2/AX) < 1.2_dl) then
        ! Far past the peak: oscillatory large-x expansion.
        JL = BJL_far_x(L, AX)
    else if (AX > 1.5_dl*NU .and. (L > BJL_recurrence_MAX_L .or. AX > 2.5_dl*NU)) then
        ! Well past the turning point every classification below lands in the
        ! post-peak Debye branch, so skip the slow nu**0.325 eta normalization.
        ! For l >= 26, ax > 1.5*nu gives u = ax/nu - 1 > 0.42, past the Airy
        ! gate; for 7 <= l <= 25, ax > 2.5*nu gives eta > 5.6, past the
        ! recurrence band.
        call BJL_postpeak_debye(NU, AX, JL)
    else
        ! Turning-point neighbourhood: classify by normalized distance from peak.
        L3 = NU**(1.0_dl/3.0_dl)
        ETA = (AX - NU)/L3

        ! Moderate orders only need recurrence in the broad transition band.
        ! Deep pre-peak and far-x cases have already returned via cheaper branches.
        if (L <= BJL_recurrence_MAX_L .and. &
            ETA >= BJL_recurrence_ETA_LOW .and. ETA <= BJL_recurrence_ETA_HIGH) then
            call BJL_recurrence(L, X, JL)
            return
        end if

        ETA_AIRY_LOW = max(BJL_AIRY_ETA_LOW, -BJL_AIRY_U_LOW*NU/L3)
        ETA_AIRY_HIGH = min(BJL_AIRY_ETA_HIGH, BJL_AIRY_U_HIGH*NU/L3)

        if ((ETA >= ETA_AIRY_LOW .and. ETA < BJL_PEAK_ETA_LOW) .or. &
            (ETA > BJL_PEAK_ETA_HIGH .and. ETA <= ETA_AIRY_HIGH)) then
            ! Shoulder bands: corrected uniform Airy approximation.
            call BJL_uniform_airy_fast(L, X, L3*L3, JL)
            return
        else if (ETA < ETA_AIRY_LOW) then
            ! Below the peak but outside the exponentially tiny region.
            COSB = NU/AX
            SX = sqrt(NU2 - AX2)
            COTB = NU/SX
            SECB = AX/NU
            BETA = log(COSB + SX/AX)
            COT3B = COTB**3
            COT6B = COT3B**2
            SEC2B = SECB**2
            EXPTERM = ((2.0_dl + 3.0_dl*SEC2B)*COT3B/24.0_dl &
                - ((4.0_dl + SEC2B)*SEC2B*COT6B/16.0_dl &
                + ((16.0_dl - (1512.0_dl + (3654.0_dl + 375.0_dl*SEC2B)*SEC2B)*SEC2B)*COT3B/5760.0_dl &
                + (32.0_dl + (288.0_dl + (232.0_dl + 13.0_dl*SEC2B)*SEC2B)*SEC2B)*SEC2B*COT6B/128.0_dl/NU) &
                *COT6B/NU)/NU)/NU
            JL = sqrt(COTB*COSB)/(2.0_dl*NU)*exp(-NU*BETA + NU/COTB - EXPTERM)
        else if (ETA > ETA_AIRY_HIGH) then
            ! Above the peak: oscillatory post-peak asymptotic form.
            call BJL_postpeak_debye(NU, AX, JL)
        else
            ! Very close to the peak: polynomial transition expansion.
            BETA = AX - NU
            BETA2 = BETA**2
            SX = 6.0_dl/AX
            SX2 = SX**2
            SECB = SX**(1.0_dl/3.0_dl)
            SEC2B = SECB**2
            JL = (GAMMA1*SECB + BETA*GAMMA2*SEC2B &
                - (BETA2/18.0_dl - 1.0_dl/45.0_dl)*BETA*SX*SECB*GAMMA1 &
                - ((BETA2 - 1.0_dl)*BETA2/36.0_dl + 1.0_dl/420.0_dl)*SX*SEC2B*GAMMA2 &
                + (((BETA2/1620.0_dl - 7.0_dl/3240.0_dl)*BETA2 + 1.0_dl/648.0_dl)*BETA2 &
                - 1.0_dl/8100.0_dl)*SX2*SECB*GAMMA1 &
                + (((BETA2/4536.0_dl - 1.0_dl/810.0_dl)*BETA2 + 19.0_dl/11340.0_dl)*BETA2 &
                - 13.0_dl/28350.0_dl)*BETA*SX2*SEC2B*GAMMA2 &
                - ((((BETA2/349920.0_dl - 1.0_dl/29160.0_dl)*BETA2 + 71.0_dl/583200.0_dl)*BETA2 &
                - 121.0_dl/874800.0_dl)*BETA2 + 7939.0_dl/224532000.0_dl)*BETA*SX2*SX*SECB*GAMMA1) &
                *sqrt(SX)/ROOTPI12
        end if
    end if

    if (X < 0.0_dl .and. mod(L, 2) /= 0) JL = -JL

    end subroutine BJL

    elemental integer function BJL_branch(L, X) result(branch)
    ! The branch of BJL used for j_L(X): BJL_BRANCH_FAR_X (BJL_far_x), BJL_BRANCH_DEBYE (BJL_postpeak_debye
    ! well past the turning point) or BJL_BRANCH_OTHER. Must use the same tests as BJL.
    integer, intent(in) :: L
    real(dl), intent(in) :: X
    real(dl) :: NU

    branch = BJL_BRANCH_OTHER
    NU = real(L, dl) + 0.5_dl
    if (L < 7 .or. X < 1.0e-40_dl) return
    if ((X**2/real(L, dl)) < 5.0e-1_dl) return
    if ((real(L, dl)**2/X) < 1.2_dl) then
        branch = BJL_BRANCH_FAR_X
    else if (X > 1.5_dl*NU .and. (L > BJL_recurrence_MAX_L .or. X > 2.5_dl*NU)) then
        branch = BJL_BRANCH_DEBYE
    end if

    end function BJL_branch

    subroutine BJL_block(L, n, X, JL)
    ! JL(i) = j_L(X(i)) as BJL(L, X(i), JL(i)) for i = 1..n, the same to rounding. Runs of points using
    ! the far-x or post-peak Debye forms are evaluated in loops without branches, which the compiler can
    ! vectorize (including the vector cos/sin of libmvec where available).
    integer, intent(in) :: L, n
    real(dl), intent(in) :: X(n)
    real(dl), intent(out) :: JL(n)
    integer :: i, j, k, branch

    i = 1
    do while (i <= n)
        branch = BJL_branch(L, X(i))
        j = i
        do while (j < n)
            if (BJL_branch(L, X(j + 1)) /= branch) exit
            j = j + 1
        end do
        select case (branch)
        case (BJL_BRANCH_FAR_X)
            do k = i, j
                JL(k) = BJL_far_x(L, X(k))
            end do
        case (BJL_BRANCH_DEBYE)
            call BJL_postpeak_debye_osc(real(L, dl) + 0.5_dl, j - i + 1, X(i:j), JL(i:j))
        case default
            do k = i, j
                call BJL(L, X(k), JL(k))
            end do
        end select
        i = j + 1
    end do

    end subroutine BJL_block

    elemental real(dl) function BJL_far_x(L, AX) result(JL)
    ! Oscillatory large-x expansion of j_L(AX), used by BJL far past the peak (L**2/AX < 1.2).
    ! At the q = l^2/x = 1.2 gate the truncation error is < ~6e-6 of peak
    ! for l <= 15, < 3e-6 for l >= 25, falling rapidly with l and with x.
    integer, intent(in) :: L
    real(dl), intent(in) :: AX
    real(dl), parameter :: PID2 = 1.5707963267948966192313217_dl
    real(dl) :: NU2, AX2, BETA

    NU2 = (real(L, dl) + 0.5_dl)**2
    AX2 = AX**2
    BETA = AX - PID2*real(L + 1, dl)
    JL = (cos(BETA)*(1.0_dl - (NU2 - 0.25_dl)*(NU2 - 2.25_dl)/8.0_dl/AX2 &
        *(1.0_dl - (NU2 - 6.25_dl)*(NU2 - 12.25_dl)/48.0_dl/AX2)) &
        - sin(BETA)*(NU2 - 0.25_dl)/2.0_dl/AX &
        *(1.0_dl - (NU2 - 2.25_dl)*(NU2 - 6.25_dl)/24.0_dl/AX2 &
        *(1.0_dl - (NU2 - 12.25_dl)*(NU2 - 20.25_dl)/80.0_dl/AX2)))/AX

    end function BJL_far_x

    elemental subroutine BJL_postpeak_debye(nu, ax, jl)
    ! Oscillatory Debye asymptotic above the turning point, valid above the
    ! Airy band (u = ax/nu - 1 > 0.42, or eta above the gates in BJL).
    ! Standard two-correction form (first phase correction only in the
    ! far tail), with
    !   sqrt(cotb*cosb)/nu = 1/sqrt(sx*ax),  nu/cotb = sx,
    ! exp(-expterm) expanded to second order (expterm < ~1e-3 over the
    ! accepted domain, so the expansion error is < ~1e-9), and
    ! nu*acos(cosb) = nu*(pi/2 - asin(cosb)) evaluated via a polynomial fit
    ! of asin(c)/c in c^2 on [0, 0.4975] (max |asin error| 3.7e-11) when in
    ! range, i.e. for ax > ~1.42*nu (BJL_postpeak_debye_osc); acos is only
    ! called close to the turning point.
    implicit none
    real(dl), intent(in) :: nu, ax
    real(dl), intent(out) :: jl
    real(dl) :: sx, cb, jl_n(1)

    cb = nu/ax
    if (cb*cb < 0.4975_dl) then
        call BJL_postpeak_debye_osc(nu, 1, [ax], jl_n)
        jl = jl_n(1)
    else
        sx = sqrt(ax*ax - nu*nu)
        jl = debye_corrected(nu, ax, sx, sx - nu*acos(cb), .false.)
    end if

    end subroutine BJL_postpeak_debye

    pure subroutine BJL_postpeak_debye_osc(nu, n, ax, jl)
    ! jl(i) from BJL_postpeak_debye(nu, ax(i), jl(i)) for (nu/ax(i))**2 < 0.4975, in a loop without branches
    real(dl), intent(in) :: nu
    integer, intent(in) :: n
    real(dl), intent(in) :: ax(n)
    real(dl), intent(out) :: jl(n)
    real(dl), parameter :: pid2 = 1.5707963267948966192313217_dl
    real(dl), parameter :: a(0:10) = [ &
        +1.00000000003854628e+00_dl, +1.66666648374737825e-01_dl, &
        +7.50014285476487963e-02_dl, +4.45995913792991625e-02_dl, &
        +3.10488804563286078e-02_dl, +1.64373788064744349e-02_dl, &
        +4.97790102349004449e-02_dl, -9.71772607183009063e-02_dl, &
        +2.46755256321489758e-01_dl, -2.76229262323224423e-01_dl, &
        +1.68861570948557360e-01_dl]
    real(dl) :: sx, cb, s, p, p_tail
    integer :: i
    logical :: far_tail

    do i = 1, n
        sx = sqrt(ax(i)*ax(i) - nu*nu)
        cb = nu/ax(i)
        s = cb*cb
        far_tail = nu > real(BJL_recurrence_MAX_L, dl) + 0.5_dl .and. ax(i) >= 3.0_dl*nu

        ! In the far post-peak tail (see debye_corrected) cb = nu/ax <= 1/3, so a
        ! short asin(cb)/cb series is accurate enough.
        p_tail = 1.0_dl + s*(1.0_dl/6.0_dl + s*(3.0_dl/40.0_dl + s*(5.0_dl/112.0_dl &
            + s*(35.0_dl/1152.0_dl + s*(63.0_dl/2816.0_dl + s*(231.0_dl/13312.0_dl))))))
        p = (((((((((a(10)*s + a(9))*s + a(8))*s + a(7))*s + a(6))*s + a(5))*s + a(4))*s + a(3))*s + a(2))*s &
            + a(1))*s + a(0)
        p = merge(p_tail, p, far_tail)
        jl(i) = debye_corrected(nu, ax(i), sx, sx + nu*(cb*p - pid2), far_tail)
    end do

    end subroutine BJL_postpeak_debye_osc

    elemental real(dl) function debye_corrected(nu, ax, sx, trigarg0, far_tail) result(jl)
    ! Post-peak Debye j_l from the leading phase trigarg0 = sx - nu*acos(nu/ax), sx = sqrt(ax**2 - nu**2).
    ! In the far post-peak tail (far_tail: L >= 26 and ax >= 3*nu) the first phase correction dominates
    ! the remaining Debye terms, which are dropped (error below 5e-6 peak-normalized, improving rapidly
    ! with ax/nu).
    real(dl), intent(in) :: nu, ax, sx, trigarg0
    logical, intent(in) :: far_tail
    real(dl), parameter :: pid4 = 0.78539816339744830961566084582_dl
    real(dl) :: trigarg, expterm, h, h2, w, cotb

    ! Express the Debye corrections using h=1/sx and w=(nu/sx)**2,
    ! eliminating reciprocal secant factors and repeated divisions.
    h = 1.0_dl/sx
    cotb = nu*h
    w = cotb*cotb
    trigarg = trigarg0 - pid4 - h*(3.0_dl + 5.0_dl*w)/24.0_dl

    h2 = h*h
    expterm = h2*(1.0_dl + w)*((1.0_dl + 5.0_dl*w)/16.0_dl &
        - h2*(13.0_dl + w*(271.0_dl + w*(791.0_dl + 565.0_dl*w)))/128.0_dl)
    trigarg = merge(trigarg, trigarg + h*h2*(375.0_dl + w*(4779.0_dl + w*(9945.0_dl + 5525.0_dl*w)))/5760.0_dl, &
        far_tail)
    jl = merge(1.0_dl, 1.0_dl - expterm*(1.0_dl - 0.5_dl*expterm), far_tail)*cos(trigarg)/sqrt(sx*ax)

    end function debye_corrected

    elemental subroutine BJL_uniform_airy_fast(l, x, nu23, jl)
    ! Two-term corrected Olver uniform Airy approximation:
    !
    !   j_l(x) ~= pref * [ Ai(tau)
    !       + eps  * (P1(tau) Ai(tau) + Q1(tau) Ai'(tau))
    !       + eps^2* (P2(tau) Ai(tau) + Q2(tau) Ai'(tau)) ]
    !
    ! nu23 must be (l + 0.5)**(2/3) (passed in to avoid a second power;
    ! the caller already has nu**(1/3)).
    !
    ! Intended domain: the BJL shoulder bands, eta = (x-nu)/nu^(1/3) in
    ! [-2.4,-0.65) U (0.65,3.85] (capped so u = x/nu - 1 is in [-0.26, 0.42])
    ! with l >= 26, i.e. tau = nu^(2/3) zeta in roughly [-4.85, 3.3].
    !
    ! The Olver mapping is evaluated through a single polynomial
    !   P(u) = zeta/u  (analytic through the turning point),
    ! with ratio = 4 zeta/(1-z^2) = -4 P(u)/(2+u), fitted on
    ! u in [-0.26, 0.42] with max |delta zeta| ~ 2e-10. This reproduces the
    ! exact log/acos mapping to ~9e-10 peak-normalized over the gate domain
    ! and is ~1.7x faster. Calls outside the fitted u range are inaccurate;
    ! widen the fit if the eta/u gates in BJL change.
    !
    ! The P1..Q2 corrections are a single weighted least-squares fit of
    ! exact j_l residuals over the gate domain for l >= 26 (so they are
    ! effective coefficients absorbing mapping and higher-order truncation
    ! effects, not the analytic Olver functions); the fit is accurate to
    ! ~3.5e-6 peak-normalized at l = 26, improving towards high l, on top
    ! of the ~1e-6 airy_fast floor (see below).

    use constants, only: const_pi
    implicit none
    integer, intent(in) :: l
    real(dl), intent(in) :: x, nu23
    real(dl), intent(out) :: jl

    real(dl) :: ax, nu, zeta, tau, eps, pref, ratio
    real(dl) :: u, pu
    real(dl) :: ai, aip
    real(dl) :: p1, q1, p2, q2
    integer :: k

    ! P(u) = zeta/u monomial fit on u in [-0.26, 0.42], max fit error 6.6e-10.
    real(dl), parameter :: pc(0:10) = [ &
        -1.25992104996821208e+00_dl, +3.77976310917083169e-01_dl, &
        -2.30385514085488935e-01_dl, +1.65910344421374395e-01_dl, &
        -1.29319657869220062e-01_dl, +1.05647827110811374e-01_dl, &
        -8.89230826554308490e-02_dl, +7.73642310050780407e-02_dl, &
        -7.19131136272972149e-02_dl, +6.33363780675322147e-02_dl, &
        -3.21834319307111594e-02_dl]

    real(dl), parameter :: c(24) = [ &
        -3.68007293378092709e-02_dl, +1.52097125394687113e-02_dl, &
        +9.45343855707463099e-02_dl, +5.29457464968014282e-02_dl, &
        +1.01673865085949999e-02_dl, +6.32096478967918564e-04_dl, &
        -5.02972020102563366e-02_dl, +5.78573966116145630e-02_dl, &
        +7.95031046204105196e-02_dl, +2.60219848032685157e-02_dl, &
        +3.01851478297665045e-03_dl, +9.36429652248560787e-05_dl, &
        -4.78203638758779526e-01_dl, -8.70173349815381719e-02_dl, &
        +7.22863184145759674e-01_dl, +4.11559433361555371e-01_dl, &
        +7.15565959786843286e-02_dl, +3.57357294204752518e-03_dl, &
        -6.38867125689511428e-01_dl, +3.58715633433204339e-01_dl, &
        +6.31913102077036770e-01_dl, +1.96335539191201919e-01_dl, &
        +1.90209925594464375e-02_dl, +2.98832052141368223e-04_dl]

    ax = abs(x)

    if (ax == 0.0_dl) then
        if (l == 0) then
            jl = 1.0_dl
        else
            jl = 0.0_dl
        end if
        return
    end if

    nu = real(l, dl) + 0.5_dl
    u = ax/nu - 1.0_dl

    pu = pc(10)
    do k = 9, 0, -1
        pu = pu*u + pc(k)
    end do
    zeta = u*pu
    ratio = -4.0_dl*pu/(2.0_dl + u)

    eps = 1.0_dl/nu23
    tau = nu23*zeta

    call airy_fast(tau, ai, aip)

    pref = sqrt(const_pi/(2.0_dl*ax*nu23)*sqrt(ratio))

    ! Horner evaluation of correction polynomials.
    p1 = c(6)
    q1 = c(12)
    p2 = c(18)
    q2 = c(24)

    do k = 4, 0, -1
        p1 = p1*tau + c(1 + k)
        q1 = q1*tau + c(7 + k)
        p2 = p2*tau + c(13 + k)
        q2 = q2*tau + c(19 + k)
    end do

    jl = pref*(ai*(1.0_dl + eps*(p1 + eps*p2)) + aip*eps*(q1 + eps*q2))

    if (x < 0.0_dl .and. mod(l, 2) /= 0) jl = -jl

    end subroutine BJL_uniform_airy_fast

    elemental subroutine BJL_recurrence(L, X, JL)
    ! Stable recurrence evaluation of j_l(x), used by BJL in the moderate-l
    ! transition band where the asymptotic expansions are not yet accurate.
    !   ax > l : direct upward three-term recurrence from j_0, j_1 (stable here).
    !   ax <= l: Miller's algorithm - downward recurrence from an order well
    !            above l, rescaling to avoid overflow, then normalized against
    !            the accurately-known j_0 or j_1 (upward recurrence would be
    !            unstable in this regime).
    implicit none

    integer, intent(in) :: L
    real(dl), intent(in) :: X
    real(dl), intent(out) :: JL

    integer :: n, Nstart, margin
    real(dl) :: ax, j0, j1, jm1, jcur, jp1, scale

    ! Scalars for Miller downward recurrence
    real(dl) :: w_np1, w_n, w_nm1, w0, w1, wL
    logical :: have_wL

    real(dl), parameter :: big = 1.0e200_dl
    real(dl), parameter :: small = 1.0e-200_dl

    if (L < 0) error stop 'Can not evaluate Spherical Bessel Function with index l<0'

    ax = abs(X)

    if (ax == 0.0e0_dl) then
        if (L == 0) then
            JL = 1.0e0_dl
        else
            JL = 0.0e0_dl
        end if
        return
    end if

    if (ax < 1.0e-4_dl) then
        j0 = 1.0e0_dl - ax**2/6.0e0_dl + ax**4/120.0e0_dl - ax**6/5040.0e0_dl
        j1 = ax/3.0e0_dl*(1.0e0_dl - ax**2/10.0e0_dl + ax**4/280.0e0_dl - ax**6/15120.0e0_dl)
    else
        j0 = sin(ax)/ax
        j1 = sin(ax)/ax**2 - cos(ax)/ax
    end if

    if (L == 0) then
        JL = j0

    else if (L == 1) then
        JL = j1

    else if (ax > real(L, dl)) then
        jm1 = j0
        jcur = j1

        do n = 1, L - 1
            jp1 = (real(2*n + 1, dl)/ax)*jcur - jm1
            jm1 = jcur
            jcur = jp1
        end do

        JL = jcur

    else
        margin = max(80, int(12.0e0_dl*sqrt(real(L + 1, dl))))
        Nstart = max(L + margin, int(ax) + margin)

        ! Miller downward recurrence:
        w_np1 = 0.0e0_dl
        w_n = 1.0e0_dl

        w0 = 0.0e0_dl
        w1 = 0.0e0_dl
        wL = 0.0e0_dl
        have_wL = .false.

        do n = Nstart, 1, -1
            w_nm1 = (real(2*n + 1, dl)/ax)*w_n - w_np1

            if (n - 1 == L) then
                wL = w_nm1
                have_wL = .true.
            end if

            if (abs(w_nm1) > big) then
                w_nm1 = w_nm1*small
                w_n = w_n*small
                w_np1 = w_np1*small

                if (have_wL) wL = wL*small
            end if

            if (n == 1) then
                w0 = w_nm1
                w1 = w_n
            end if

            w_np1 = w_n
            w_n = w_nm1
        end do

        if (abs(w0) > abs(w1)) then
            scale = j0/w0
        else
            scale = j1/w1
        end if

        JL = wL*scale
    end if

    if (X < 0.0e0_dl .and. mod(L, 2) /= 0) JL = -JL

    end subroutine BJL_recurrence

    end module FlatBessels


    subroutine BJL_external(L, X, JL)
    ! External-linkage wrapper around FlatBessels::bjl, for callers (e.g.
    ! results.f90) that declare it `external` rather than `use FlatBessels`,
    ! to avoid a circular module dependency.
    use FlatBessels
    use precision
    implicit none
    integer L
    real(dl) X, JL

    call BJL(L, X, JL)

    end subroutine BJL_external
