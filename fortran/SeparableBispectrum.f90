    ! First version AL October 2010

    ! Calculates primordial local non-Gaussianity and CMB lensing bispectra
    ! CMB lensing bispectra are calculated in the approximation in which the first-order
    ! result is used replacing the unlensed with the lensing power spectra
    ! This is non-perturbatively correct to about 1%
    ! Note the lensing bispectrum only includes the linear potentials, no Rees-Sciama or SZ
    ! See Lewis, Challinor & Hanson 2010 for details

    ! Note that the primordial bispectra are unlensed (see arXiv: 0905.4732)

    ! Fisher results are with and without the cosmic variance from low L_1

    ! The calculation is done for one l1 at a time (a "shell" of all l1 <= l2 <= l3), so only the results that are
    ! asked for need to be stored. For given l1 and l2, l3 has step 2 (fixed parity of l1 + l2 + l3), starting from l2
    ! or l2 + 1.

    module Bispectrum
    use results
    use InitialPower
    use SpherBessels
    use constants
    use MathUtils, only: GetThreeJs
    use RangeUtils
    use MiscUtils
    use StringUtils
    use MpiUtils
    implicit none

    integer, parameter :: max_bispectrum_deltas = 5, max_bispectrum_fields = 3, max_bispectra = 2

    type TBispectrumParams
        logical :: do_lensing_bispectrum = .true.
        logical :: do_primordial_bispectrum = .false.
        integer :: nfields = 2
        integer :: Slice_Base_L = 0
        integer :: ndelta = 0
        integer :: deltas(max_bispectrum_deltas) = 0
        logical :: do_parity_odd = .false.
        logical :: DoFisher = .false.
        logical :: export_alpha_beta = .false.
        real(dl) :: FisherNoise = 0
        real(dl) :: FisherNoisePol = 0
        real(dl) :: FisherNoiseFwhmArcmin = 7
        character(len=Ini_max_string_len) :: FullOutputFile = ''
        logical :: SparseFullOutput = .false.
        logical :: write_slices = .true.
    end type

    type TBispectrumResult
        integer nbispectra, nfields, lmax
        logical has_fisher, has_optimal_fisher, has_lensing_variance
        real(dl) Fisher(max_bispectra, max_bispectra)
        real(dl) OptimalFisher(max_bispectra, max_bispectra)
        real(dl) Sigma(max_bispectra)
        real(dl) OptimalSigma(max_bispectra)
        real(dl) LensingFisherWithVariance
    end type

    ! Functions of l and comoving distance r that primordial bispectra are made from, for each field:
    ! (2/pi) int k^2 dk j_l(kr) Delta_l(k) [1, P], where P is the (dimensionful) power spectrum
    integer, parameter :: radial_alpha = 1, radial_beta = 2
    integer, parameter :: num_radial = 2

    integer, parameter :: num_unrolled = 8 ! number of rows added at once in AddRows

    type TRadialFunctions
        integer :: nr = 0
        real(dl), allocatable :: r(:), weight(:) ! integral over r^2 dr is sum over weight
        integer, allocatable :: lmax_r(:) ! functions are negligible for products with l2, l3 above this
        ! f(i, function, r index, field, parity) for l = 2*i + parity, so that l3 values are contiguous
        real(dl), allocatable :: f(:, :, :, :, :)
    end type TRadialFunctions

    type TBispectrumCalc
        integer :: nfields, lmin, lmax
        integer :: nbispectra
        integer :: fnl_ix, lens_ix ! index of each type of bispectrum, or zero if not calculated
        character(len=26) :: names(max_bispectra)
        ! C^{phi phi}, C^{T phi}, C^{E phi} and CMB spectra
        real(dl), allocatable :: CPhi(:, :), CForLensing(:, :, :)
        real(dl), allocatable :: ll(:), sqrt_ll(:), sqrt_ll2(:) ! l(l+1), its square root, and sqrt((l+2)(l-1))
        type(TRadialFunctions) :: Radial
    end type TBispectrumCalc

    type TBispectrumFisher
        real(dl), allocatable :: InvC(:, :, :)
        real(dl), allocatable :: threej_A(:) ! for squares of 3j symbols with zero m
        ! Without factor of InvC(field1, f1, l1): l1 sample, type, type2, field1, f1 (field1 for type2)
        real(dl), allocatable :: contribs(:, :, :, :, :)
    end type TBispectrumFisher

    real(dl), parameter :: InternalScale = 1d10

    ! assume C^{T\psi} zero above this for CMB lensing; also neglect lensing contributions to variance
    integer, parameter :: lmax_lensing_corrT = 300
    integer, parameter :: lmax_lensing_corrE = 40 ! assume C^{E\psi} zero above this for CMB lensing
    ! Full bispectrum output has every l up to this
    integer, parameter :: lmax_dense_output = 60

    integer, parameter :: parities(3) = [1, 1, -1] ! T, E, B

    contains

    subroutine Bispectrum_InitResult(Result)
    type(TBispectrumResult) :: Result

    Result%nbispectra = 0
    Result%nfields = 0
    Result%lmax = 0
    Result%has_fisher = .false.
    Result%has_optimal_fisher = .false.
    Result%has_lensing_variance = .false.
    Result%Fisher = 0
    Result%OptimalFisher = 0
    Result%Sigma = 0
    Result%OptimalSigma = 0
    Result%LensingFisherWithVariance = 0

    end subroutine Bispectrum_InitResult

    pure integer function FirstL3(l1, l2, odd)
    ! Smallest l3 >= l2 with l1 + l2 + l3 even (or odd)
    integer, intent(in) :: l1, l2
    logical, intent(in) :: odd

    FirstL3 = l2 + mod(l1 + merge(1, 0, odd), 2)

    end function FirstL3

    pure integer function CountL3(l1, l2, lmax, odd)
    ! Number of l3 values, FirstL3, FirstL3 + 2, ... <= min(lmax, l1 + l2)
    integer, intent(in) :: l1, l2, lmax
    logical, intent(in) :: odd

    CountL3 = max(0, (min(lmax, l1 + l2) - FirstL3(l1, l2, odd))/2 + 1)
    if (FirstL3(l1, l2, odd) > min(lmax, l1 + l2)) CountL3 = 0

    end function CountL3

    pure integer function ShellSize(this, l1, odd)
    ! Number of l2, l3 for given l1, in order of l2 and then l3
    class(TBispectrumCalc), intent(in) :: this
    integer, intent(in) :: l1
    logical, intent(in) :: odd
    integer l2

    ShellSize = 0
    do l2 = max(this%lmin, l1), this%lmax
        ShellSize = ShellSize + CountL3(l1, l2, this%lmax, odd)
    end do

    end function ShellSize

    subroutine InitLensingSpectra(this, State)
    class(TBispectrumCalc) :: this
    class(CAMBdata) :: State
    integer l
    real(dl) fac

    associate(lmin => this%lmin, lmax => this%lmax)
        allocate(this%CPhi(3, lmin:lmax), source=0._dl)
        allocate(this%CForLensing(lmin:lmax, 2, 2))
        allocate(this%ll(lmin:lmax), this%sqrt_ll(lmin:lmax), this%sqrt_ll2(lmin:lmax))
        do l = lmin, lmax
            this%CPhi(1, l) = State%CLdata%Cl_scalar(l, C_Phi)/real(l, dl)**4*InternalScale
            ! set correlations to zero where very small to avoid numerical issues
            if (l <= lmax_lensing_corrT) &
                this%CPhi(2, l) = State%CLdata%Cl_scalar(l, C_PhiTemp)/real(l, dl)**3*InternalScale
            if (l <= lmax_lensing_corrE) &
                this%CPhi(3, l) = State%CLdata%Cl_scalar(l, C_PhiE)/real(l, dl)**3*InternalScale
            fac = InternalScale*const_twopi/(l*(l + 1._dl))
            this%CForLensing(l, 1, 1) = State%CLdata%Cl_lensed(l, CT_Temp)*fac
            this%CForLensing(l, 1, 2) = State%CLdata%Cl_lensed(l, CT_Cross)*fac
            this%CForLensing(l, 2, 1) = this%CForLensing(l, 1, 2)
            this%CForLensing(l, 2, 2) = State%CLdata%Cl_lensed(l, CT_E)*fac
            this%ll(l) = l*(l + 1._dl)
            this%sqrt_ll(l) = sqrt(this%ll(l))
            this%sqrt_ll2(l) = sqrt((l + 2._dl)*(l - 1._dl))
        end do
    end associate

    end subroutine InitLensingSpectra

    subroutine GetLensingShell(this, l1, b, kernel)
    ! Lensing reduced bispectra b(:, field3, field2, field1) for given l1.
    ! kernel is what multiplies CPhi(1 + field1, l1), giving the bispectrum if l1 is much smaller than l2 and l3
    class(TBispectrumCalc), intent(in) :: this
    integer, intent(in) :: l1
    real(dl), intent(out) :: b(:, :, :, :)
    real(dl), intent(out), optional :: kernel(:, :, :)
    ! Half the ratio of 3j symbols with spin -2 and 2 for pairs of l (1 = l1, etc), and zero for the other l, to the
    ! symbol with zero m, for each field
    real(dl), dimension(this%lmax/2 + 1, 2) :: g12, g13, g23
    real(dl), dimension(this%lmax/2 + 1) :: w1, w2, w3
    integer l2, l3, i, n, ix, first, field1, field2, field3

    g12(:, 1) = 0.5_dl
    g13(:, 1) = 0.5_dl
    g23(:, 1) = 0.5_dl
    ix = 0
    associate(ll => this%ll, CPhi => this%CPhi, C => this%CForLensing)
        do l2 = max(this%lmin, l1), this%lmax
            n = CountL3(l1, l2, this%lmax, .false.)
            first = FirstL3(l1, l2, .false.) - 2
            do i = 1, n
                l3 = first + 2*i
                w1(i) = -ll(l1) + ll(l2) + ll(l3)
                w2(i) = -ll(l2) + ll(l3) + ll(l1)
                w3(i) = -ll(l3) + ll(l1) + ll(l2)
            end do
            if (this%nfields > 1) then
                do i = 1, n
                    l3 = first + 2*i
                    g12(i, 2) = HalfSpinRatio(-w3(i), l1, l2)
                    g13(i, 2) = HalfSpinRatio(-w2(i), l1, l3)
                    g23(i, 2) = HalfSpinRatio(-w1(i), l2, l3)
                end do
            end if
            do field1 = 1, this%nfields
                do field2 = 1, this%nfields
                    do field3 = 1, this%nfields
                        do i = 1, n
                            l3 = first + 2*i
                            b(ix + i, field3, field2, field1) = &
                                w1(i)*(g13(i, field1)*CPhi(1 + field2, l2)*C(l3, field1, field3) + &
                                g12(i, field1)*CPhi(1 + field3, l3)*C(l2, field1, field2)) + &
                                w2(i)*(g12(i, field2)*CPhi(1 + field3, l3)*C(l1, field2, field1) + &
                                g23(i, field2)*CPhi(1 + field1, l1)*C(l3, field2, field3)) + &
                                w3(i)*(g23(i, field3)*CPhi(1 + field1, l1)*C(l2, field3, field2) + &
                                g13(i, field3)*CPhi(1 + field2, l2)*C(l1, field3, field1))
                        end do
                    end do
                end do
            end do
            if (present(kernel)) then
                do field2 = 1, this%nfields
                    do field3 = 1, this%nfields
                        do i = 1, n
                            l3 = first + 2*i
                            kernel(ix + i, field3, field2) = w2(i)*g23(i, field2)*C(l3, field2, field3) + &
                                w3(i)*g23(i, field3)*C(l2, field3, field2)
                        end do
                    end do
                end do
            end if
            ix = ix + n
        end do
    end associate

    contains

    pure real(dl) function HalfSpinRatio(diff, la, lb)
    ! Half of (la lb lc; 2 -2 0)/(la lb lc; 0 0 0) for even la + lb + lc, with diff = lc(lc+1) - la(la+1) - lb(lb+1).
    ! From acting twice on zero-m symbols with J_a.J_b, which raises and lowers m_a and m_b
    real(dl), intent(in) :: diff
    integer, intent(in) :: la, lb
    real(dl) root

    root = this%sqrt_ll(la)*this%sqrt_ll(lb)
    HalfSpinRatio = ((diff + 2)*diff/(2*root) - root)/(2*this%sqrt_ll2(la)*this%sqrt_ll2(lb))

    end function HalfSpinRatio

    end subroutine GetLensingShell

    subroutine GetOddLensingShell(this, l1, b)
    ! Lensing bispectra b(:, field3, field2, field1) of T, E and B with one B and l1 + l2 + l3 odd, for given l1.
    ! These are not the reduced bispectra, and are without the factor of i. Since the 3j symbol for l1, l2, l3 is
    ! antisymmetric, they change sign if any two (l, field) are exchanged.
    class(TBispectrumCalc), intent(in) :: this
    integer, intent(in) :: l1
    real(dl), intent(out) :: b(:, :, :, :)
    real(dl) g(0:2*this%lmax + 1, 3) ! 3j symbols with spins at l1 and l3, at l2 and l3, and at l1 and l2
    real(dl) w1, w2, w3
    integer l2, l3, i, n, ix, field1, field2, field3

    b = 0
    ix = 0
    associate(ll => this%ll, CPhi => this%CPhi, C => this%CForLensing)
        do l2 = max(this%lmin, l1), this%lmax
            n = CountL3(l1, l2, this%lmax, .true.)
            call GetThreeJs(g(max(2, l2 - l1), 1), l1, l2, 2, 0)
            call GetThreeJs(g(max(2, l2 - l1), 2), l1, l2, 0, 2)
            call GetThreeJs(g(l2 - l1, 3), l1, l2, 2, -2)
            do i = 1, n
                l3 = FirstL3(l1, l2, .true.) + 2*(i - 1)
                g(l3, :) = g(l3, :)*0.5_dl*sqrt((2*l1 + 1._dl)*(2*l2 + 1)*(2*l3 + 1)/const_fourpi)
            end do
            do i = 1, n
                l3 = FirstL3(l1, l2, .true.) + 2*(i - 1)
                w1 = -ll(l1) + ll(l2) + ll(l3)
                w2 = -ll(l2) + ll(l3) + ll(l1)
                w3 = -ll(l3) + ll(l1) + ll(l2)
                do field2 = 1, 2
                    do field3 = 1, 2
                        b(ix + i, field3, field2, 3) = w1*( &
                            g(l3, 1)*CPhi(1 + field2, l2)*C(l3, 2, field3) + &
                            g(l3, 3)*CPhi(1 + field3, l3)*C(l2, 2, field2))
                    end do
                end do
                do field1 = 1, 2
                    do field3 = 1, 2
                        b(ix + i, field3, 3, field1) = w2*( &
                            -g(l3, 3)*CPhi(1 + field3, l3)*C(l1, 2, field1) + &
                            g(l3, 2)*CPhi(1 + field1, l1)*C(l3, 2, field3))
                    end do
                    do field2 = 1, 2
                        b(ix + i, 3, field2, field1) = w3*( &
                            -g(l3, 2)*CPhi(1 + field1, l1)*C(l2, 2, field2) - &
                            g(l3, 1)*CPhi(1 + field2, l2)*C(l1, 2, field1))
                    end do
                end do
            end do
            ix = ix + n
        end do
    end associate

    end subroutine GetOddLensingShell

    subroutine GetRadialFunctions(this, State, CTrans)
    ! Get functions of the form int dk k^2 j_l(kr) Delta_l(k) [P].
    ! The integral for alpha(r) has no factor of the power spectrum to make it converge at high k, so if it is just cut
    ! off it oscillates in r over the whole range at the per cent level. It is smoothly tapered to zero instead: alpha
    ! is then very small except near recombination and the late-time sources, and zero before the big bang as required
    ! by causality. Only alpha at wavenumbers that contribute to the C_l is needed: a good test of all of the sampling is
    ! that sum_r weight*alpha*beta = C_l.
    class(TBispectrumCalc) :: this
    class(CAMBdata) :: State
    type(ClTransferData) :: CTrans
    ! Taper is over this fraction of the wavenumber range and above
    real(dl), parameter :: taper_start = 0.8_dl
    ! For each l, neglect contributions of times that are less than this fraction of the total
    real(dl), parameter :: negligible_fraction = 1e-7_dl
    type(TRanges) :: TimeSteps
    integer i, j, m, q_ix, jb, func, field, nblock, nr, ir, nq, l, bes_ix
    real(dl) k, x, a2, dlnk, P, x_start, l_low, step, tau_early, J_l(bessel_block)
    real(dl) sums(bessel_block, num_radial, this%nfields)
    real(dl), allocatable :: weights(:, :, :, :), sampled(:, :, :, :), k_weights(:, :), k_max(:), all_l(:), contrib(:)
    type(lSamples) :: lCMB
    integer, allocatable :: cmb_ix(:)

    associate(CP => State%CP, Radial => this%Radial, ls => CTrans%ls, nfields => this%nfields)
        ! Integrate over the conformal times at which sources at r would be observed, with small steps from before the
        ! big bang (beta is not zero there) until after recombination. At high l the functions vary on scale r/l.
        step = State%taurst/25/max(1._dl, this%lmax/2100._dl)/CP%Accuracy%AccuracyBoost
        tau_early = State%taurend + State%taurst
        call TimeSteps%Init()
        call TimeSteps%Add_delta(-State%taurst, tau_early, step)
        call TimeSteps%Add_delta(tau_early, State%tau0, State%tau0/500/CP%Accuracy%AccuracyBoost)
        call TimeSteps%GetArray(.true.)
        nr = TimeSteps%npoints - 2
        Radial%nr = nr
        allocate(Radial%r(nr), Radial%weight(nr))
        do ir = 1, nr
            i = TimeSteps%npoints - ir
            Radial%r(ir) = State%tau0 - TimeSteps%points(i)
            Radial%weight(ir) = Radial%r(ir)**2*TimeSteps%dpoints(i)
        end do

        nq = CTrans%q%npoints
        ! The transfer functions are only calculated up to these wavenumbers when there is lensing (qmax_int in cmbmain)
        allocate(k_max(ls%nl))
        k_max = min(CTrans%q%points(nq), max(850, ls%l(1:ls%nl))*3*1.2_dl*CP%Accuracy%AccuracyBoost* &
            CP%Accuracy%BessIntBoost/State%tau0)
        allocate(k_weights(num_radial, nq))
        do q_ix = 1, nq
            k = CTrans%q%points(q_ix)
            dlnk = CTrans%q%dpoints(q_ix)/k
            P = CP%InitPower%ScalarPower(k)*InternalScale
            k_weights(radial_alpha, q_ix) = k**3*dlnk*2/const_pi
            k_weights(radial_beta, q_ix) = P*dlnk*const_fourpi
        end do

        ! Does nothing if the table already goes far enough
        call InitSpherBessels(ls, CP, ls%nl, k_max(ls%nl)*Radial%r(nr) + 1)

        nblock = (ls%nl - 1)/bessel_block + 1
        allocate(weights(bessel_block, num_radial, nfields, nq))
        allocate(sampled(ls%nl, num_radial, nfields, nr))
        do jb = 1, nblock
            weights = 0
            do q_ix = 1, nq
                k = CTrans%q%points(q_ix)
                do m = 1, min(bessel_block, ls%nl - (jb - 1)*bessel_block)
                    j = (jb - 1)*bessel_block + m
                    if (k > k_max(j)) cycle
                    l = ls%l(j)
                    weights(m, :, 1, q_ix) = k_weights(:, q_ix)*CTrans%Delta_p_l_k(1, j, q_ix)
                    if (nfields > 1) weights(m, :, 2, q_ix) = k_weights(:, q_ix)*CTrans%Delta_p_l_k(2, j, q_ix)* &
                        sqrt((l + 2._dl)*(l + 1)*l*(l - 1))
                    x = (k/k_max(j) - taper_start)/(1 - taper_start)
                    if (x > 0) weights(m, radial_alpha, :, q_ix) = &
                        weights(m, radial_alpha, :, q_ix)*cos(const_pi/2*x)**2
                end do
            end do
            ! The Bessel functions are very small well before the first peak
            l_low = ls%l((jb - 1)*bessel_block + 1)
            x_start = l_low - 1.5_dl*BJL_pre_peak_start_factor*l_low**(1._dl/3)

            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), &
            !$OMP PRIVATE(ir, q_ix, sums, k, x, bes_ix, a2, J_l, field, func, m)
            do ir = 1, nr
                sums = 0
                do q_ix = 1, nq
                    k = CTrans%q%points(q_ix)
                    if (k > k_max(min(jb*bessel_block, ls%nl))) exit
                    x = k*Radial%r(ir)
                    if (x < x_start) cycle
                    bes_ix = BessRanges%IndexOf(x)
                    a2 = (BessRanges%points(bes_ix + 1) - x)/ &
                        (BessRanges%points(bes_ix + 1) - BessRanges%points(bes_ix))
                    J_l = bessel_horner(:, 1, bes_ix, jb) + a2*(bessel_horner(:, 2, bes_ix, jb) + &
                        a2*(bessel_horner(:, 3, bes_ix, jb) + a2*bessel_horner(:, 4, bes_ix, jb)))
                    do field = 1, nfields
                        do func = 1, num_radial
                            do m = 1, bessel_block
                                sums(m, func, field) = sums(m, func, field) + J_l(m)*weights(m, func, field, q_ix)
                            end do
                        end do
                    end do
                end do
                do m = 1, min(bessel_block, ls%nl - (jb - 1)*bessel_block)
                    sampled((jb - 1)*bessel_block + m, :, :, ir) = sums(m, :, :)
                end do
            end do
            !$OMP END PARALLEL DO
        end do

        allocate(Radial%f(0:this%lmax/2, num_radial, nr, nfields, 0:1), source=0._dl)
        ! The CMB transfer functions are zero for any l only added for source windows
        lCMB = ls%CMBSamples()
        allocate(cmb_ix, source=[(j, j=1, ls%nl)])
        if (allocated(ls%cmb_ix)) cmb_ix = ls%cmb_ix
        allocate(all_l(ls%lmin:ls%l(ls%nl)))
        do ir = 1, nr
            do field = 1, nfields
                do func = 1, num_radial
                    call lCMB%InterpolateClArr(sampled(cmb_ix, func, field, ir), all_l)
                    do l = this%lmin, this%lmax
                        Radial%f(l/2, func, ir, field, mod(l, 2)) = all_l(l)
                    end do
                end do
            end do
        end do

        ! Late times only contribute at low l
        allocate(Radial%lmax_r(nr), source=0)
        allocate(contrib(nr))
        do l = this%lmin, this%lmax
            do field = 1, nfields
                associate(alpha => Radial%f(l/2, radial_alpha, :, field, mod(l, 2)), &
                    beta => Radial%f(l/2, radial_beta, :, field, mod(l, 2)))
                    contrib = Radial%weight*abs(alpha*beta)
                    where (contrib > negligible_fraction*sum(contrib)) Radial%lmax_r = l
                    contrib = Radial%weight*beta**2
                    where (contrib > negligible_fraction*sum(contrib)) Radial%lmax_r = l
                end associate
            end do
        end do
    end associate

    end subroutine GetRadialFunctions

    subroutine AddRows(n, nrows, stride, coeffs, rows, b)
    ! Add sum_j coeffs(j)*rows(:, j) to b
    integer, intent(in) :: n, nrows, stride
    real(dl), intent(in) :: coeffs(num_unrolled), rows(stride, *)
    real(dl), intent(inout) :: b(n)
    integer i, j

    if (nrows == num_unrolled) then
        do i = 1, n
            b(i) = b(i) + coeffs(1)*rows(i, 1) + coeffs(2)*rows(i, 2) + coeffs(3)*rows(i, 3) + &
                coeffs(4)*rows(i, 4) + coeffs(5)*rows(i, 5) + coeffs(6)*rows(i, 6) + &
                coeffs(7)*rows(i, 7) + coeffs(8)*rows(i, 8)
        end do
    else
        do j = 1, nrows
            do i = 1, n
                b(i) = b(i) + coeffs(j)*rows(i, j)
            end do
        end do
    end if

    end subroutine AddRows

    subroutine GetPrimordialShell(this, l1, b)
    ! Primordial reduced bispectra b(:, field3, field2, field1) for given l1
    class(TBispectrumCalc), intent(in) :: this
    integer, intent(in) :: l1
    real(dl), intent(out), contiguous :: b(:, :, :, :)
    integer, parameter :: block_r = num_unrolled/num_radial
    real(dl) coeffs(num_radial, block_r), x1(num_radial), x2(num_radial)
    integer ir, ir1, ir2, l2, l3, n, ix, parity, field1, field2, field3

    b = 0
    associate(Radial => this%Radial, f => this%Radial%f)
        do ir1 = 1, Radial%nr, block_r
            ir2 = min(Radial%nr, ir1 + block_r - 1)
            ix = 0
            do l2 = max(this%lmin, l1), min(this%lmax, maxval(Radial%lmax_r(ir1:ir2)))
                n = CountL3(l1, l2, this%lmax, .false.)
                if (n == 0) cycle
                l3 = FirstL3(l1, l2, .false.)
                parity = mod(l3, 2)
                do field1 = 1, this%nfields
                    do field2 = 1, this%nfields
                        do ir = ir1, ir2
                            x1 = f(l1/2, :, ir, field1, mod(l1, 2))
                            x2 = f(l2/2, :, ir, field2, mod(l2, 2))
                            ! Local f_NL = 1, for primordial curvature perturbations
                            coeffs(radial_alpha, ir - ir1 + 1) = 2*(3._dl/5)*Radial%weight(ir)* &
                                x1(radial_beta)*x2(radial_beta)
                            coeffs(radial_beta, ir - ir1 + 1) = 2*(3._dl/5)*Radial%weight(ir)* &
                                (x1(radial_alpha)*x2(radial_beta) + x1(radial_beta)*x2(radial_alpha))
                        end do
                        do field3 = 1, this%nfields
                            call AddRows(n, num_radial*(ir2 - ir1 + 1), size(f, 1), coeffs, &
                                f(l3/2, 1, ir1, field3, parity), b(ix + 1:ix + n, field3, field2, field1))
                        end do
                    end do
                end do
                ix = ix + n
            end do
        end do
    end associate

    end subroutine GetPrimordialShell

    subroutine WriteAlphaBeta(this, root)
    ! Note that all the points outside recombination are not really needed.
    ! These are for the curvature perturbation, so do not include a 3/5 factor
    use FileUtils
    class(TBispectrumCalc), intent(in) :: this
    character(len=*), intent(in) :: root
    type(TTextFile) :: file_alpha, file_beta, file_r
    integer ir, l

    call file_alpha%CreateFile(root // '_alpha.txt')
    call file_beta%CreateFile(root // '_beta.txt')
    call file_r%CreateFile(root // '_alpha_beta_r.txt')
    do ir = 1, this%Radial%nr
        write(file_alpha%unit, '(*(E15.5))') (this%Radial%f(l/2, radial_alpha, ir, 1, mod(l, 2)), l=this%lmin, &
            this%lmax)
        write(file_beta%unit, '(*(E15.5))') (this%Radial%f(l/2, radial_beta, ir, 1, mod(l, 2)), l=this%lmin, this%lmax)
        write(file_r%unit, '(1E20.12)') this%Radial%r(ir)
    end do
    call file_alpha%Close()
    call file_beta%Close()
    call file_r%Close()

    end subroutine WriteAlphaBeta

    subroutine InitFisher(this, Calc, State, Params, nl1)
    class(TBispectrumFisher) :: this
    class(TBispectrumCalc), intent(in) :: Calc
    class(CAMBdata) :: State
    type(TBispectrumParams), intent(in) :: Params
    integer, intent(in) :: nl1
    integer l, i
    real(dl) Noise, NoiseP, sigma2, beam, fac, Cl(4)

    Noise = Params%FisherNoise/(State%CP%TCMB*1d6)**2 ! dimensionless units
    NoiseP = Params%FisherNoisePol/(State%CP%TCMB*1d6)**2
    sigma2 = (Params%FisherNoiseFwhmArcmin/60*const_pi/180)**2/(8*log(2._dl))
    allocate(this%InvC(Calc%nfields, Calc%nfields, Calc%lmin:Calc%lmax))
    do l = Calc%lmin, Calc%lmax
        if (State%CP%DoLensing) then
            Cl = State%CLdata%Cl_lensed(l, CT_Temp:CT_Cross)
        else
            Cl = 0
            Cl(CT_Temp) = State%CLdata%Cl_scalar(l, C_Temp)
            Cl(CT_E) = State%CLdata%Cl_scalar(l, C_E)
            Cl(CT_Cross) = State%CLdata%Cl_scalar(l, C_Cross)
        end if
        if (State%CP%WantTensors .and. l <= State%CP%Max_l_tensor) &
            Cl = Cl + State%CLdata%Cl_tensor(l, CT_Temp:CT_Cross)
        Cl = Cl*const_twopi/(l*(l + 1._dl))
        beam = exp(min(l*(l + 1)*sigma2, 200._dl)) ! (avoid overflow)
        Cl(CT_Temp) = Cl(CT_Temp) + Noise*beam
        Cl(CT_E) = Cl(CT_E) + NoiseP*beam
        fac = (2*l + 1)/InternalScale
        if (Calc%nfields == 1) then
            this%InvC(1, 1, l) = fac/Cl(CT_Temp)
        else
            fac = fac/(Cl(CT_Temp)*Cl(CT_E) - Cl(CT_Cross)**2)
            this%InvC(1, 1, l) = fac*Cl(CT_E)
            this%InvC(1, 2, l) = -fac*Cl(CT_Cross)
            this%InvC(2, 1, l) = -fac*Cl(CT_Cross)
            this%InvC(2, 2, l) = fac*Cl(CT_Temp)
        end if
    end do

    ! 3j(l1, l2, l3; 0 0 0)^2 is A(s-l1) A(s-l2) A(s-l3)/(A(s) (2s+1)) for s = (l1+l2+l3)/2, A(n) = (2n)!/(2^n n!)^2
    allocate(this%threej_A(0:3*Calc%lmax/2 + 1))
    this%threej_A(0) = 1
    do i = 1, ubound(this%threej_A, 1)
        this%threej_A(i) = this%threej_A(i - 1)*(2*i - 1)/(2*i)
    end do
    allocate(this%contribs(nl1, Calc%nbispectra, Calc%nbispectra, Calc%nfields, Calc%nfields), source=0._dl)

    end subroutine InitFisher

    subroutine AddFisherShell(this, Calc, il1, l1, b, has_lensing)
    ! Set the contributions to the Fisher matrix from l1 (with l2, l3 >= l1), using bispectra
    ! b(:, field3, field2, field1, type). The one for lensing is zero if not has_lensing
    class(TBispectrumFisher) :: this
    class(TBispectrumCalc), intent(in) :: Calc
    integer, intent(in) :: il1, l1
    real(dl), intent(in) :: b(:, :, :, :, :)
    logical, intent(in) :: has_lensing
    real(dl) filtered(Calc%lmax/2 + 1, Calc%nfields), weight(Calc%lmax/2 + 1), C2, tmp
    integer l2, l3, first, i, n, ix, s, type1, type2, field1, field2, field3, f1, f2, f3

    ix = 0
    associate(InvC => this%InvC, A => this%threej_A, nfields => Calc%nfields)
        do l2 = max(Calc%lmin, l1), Calc%lmax
            n = CountL3(l1, l2, Calc%lmax, .false.)
            if (n == 0) cycle
            first = FirstL3(l1, l2, .false.) - 2
            do i = 1, n
                l3 = first + 2*i
                s = (l1 + l2 + l3)/2
                weight(i) = A(s - l1)*A(s - l2)*A(s - l3)/(A(s)*(2*s + 1)*const_fourpi*InternalScale)
            end do
            ! Symmetry factors
            if (first + 2 == l2) then
                weight(1) = weight(1)/merge(6, 2, l1 == l2)
                if (l1 == l2) weight(2:n) = weight(2:n)/2
            else if (l1 == l2) then
                weight(1:n) = weight(1:n)/2
            end if
            do type1 = 1, Calc%nbispectra
                if (type1 == Calc%lens_ix .and. .not. has_lensing) cycle
                do field1 = 1, nfields
                    do f2 = 1, nfields
                        ! Inverse-variance weight type1 at l2 and l3
                        filtered(1:n, :) = 0
                        do field2 = 1, nfields
                            C2 = InvC(field2, f2, l2)
                            do field3 = 1, nfields
                                do f3 = 1, nfields
                                    do i = 1, n
                                        filtered(i, f3) = filtered(i, f3) + C2*InvC(field3, f3, first + 2*i)* &
                                            b(ix + i, field3, field2, field1, type1)
                                    end do
                                end do
                            end do
                        end do
                        do type2 = type1, Calc%nbispectra
                            if (type2 == Calc%lens_ix .and. .not. has_lensing) cycle
                            do f1 = 1, nfields
                                tmp = 0
                                do f3 = 1, nfields
                                    do i = 1, n
                                        tmp = tmp + weight(i)*filtered(i, f3)*b(ix + i, f3, f2, f1, type2)
                                    end do
                                end do
                                this%contribs(il1, type1, type2, field1, f1) = &
                                    this%contribs(il1, type1, type2, field1, f1) + tmp
                            end do
                        end do
                    end do
                end do
            end do
            ix = ix + n
        end do
    end associate

    end subroutine AddFisherShell

    function InverseMatrix(M) result(inv)
    ! Inverse of a small general matrix, by Gauss-Jordan elimination with partial pivoting
    real(dl), intent(in) :: M(:, :)
    real(dl) :: inv(size(M, 1), size(M, 1)), work(size(M, 1), 2*size(M, 1)), row(2*size(M, 1))
    integer i, j, n, pivot

    n = size(M, 1)
    work = 0
    work(:, 1:n) = M
    do i = 1, n
        work(i, n + i) = 1
    end do
    do i = 1, n
        pivot = i - 1 + maxloc(abs(work(i:n, i)), dim=1)
        row = work(pivot, :)
        work(pivot, :) = work(i, :)
        work(i, :) = row/row(i)
        do j = 1, n
            if (j /= i) work(j, :) = work(j, :) - work(j, i)*work(i, :)
        end do
    end do
    inv = work(:, n + 1:)

    end function InverseMatrix

    subroutine GetFisherResults(this, Calc, SampleL, Result)
    ! Sum over l1, interpolating from the sampled values, for zero-signal and optimal Fisher matrices
    class(TBispectrumFisher), intent(in) :: this
    class(TBispectrumCalc), intent(in) :: Calc
    type(lSamples), intent(in) :: SampleL
    type(TBispectrumResult), intent(inout) :: Result
    real(dl), allocatable :: contribs(:, :, :) ! l, field and type, field and type
    real(dl) signal(Calc%nfields, Calc%nfields), amp(Calc%nfields*Calc%nbispectra)
    integer type1, type2, field1, f1, i1, i2, l, n, nf

    nf = Calc%nfields
    n = nf*Calc%nbispectra
    allocate(contribs(Calc%lmin:Calc%lmax, n, n))
    do type1 = 1, Calc%nbispectra
        do type2 = type1, Calc%nbispectra
            do field1 = 1, nf
                do f1 = 1, nf
                    i1 = (type1 - 1)*nf + field1
                    i2 = (type2 - 1)*nf + f1
                    ! Interpolate the smoother function: lensing terms do not have the acoustic
                    ! oscillations of C_l1, but primordial ones do, cancelling those in InvC
                    if (any([type1, type2] == Calc%lens_ix)) then
                        call SampleL%InterpolateClArr(this%contribs(:, type1, type2, field1, f1), &
                            contribs(:, i1, i2))
                        contribs(:, i1, i2) = contribs(:, i1, i2)*this%InvC(field1, f1, :)
                    else
                        call SampleL%InterpolateClArr(this%contribs(:, type1, type2, field1, f1)* &
                            this%InvC(field1, f1, SampleL%l), contribs(:, i1, i2))
                    end if
                    if (type1 /= type2) contribs(:, i2, i1) = contribs(:, i1, i2)
                end do
            end do
        end do
    end do

    do l = Calc%lmin, Calc%lmax
        ! The lensing contributions are for unit C^{T\psi}, C^{E\psi} at l1 (which vary too fast to interpolate)
        amp = 1
        i1 = (Calc%lens_ix - 1)*nf
        if (Calc%lens_ix > 0) amp(i1 + 1:i1 + nf) = Calc%CPhi(2:1 + nf, l)
        call AddTypes(contribs(l, :, :), Result%Fisher)
        if (Calc%lens_ix > 0 .and. l <= lmax_lensing_corrT) then
            ! Cosmic variance of the lensing modes at l1, from the covariance of the estimated C^{T\psi} and C^{E\psi}
            ! (including any noise in the l1 modes)
            signal = Calc%CPhi(1, l)*InverseMatrix(this%InvC(:, :, l))
            do field1 = 1, nf
                do f1 = 1, nf
                    signal(f1, field1) = signal(f1, field1) + &
                        Calc%CPhi(1 + field1, l)*Calc%CPhi(1 + f1, l)/(2*l + 1)
                end do
            end do
            associate(F => contribs(l, i1 + 1:i1 + nf, i1 + 1:i1 + nf))
                Result%LensingFisherWithVariance = Result%LensingFisherWithVariance + dot_product( &
                    amp(i1 + 1:i1 + nf), matmul(matmul(F, InverseMatrix(PlusIdentity(matmul(signal, F)))), &
                    amp(i1 + 1:i1 + nf)))
            end associate
            call AddTypes(matmul(contribs(l, :, :), InverseMatrix(PlusIdentity(SignalResponse()))), &
                Result%OptimalFisher)
        else
            call AddTypes(contribs(l, :, :), Result%OptimalFisher)
        end if
    end do

    Result%has_fisher = .true.
    Result%has_optimal_fisher = .true.
    Result%has_lensing_variance = Calc%lens_ix > 0
    do type1 = 1, Calc%nbispectra
        Result%Sigma(type1) = 1/sqrt(Result%Fisher(type1, type1))
        Result%OptimalSigma(type1) = 1/sqrt(Result%OptimalFisher(type1, type1))
    end do

    contains

    subroutine AddTypes(M, F)
    ! Sum over fields to add to the matrix for the different types of bispectra
    real(dl), intent(in) :: M(:, :)
    real(dl), intent(inout) :: F(:, :)
    integer i, j

    do i = 1, n
        do j = 1, n
            F((i - 1)/nf + 1, (j - 1)/nf + 1) = F((i - 1)/nf + 1, (j - 1)/nf + 1) + amp(i)*M(i, j)*amp(j)
        end do
    end do

    end subroutine AddTypes

    function SignalResponse() result(M)
    ! Product of the lensing signal covariance and Fisher matrix
    real(dl) M(n, n)

    M = 0
    M(i1 + 1:i1 + nf, :) = matmul(signal, contribs(l, i1 + 1:i1 + nf, :))

    end function SignalResponse

    function PlusIdentity(M) result(M1)
    real(dl), intent(in) :: M(:, :)
    real(dl) M1(size(M, 1), size(M, 2))
    integer i

    M1 = M
    do i = 1, size(M, 1)
        M1(i, i) = M1(i, i) + 1
    end do

    end function PlusIdentity

    end subroutine GetFisherResults

    subroutine PrintFisherResults(Calc, Result)
    class(TBispectrumCalc), intent(in) :: Calc
    type(TBispectrumResult), intent(in) :: Result
    real(dl) :: cov(Calc%nbispectra, Calc%nbispectra)
    integer i, j, n

    n = Calc%nbispectra
    write(*, *) 'Fisher results for lmax = ', Calc%lmax
    do i = 1, n
        do j = i, n
            write(*, *) 'Zero-signal Fisher ', trim(Calc%names(i)) // '-' // trim(Calc%names(j)), ':', &
                Result%Fisher(i, j)
        end do
    end do
    if (Result%has_lensing_variance) &
        write(*, *) 'Lensing Fisher including lensing variance ', Result%LensingFisherWithVariance

    write(*, *) 'Results assuming zero fiducial bispectra'
    do i = 1, n
        write(*, *) trim(IntToStr(i)) // '-' // trim(Calc%names(i)), ': 1/sqrt(F_ii) = ', Result%Sigma(i)
    end do
    do i = 1, n
        do j = i + 1, n
            write(*, *) 'Bias of ', trim(Calc%names(j)), ' on ', trim(Calc%names(i)), ':', &
                Result%Fisher(i, j)/Result%Fisher(i, i)
        end do
    end do
    if (n > 1) then
        call PrintCorrelation('Zero-signal Bispectrum correlation matrix:', Result%Fisher)
        do i = 1, n
            write(*, *) 'Optimal Inc. lensing:', trim(IntToStr(i)) // '-' // trim(Calc%names(i)), &
                ': 1/sqrt(F_ii) = ', Result%OptimalSigma(i)
        end do
        cov = InverseMatrix(Result%OptimalFisher(1:n, 1:n))
        do i = 1, n
            write(*, *) 'Optimal Inc. lensing:', trim(IntToStr(i)) // '-' // trim(Calc%names(i)), &
                ': Cov_ii = ', sqrt(cov(i, i))
        end do
        call PrintCorrelation('Optimal Bispectrum correlation matrix with lensing variance:', Result%OptimalFisher)
    end if

    contains

    subroutine PrintCorrelation(label, F)
    character(len=*), intent(in) :: label
    real(dl), intent(in) :: F(:, :)

    write(*, *) label
    do i = 1, n
        write(*, *) (F(j, i)/sqrt(F(i, i)*F(j, j)), j=1, n)
    end do

    end subroutine PrintCorrelation

    end subroutine PrintFisherResults

    subroutine GetSampleL(AccuracyBoost, lmax, SampleL)
    ! Values of l1 to calculate for the Fisher matrix, for interpolating the sum over l2 and l3
    real(dl), intent(in) :: AccuracyBoost
    integer, intent(in) :: lmax
    type(lSamples), intent(out) :: SampleL
    integer ls(lmax), l1

    SampleL%lmin = 2
    SampleL%nl = 0
    l1 = 1
    do while (l1 < lmax)
        if (l1 <= lmax_lensing_corrE) then
            l1 = l1 + 1
        else if (l1 < 120) then
            l1 = l1 + max(1, nint(7/AccuracyBoost))
        else
            l1 = l1 + max(1, nint(50/AccuracyBoost))
        end if
        l1 = min(l1, lmax)
        SampleL%nl = SampleL%nl + 1
        ls(SampleL%nl) = l1
    end do
    allocate(SampleL%l, source=ls(1:SampleL%nl))

    end subroutine GetSampleL

    subroutine GetBispectrum(State, CTrans, Params, Result, outroot, slices)
    use FileUtils
    use StringUtils
    class(CAMBdata), target :: State
    type(ClTransferData) :: CTrans
    type(TBispectrumParams), intent(in) :: Params
    type(TBispectrumResult), optional :: Result
    character(len=*), intent(in), optional :: outroot
    ! Slices in muK^3 indexed by field3, field2, field1, l2, delta, type
    real(dl), intent(inout), optional :: slices(:, :, :, 0:, :, :)
    type(TBispectrumParams) :: ThisParams
    type(TBispectrumResult) :: ThisResult
    type(TBispectrumCalc) :: Calc
    type(TBispectrumFisher) :: Fisher
    type(lSamples) :: SampleL
    character(len=:), allocatable :: root
    type(TTextFile), allocatable :: full_files(:)
    logical has_lensing
    real(dl), allocatable :: b(:, :, :, :, :), kernel(:, :, :)
    real(dl) Bscale
    integer il1, l1, i, field1
    logical full_output
    type(TTimer) :: Timer

    ThisParams = Params
    root = ''
    if (present(outroot)) root = trim(outroot)
    call Bispectrum_InitResult(ThisResult)

    associate(CP => State%CP, nfields => ThisParams%nfields)
        Calc%nfields = nfields
        Calc%nbispectra = 0
        Calc%fnl_ix = 0
        Calc%lens_ix = 0
        if (ThisParams%do_primordial_bispectrum) call AddType('fnl', Calc%fnl_ix)
        if (ThisParams%do_lensing_bispectrum) call AddType('lensing', Calc%lens_ix)
        if (nfields == 1 .or. Calc%lens_ix == 0) ThisParams%do_parity_odd = .false.
        ThisResult%nbispectra = Calc%nbispectra
        ThisResult%nfields = nfields
        if (present(Result)) Result = ThisResult

        if (.not. CP%Want_CMB) then
            call GlobalError('Must have want_CMB = T to get CMB bispectra', error_unsupported_params)
            return
        end if
        if (Calc%lens_ix > 0 .and. .not. CP%DoLensing) then
            call GlobalError('Must turn on lensing to get lensing bispectra', error_unsupported_params)
            return
        end if
        if (Calc%lens_ix > 0 .and. State%num_redshiftwindows > 0 .and. CP%SourceTerms%limber_windows .and. &
            CP%SourceTerms%limber_phi_lmin > 0 .and. CP%SourceTerms%limber_phi_lmin < lmax_lensing_corrT .and. &
            print_fortran_warnings) write(*, *) 'WARNING: lensing bispectra are zero for l1 >= limber_phi_lmin'
        if (Calc%fnl_ix > 0 .and. .not. State%flat) then
            call GlobalError('Primordial bispectra are only implemented for flat models', error_unsupported_params)
            return
        end if

        Calc%lmin = max(2, CTrans%ls%lmin)
        Calc%lmax = CTrans%ls%l(CTrans%ls%nl)
        if (CP%DoLensing) Calc%lmax = State%CLdata%lmax_lensed

        ThisResult%lmax = Calc%lmax

        if (ThisParams%Slice_Base_L > 0 .and. ThisParams%Slice_Base_L < Calc%lmin) then
            call GlobalError('Slice_Base_L must be at least 2', error_unsupported_params)
            return
        else if (ThisParams%Slice_Base_L > Calc%lmax) then
            call GlobalError('Slice_Base_L is larger than the maximum multipole of the (lensed) spectra', &
                error_unsupported_params)
            return
        end if

        full_output = ThisParams%FullOutputFile /= ''
        if (ThisParams%DoFisher) call GetSampleL(CP%Accuracy%AccuracyBoost, Calc%lmax, SampleL)

        if (Calc%lens_ix > 0) call InitLensingSpectra(Calc, State)
        if (Calc%fnl_ix > 0) then
            if (DebugMsgs) call Timer%Start()
            call GetRadialFunctions(Calc, State, CTrans)
            if (DebugMsgs) call Timer%WriteTime('Time for primordial radial functions:')
            if (ThisParams%export_alpha_beta) call WriteAlphaBeta(Calc, root)
        end if
        if (ThisParams%DoFisher) call InitFisher(Fisher, Calc, State, ThisParams, SampleL%nl)

        ! Output is in (muK)^3 units
        Bscale = (CP%TCMB*1d6)**3/InternalScale**2
        if (full_output) then
            allocate(full_files(Calc%nbispectra))
            do i = 1, Calc%nbispectra
                call full_files(i)%CreateFile(root // trim(ThisParams%FullOutputFile) // '_' // &
                    trim(Calc%names(i)) // '.dat')
            end do
        end if

        if (DebugMsgs) call Timer%Start()
        if (ThisParams%DoFisher) then
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(il1, l1, b, kernel, field1, has_lensing)
            do il1 = 1, SampleL%nl
                l1 = SampleL%l(il1)
                ! (one sample past the limit is needed to interpolate the kernel in l1)
                has_lensing = Calc%lens_ix > 0 .and. &
                    (l1 <= lmax_lensing_corrT .or. SampleL%l(max(1, il1 - 1)) <= lmax_lensing_corrT)
                call GetShell(l1, has_lensing, b, kernel)
                if (has_lensing) then
                    do field1 = 1, nfields
                        b(:, :, :, field1, Calc%lens_ix) = kernel
                    end do
                end if
                call AddFisherShell(Fisher, Calc, il1, l1, b, has_lensing)
                deallocate(b, kernel)
            end do
            !$OMP END PARALLEL DO
        end if
        if (full_output) then
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), ORDERED, PRIVATE(l1, b, kernel, has_lensing)
            do l1 = Calc%lmin, Calc%lmax
                has_lensing = Calc%lens_ix > 0 .and. l1 <= lmax_lensing_corrT
                if (.not. IsOutputL(l1) .or. .not. has_lensing .and. Calc%fnl_ix == 0) cycle
                call GetShell(l1, has_lensing, b, kernel)
                !$OMP ORDERED
                call WriteFullShell(l1, b)
                !$OMP END ORDERED
                deallocate(b, kernel)
            end do
            !$OMP END PARALLEL DO
        end if
        if (ThisParams%Slice_Base_L > 0) then
            call GetShell(ThisParams%Slice_Base_L, Calc%lens_ix > 0 .and. &
                ThisParams%Slice_Base_L <= lmax_lensing_corrT, b, kernel)
            call OutputSlices(b)
            deallocate(b, kernel)
        end if
        if (DebugMsgs) call Timer%WriteTime('Time for bispectra:')

        if (ThisParams%DoFisher) then
            call GetFisherResults(Fisher, Calc, SampleL, ThisResult)
            if (FeedbackLevel > 0 .or. .not. present(Result)) call PrintFisherResults(Calc, ThisResult)
        end if
        if (present(Result)) Result = ThisResult
    end associate

    contains

    subroutine AddType(name, ix)
    character(len=*), intent(in) :: name
    integer, intent(out) :: ix

    Calc%nbispectra = Calc%nbispectra + 1
    ix = Calc%nbispectra
    Calc%names(ix) = name

    end subroutine AddType

    subroutine GetShell(l1, has_lensing, b, kernel)
    ! All reduced bispectra b(:, field3, field2, field1, type) for given l1, and lensing kernel if has_lensing
    integer, intent(in) :: l1
    logical, intent(in) :: has_lensing
    real(dl), allocatable, intent(out) :: b(:, :, :, :, :), kernel(:, :, :)
    integer n

    n = ShellSize(Calc, l1, .false.)
    allocate(b(n, Calc%nfields, Calc%nfields, Calc%nfields, Calc%nbispectra))
    allocate(kernel(merge(n, 0, has_lensing), Calc%nfields, Calc%nfields))
    if (Calc%fnl_ix > 0) call GetPrimordialShell(Calc, l1, b(:, :, :, :, Calc%fnl_ix))
    if (Calc%lens_ix > 0) then
        b(:, :, :, :, Calc%lens_ix) = 0
        if (has_lensing) call GetLensingShell(Calc, l1, b(:, :, :, :, Calc%lens_ix), kernel)
        if (l1 > lmax_lensing_corrT) b(:, :, :, :, Calc%lens_ix) = 0
    end if

    end subroutine GetShell

    subroutine OutputSlices(b)
    ! Write out l2 and the bispectra for all fields, for each delta = l3 - l2
    real(dl), intent(in) :: b(:, :, :, :, :)
    real(dl), allocatable :: odd_b(:, :, :, :)
    integer idelta, delta, bispectrum_type, base

    base = ThisParams%Slice_Base_L
    if (ThisParams%do_parity_odd) then
        allocate(odd_b(ShellSize(Calc, base, .true.), 3, 3, 3))
        call GetOddLensingShell(Calc, base, odd_b)
    end if
    do bispectrum_type = 1, Calc%nbispectra
        do idelta = 1, ThisParams%ndelta
            delta = ThisParams%deltas(idelta)
            if (mod(base + delta, 2) == 0) then
                call OutputSlice(b(:, :, :, :, bispectrum_type), bispectrum_type, idelta, .false.)
            else if (allocated(odd_b) .and. bispectrum_type == Calc%lens_ix) then
                call OutputSlice(odd_b, bispectrum_type, idelta, .true.)
            end if
        end do
    end do

    end subroutine OutputSlices

    subroutine OutputSlice(b, bispectrum_type, idelta, odd)
    real(dl), intent(in) :: b(:, :, :, :)
    integer, intent(in) :: bispectrum_type, idelta
    logical, intent(in) :: odd
    type(TTextFile) :: slice_file
    real(dl), allocatable :: row(:)
    integer base, l2, ix, i, n, delta, f1, f2, f3

    base = ThisParams%Slice_Base_L
    delta = ThisParams%deltas(idelta)
    if (ThisParams%write_slices) call slice_file%CreateFile(concat(root // 'bispectrum_' // &
        trim(Calc%names(bispectrum_type)) // '_base_', base, '_delta_', delta, '.dat'))
    ix = 0
    do l2 = max(Calc%lmin, base), Calc%lmax
        n = CountL3(base, l2, Calc%lmax, odd)
        i = (l2 + delta - FirstL3(base, l2, odd))/2 + 1
        if (delta >= 0 .and. i <= n) then
            if (present(slices)) slices(:size(b, 2), :size(b, 3), :size(b, 4), l2, idelta, bispectrum_type) = &
                b(ix + i, :, :, :)*Bscale
            if (ThisParams%write_slices) then
                allocate(row(0))
                do f1 = 1, size(b, 4)
                    do f2 = 1, size(b, 3)
                        do f3 = 1, size(b, 2)
                            ! Odd parity only has terms with one B
                            if (odd .and. parities(f1) + parities(f2) + parities(f3) /= 1) cycle
                            row = [row, b(ix + i, f3, f2, f1)*Bscale]
                        end do
                    end do
                end do
                write(slice_file%unit, '(1I5, *(1E15.5))') l2, row
                deallocate(row)
            end if
        end if
        ix = ix + n
    end do

    end subroutine OutputSlice

    logical function IsOutputL(l)
    ! Sampling of l1, and l2 if SparseFullOutput, for accurate interpolation (acoustic oscillations have period ~ 300)
    integer, intent(in) :: l

    IsOutputL = l <= lmax_dense_output .or. l < 100 .and. mod(l, 5) == 0 .or. mod(l, 10) == 0 .or. l == Calc%lmax

    end function IsOutputL

    logical function IsNearCut(l)
    ! C^{T\psi} is cut at lmax_lensing_corrT, so splines are only accurate if every l is used around there
    ! (the cut in C^{E\psi} is at lower l, where every l is output)
    integer, intent(in) :: l

    IsNearCut = Calc%lens_ix > 0 .and. abs(l - lmax_lensing_corrT) <= 20

    end function IsNearCut

    subroutine WriteFullShell(l1, b)
    integer, intent(in) :: l1
    real(dl), intent(in) :: b(:, :, :, :, :)
    integer bispectrum_type, l2, l3, ix, i, n, f1, f2, f3

    do bispectrum_type = 1, Calc%nbispectra
        if (bispectrum_type == Calc%lens_ix .and. l1 > lmax_lensing_corrT) cycle
        ix = 0
        do l2 = max(Calc%lmin, l1), Calc%lmax
            n = CountL3(l1, l2, Calc%lmax, .false.)
            if (ThisParams%SparseFullOutput .and. .not. (l2 == l1 .or. IsOutputL(l2) .or. IsNearCut(l2))) then
                ix = ix + n
                cycle
            end if
            do i = 1, n
                l3 = FirstL3(l1, l2, .false.) + 2*(i - 1)
                ! l3 is in steps of 10, except at low l1, at the end, and around the cut
                if (l1 > lmax_dense_output .and. mod(i - 1, 5) /= 0 .and. i /= n .and. .not. IsNearCut(l3)) cycle
                write(full_files(bispectrum_type)%unit, '(3I5, *(E14.5))') l1, l2, l3, &
                    (((b(ix + i, f3, f2, f1, bispectrum_type)*Bscale, f3=1, Calc%nfields), &
                    f2=1, Calc%nfields), f1=1, Calc%nfields)
            end do
            ix = ix + n
        end do
    end do

    end subroutine WriteFullShell

    end subroutine GetBispectrum

    subroutine Bispectrum_SetDefParams(B)
    type(TBispectrumParams) :: B

    B%nfields = 2
    B%Slice_Base_L = 0
    B%ndelta = 0
    B%DoFisher = .true.
    B%FisherNoise = 0 ! 2d-4 !Planckish
    B%FisherNoisePol = 4*B%FisherNoise
    B%FisherNoiseFwhmArcmin = 7
    B%FullOutputFile = '' ! quite large
    B%SparseFullOutput = .false.
    B%write_slices = .true.
    B%do_lensing_bispectrum = .true.
    B%do_primordial_bispectrum = .true.
    B%do_parity_odd = .false.
    B%export_alpha_beta = .false.

    end subroutine Bispectrum_SetDefParams

    subroutine Bispectrum_ReadParams(B, Ini)
    use IniObjects
    type(TBispectrumParams) :: B
    type(TIniFile) :: Ini
    integer i

    call Bispectrum_SetDefParams(B)

    B%do_lensing_bispectrum = Ini%Read_Logical('do_lensing_bispectrum', .false.)
    B%do_primordial_bispectrum = Ini%Read_Logical('do_primordial_bispectrum', .false.)

    if (B%do_lensing_bispectrum .or. B%do_primordial_bispectrum) then

        call Ini%Read('bispectrum_nfields', B%nfields)
        if (B%nfields /= 2 .and. B%nfields /= 1) then
            call GlobalError('Bispectrum: nfields=1 for T only or 2 for polarization', error_ini)
            return
        end if
        B%do_parity_odd = Ini%Read_Logical('do_parity_odd', .false.)
        if (B%do_parity_odd .and. (.not. B%do_lensing_bispectrum .or. B%nfields == 1)) then
            B%do_parity_odd = .false.
            write(*, *) 'Ignoring do_parity_odd since do_lensing_bispectrum=F or no polarization'
        end if
        call Ini%Read('bispectrum_slice_base_L', B%Slice_Base_L)
        if (B%Slice_Base_L < 0) then
            call GlobalError('Bispectrum: bispectrum_slice_base_L must not be negative', error_ini)
            return
        end if
        if (B%Slice_Base_L > 0) then
            call Ini%Read('bispectrum_ndelta', B%ndelta)
            if (B%ndelta < 0 .or. B%ndelta > max_bispectrum_deltas) then
                call GlobalError('Bispectrum: invalid bispectrum_ndelta (must be 0 to max_bispectrum_deltas)', &
                    error_ini)
                return
            end if
            do i = 1, B%ndelta
                B%deltas(i) = Ini%Read_Int_Array('bispectrum_delta', i)
            end do
            if (any(B%deltas(1:B%ndelta) < 0)) then
                call GlobalError('Bispectrum: bispectrum_delta must not be negative', error_ini)
                return
            end if
            if (.not. B%do_parity_odd .and. B%Slice_Base_L > 0 .and. &
                any(mod(B%Slice_Base_L + B%deltas(1:B%ndelta), 2) /= 0)) then
                call GlobalError('Slice is zero for even parity with L1+L2+L3 odd, i.e. Base+DeltaL3 odd', error_ini)
                return
            end if

        end if
        call Ini%Read('bispectrum_do_fisher', B%DoFisher)
        if (B%DoFisher) then
            call Ini%Read('bispectrum_fisher_noise', B%FisherNoise)
            call Ini%Read('bispectrum_fisher_noise_pol', B%FisherNoisePol)
            call Ini%Read('bispectrum_fisher_fwhm_arcmin', B%FisherNoiseFwhmArcmin)
            if (B%FisherNoise < 0 .or. B%FisherNoisePol < 0 .or. B%FisherNoiseFwhmArcmin < 0) then
                call GlobalError('Bispectrum: Fisher noise and beam width must not be negative', error_ini)
                return
            end if
        end if
        B%FullOutputFile = Ini%Read_String('bispectrum_full_output_file')
        if (B%FullOutputFile /= '') then
            call Ini%Read('bispectrum_full_output_sparse', B%SparseFullOutput)
        end if

        if (B%do_primordial_bispectrum) then
            call Ini%Read('bispectrum_export_alpha_beta', B%export_alpha_beta)
        end if

    end if

    end subroutine Bispectrum_ReadParams

    end module Bispectrum
