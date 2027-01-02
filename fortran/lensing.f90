    ! Lensing the C_l using the deflection angle from the computed lensing potential
    ! power spectrum.
    ! lensing_method = 2: flat-sky approximation, agreeing with the full sky to about 0.5% in TT and 0.3% in EE
    !                  (100 < L < 3000). Only for comparison: it is slower.
    ! lensing_method = 5 (default), 1 or 4: accurate curved-sky correlation function method, integrating over angles by
    !                  Gauss-Legendre quadrature following the structure of camb.correlations.lensed_cls.
    !                  Before CAMB 2.1.1, values 1 and 4 selected separate methods (1 less accurate).
    ! lensing_method = 3 (inaccurate perturbative harmonic method of astro-ph/0001303) was removed, and gives an error.

    ! Set accurate_BB=T if you want BB accurately by integrating the full angular range
    ! otherwise it saves a large amount of time by only integrating the small scales
    ! accurate_BB does *not* include any non-linear corrections or ensure you have
    ! chosen sufficiently high l_max and k_max, so does not necessarily give an accurate
    ! result

    ! Uses the un-lensed Cls and the computed lensing potential power spectrum.
    ! Usual values of k_max are fine for all but the lensed BB Cls
    ! To get the lensed BB accurate around l=1000 you need to go to l_max >2000, and
    ! higher for higher l. Since this probes small scales in the lensing power spectrum you
    ! also need to go to higher k_max - for concordance models something like
    ! k_eta_max_scalar = 10000. At l > 1000 you can expect to need higher k_max, and for
    ! non-linear evolution to cause a significant error.

    ! The correlation function method is from astro-ph/0601594, non-perturbative in the deflection variance and to
    ! second order in the anisotropic deflection correlation C_{gl,2}.

    module lensing
    use precision
    use results
    use constants, only: const_pi, const_twopi
    use MathUtils, only: Gauss_Legendre
    implicit none
    integer, parameter :: lensing_method_curv_corr = 1, lensing_method_flat_corr = 2, &
        lensing_method_harmonic = 3, lensing_method_curv_corr_full = 4, lensing_method_optimized = 5

    integer :: lensing_method = lensing_method_optimized

    real(dl) :: lensing_sanity_check_amplitude = 1e-7_dl

    real(dl) :: ALens_Fiducial = 0._dl
    ! Change from zero to set lensing smoothing by scaling amplitude of fiducial template

    private

    real(dl), parameter :: low_l_ee_lensing_taper_lmin = 2._dl
    real(dl), parameter :: low_l_ee_lensing_taper_lmax = 20._dl
    integer, parameter :: default_lensing_extrap_lmax_margin = 750
    integer, parameter :: lensing_extrap_lmax_min = 3000

    ! Bessel function tables for the flat-sky approximation
    real(dl), parameter :: dbessel = 0.05_dl
    integer, parameter :: maxbessel = 10
    real(dl), dimension(:, :), allocatable :: Bess, ddBess

    ! Lensed spectra are calculated for channels (u, v, kind): the lensed cross-spectrum <V^*_lm W_lm> of fields V and
    ! W with spins u and v. The kind is that of the unlensed fields and spectrum: 1 TT, 2 EE-BB, 3 EE+BB, 4 TE (fields
    ! T, P^* = -(Q-iU) with spin -2 and harmonic coefficients E-iB, and P = -(Q+iU) with spin 2; the first is T for TT
    ! and P^* otherwise, the second T, P, P^* or T by kind). If u or v is not the spin of the unlensed field below, V or
    ! W is the remapped spin-raised or lowered derivative of the field.
    integer, parameter :: channel_s1(4) = [0, -2, -2, -2], channel_s2(4) = [0, 2, -2, 0]
    integer, parameter :: n_lensed = 4, n_grad = 9, n_gradgrad = 12
    integer, parameter :: lensed_channels(3, n_lensed) = reshape( &
        [0, 0, 1, -2, -2, 3, -2, 2, 2, -2, 0, 4], [3, n_lensed])
    integer, parameter :: grad_channels(3, n_grad) = reshape( &
        [1, 0, 1, -1, 2, 2, -3, 2, 2, -1, -2, 3, -3, -2, 3, -1, 0, 4, -3, 0, 4, 1, 1, 1, 1, -1, 1], [3, n_grad])
    integer, parameter :: gradgrad_channels(3, n_gradgrad) = reshape( &
        [1, 1, 1, 1, -1, 1, -1, -1, 3, -3, -3, 3, -1, -3, 3, -1, 1, 2, -1, 3, 2, -3, 3, 2, &
        -1, -1, 4, -1, 1, 4, -3, -1, 4, -3, 1, 4], [3, n_gradgrad])

    public lens_Cls, lensing_method, lensing_method_flat_corr, &
        lensing_method_curv_corr, lensing_method_harmonic, lensing_method_curv_corr_full, lensing_method_optimized, &
        ALens_Fiducial, lensing_sanity_check_amplitude, lensClsWithSpectrum, SetLensingPotentialSpectrum, &
        GetLensedCGrads, GetLensedCGradGrads

    contains

    subroutine lens_Cls(State)
    class(CAMBdata) :: State
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call CalcLensedCls(State, CPP, State%CLdata%lmax_lensed, State%CLdata%Cl_lensed)

    end subroutine lens_Cls

    subroutine lensClsWithSpectrum(State, CPP, lensedCls, lmax_lensed)
    ! Get lensed CL using CPP as the lensing spectrum
    ! CPP is [L(L+1)]^2C_phi_phi/2/pi
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    real(dl) :: lensedCls(4, 0:State%CP%Max_l)
    integer :: lmax_lensed
    real(dl), allocatable :: Cl_lensed(:, :)

    lmax_lensed = 0
    if (.not. allocated(State%CLdata%Cl_scalar)) then
        call GlobalError('CMB power spectra have not been calculated', error_unsupported_params)
        return
    end if
    call CalcLensedCls(State, CPP, lmax_lensed, Cl_lensed)
    if (global_error_flag == 0) lensedCls(:, State%CP%Min_l:lmax_lensed) = transpose(Cl_lensed)

    end subroutine lensClsWithSpectrum

    subroutine CalcLensedCls(State, CPP, lmax_lensed, Cl_lensed)
    ! Lensed TT, EE, BB, TE for lensing potential [L(L+1)]^2 C_L_phi_phi/2pi = CPP, and the largest L calculated
    class(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(out) :: lmax_lensed
    real(dl), allocatable, intent(inout) :: Cl_lensed(:, :)
    integer :: ix, lmin, l
    real(dl), allocatable :: corr(:, :)
    type(lSamples) :: lSamp

    select case (lensing_method)
    case (lensing_method_curv_corr, lensing_method_flat_corr, lensing_method_curv_corr_full, lensing_method_optimized)
    case (lensing_method_harmonic)
        call GlobalError('lensing_method 3 (harmonic) has been removed as inaccurate, use the default method', &
            error_unsupported_params)
        return
    case default
        call GlobalError('Unknown lensing_method', error_unsupported_params)
        return
    end select

    ! (the samples of the CMB spectra, not those only added for redshift windows)
    lSamp = State%CLdata%CTransScal%ls%CMBSamples()
    associate(CP => State%CP, Cl_scalar => State%CLdata%Cl_scalar)
        ix = lSamp%nl - 1
        do while (lSamp%l(ix) > CP%Max_l - (CP%lens_output_margin - lens_convolution_gap))
            ix = ix - 1
        end do
        lmax_lensed = max(lSamp%l(ix), CP%Max_l - CP%lens_output_margin)
        lmin = CP%Min_l
        if (allocated(Cl_lensed)) deallocate(Cl_lensed)
        allocate(Cl_lensed(lmin:lmax_lensed, 4), corr(0:lmax_lensed, n_lensed))
        call LensedChannelSpectra(State, CPP, lensed_channels, lensing_method == lensing_method_flat_corr, &
            lmax_lensed, corr)
        do l = lmin, lmax_lensed
            Cl_lensed(l, CT_Temp) = Cl_scalar(l, C_Temp) + corr(l, 1)
            Cl_lensed(l, CT_E) = Cl_scalar(l, C_E) + (corr(l, 2) + corr(l, 3))/2
            Cl_lensed(l, CT_B) = (corr(l, 2) - corr(l, 3))/2
            Cl_lensed(l, CT_Cross) = Cl_scalar(l, C_Cross) + corr(l, 4)
        end do
    end associate

    end subroutine CalcLensedCls

    subroutine LensedChannelSpectra(State, CPP, channels, flat_sky, lmax_out, corr)
    ! Lensed-minus-unlensed spectra corr(L, c) (with L(L+1)/2pi factor) of each channel c, divided by the product of
    ! the harmonic weights of its derivatives (zero if that is zero)
    class(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    integer, intent(in) :: channels(:, :), lmax_out
    logical, intent(in) :: flat_sky
    real(dl), intent(out) :: corr(0:lmax_out, size(channels, 2))
    integer :: l, c, lmin, lmax, lmax_phi, nchannels
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:), spectra(:, :), weights(:, :), source(:, :)

    corr = 0
    nchannels = size(channels, 2)
    lmin = State%CP%Min_l
    lmax = LensingExtrapLmax(State)
    ! The lensing potential is needed to larger L than the unlensed spectra, as the deflection variance sigma_>^2 from
    ! smaller-scale lenses reduces the lensed C_l by a fraction l(l+1) sigma_>^2/2, which decreases slowly with
    ! lmax_phi (as about 1/lmax_phi^1.6, 1e-3 at l = 3500 for lmax_phi = 7000).
    lmax_phi = max(lmax, lmax_extrap_lensing)
    allocate(Cphil3(lmin:lmax_phi), CTT(lmin:lmax), CTE(lmin:lmax), CEE(lmin:lmax))
    call PrepareLensedCLSpectra(State, State%CLdata, lmin, lmax, lmax_phi, flat_sky, CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return

    allocate(spectra(0:lmax, 4), source=0._dl)
    spectra(lmin:, 1) = CTT
    do l = max(2, lmin), lmax
        spectra(l, 2:4) = [CEE(l), CEE(l), CTE(l)]
    end do
    allocate(weights(0:lmax, nchannels), source(nchannels, 0:lmax))
    do c = 1, nchannels
        weights(:, c) = SpinWeight(channel_s1(channels(3, c)), channels(1, c))* &
            SpinWeight(channel_s2(channels(3, c)), channels(2, c))
        source(c, :) = weights(:, c)*spectra(:, channels(3, c))
    end do
    call LensedSpinCorrelationTransforms(State, nchannels, channels(1, :), channels(2, :), flat_sky, source, Cphil3, &
        lmin, lmax, lmax_phi, lmax_out, corr)
    do c = 1, nchannels
        do l = 0, lmax_out
            if (weights(l, c) /= 0) &
                corr(l, c) = corr(l, c)*(l*(l + 1)*(const_twopi/OutputDenominator))/weights(l, c)
        end do
    end do

    contains

    function SpinWeight(s, u) result(w)
    ! Harmonic weights of the derivative taking spin s to spin u = s +- 1: sqrt(l(l+1) - s(s+1)) (eth) and
    ! -sqrt(l(l+1) - s(s-1)) (ethbar), or +-l on the flat sky. One if there is no derivative (u = s).
    integer, intent(in) :: s, u
    real(dl) :: w(0:lmax)
    integer :: l

    if (u == s) then
        w = 1
    else
        do l = 0, lmax
            w(l) = (u - s)*sqrt(max(0._dl, LFactor(l, flat_sky) - merge(0, s*u, flat_sky)))
        end do
    end if

    end function SpinWeight

    end subroutine LensedChannelSpectra

    pure real(dl) function LFactor(l, flat_sky)
    integer, intent(in) :: l
    logical, intent(in) :: flat_sky

    LFactor = real(l, dl)*merge(l, l + 1, flat_sky)

    end function LFactor

    pure function LowLEELensingTaper(l) result(taper)
    integer, intent(in) :: l
    real(dl) :: taper, x

    x = (real(l, dl) - low_l_ee_lensing_taper_lmin)/ &
        (low_l_ee_lensing_taper_lmax - low_l_ee_lensing_taper_lmin)
    taper = max(0._dl, min(1._dl, x))
    taper = taper**2*(3._dl - 2._dl*taper)

    end function LowLEELensingTaper

    integer function LensingExtrapLmax(State) result(lmax)
    class(CAMBdata), intent(in) :: State
    integer :: extrap_margin, output_lmax
    real(dl) :: LensAccuracyBoost

    output_lmax = State%CP%Max_l - State%CP%lens_output_margin
    LensAccuracyBoost = State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    extrap_margin = max(default_lensing_extrap_lmax_margin, ceiling((0.45_dl*output_lmax + 400._dl)*LensAccuracyBoost))

    ! B modes at all L are generated from the peak of the E-mode power, even if output_lmax is small
    lmax = max(output_lmax + lens_convolution_gap + extrap_margin, lensing_extrap_lmax_min)
    lmax = min(lmax_extrap_lensing, lmax)
    lmax = max(lmax, State%CP%Max_l)

    end function LensingExtrapLmax

    subroutine SetLensingPotentialSpectrum(State, CPP)
    class(CAMBdata), intent(in) :: State
    real(dl), intent(out) :: CPP(0:State%CP%Max_l)
    integer :: l

    do l = State%CP%Min_l, State%CP%Max_l
        ! Cl_scalar(l,1,C_Phi) is l^4 C_phi_phi.
        CPP(l) = State%CLdata%Cl_scalar(l, C_Phi)*(l + 1)**2/real(l, dl)**2/const_twopi
    end do

    end subroutine SetLensingPotentialSpectrum

    pure function LensingClWeight(l, flat_sky) result(sc)
    ! Weight of each l in the correlation function integrands: sum_l (2l+1)/4pi on the
    ! curved sky, int l dl/2pi in the flat-sky approximation. The 2pi/(l(l+1)) undoes the
    ! l(l+1)/2pi in the stored spectra.
    integer, intent(in) :: l
    logical, intent(in) :: flat_sky
    real(dl) :: sc

    sc = merge(real(l, dl), l + 0.5_dl, flat_sky)/(l*(l + 1))

    end function LensingClWeight

    pure function LensingPhiWeight(l, flat_sky) result(sc)
    ! Weight turning CPP = [l(l+1)]^2 C_l^phiphi/2pi into the deflection correlation
    ! integrand: (2l+1)l(l+1)C_l^phiphi/4pi on the curved sky, l^3 C_l^phiphi/2pi flat.
    integer, intent(in) :: l
    logical, intent(in) :: flat_sky
    real(dl) :: sc

    if (flat_sky) then
        sc = l/real((l + 1)**2, dl)
    else
        sc = (l + 0.5_dl)/real((l + 1)*l, dl)
    end if

    end function LensingPhiWeight

    subroutine PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax_phi, flat_sky, CPP, Cphil3, CTT, CEE, CTE)
    ! Weighted unlensed spectra and lensing potential entering the correlation function
    ! integrands, extended above CP%Max_l using the (rescaled) high-L template. The unlensed spectra are for l <= lmax,
    ! the lensing potential for l <= lmax_phi, where lmax_phi >= lmax.
    ! Sets global error if the lensing spectrum is unrealistically large.
    class(CAMBdata), target :: State
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: lmin, lmax, lmax_phi
    logical, intent(in) :: flat_sky ! use the flat-sky rather than curved-sky l weights
    real(dl), intent(in) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    real(dl), intent(out) :: Cphil3(lmin:lmax_phi), CTT(lmin:lmax), CEE(lmin:lmax), CTE(lmin:lmax)
    integer :: l
    real(dl) :: sc, fac, fac2, fac3, tail_te_fac, template_l_scale, template_tt, template_ee, r_cut
    real(dl) :: tail(State%CP%Max_l + 1:max(lmax, State%CP%Max_l + 1), 3)
    real(dl) :: phi_tail(State%CP%Max_l + 1:max(lmax_phi, State%CP%Max_l + 1))
    logical :: fitted, phi_fitted, ee_from_tt
    real(dl), parameter :: te_decay_l = 150._dl

    call CheckLoadedHighLTemplate() ! (CAMB_FreeGlobalMemory may have been called since the C_l were calculated)
    associate(CP => State%CP)
        do l = lmin, CP%Max_l
            Cphil3(l) = CPP(l)*LensingPhiWeight(l, flat_sky)
            fac = LensingClWeight(l, flat_sky)
            CTT(l) = CL%Cl_scalar(l, C_Temp)*fac
            CEE(l) = CL%Cl_scalar(l, C_E)*fac
            ! When only integrating small angles, taper out the reionization-bump EE: its low-L lensed BB contribution
            ! is otherwise window-sensitive (does not converge with the integration range for high tau)
            if (.not. CP%Accuracy%AccurateBB) CEE(l) = CEE(l)*LowLEELensingTaper(l)
            CTE(l) = CL%Cl_scalar(l, C_Cross)*fac
        end do
        if (CP%Max_l >= 10 .and. Cphil3(10) > lensing_sanity_check_amplitude) then
            call GlobalError('You need to normalize realistically to use lensing. ' &
                // 'See https://cosmocoffee.info/viewtopic.php?t=94')
            return
        end if
        if (lmax_phi > CP%Max_l) then
            ! The lensing potential has no acoustic phase, but its high-L slope depends on the model (e.g.
            ! linear vs non-linear lensing), so its amplitude and slope are fitted (FitPhiTail).
            call FitPhiTail(CPP, CP%Max_l, lmax_phi, phi_tail, phi_fitted)
            if (highL_CL_template(CP%Max_l, C_Phi) > 0) then
                fac = Cphil3(CP%Max_l)/(LensingPhiWeight(CP%Max_l, flat_sky)*highL_CL_template(CP%Max_l, C_Phi))
            else
                fac = 0 ! (custom) template with no lensing potential at Max_l: no tail
            end if
            do l = CP%Max_l + 1, lmax_phi
                if (phi_fitted) then
                    Cphil3(l) = phi_tail(l)*LensingPhiWeight(l, flat_sky)
                else
                    Cphil3(l) = highL_CL_template(l, C_Phi)*fac*LensingPhiWeight(l, flat_sky)
                end if
            end do
            if (.not. (Cphil3(CP%Max_l + 1) <= 1e-7_dl)) then
                ! (the fitted tail follows the model, so this can also be an unstable model rather than the template)
                call GlobalError('Lensing potential above max_l is unrealistically large (or the high-L template ' &
                    // 'is not dimensionless)', error_unsupported_params)
                return
            end if
        end if
        if (lmax > CP%Max_l) then
            ! The template is the Planck 2018 fiducial model, with acoustic peaks at about l/template_l_scale
            ! in this model. A tail matched only at CP%Max_l is biased by the local peak phase, and the
            ! short-range correlation-function lensing rings from any mismatch into the top few hundred
            ! output L. So fit the template to the model over the last few acoustic peaks (FitTemplateTail).
            template_l_scale = State%lensing_template_l_scale()
            call FitTemplateTail(CL, CP%Max_l, template_l_scale, tail, fitted)
            l = CP%Max_l
            if (.not. fitted) then
                ! too few multipoles to fit, or the template is not usable for a fit: match amplitudes at CP%Max_l.
                ! Where the template EE is not consistent with the model (it is inaccurate above L ~ 6000, and goes
                ! negative at L ~ 7000-7300), use the TT template shape for EE, and decay the model's TE
                ! correlation coefficient at CP%Max_l, rather than dividing by a template value near zero.
                template_tt = HighLTemplateAt(l/template_l_scale, C_Temp)
                template_ee = HighLTemplateAt(l/template_l_scale, C_E)
                fac2 = CL%Cl_scalar(l, C_Temp)/template_tt
                ee_from_tt = .not. (template_ee/template_tt > &
                    0.2_dl*CL%Cl_scalar(l, C_E)/CL%Cl_scalar(l, C_Temp))
                if (ee_from_tt) then
                    fac3 = CL%Cl_scalar(l, C_E)/template_tt
                    r_cut = CL%Cl_scalar(l, C_Cross) &
                        /sqrt(max(tiny(1._dl), CL%Cl_scalar(l, C_Temp)*CL%Cl_scalar(l, C_E)))
                    r_cut = max(-0.99_dl, min(0.99_dl, r_cut))
                else
                    fac3 = CL%Cl_scalar(l, C_E)/template_ee
                end if
                tail_te_fac = sqrt(max(0._dl, fac2*fac3))
            end if
            do l = CP%Max_l + 1, lmax
                ! Fill in tail from template
                sc = LensingClWeight(l, flat_sky)
                if (.not. fitted) then
                    tail(l, 1) = HighLTemplateAt(l/template_l_scale, C_Temp)*fac2
                    if (ee_from_tt) then
                        tail(l, 2) = HighLTemplateAt(l/template_l_scale, C_Temp)*fac3
                        tail(l, 3) = r_cut*exp(-(l - CP%Max_l)/te_decay_l)*sqrt(max(0._dl, tail(l, 1)*tail(l, 2)))
                    else
                        tail(l, 2) = HighLTemplateAt(l/template_l_scale, C_E)*fac3
                        tail(l, 3) = HighLTemplateAt(l/template_l_scale, C_Cross)*tail_te_fac
                    end if
                end if
                CTT(l) = tail(l, 1)*sc
                CEE(l) = tail(l, 2)*sc
                CTE(l) = tail(l, 3)*sc
            end do
        end if
        if (ALens_Fiducial > 0) then
            do l = 2, min(lmax_phi, lmax_extrap_lensing)
                Cphil3(l) = LensingPhiWeight(l, flat_sky)*highL_CL_template(l, C_Phi)*ALens_Fiducial
            end do
        end if
    end associate

    end subroutine PrepareLensedCLSpectra

    subroutine FitPhiTail(CPP, lcut, lmax, tail, fitted)
    ! Lensing potential above lcut from the high-L template, with log(CPP/template) fitted by a straight
    ! line in log(l) (a power law in l; index clipped) over the last (up to) 600 multipoles below lcut, and the
    ! residual at lcut decaying over blend_l so the tail is continuous. A power law rather than exponential
    ! correction extrapolates well over the thousands of L above lcut (e.g. for linear lensing, which falls more
    ! steeply than the non-linear template). The index is usually below 0.2, but can be large for a supplied spectrum
    ! that is rising relative to the template at lcut (e.g. a residual after delensing), which would then be
    ! unrealistically large at L >> lcut, so the index is at most max_far_index above far_fac*lcut.
    ! fitted is false (tail not set) if lcut is too low to fit or beyond the (extended) template, or the spectra
    ! are not positive.
    ! The python version in correlations._extrapolate_lensing_inputs should give the same result.
    integer, intent(in) :: lcut, lmax
    real(dl), intent(in) :: CPP(0:lcut)
    real(dl), intent(inout) :: tail(lcut + 1:)
    logical, intent(out) :: fitted
    integer, parameter :: fit_window = 600, min_fit_l = 200
    real(dl), parameter :: blend_l = 150._dl, max_index = 3._dl, far_fac = 1.2_dl, max_far_index = 0.25_dl
    integer :: l0, l
    real(dl) :: x, y, sx, sxx, sy, sxy, n, b, c0, jump

    fitted = .false.
    l0 = max(min_fit_l, lcut - min(fit_window, lcut - min_fit_l))
    if (lcut - l0 < 100 .or. lcut >= lmax_extrap_lensing) return
    if (any(CPP(l0:lcut) <= 0) .or. any(highL_CL_template(l0:min(lmax, lmax_extrap_lensing), C_Phi) <= 0)) return
    fitted = .true.
    sx = 0
    sxx = 0
    sy = 0
    sxy = 0
    do l = l0, lcut
        x = log(real(l, dl)/lcut)
        y = log(CPP(l)/highL_CL_template(l, C_Phi))
        sx = sx + x
        sxx = sxx + x**2
        sy = sy + y
        sxy = sxy + x*y
    end do
    n = lcut - l0 + 1
    b = (n*sxy - sx*sy)/(n*sxx - sx**2)
    c0 = (sy - b*sx)/n
    jump = log(CPP(lcut)/highL_CL_template(lcut, C_Phi)) - c0
    b = max(-max_index, min(max_index, b))
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do l = lcut + 1, ubound(tail, 1)
        tail(l) = highL_CL_template(min(l, lmax_extrap_lensing), C_Phi)* &
            exp(c0 + b*log(min(real(l, dl)/lcut, far_fac)) &
            + min(b, max_far_index)*log(max(real(l, dl)/lcut, far_fac)/far_fac) + jump*exp(-(l - lcut)/blend_l))
    end do
    !$OMP END PARALLEL DO

    end subroutine FitPhiTail

    subroutine FitTemplateTail(CL, lcut, s, tail, fitted)
    ! Unlensed TT, EE, TE above lcut from the high-L template, evaluated at (l - delta)/s for acoustic scale
    ! ratio s, fitted to the model over the last (up to) 600 multipoles below lcut:
    ! - TT and EE: log(C_l/template) fitted by a straight line in l (amplitude and damping slope), with the
    !   residual at lcut decaying over blend_l so the tail is continuous; for EE also the shift delta in l
    !   (phase) that best fits, since baryon density changes the phase of the peaks
    ! - TE: correlation coefficient TE/sqrt(TT EE) fitted as a linear combination of the template's (at the EE
    !   shift), its derivative and a constant, again with the residual at lcut decaying over blend_l.
    ! fitted is false (tail not set) if lcut is too low to fit, the fit window extends beyond the template, or the
    ! template is not positive where it is fitted (the template EE goes slightly negative at L ~ 7000-7300).
    ! The python version in correlations._extrapolate_lensing_inputs should give the same result.
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: lcut
    real(dl), intent(in) :: s
    real(dl), intent(inout) :: tail(lcut + 1:, :)
    logical, intent(out) :: fitted
    integer, parameter :: fit_window = 600, min_fit_l = 200, max_shift = 40, cols(2) = [C_Temp, C_E]
    real(dl), parameter :: blend_l = 150._dl, max_slope = 3e-3_dl
    integer :: l0, l, i, k
    real(dl) :: c0(2), b(2), jump(2), shift(2), rss(-1:1), best, den, w, r_jump, r_pred
    real(dl) :: A(3, 3), rhs(3), basis(3), coef(3)
    real(dl), allocatable :: log_cl(:), log_template(:)

    fitted = .false.
    l0 = max(min_fit_l, lcut - min(fit_window, lcut - min_fit_l))
    if (lcut - l0 < 100) return
    if (any(CL%Cl_scalar(l0:lcut, C_Temp) <= 0) .or. any(CL%Cl_scalar(l0:lcut, C_E) <= 0)) return
    ! (beyond the template the fit would be to a constant, and the TE normal equations singular)
    if ((lcut + max_shift + 1)/s >= lmax_extrap_highl - 1) return
    i = int((lcut + max_shift + 1)/s) + 1
    l = max(2, min(i, int((l0 - max_shift - 1)/s)))
    if (any(highL_CL_template(l:i, C_Temp) <= 0) .or. any(highL_CL_template(l:i, C_E) <= 0)) return
    fitted = .true.

    shift(1) = 0
    ! EE shift: best on a grid of integer shifts, refined by a parabola through the neighbouring values
    allocate(log_cl(l0:lcut), log_template(l0 - max_shift:lcut + max_shift))
    log_cl = log(CL%Cl_scalar(l0:lcut, C_E))
    do l = l0 - max_shift, lcut + max_shift
        log_template(l) = log(HighLTemplateAt(l/s, C_E))
    end do
    best = huge(1._dl)
    shift(2) = -max_shift
    do i = -max_shift, max_shift
        call LineFit(log_cl - log_template(l0 - i:lcut - i), c0(2), b(2), rss(0))
        if (rss(0) < best) then
            best = rss(0)
            shift(2) = i
        end if
    end do
    if (abs(shift(2)) < max_shift) then
        do i = -1, 1
            k = nint(shift(2)) + i
            call LineFit(log_cl - log_template(l0 - k:lcut - k), c0(2), b(2), rss(i))
        end do
        den = rss(-1) - 2*rss(0) + rss(1)
        if (den > 0) shift(2) = shift(2) + (rss(-1) - rss(1))/(2*den)
    end if
    do k = 1, 2
        do l = l0, lcut
            log_cl(l) = log(CL%Cl_scalar(l, cols(k))/HighLTemplateAt((l - shift(k))/s, cols(k)))
        end do
        call LineFit(log_cl, c0(k), b(k), rss(0))
        jump(k) = log_cl(lcut) - c0(k)
        b(k) = max(-max_slope, min(max_slope, b(k)))
    end do

    ! TE correlation coefficient, normal equations for the three basis functions
    A = 0
    rhs = 0
    do l = l0, lcut
        call TEBasis((l - shift(2))/s, basis)
        do i = 1, 3
            A(:, i) = A(:, i) + basis*basis(i)
        end do
        rhs = rhs + basis*CL%Cl_scalar(l, C_Cross)/sqrt(CL%Cl_scalar(l, C_Temp)*CL%Cl_scalar(l, C_E))
    end do
    call Solve3(A, rhs, coef)
    call TEBasis((lcut - shift(2))/s, basis)
    r_jump = CL%Cl_scalar(lcut, C_Cross)/sqrt(CL%Cl_scalar(lcut, C_Temp)*CL%Cl_scalar(lcut, C_E)) &
        - dot_product(basis, coef)

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(k, w, basis, r_pred)
    do l = lcut + 1, ubound(tail, 1)
        w = exp(-(l - lcut)/blend_l)
        do k = 1, 2
            tail(l, k) = HighLTemplateAt((l - shift(k))/s, cols(k))*exp(c0(k) + b(k)*(l - lcut) + jump(k)*w)
        end do
        call TEBasis((l - shift(2))/s, basis)
        r_pred = dot_product(basis, coef) + r_jump*w
        r_pred = max(-0.99_dl, min(0.99_dl, r_pred))
        tail(l, 3) = r_pred*sqrt(max(0._dl, tail(l, 1)*tail(l, 2)))
    end do
    !$OMP END PARALLEL DO

    contains

    subroutine LineFit(y, c0, b, rss)
    ! least-squares straight line c0 + b*(l - lcut) for y = log(C_l/template), l = l0..lcut
    real(dl), intent(in) :: y(l0:lcut)
    real(dl), intent(out) :: c0, b, rss
    real(dl) :: x, sx, sxx, sy, sxy, n
    integer :: l

    sx = 0
    sxx = 0
    sy = 0
    sxy = 0
    do l = l0, lcut
        x = l - lcut
        sx = sx + x
        sxx = sxx + x**2
        sy = sy + y(l)
        sxy = sxy + x*y(l)
    end do
    n = lcut - l0 + 1
    b = (n*sxy - sx*sy)/(n*sxx - sx**2)
    c0 = (sy - b*sx)/n
    rss = 0
    do l = l0, lcut
        rss = rss + (y(l) - c0 - b*(l - lcut))**2
    end do

    end subroutine LineFit

    subroutine TEBasis(lt, basis)
    ! template correlation coefficient, its change over one multipole of the model, and a constant
    real(dl), intent(in) :: lt
    real(dl), intent(out) :: basis(3)

    basis(1) = TemplateR(lt)
    basis(2) = TemplateR(lt + 0.5_dl/s) - TemplateR(lt - 0.5_dl/s)
    basis(3) = 1

    end subroutine TEBasis

    real(dl) function TemplateR(lt)
    ! template correlation coefficient (zero where the template EE is not positive)
    real(dl), intent(in) :: lt
    real(dl) :: TTEE

    TTEE = HighLTemplateAt(lt, C_Temp)*HighLTemplateAt(lt, C_E)
    if (TTEE > 0) then
        TemplateR = max(-1._dl, min(1._dl, HighLTemplateAt(lt, C_Cross)/sqrt(TTEE)))
    else
        TemplateR = 0
    end if

    end function TemplateR

    subroutine Solve3(A, rhs, x)
    ! Gaussian elimination with partial pivoting for a 3x3 system
    real(dl), intent(in) :: A(3, 3), rhs(3)
    real(dl), intent(out) :: x(3)
    real(dl) :: M(3, 4), row(4)
    integer :: i, j, p

    M(:, 1:3) = A
    M(:, 4) = rhs
    do i = 1, 3
        p = i - 1 + maxloc(abs(M(i:3, i)), 1)
        if (p /= i) then
            row = M(i, :)
            M(i, :) = M(p, :)
            M(p, :) = row
        end if
        do j = i + 1, 3
            M(j, i:4) = M(j, i:4) - M(j, i)/M(i, i)*M(i, i:4)
        end do
    end do
    do i = 3, 1, -1
        x(i) = (M(i, 4) - dot_product(M(i, i + 1:3), x(i + 1:3)))/M(i, i)
    end do

    end subroutine Solve3

    end subroutine FitTemplateTail

    pure subroutine CanonicalWignerIndices(m, mp, a, b, phase)
    ! d^l_{m mp} = phase * d^l_{a b} with a = max(|m|,|mp|) >= 0, using
    ! d_{m mp} = (-1)^(m-mp) d_{mp m} = (-1)^(m-mp) d_{-m,-mp} = d_{-mp,-m}
    integer, intent(in) :: m, mp
    integer, intent(out) :: a, b
    real(dl), intent(out) :: phase

    phase = 1._dl
    if (abs(m) >= abs(mp)) then
        a = m
        b = mp
        if (m < 0) then
            a = -m
            b = -mp
            if (mod(abs(m - mp), 2) == 1) phase = -1._dl
        end if
    else if (mp > 0) then
        a = mp
        b = m
        if (mod(abs(m - mp), 2) == 1) phase = -1._dl
    else
        a = -mp
        b = -m
    end if

    end subroutine CanonicalWignerIndices

    subroutine LensedSpinCorrelationTransforms(State, nchannels, channel_u, channel_v, flat_sky, source, Cphil3, &
        lmin, lmax_sum, lmax_phi, lmax_out, transforms)
    ! For each channel c with spins (u, v) = (channel_u(c), channel_v(c)) the lensed-minus-unlensed correlation
    ! function is
    !   chi_c(beta) = sum_l source(c, l) [ (exp(-l(l + 1) sigma^2/2) (1 + A^2/4) - 1) d^l_{uv}
    !                 + exp(-l(l+1) sigma^2/2) (A/2 (d^l_{u+1,v-1} + d^l_{u-1,v+1})
    !                                           + A^2/8 (d^l_{u+2,v-2} + d^l_{u-2,v+2})) ]
    ! with A = l(l+1) C_gl,2(beta)/2, i.e. the deflection variance sigma^2 = C_gl(0) - C_gl(beta) kept
    ! non-perturbatively and C_gl,2 to second order; source(c, l) is (2l+1)/4pi times the unlensed spectrum and
    ! any l-dependent weights, for l <= lmax_sum. The deflection correlations are summed to lmax_phi >= lmax_sum.
    ! Returns transforms(L, c) = sum_i w_i chi_c(beta_i) d^L_{uv}(beta_i) over the
    ! Gauss-Legendre points (with weights w_i), for beta < pi/32 with a taper unless AccurateBB.
    ! The Wigner d^l_{ab} are generated by three-term recurrences in l, for blocks of points at once.
    ! The flat-sky limit is the same with d^l_{ab}(beta) -> J_{b-a}(l beta), l(l+1) -> l^2 and sin(beta) -> beta.
    type(CAMBdata), target :: State
    integer, intent(in) :: nchannels, lmin, lmax_sum, lmax_phi, lmax_out
    integer, intent(in) :: channel_u(nchannels), channel_v(nchannels)
    logical, intent(in) :: flat_sky
    real(dl), intent(in) :: source(nchannels, 0:lmax_sum), Cphil3(lmin:lmax_phi)
    real(dl), intent(out) :: transforms(0:lmax_out, nchannels)
    integer, parameter :: nblock = 32 ! integration points processed together (vectorized)
    ! Largest number of groups of blocks, each summed separately. The groups do not depend on the number of threads, so
    ! neither does the order of the sums, and they can be given to threads dynamically (cores may have different speeds).
    integer, parameter :: max_groups = 64
    integer :: l, i, j, c, n, p, k, s, ib, nblocks, ngroups, group, npairs, npoints, imin
    integer :: a, b, amax, nout, max_pairs, lmax_defl
    integer :: ix(-2:2), pair_ix(nchannels, -2:2), out_pair(nchannels)
    integer, allocatable :: pair_a(:), pair_b(:)
    real(dl) :: pair_phase(nchannels, -2:2), phase, w(-2:2)
    real(dl) :: LensAccuracyBoost, sampling_factor, range_fac, theta_max, xmin, xtaper_start, apodize_theta_width
    real(dl) :: taper, fac, sigma2_highl
    real(dl), dimension(nblock) :: x, theta, weight, cos_half, sin_half, sigma2, Cg2, expsig, expl, facexp, aniso
    real(dl), dimension(nblock) :: k0, k1, k2
    real(dl), allocatable :: xvals(:), weights(:)
    real(dl), allocatable :: lfacs(:), pair_norm(:), rec_x(:, :), rec_c(:, :), rec_b(:, :), d(:, :, :), chi(:, :)
    real(dl), allocatable :: defl_x(:), defl_c(:), defl_b(:)
    real(dl), dimension(nblock, 0:1) :: d11, dm11
    real(dl), allocatable :: lens_contrib(:, :, :)
    type(TTimer) :: Timer

    associate(CP => State%CP)
        ! (fewer points than lmax_sum would be aliased)
        LensAccuracyBoost = max(0.8_dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost)
        sampling_factor = 1.4_dl*LensAccuracyBoost
        npoints = int(sampling_factor*lmax_sum) + 1
        allocate(xvals(npoints), weights(npoints))
        call Gauss_Legendre(xvals, weights, npoints)
        if (.not. CP%Accuracy%AccurateBB) then
            range_fac = max(1._dl, 32._dl/LensAccuracyBoost)
            theta_max = const_pi/range_fac
            xmin = cos(theta_max)
            ! only use nodes above xmin
            imin = npoints + 1
            do while (imin > 1)
                if (xvals(imin - 1) < xmin) exit
                imin = imin - 1
            end do
            ! C2 taper over a fixed angular width. This damps short-range ringing
            ! without tying the window shape to the local Gauss-Legendre point spacing.
            ! At most a quarter of the range, else low-lmax BB is biased by the window.
            apodize_theta_width = min(theta_max/4, 48._dl*const_pi/lmax_sum)
            xtaper_start = cos(theta_max - apodize_theta_width)
        else
            imin = 1
            theta_max = const_pi
            apodize_theta_width = 0._dl
            xtaper_start = -1._dl
        end if
    end associate

    allocate(lfacs(0:lmax_sum))
    do l = 0, lmax_sum
        lfacs(l) = LFactor(l, flat_sky)
    end do

    ! The kernel needs d^l_{u+n,v-n}, |n| <= 2, for each channel; map these to distinct canonical d^l_{ab}, a >= |b|,
    ! each computed by the recurrence in l.
    max_pairs = 5*nchannels
    allocate(pair_a(max_pairs), pair_b(max_pairs), pair_norm(max_pairs))
    npairs = 0
    do c = 1, nchannels
        do n = -2, 2
            call CanonicalWignerIndices(channel_u(c) + n, channel_v(c) - n, a, b, phase)
            if (flat_sky) then
                a = a - b ! only the difference matters, see FlatRow
                b = 0
            end if
            pair_phase(c, n) = phase
            call AddPair(a, b, pair_ix(c, n))
        end do
    end do
    ! d^{l+1}_{ab} = (rec_x(l) x + rec_c(l)) d^l_{ab} + rec_b(l) d^{l-1}_{ab}, from l = a where
    ! d^a_{ab} = (-1)^(a-b) sqrt((2a)!/((a+b)!(a-b)!)) cos(beta/2)^(a+b) sin(beta/2)^(a-b)
    allocate(rec_x(npairs, 0:lmax_sum), rec_c(npairs, 0:lmax_sum), rec_b(npairs, 0:lmax_sum))
    do p = 1, npairs
        a = pair_a(p)
        b = pair_b(p)
        pair_norm(p) = (-1)**(a - b)*exp((log_gamma(2._dl*a + 1) - log_gamma(a + b + 1._dl) &
            - log_gamma(a - b + 1._dl))/2)
    end do
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(l, p, a, b, fac)
    do l = 0, lmax_sum
        rec_x(:, l) = 0
        rec_c(:, l) = 0
        rec_b(:, l) = 0
        do p = 1, npairs
            a = pair_a(p)
            b = pair_b(p)
            if (l == 0 .and. a == 0) rec_x(p, 0) = 1
            if (l < max(a, 1) .or. l == lmax_sum) cycle
            fac = real(l, dl)*sqrt(real(l + 1 - a, dl)*(l + 1 + a)*real(l + 1 - b, dl)*(l + 1 + b))
            rec_x(p, l) = (2*l + 1)*lfacs(l)/fac
            rec_c(p, l) = -(2*l + 1)*a*b/fac
            rec_b(p, l) = -(l + 1)*sqrt(real(l - a, dl)*(l + a)*real(l - b, dl)*(l + b))/fac
        end do
    end do
    !$OMP END PARALLEL DO

    ! The integration (exact up to degree 2*npoints - 1) would alias power scattered to high l by lenses at higher L
    ! than about npoints onto the output L. These lenses do not scatter significant power directly to L <= lmax_out,
    ! and are uncorrelated between integration points, so only include their total deflection variance.
    lmax_defl = min(lmax_phi, npoints)
    sigma2_highl = sum(Cphil3(lmax_defl + 1:lmax_phi))

    if (flat_sky) call GetBessels(theta_max*max(lmax_sum, lmax_defl))

    ! The same recurrence for d^l_{11} (and d^l_{1,-1}, with defl_c -> -defl_c), for sigma^2 and C_gl,2
    allocate(defl_x(1:lmax_defl), defl_c(1:lmax_defl), defl_b(1:lmax_defl))
    do l = 1, lmax_defl
        fac = real(l, dl)*(l + 2)
        defl_x(l) = (2*l + 1)*(l + 1)/fac
        defl_c(l) = -(2*l + 1)/(l*fac)
        defl_b(l) = -(l + 1)*(real(l, dl)**2 - 1)/(l*fac)
    end do

    ! Distinct pairs needed for the back-transform with d^L_{uv} (the n = 0 terms)
    nout = 0
    do c = 1, nchannels
        if (all(out_pair(1:nout) /= pair_ix(c, 0))) then
            nout = nout + 1
            out_pair(nout) = pair_ix(c, 0)
        end if
    end do
    amax = maxval(pair_a(1:npairs))
    nblocks = (npoints - imin + nblock)/nblock

    ngroups = min(nblocks, max_groups)
    allocate(lens_contrib(0:lmax_out, nchannels, ngroups))
    if (DebugMsgs) call Timer%Start()

    ! Integration points are processed in blocks of nblock so that the recurrences vectorize over points;
    ! padding points at the end of the last block have zero weight.
    !$OMP PARALLEL DEFAULT(NONE), &
    !$OMP PRIVATE(l, i, j, c, p, k, s, ib, group, w, ix, theta, taper, fac, d, chi, d11, dm11), &
    !$OMP PRIVATE(x, weight, cos_half, sin_half, sigma2, Cg2, expsig, expl, facexp, aniso, k0, k1, k2), &
    !$OMP SHARED(nchannels, lmin, lmax_sum, lmax_defl, lmax_out, imin, npoints, nblocks, ngroups, xvals, weights), &
    !$OMP SHARED(flat_sky, Cphil3, sigma2_highl, lfacs, source, defl_x, defl_c, defl_b), &
    !$OMP SHARED(npairs, amax, pair_a, pair_b, pair_ix, pair_phase, pair_norm, rec_x, rec_c, rec_b), &
    !$OMP SHARED(nout, out_pair, lens_contrib, theta_max, apodize_theta_width, xtaper_start)
    ! d(:, p, mod(l, 2)) holds d^l_{ab}(x) for pair p, the other slot d^{l-1}_{ab}
    allocate(d(nblock, npairs, 0:1), chi(nblock, nchannels))
    !$OMP DO SCHEDULE(DYNAMIC)
    do group = 1, ngroups
        lens_contrib(:, :, group) = 0
        do ib = (group - 1)*nblocks/ngroups + 1, group*nblocks/ngroups
            do j = 1, nblock
                i = min(imin + (ib - 1)*nblock + j - 1, npoints)
                x(j) = xvals(i)
                weight(j) = weights(i)
                if (imin + (ib - 1)*nblock + j - 1 > npoints) weight(j) = 0._dl
                theta(j) = acos(x(j))
                if (flat_sky) weight(j) = weight(j)*theta(j)/sin(theta(j))
                if (apodize_theta_width > 0._dl .and. x(j) < xtaper_start) then
                    taper = max(0._dl, min(1._dl, (theta_max - theta(j))/apodize_theta_width))
                    weight(j) = weight(j)*taper**3*(10._dl + taper*(-15._dl + 6._dl*taper))
                end if
            end do
            cos_half = sqrt((1._dl + x)/2)
            sin_half = sqrt((1._dl - x)/2)

            ! sigma^2 = C_gl(0) - C_gl(beta) and C_gl,2, from d^l_{11} and d^l_{1,-1} (seeded at l = 1)
            d11(:, 0) = 0._dl
            d11(:, 1) = (1._dl + x)/2
            dm11(:, 0) = 0._dl
            dm11(:, 1) = (1._dl - x)/2
            sigma2 = sigma2_highl
            Cg2 = 0._dl
            do l = 1, lmax_defl
                s = mod(l, 2)
                if (flat_sky) then
                    call BesselRow(0, l*theta, d11(:, s))
                    call BesselRow(2, l*theta, dm11(:, s))
                else if (l > 1) then
                    do j = 1, nblock
                        d11(j, s) = (defl_x(l - 1)*x(j) + defl_c(l - 1))*d11(j, 1 - s) + defl_b(l - 1)*d11(j, s)
                        dm11(j, s) = (defl_x(l - 1)*x(j) - defl_c(l - 1))*dm11(j, 1 - s) + defl_b(l - 1)*dm11(j, s)
                    end do
                end if
                if (l >= lmin) then
                    do j = 1, nblock
                        sigma2(j) = sigma2(j) + (1._dl - d11(j, s))*Cphil3(l)
                        Cg2(j) = Cg2(j) + dm11(j, s)*Cphil3(l)
                    end do
                end if
            end do

            d = 0._dl
            chi = 0._dl
            expsig = exp(-sigma2)
            facexp = 1._dl ! exp(-l(l+1) sigma^2/2) (or exp(-l^2 sigma^2/2)) by recurrence
            expl = 1._dl
            if (flat_sky) expl = exp(sigma2/2)
            do l = 0, lmax_sum
                s = mod(l, 2)
                if (l > 0) then
                    expl = expl*expsig
                    facexp = facexp*expl
                end if
                if (flat_sky) then
                    do p = 1, npairs
                        call FlatRow(p, l, theta, d(:, p, s))
                    end do
                else if (l > 0) then
                    ! rec_* vanish for l <= a, so this keeps d^l_{ab} = 0 until it is seeded at l = a
                    ! (explicit loops over j: array syntax with d on both sides is several times slower)
                    do p = 1, npairs
                        do j = 1, nblock
                            d(j, p, s) = (rec_x(p, l - 1)*x(j) + rec_c(p, l - 1))*d(j, p, 1 - s) &
                                + rec_b(p, l - 1)*d(j, p, s)
                        end do
                    end do
                end if
                if (l <= amax .and. .not. flat_sky) then
                    do p = 1, npairs
                        if (l == pair_a(p)) d(:, p, s) = &
                            pair_norm(p)*cos_half**(l + pair_b(p))*sin_half**(l - pair_b(p))
                    end do
                end if
                if (l >= lmin) then
                    do j = 1, nblock
                        aniso(j) = lfacs(l)*Cg2(j)/2
                        k0(j) = facexp(j)*(1._dl + aniso(j)**2/4) - 1._dl
                        k1(j) = facexp(j)*aniso(j)/2
                        k2(j) = facexp(j)*aniso(j)**2/8
                    end do
                    do c = 1, nchannels
                        w = source(c, l)*pair_phase(c, :)
                        ix = pair_ix(c, :)
                        do j = 1, nblock
                            chi(j, c) = chi(j, c) + k0(j)*w(0)*d(j, ix(0), s) &
                                + k1(j)*(w(-1)*d(j, ix(-1), s) + w(1)*d(j, ix(1), s)) &
                                + k2(j)*(w(-2)*d(j, ix(-2), s) + w(2)*d(j, ix(2), s))
                        end do
                    end do
                end if
            end do

            ! Back-transform: recompute the d^L_{uv} needed (cheaper than storing them for all L)
            do c = 1, nchannels
                chi(:, c) = chi(:, c)*weight*pair_phase(c, 0)
            end do
            d = 0._dl
            do l = 0, lmax_out
                s = mod(l, 2)
                do k = 1, nout
                    p = out_pair(k)
                    if (flat_sky) then
                        call FlatRow(p, l, theta, d(:, p, s))
                        cycle
                    end if
                    if (l > 0) then
                        do j = 1, nblock
                            d(j, p, s) = (rec_x(p, l - 1)*x(j) + rec_c(p, l - 1))*d(j, p, 1 - s) &
                                + rec_b(p, l - 1)*d(j, p, s)
                        end do
                    end if
                    if (l == pair_a(p)) d(:, p, s) = pair_norm(p)*cos_half**(l + pair_b(p))*sin_half**(l - pair_b(p))
                end do
                do c = 1, nchannels
                    p = pair_ix(c, 0)
                    fac = 0._dl
                    !$OMP SIMD REDUCTION(+:fac)
                    do j = 1, nblock
                        fac = fac + chi(j, c)*d(j, p, s)
                    end do
                    lens_contrib(l, c, group) = lens_contrib(l, c, group) + fac
                end do
            end do
        end do
    end do
    !$OMP END DO
    deallocate(d, chi)
    !$OMP END PARALLEL

    ! (not sum(lens_contrib, dim=3), which is slow as not in memory order)
    transforms = 0
    do group = 1, ngroups
        transforms = transforms + lens_contrib(:, :, group)
    end do
    if (DebugMsgs) call Timer%WriteTime('Time for lensed correlation transforms')

    contains

    subroutine AddPair(a, b, ix)
    integer, intent(in) :: a, b
    integer, intent(out) :: ix

    do ix = 1, npairs
        if (pair_a(ix) == a .and. pair_b(ix) == b) return
    end do
    npairs = npairs + 1
    pair_a(npairs) = a
    pair_b(npairs) = b
    ix = npairs

    end subroutine AddPair

    subroutine FlatRow(p, l, theta, row)
    ! Flat-sky limit J_{b-a}(l theta) = (-1)^(a-b) J_{a-b}(l theta) of d^l_{ab} for pair p
    integer, intent(in) :: p, l
    real(dl), intent(in) :: theta(nblock)
    real(dl), intent(out) :: row(nblock)

    call BesselRow(pair_a(p) - pair_b(p), l*theta, row)
    if (mod(pair_a(p) - pair_b(p), 2) /= 0) row = -row

    end subroutine FlatRow

    end subroutine LensedSpinCorrelationTransforms

    subroutine GetLensedCGrads(State, CPP, lmax, full_sky, CGrads)
    ! Lensed gradient spectra C^(T\grad T) etc. for lensing potential CPP = [L(L+1)]^2 C_L_phi_phi/2pi.
    ! See Appendix C of https://arxiv.org/abs/1101.2234 for the first six spectra, and Appendix B of
    ! https://arxiv.org/abs/1906.08760 for the last two. Curved sky if full_sky, otherwise the flat-sky limit.
    !
    ! For a spin-s field X, the spin-raised and lowered derivatives eth X and ethbar X have spins s+1 and s-1 and
    ! harmonic coefficients kappa^+_{l,s} X_lm and kappa^-_{l,s} X_lm, with kappa^+_{l,s} = sqrt(l(l+1)-s(s+1)) and
    ! kappa^-_{l,s} = -sqrt(l(l+1)-s(s-1)). Remapped by the deflection of X, their lensed cross-spectra with Y,
    ! divided by kappa_L, give C^+_L and C^-_L, for X = T and the spin -2 polarization P^* = -(Q-iU) (harmonic
    ! coefficients E-iB; eth P^* has spin -1, ethbar P^* spin -3). Then C_par = (C^+ + C^-)/2 and
    ! C_perp = (C^- - C^+)/2 are the full-sky versions of the Appendix C spectra. The last two columns are the lensed
    ! spectra of eth T with eth T (trace) and with ethbar T (symmetric trace-free part), divided by L(L+1) and
    ! -L(L+1) respectively.
    !
    ! Sign convention for the transverse ("perp") spectra: the perpendicular parts of
    ! (C16) and (C17) are defined with the transverse covector eps_{ji} l^j (eps_{12}=+1).
    ! Projecting (C13) and (C14) on that direction gives an overall -2pi in both (C20) and
    ! (C22); the printed (C20) has +2pi, which is a typo (it is inconsistent with (C22),
    ! which is derived identically). Before CAMB 2.1.0 both columns had the opposite overall sign.
    !
    ! At L = 2 the full-sky spin -3 field ethbar P^* has no modes (kappa^-_2 = 0 for s = -2), so its channels are set
    ! equal to those of eth P^*: C_par = C^+ and C_perp = 0 there (C^- always enters responses times kappa^-_2).
    ! Polarization columns are zero at L < 2.
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    logical, intent(in) :: full_sky
    real(dl), intent(out) :: CGrads(8, 0:lmax)
    integer :: l, lmax_out
    real(dl), allocatable :: corr(:, :)

    CGrads = 0
    lmax_out = min(State%CLdata%lmax_lensed, lmax)
    allocate(corr(0:lmax_out, n_grad))
    call LensedChannelSpectra(State, CPP, grad_channels, .not. full_sky, lmax_out, corr)
    if (global_error_flag /= 0) return
    if (full_sky .and. lmax_out >= 2) corr(2, [3, 5, 7]) = corr(2, [2, 4, 6])

    associate(Cl_scalar => State%CLdata%Cl_scalar)
        do l = max(1, State%CP%Min_l), lmax_out
            CGrads(1, l) = corr(l, 1) + Cl_scalar(l, C_Temp)
            CGrads(7:8, l) = corr(l, 8:9) + Cl_scalar(l, C_Temp)
            if (l >= 2) then
                CGrads(2, l) = sum(corr(l, 2:5))/4 + Cl_scalar(l, C_E)
                CGrads(3, l) = (corr(l, 4) + corr(l, 5) - corr(l, 2) - corr(l, 3))/4
                CGrads(4, l) = (corr(l, 3) - corr(l, 2))/2
                CGrads(5, l) = (corr(l, 6) + corr(l, 7))/2 + Cl_scalar(l, C_Cross)
                CGrads(6, l) = (corr(l, 7) - corr(l, 6))/2
            end if
        end do
    end associate

    end subroutine GetLensedCGrads

    subroutine GetLensedCGradGrads(State, CPP, lmax, full_sky, CGG)
    ! Lensed gradient-gradient spectra: lensed cross-spectra <V^*_LM W_LM> of the remapped spin-raised and
    ! lowered derivatives V and W of the unlensed fields on both legs (gradgrad_channels), divided
    ! by the product of their harmonic derivative weights so that each is the unlensed TT, EE-BB,
    ! EE+BB or TE spectrum without lensing. They give the non-perturbative response of the lensed covariance to
    ! two lens modes; channels 1 and 2 are the last two columns of GetLensedCGrads.
    ! Curved sky if full_sky, otherwise the flat-sky limit, where channels with the same v - u and unlensed spectrum
    ! (3 and 4, 10 and 11) are equal.
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    logical, intent(in) :: full_sky
    real(dl), intent(out) :: CGG(n_gradgrad, 0:lmax)
    integer :: l, lmax_out
    real(dl) :: unlensed(4)
    real(dl), allocatable :: corr(:, :)

    CGG = 0
    lmax_out = min(State%CLdata%lmax_lensed, lmax)
    allocate(corr(0:lmax_out, n_gradgrad))
    call LensedChannelSpectra(State, CPP, gradgrad_channels, .not. full_sky, lmax_out, corr)
    if (global_error_flag /= 0) return
    ! at L = 2 the full-sky spin +-3 fields have no modes, so set their channels equal to those with spin +-1
    if (full_sky .and. lmax_out >= 2) corr(2, [4, 5, 7, 8, 11, 12]) = corr(2, [3, 3, 6, 6, 9, 10])

    do l = max(1, State%CP%Min_l), lmax_out
        unlensed = State%CLdata%Cl_scalar(l, [C_Temp, C_E, C_E, C_Cross])
        CGG(:, l) = corr(l, :) + unlensed(gradgrad_channels(3, :))
        if (l < 2) CGG(3:, l) = 0
    end do

    end subroutine GetLensedCGradGrads

    subroutine GetBessels(MaxArg)
    ! Tables of J_0 to J_maxbessel for BesselRow, for arguments up to MaxArg
    use Interpolation, only: cubic_spline_second_derivs
    real(dl), intent(in) :: MaxArg
    integer i
    real(dl), allocatable, dimension(:) :: x
    integer max_bes_ix, ix
    integer, save :: last_max = 0

    max_bes_ix = nint(MaxArg/dbessel) + 3
    if (max_bes_ix > last_max) then
        last_max = max_bes_ix
        if (allocated(Bess)) then
            deallocate(Bess, ddBess)
        end if
        allocate(Bess(max_bes_ix, 0:maxbessel), ddBess(max_bes_ix, 0:maxbessel))

        allocate(x(max_bes_ix))
        Bess(1, 1:maxbessel) = 0
        Bess(1, 0) = 1
        x(1) = 0
        do i = 2, max_bes_ix
            x(i) = (i - 1)*dbessel
            Bess(i, :) = bessel_jn(0, maxbessel, x(i))
        end do
        do ix = 0, maxbessel
            call cubic_spline_second_derivs(x, Bess(:, ix), max_bes_ix, ddBess(:, ix))
        end do

        deallocate(x)
    end if

    end subroutine GetBessels

    pure subroutine BesselRow(n, x, J)
    ! J_n(x) for an array of arguments, interpolating the tables from GetBessels
    integer, intent(in) :: n
    real(dl), intent(in) :: x(:)
    real(dl), intent(out) :: J(:)
    integer :: i, lo
    real(dl) :: a, b

    do i = 1, size(x)
        lo = int(x(i)/dbessel) + 1
        a = lo - x(i)/dbessel
        b = 1._dl - a
        J(i) = a*Bess(lo, n) + b*Bess(lo + 1, n) &
            - a*b*dbessel**2/6*((1 + a)*ddBess(lo, n) + (1 + b)*ddBess(lo + 1, n))
    end do

    end subroutine BesselRow

    end module lensing
