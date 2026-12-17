    ! Lensing the C_l using the deflection angle from the computed lensing potential
    ! power spectrum.
    ! lensing_method = 1: using an accurate curved-sky correlation function method
    ! lensing_method = 2: using the flat-sky lower order result of astro-ph/9505109
    !                  and astro-ph/9803150 as in CMBFAST
    ! lensing_method = 3: using inaccurate full sky harmonic method of astro-ph/0001303
    ! lensing_method = 4: using full Gauss-Legendre curved-sky integration following
    !                  the structure of camb.correlations.lensed_cls
    ! lensing_method = 5: optimized May 2026 default; use method 1 when AccurateBB = F
    !                  and method 4 when AccurateBB=T
    ! lensing_method = 6: experimental generic fixed-index recurrence implementation
    !                  of method 4 (useful as an independent regression, but slower)

    ! The flat sky result is accurate to about 0.1% in TT, and 0.4% in EE and is
    ! about a factor of two faster than lensing_method=1.
    ! lensing_method = 3 is only present for comparison and is not recommended in any regime

    ! Set accurate_BB=T if you want BB accurately by integrating the full angular range
    ! otherwise it saves a large amount of time by only integrating the small scales
    ! accute_BB only does *not* include any non-linear corrections or ensure you have
    ! chosen sufficiently high l_max and k_max, so does not necessarily give an accurate
    ! result

    ! Uses the un-lensed Cls and the computed lensing potential power spectrum.
    ! Usual values of k_max are fine for all but the lensed BB Cls
    ! To get the lensed BB accurate around l=1000 you need to go to l_max >2000, and
    ! higher for higher l. Since this probes small scales in the lensing power spectrum you
    ! also need to go to higher k_max - for concordance models something like
    ! k_eta_max_scalar = 10000. At l > 1000 you can expect to need higher k_max, and for
    ! non-linear evolution to cause a significant error.

    ! Correlation function routines by AL+AC Nov 2004 with flat-sky borrowings from CMBFAST
    ! Curved sky results use the method of astro-ph/xxx.

    ! Full sky harmonic lensing routines by Gayoung Chon and AC.
    ! Ref: astro-ph/0001303 by W. Hu.
    ! For better derivations see also astro-ph/0301064 and astro-ph/0301031
    ! Adapted for CAMB and optimized by AL.
    ! Uses f90 version of "J1-RECURSION OF 3J-COEFFICIENTS" by K. Schulten and R.G. Gordon
    ! obtainable from the CPC program library (www.cpc.cs.qub.ac.uk).

    ! March 2006: fixed problem with l_max when generating with tensors (thanks Chad Fendt)
    ! May 2026: added full curved-sky method 4 and optimized selector method 5;
    ! method 5 is now the default lensing method.

    module lensing
    use precision
    use results
    use constants, only: const_pi, const_twopi, const_fourpi
    use MathUtils, only: Gauss_Legendre
    !$ use omp_lib, only: omp_get_thread_num, omp_get_max_threads
    implicit none
    integer, parameter :: lensing_method_curv_corr = 1, lensing_method_flat_corr = 2, &
        lensing_method_harmonic = 3, lensing_method_curv_corr_full = 4, lensing_method_optimized = 5, &
        lensing_method_curv_corr_full_fused = 6

    integer :: lensing_method = lensing_method_optimized

    real(dl) :: lensing_sanity_check_amplitude = 1e-7_dl

    real(dl) :: ALens_Fiducial = 0._dl
    ! Change from zero to set lensing smoothing by scaling amplitude of fiducial template

    private

    logical :: lensing_includes_tensors = .false.
    real(dl), parameter :: low_l_ee_lensing_taper_lmin = 2._dl
    real(dl), parameter :: low_l_ee_lensing_taper_lmax = 20._dl
    integer, parameter :: default_lensing_extrap_lmax_margin = 750

    ! flat method stores
    real(dl), parameter :: dbessel = 0.05_dl
    integer, parameter :: maxbessel = 9
    real(dl), dimension(:, :), allocatable :: Bess, ddBess

    ! Harmonic method stores
    integer :: lmax_donelnfa = 0
    real(dl), dimension(:), allocatable :: lnfa

    integer :: gauss_legendre_cache_npoints = 0
    real(dl), dimension(:), allocatable, target :: gauss_legendre_cache_xvals, gauss_legendre_cache_weights

    public lens_Cls, lensing_includes_tensors, lensing_method, lensing_method_flat_corr, &
        lensing_method_curv_corr, lensing_method_harmonic, lensing_method_curv_corr_full, lensing_method_optimized, &
        lensing_method_curv_corr_full_fused, &
        ALens_Fiducial, lensing_sanity_check_amplitude, lensClsWithSpectrum, &
        GetFlatSkyCGrads, GetFlatSkyCGradsWithSpectrum, GetCurvedSkyCGrads, &
        GetCurvedSkyCGradsWithSpectrum, GetCurvedSkyCGradsLC1, GetCurvedSkyCGradsWithSpectrumLC1, &
        GetCurvedSkyCGradsLC2, GetCurvedSkyCGradsWithSpectrumLC2, &
        CurvedSkyCGradsFromCls, CurvedSkyCGradsFromClsLC1, CurvedSkyCGradsFromClsLC2, &
        GetCurvedSkyScalarSecond, GetCurvedSkyScalarSecondWithSpectrum, &
        GetCurvedSkyScalarSecondLC1, GetCurvedSkyScalarSecondWithSpectrumLC1, &
        GetCurvedSkyScalarSecondLC2, GetCurvedSkyScalarSecondWithSpectrumLC2, &
        CurvedSkyScalarSecondFromCls, CurvedSkyScalarSecondFromClsLC1, CurvedSkyScalarSecondFromClsLC2

    contains

    pure function LowLEELensingTaper(l) result(taper)
    integer, intent(in) :: l
    real(dl) :: taper, x

    x = (real(l, dl) - low_l_ee_lensing_taper_lmin)/ &
        (low_l_ee_lensing_taper_lmax - low_l_ee_lensing_taper_lmin)
    taper = max(0._dl, min(1._dl, x))
    taper = taper**2*(3._dl - 2._dl*taper)

    end function LowLEELensingTaper

    integer function effective_lensing_method(CP) result(method)
    use model, only: CAMBParams
    type(CAMBParams), intent(in) :: CP

    method = lensing_method
    if (method == lensing_method_optimized) then
        if (CP%Accuracy%AccurateBB) then
            method = lensing_method_curv_corr_full
        else
            method = lensing_method_curv_corr
        end if
    end if

    end function effective_lensing_method

    subroutine lens_Cls(State)
    class(CAMBdata) :: State
    integer :: method

    method = effective_lensing_method(State%CP)

    if (method == lensing_method_curv_corr .or. method == lensing_method_curv_corr_full .or. &
        method == lensing_method_curv_corr_full_fused) then
        call LensClsWithDefaultSpectrum(State, method == lensing_method_curv_corr_full .or. &
            method == lensing_method_curv_corr_full_fused, method == lensing_method_curv_corr_full_fused)
    else if (method == lensing_method_flat_corr) then
        call CorrFuncFlatSky(State)
    else if (method == lensing_method_harmonic) then
        call BadHarmonic(State)
    else
        error stop 'Unknown lensing method'
    end if

    end subroutine lens_Cls

    subroutine LensClsWithDefaultSpectrum(State, full_range, fused_full_range)
    class(CAMBdata) :: State
    logical, intent(in) :: full_range
    logical, intent(in) :: fused_full_range
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call CorrFuncFullSkyWithSpectrum(State, State%CLdata, CPP, full_range, fused_full_range)

    end subroutine LensClsWithDefaultSpectrum

    subroutine lensClsWithSpectrum(State, CPP, lensedCls, lmax_lensed)
    ! Get lensed CL using CPP as the lensing spectrum
    ! CPP is [L(L+1)]^2C_phi_phi/2/pi
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    real(dl) :: lensedCls(4, 0:State%CP%Max_l)
    integer :: lmax_lensed
    type(TCLdata) :: CLout
    integer :: l, method

    lmax_lensed = 0
    if (.not. allocated(State%CLdata%Cl_scalar)) then
        call GlobalError('CMB power spectra have not been calculated', error_unsupported_params)
        return
    end if
    method = effective_lensing_method(State%CP)
    call CorrFuncFullSkyWithSpectrum(State, CLout, CPP, method == lensing_method_curv_corr_full .or. &
        method == lensing_method_curv_corr_full_fused, method == lensing_method_curv_corr_full_fused)
    if (global_error_flag /= 0) return
    lmax_lensed = CLout%lmax_lensed

    do l = State%CP%Min_l, lmax_lensed
        lensedCls(:, l) = CLout%Cl_lensed(l, :)
    end do

    end subroutine lensClsWithSpectrum

    integer function LensingExtrapLmax(State) result(lmax)
    class(CAMBdata), intent(in) :: State
    integer :: extrap_margin, output_lmax
    real(dl) :: LensAccuracyBoost

    output_lmax = State%CP%Max_l - State%CP%lens_output_margin
    LensAccuracyBoost = State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    extrap_margin = default_lensing_extrap_lmax_margin
    if (AccuracyTarget > 0) then
        extrap_margin = max(extrap_margin, ceiling((0.45_dl*output_lmax + 400._dl)*LensAccuracyBoost))
    end if

    lmax = output_lmax + lens_convolution_gap + extrap_margin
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

    subroutine CorrFuncFullSkyWithSpectrum(State, CLout, CPP, full_range, fused_full_range)
    class(CAMBdata), target :: State
    type(TCLdata) :: CLout
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    logical, intent(in) :: full_range
    logical, intent(in) :: fused_full_range

    if (full_range) then
        if (fused_full_range) then
            call CorrFuncFullSkyFused(State, State%CLdata, CLout, CPP, State%CP%Min_l, LensingExtrapLmax(State))
        else
            call CorrFuncFullSky(State, State%CLdata, CLout, CPP, State%CP%Min_l, LensingExtrapLmax(State))
        end if
    else
        call CorrFuncFullSkyApodized(State, State%CLdata, CLout, CPP, State%CP%Min_l, LensingExtrapLmax(State))
    end if

    end subroutine CorrFuncFullSkyWithSpectrum

    subroutine AmplitudeError

    call GlobalError('You need to normalize realistically to use lensing. ' &
        // 'See https://cosmocoffee.info/viewtopic.php?t=94')

    end subroutine AmplitudeError

    subroutine GetCachedGaussLegendre(npoints, xvals, weights)
    ! Note the module-level cache means this is not safe for concurrent use from
    ! different threads/States (the returned pointers are invalidated by a call
    ! with a different npoints)
    integer, intent(in) :: npoints
    real(dl), pointer :: xvals(:), weights(:)

    if (.not. allocated(gauss_legendre_cache_xvals) .or. gauss_legendre_cache_npoints /= npoints) then
        if (allocated(gauss_legendre_cache_xvals)) deallocate(gauss_legendre_cache_xvals, gauss_legendre_cache_weights)
        allocate(gauss_legendre_cache_xvals(npoints), gauss_legendre_cache_weights(npoints))
        call Gauss_Legendre(gauss_legendre_cache_xvals, gauss_legendre_cache_weights, npoints)
        gauss_legendre_cache_npoints = npoints
    end if
    xvals => gauss_legendre_cache_xvals
    weights => gauss_legendre_cache_weights

    end subroutine GetCachedGaussLegendre

    subroutine InitLensedClArrays(State, CLout, lmin)
    ! Set CLout%lmax_lensed from the l sampling and allocate the lensed output array
    class(CAMBdata), target :: State
    type(TCLdata) :: CLout
    integer, intent(in) :: lmin
    integer :: max_lensed_ix

    associate(lSamp => State%CLdata%CTransScal%ls, CP => State%CP)
        max_lensed_ix = lSamp%nl - 1
        do while (lSamp%l(max_lensed_ix) > CP%Max_l - (CP%lens_output_margin - lens_convolution_gap))
            max_lensed_ix = max_lensed_ix - 1
        end do
        CLout%lmax_lensed = max(lSamp%l(max_lensed_ix), CP%Max_l - CP%lens_output_margin)
    end associate
    if (allocated(CLout%Cl_lensed)) deallocate(CLout%Cl_lensed)
    allocate(CLout%Cl_lensed(lmin:CLout%lmax_lensed, 1:4), source=0._dl)

    end subroutine InitLensedClArrays

    pure function LensingClWeight(l, flat_sky) result(sc)
    ! Weight of each l in the correlation function integrands: sum_l (2l+1)/4pi on the
    ! curved sky, int l dl/2pi in the flat-sky approximation. The 2pi/(l(l+1)) undoes the
    ! l(l+1)/2pi in the stored spectra.
    integer, intent(in) :: l
    logical, intent(in) :: flat_sky
    real(dl) :: sc

    if (flat_sky) then
        sc = l/const_twopi*const_twopi/(l*(l + 1))
    else
        sc = (2*l + 1)/const_fourpi*const_twopi/(l*(l + 1))
    end if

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

    subroutine PrepareLensedCLSpectra(State, CL, lmin, lmax, ee_taper, flat_sky, CPP, Cphil3, CTT, CEE, CTE)
    ! Weighted unlensed spectra and lensing potential entering the correlation function
    ! integrands, extended above CP%Max_l using the (rescaled) high-L template.
    ! Sets global error (via AmplitudeError) if the lensing spectrum is unrealistically large.
    class(CAMBdata), target :: State
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: lmin, lmax
    logical, intent(in) :: ee_taper
    logical, intent(in) :: flat_sky ! use the flat-sky rather than curved-sky l weights
    real(dl), intent(in) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    real(dl), intent(out) :: Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax), CTE(lmin:lmax)
    integer :: l
    real(dl) :: sc, fac, fac2, fac3, tail_te_fac, template_l_scale, template_tt, template_ee, r_cut
    real(dl) :: tail(State%CP%Max_l + 1:max(lmax, State%CP%Max_l + 1), 3)
    real(dl) :: phi_tail(State%CP%Max_l + 1:max(lmax, State%CP%Max_l + 1))
    logical :: fitted, phi_fitted, ee_from_tt
    real(dl), parameter :: te_decay_l = 150._dl

    associate(CP => State%CP)
        do l = lmin, CP%Max_l
            Cphil3(l) = CPP(l)*LensingPhiWeight(l, flat_sky)
            fac = LensingClWeight(l, flat_sky)
            CTT(l) = CL%Cl_scalar(l, C_Temp)*fac
            CEE(l) = CL%Cl_scalar(l, C_E)*fac
            ! In the short-range convolution, reionization-bump EE has negligible
            ! impact but makes the lowest-L polarization correction window-sensitive.
            if (ee_taper) CEE(l) = CEE(l)*LowLEELensingTaper(l)
            CTE(l) = CL%Cl_scalar(l, C_Cross)*fac
        end do
        if (CP%Max_l >= 10 .and. Cphil3(10) > lensing_sanity_check_amplitude) then
            call AmplitudeError()
            return
        end if
        if (lmax > CP%Max_l) then
            ! The template is the Planck 2018 fiducial model, with acoustic peaks at about l/template_l_scale
            ! in this model. A tail matched only at CP%Max_l is biased by the local peak phase, and the
            ! short-range correlation-function lensing rings from any mismatch into the top few hundred
            ! output L. So fit the template to the model over the last few acoustic peaks (FitTemplateTail).
            ! The lensing potential has no acoustic phase, but its high-L slope depends on the model (e.g.
            ! linear vs non-linear lensing), so its amplitude and slope are fitted (FitPhiTail).
            template_l_scale = State%lensing_template_l_scale()
            call FitTemplateTail(CL, CP%Max_l, template_l_scale, tail, fitted)
            call FitPhiTail(CPP, CP%Max_l, lmax, phi_tail, phi_fitted)
            l = CP%Max_l
            if (highL_CL_template(CP%Max_l, C_Phi) > 0) then
                fac = Cphil3(CP%Max_l)/(LensingPhiWeight(l, flat_sky)*highL_CL_template(CP%Max_l, C_Phi))
            else
                fac = 0 ! (custom) template with no lensing potential at Max_l: no tail
            end if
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
                if (phi_fitted) then
                    Cphil3(l) = phi_tail(l)*LensingPhiWeight(l, flat_sky)
                else
                    Cphil3(l) = highL_CL_template(l, C_Phi)*fac*LensingPhiWeight(l, flat_sky)
                end if
                if (.not. fitted) then
                    tail(l, 1) = HighLTemplateAt(l/template_l_scale, C_Temp)*fac2
                    if (ee_from_tt) then
                        tail(l, 2) = HighLTemplateAt(l/template_l_scale, C_Temp)*fac3
                        tail(l, 3) = r_cut*exp(-(l - CP%Max_l)/te_decay_l)*sqrt(tail(l, 1)*tail(l, 2))
                    else
                        tail(l, 2) = HighLTemplateAt(l/template_l_scale, C_E)*fac3
                        tail(l, 3) = HighLTemplateAt(l/template_l_scale, C_Cross)*tail_te_fac
                    end if
                end if
                CTT(l) = tail(l, 1)*sc
                CEE(l) = tail(l, 2)*sc
                CTE(l) = tail(l, 3)*sc
            end do
            if (.not. (Cphil3(CP%Max_l + 1) <= 1e-7_dl)) then
                ! (the fitted tail follows the model, so this can also be an unstable model rather than the template)
                call GlobalError('Lensing potential above max_l is unrealistically large (or the high-L template ' &
                    // 'is not dimensionless)', error_unsupported_params)
                return
            end if
        end if
        if (ALens_Fiducial > 0) then
            do l = 2, min(lmax, lmax_extrap_lensing)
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
    ! steeply than the non-linear template).
    ! fitted is false (tail not set) if lcut is too low to fit or beyond the (extended) template, or the spectra
    ! are not positive.
    ! The python version in correlations._extrapolate_lensing_inputs should give the same result.
    integer, intent(in) :: lcut, lmax
    real(dl), intent(in) :: CPP(0:lcut)
    real(dl), intent(inout) :: tail(lcut + 1:)
    logical, intent(out) :: fitted
    integer, parameter :: fit_window = 600, min_fit_l = 200
    real(dl), parameter :: blend_l = 150._dl, max_index = 3._dl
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
    do l = lcut + 1, ubound(tail, 1)
        tail(l) = highL_CL_template(min(l, lmax_extrap_lensing), C_Phi)* &
            exp(c0 + b*log(real(l, dl)/lcut) + jump*exp(-(l - lcut)/blend_l))
    end do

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
    integer, parameter :: fit_window = 600, min_fit_l = 200, max_shift = 40
    real(dl), parameter :: blend_l = 150._dl, max_slope = 3e-3_dl
    integer :: l0, l, i, k
    real(dl) :: c0(2), b(2), jump(2), shift(2), rss(-1:1), best, den, w, r_jump, r_pred
    real(dl) :: A(3, 3), rhs(3), basis(3), coef(3)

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
    best = huge(1._dl)
    shift(2) = -max_shift
    do i = -max_shift, max_shift
        call LogRatioFit(2, real(i, dl), c0(2), b(2), rss(0))
        if (rss(0) < best) then
            best = rss(0)
            shift(2) = i
        end if
    end do
    if (abs(shift(2)) < max_shift) then
        do i = -1, 1
            call LogRatioFit(2, shift(2) + i, c0(2), b(2), rss(i))
        end do
        den = rss(-1) - 2*rss(0) + rss(1)
        if (den > 0) shift(2) = shift(2) + (rss(-1) - rss(1))/(2*den)
    end if
    do k = 1, 2
        call LogRatioFit(k, shift(k), c0(k), b(k), rss(0), jump(k))
        b(k) = max(-max_slope, min(max_slope, b(k)))
    end do
    do l = lcut + 1, ubound(tail, 1)
        w = exp(-(l - lcut)/blend_l)
        do k = 1, 2
            tail(l, k) = TemplateCl((l - shift(k))/s, k)*exp(c0(k) + b(k)*(l - lcut) + jump(k)*w)
        end do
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
    do l = lcut + 1, ubound(tail, 1)
        call TEBasis((l - shift(2))/s, basis)
        r_pred = dot_product(basis, coef) + r_jump*exp(-(l - lcut)/blend_l)
        r_pred = max(-0.99_dl, min(0.99_dl, r_pred))
        tail(l, 3) = r_pred*sqrt(max(0._dl, tail(l, 1)*tail(l, 2)))
    end do

    contains

    real(dl) function TemplateCl(lt, k)
    real(dl), intent(in) :: lt
    integer, intent(in) :: k

    if (k == 1) then
        TemplateCl = HighLTemplateAt(lt, C_Temp)
    else
        TemplateCl = HighLTemplateAt(lt, C_E)
    end if

    end function TemplateCl

    subroutine LogRatioFit(k, delta, c0, b, rss, jump)
    ! least-squares straight line c0 + b*(l - lcut) for log(C_l/template((l - delta)/s)), l = l0..lcut
    integer, intent(in) :: k
    real(dl), intent(in) :: delta
    real(dl), intent(out) :: c0, b, rss
    real(dl), intent(out), optional :: jump
    real(dl) :: y(l0:lcut), x, sx, sxx, sy, sxy, n
    integer :: l, ix

    ix = C_Temp
    if (k == 2) ix = C_E
    sx = 0
    sxx = 0
    sy = 0
    sxy = 0
    do l = l0, lcut
        y(l) = log(CL%Cl_scalar(l, ix)/TemplateCl((l - delta)/s, k))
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
    if (present(jump)) jump = y(lcut) - c0

    end subroutine LogRatioFit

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

    subroutine CorrFuncFullSkyApodized(State, CL, CLout, CPP, lmin, lmax)
    ! Accurate curved sky correlation function method
    ! Uses non-perturbative isotropic term with 2nd order expansion in C_{gl,2}
    ! Neglects C_{gl}(theta) terms (very good approx)
    class(CAMBdata), target :: State
    type(TCLdata) :: CL, CLout
    real(dl) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    integer, intent(in) :: lmin, lmax
    integer l, i
    integer :: npoints
    real(dl) corr(4), Cg2, sigmasq, theta
    real(dl) dtheta
    real(dl) llp1, fac, fac1, fac2, fac3, rootllp1, rootfac1, rootfac2, rootfac3
    real(dl), allocatable :: P(:), dP(:)
    real(dl) sinth, halfsinth, x, T2, T4
    real(dl), allocatable :: roots(:), lfacs(:), lfacs2(:), lrootfacs(:)
    real(dl), allocatable :: d_11(:), d_m11(:)
    real(dl), allocatable :: d_22(:), d_2m2(:), d_20(:)
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:)
    integer, allocatable :: ls(:)
    real(dl), allocatable :: lens_contrib(:, :, :)
    integer thread_ix
    real(dl) pmm, pmmp1
    real(dl) d4m4, d11, dm11, d2m2, d22, d20, d23, d2m3, d33, d3m3, d04, d1m2, d12, d13, d1m3, d2m4
    real(dl) sinfac, Cg2sq
    real(dl) X000, X022, X220, X121, X132, X242
    real(dl) dX000, dX022
    integer interp_fac
    integer j, jmax
    real(dl) sc, taper
    integer apodize_point_width
    logical :: short_integral_range
    real(dl) range_fac, apodize_width
    logical, parameter :: approx = .false.
    real(dl), allocatable :: theta_cut(:)
    real(dl) :: LensAccuracyBoost, ThetaSampleBoost, LensRangeBoost
    real(dl) high_l_lensed_lmax, high_l_ramp
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')
    allocate(roots(-1:lmax + 4), lfacs(lmax), lfacs2(lmax), lrootfacs(lmax), theta_cut(lmax))
    allocate(Cphil3(lmin:lmax), CTT(lmin:lmax), CTE(lmin:lmax), CEE(lmin:lmax), ls(lmax))
    associate(CP => State%CP)

        high_l_lensed_lmax = real(CP%Max_l - CP%lens_output_margin, dl)
        high_l_ramp = min(1._dl, max(0._dl, (high_l_lensed_lmax - 2500._dl)/1000._dl))
        high_l_ramp = high_l_ramp**2*(3._dl - 2._dl*high_l_ramp)
        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost
        LensRangeBoost = LensAccuracyBoost
        ThetaSampleBoost = LensAccuracyBoost

        if (AccuracyTarget > 0) then
            ThetaSampleBoost = ThetaSampleBoost*(1.6_dl + 0.6_dl*high_l_ramp)
        else if (CP%Max_l > 3500) then
            ThetaSampleBoost = ThetaSampleBoost*1.3_dl
        end if
        call InitLensedClArrays(State, CLout, lmin)

        npoints = CP%Max_l*2*ThetaSampleBoost
        short_integral_range = .not. CP%Accuracy%AccurateBB
        dtheta = const_pi/npoints
        apodize_width = 0.012_dl
        apodize_point_width = nint(apodize_width/dtheta)
        npoints = int(const_pi/dtheta)
        if (short_integral_range) then
            range_fac = max(1._dl, 32/LensRangeBoost) ! fraction of range to integrate
            npoints = int(npoints/range_fac)
            ! OK for TT, EE, TE but inaccurate for low l BB
            ! this induces high frequency ringing on very small scales
            ! which is then mitigated by the apodization below
        else
            range_fac = 1
        end if

        if (DebugMsgs) call Timer%Start()

        interp_fac = max(1, min(nint(10/LensRangeBoost), int(range_fac*2) - 1))

        jmax = 0
        do l = lmin, lmax
            if (l <= 15 .or. mod(l - 15, interp_fac) == interp_fac/2) then
                jmax = jmax + 1
                ls(jmax) = l
            end if
            lfacs(l) = real(l*(l + 1), dl)
            lfacs2(l) = real((l + 2)*(l - 1), dl)
            lrootfacs(l) = sqrt(lfacs(l)*lfacs2(l))
        end do
        do l = 2, lmax
            ! Equivalent to the Python correlations.py indser threshold, but written
            ! as a per-l cutoff in theta rather than a per-x split in l.
            theta_cut(l) = 0.244949_dl/sqrt(3._dl*lfacs(l) - 8._dl)
        end do

        roots(-1) = 0 ! just so dipole doesn't screw up
        do l = 0, lmax + 4
            roots(l) = sqrt(real(l, dl))
        end do

        thread_ix = 1
        !$ thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(4, CLout%lmax_lensed, thread_ix))

        call PrepareLensedCLSpectra(State, CL, lmin, lmax, .true., .false., CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        lens_contrib = 0

        !$OMP PARALLEL DEFAULT(PRIVATE), &
        !$OMP SHARED(lfacs, lfacs2, lrootfacs, Cphil3, CTT, CTE, CEE, lens_contrib, theta_cut), &
        !$OMP SHARED(lmin, lmax, dtheta, CL, CLout, roots, npoints, interp_fac), &
        !$OMP SHARED(jmax, ls, short_integral_range, apodize_point_width)
        thread_ix = 1
        !$ thread_ix = OMP_GET_THREAD_NUM() + 1
        allocate(P(lmax), dP(lmax), d_11(lmax), d_m11(lmax), d_22(lmax), d_2m2(lmax), d_20(lmax))
        !$OMP DO
        do i = 1, npoints - 1

            theta = i*dtheta
            x = cos(theta)
            sinth = sin(theta)
            halfsinth = sinth/2

            pmm = 1
            pmmp1 = x

            Cg2 = 0
            sigmasq = 0
            if (lmin == 1) then
                d_11(1) = cos(theta/2)**2
                d_m11(1) = sin(theta/2)**2
                sigmasq = sigmasq + (1 - d_11(1))*Cphil3(lmin)
                Cg2 = Cg2 + d_m11(1)*Cphil3(lmin)
                P(1) = x
                d_22(1) = 0
                d_2m2(1) = 0
                d_20(1) = 0
            end if
            do l = 2, lmax

                P(l) = ((2*l - 1)*x*pmmp1 - (l - 1)*pmm)/l
                dP(l) = l*(pmmp1 - x*P(l))/sinth**2
                pmm = pmmp1
                pmmp1 = P(l)
                llp1 = lfacs(l)

                fac1 = (1 - x)
                fac2 = (1 + x)
                fac = fac1/fac2

                d_11(l) = fac1*dP(l)/llp1 + P(l)
                d_m11(l) = fac2*dP(l)/llp1 - P(l)

                sigmasq = sigmasq + (1 - d_11(l))*Cphil3(l)
                Cg2 = Cg2 + d_m11(l)*Cphil3(l)

                d_22(l) = (((4*x - 8)/fac2 + llp1)*P(l) &
                    + 4*fac*(fac2 + (x - 2)/llp1)*dP(l))/lfacs2(l)

                ! For small theta use Taylor expansion for better stability (thanks Pavel Motloch)
                if (theta > theta_cut(l)) then
                    d_2m2(l) = ((llp1 - (4*x + 8)/fac1)*P(l) &
                        + 4/fac*(-fac1 + (x + 2)/llp1)*dP(l))/lfacs2(l)
                else
                    d_2m2(l) = lfacs(l)*lfacs2(l)*theta**4*(1._dl/384._dl &
                        - (3._dl*lfacs(l) - 8._dl)/23040._dl*theta**2)
                end if

                d_20(l) = (2*x*dP(l) - llp1*P(l))/lrootfacs(l)

            end do

            corr = 0._dl
            do j = 1, jmax
                l = ls(j)

                fac1 = (1 - x)
                fac2 = (1 + x)
                llp1 = lfacs(l)

                rootllp1 = roots(l)*roots(l + 1)
                rootfac1 = roots(l + 2)*roots(l - 1)
                rootfac2 = roots(l + 3)*roots(l - 2)

                llp1 = lfacs(l)
                dm11 = d_m11(l)
                d11 = d_11(l)
                if (l < 2) then
                    d2m2 = 0
                    d22 = 0
                    d20 = 0
                    d1m2 = 0
                    d12 = 0
                else
                    d2m2 = d_2m2(l)
                    d22 = d_22(l)
                    d20 = d_20(l)
                    d1m2 = sinth/rootfac1*(dP(l) - 2/fac1*dm11)
                    d12 = sinth/rootfac1*(dP(l) - 2/fac2*d11)
                end if
                if (l < 3) then
                    d1m3 = 0
                    d2m3 = 0
                    d3m3 = 0
                    d13 = 0
                    d23 = 0
                    d33 = 0
                else
                    sinfac = 4/sinth
                    d1m3 = (-(x + 0.5_dl)*d1m2*sinfac - lfacs2(l)*dm11/rootfac1)/rootfac2
                    d2m3 = (-fac2*d2m2*sinfac - rootfac1*d1m2)/rootfac2
                    d3m3 = (-(x + 1.5_dl)*d2m3*sinfac - rootfac1*d1m3)/rootfac2
                    d13 = ((x - 0.5_dl)*d12*sinfac - lfacs2(l)*d11/rootfac1)/rootfac2
                    d23 = (-fac1*d22*sinfac + rootfac1*d12)/rootfac2
                    d33 = (-(x - 1.5_dl)*d23*sinfac - rootfac1*d13)/rootfac2
                end if
                if (l < 4) then
                    d04 = 0
                    d2m4 = 0
                    d4m4 = 0
                    rootfac3 = 0
                else
                    rootfac3 = roots(l - 3)*roots(l + 4)
                    d04 = ((-llp1 + (18*x**2 + 6)/sinth**2)*d20 - &
                        6*x*lfacs2(l)*dP(l)/lrootfacs(l))/(rootfac2*rootfac3)
                    d2m4 = (-(6*x + 4)*d2m3/sinth - rootfac2*d2m2)/rootfac3
                    d4m4 = (-7/5._dl*(llp1 - 6)*d2m2 + &
                        12/5._dl*(-llp1 + (9*x + 26)/fac1)*d3m3)/(llp1 - 12)
                end if

                ! Non perturbative isotropic integrals
                ! these are approx, but extremely good approximations
                X000 = exp(-llp1*sigmasq/4)
                if (approx) then

                    X022 = X000
                    X220 = rootllp1**2/4*X000
                    X121 = -0.5_dl*rootllp1*X000
                    X132 = -0.5_dl*rootllp1*X000
                    X242 = 0.25_dl*rootllp1**2*X022

                    dX000 = -llp1/4*X000
                    dX022 = -llp1/4*X022
                else
                    X022 = X000*(1 + sigmasq) ! exp(-(llp1-4)*sigmasq/4)
                    X220 = lrootfacs(l)/4*X000
                    X121 = -0.5_dl*rootfac1*X000
                    X132 = -0.5_dl*rootfac2*X000
                    X242 = 0.25_dl*rootfac2*rootfac3*X022

                    dX000 = -llp1/4*X000
                    dX022 = (1 - llp1/4)*X022
                end if
                ! second order
                ! TT
                fac1 = dX000**2
                fac3 = X220**2
                Cg2sq = Cg2**2

                ! Here we drop terms in Cgt which are down by powers of l
                ! Approx good to 1e-4 level
                fac = ((X000**2 - 1) + Cg2sq*fac1)*P(l) + Cg2sq*fac3*d2m2 &
                    + 8/llp1*fac1*Cg2*dm11

                if (j > 14) then
                    sc = real(interp_fac, dl)
                else
                    sc = 1._dl
                end if
                corr(1) = corr(1) + sc*CTT(l)*fac

                fac2 = (Cg2*dX022)**2 + (X022**2 - 1)
                ! Q+U
                fac = 2*Cg2*X121*X132*d13 + fac2*d22 + Cg2sq*X242*X220*d04

                corr(2) = corr(2) + sc*CEE(l)*fac

                ! Q-U
                fac = (fac3*P(l) + X242**2*d4m4)*Cg2sq/2 &
                    + Cg2*(X121**2*dm11 + X132**2*d3m3) + fac2*d2m2

                corr(3) = corr(3) + sc*CEE(l)*fac

                ! TE
                fac = (X000*X022 - 1)*d20 + &
                    2*dX000*Cg2*(X121*d11 + X132*d1m3)/rootllp1 &
                    + Cg2sq*(X220/2*d2m4*X242 + (fac3/2 + dX022*dX000)*d20)

                corr(4) = corr(4) + sc*CTE(l)*fac

            end do

            if (short_integral_range .and. i > npoints - apodize_point_width) then
                ! taper the end to help prevent ringing
                taper = real(npoints - i, dl)/real(apodize_point_width, dl)
                taper = max(0._dl, min(1._dl, taper))
                taper = taper**3*(10._dl + taper*(-15._dl + 6._dl*taper))
                corr = corr*taper
            end if

            do l = lmin, CLout%lmax_lensed
                ! theta factors were put in earlier (already in corr)

                lens_contrib(C_Temp, l, thread_ix) = lens_contrib(C_Temp, l, thread_ix) + &
                    corr(1)*P(l)*sinth

                T2 = corr(2)*d_22(l)
                T4 = corr(3)*d_2m2(l)

                lens_contrib(CT_E, l, thread_ix) = lens_contrib(CT_E, l, thread_ix) + &
                    (T2 + T4)*halfsinth
                lens_contrib(CT_B, l, thread_ix) = lens_contrib(CT_B, l, thread_ix) + &
                    (T2 - T4)*halfsinth

                lens_contrib(CT_Cross, l, thread_ix) = lens_contrib(CT_Cross, l, thread_ix) + &
                    corr(4)*d_20(l)*sinth

            end do

        end do
        !$OMP END DO
        !$OMP END PARALLEL

        do l = lmin, CLout%lmax_lensed
            corr = 0._dl
            do thread_ix = 1, size(lens_contrib, 3)
                corr = corr + lens_contrib(:, l, thread_ix)
            end do
            ! sign from d(cos theta) = -sin theta dtheta
            fac = l*(l + 1)/OutputDenominator*dtheta*const_twopi
            CLout%Cl_lensed(l, CT_Temp) = corr(CT_Temp)*fac + CL%Cl_scalar(l, C_Temp)
            CLout%Cl_lensed(l, CT_E) = corr(CT_E)*fac + CL%Cl_scalar(l, C_E)
            CLout%Cl_lensed(l, CT_B) = corr(CT_B)*fac
            CLout%Cl_lensed(l, CT_Cross) = corr(CT_Cross)*fac + CL%Cl_scalar(l, C_Cross)

        end do

        if (DebugMsgs) call Timer%WriteTime('Time for corr lensing')
    end associate

    end subroutine CorrFuncFullSkyApodized

    subroutine CorrFuncFullSkyFused(State, CL, CLout, CPP, lmin, lmax)
    ! Fused full Gauss-Legendre curved-sky lensing transform. The four ordinary
    ! correlation channels require 20 shifted Wigner-d occurrences at quadratic
    ! C_{gl,2} order, but only 12 symmetry-inequivalent fixed-index recurrences.
    ! The (1,1) and (1,-1) members of the same pool also give sigma2 and Cg2, so
    ! every recurrence is advanced only once at each angular point.
    class(CAMBdata), target :: State
    type(TCLdata) :: CL, CLout
    real(dl) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    integer, intent(in) :: lmin, lmax
    integer, parameter :: nchannels = 4, npairs = 12
    integer, parameter :: pair_a(npairs) = [0, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4]
    integer, parameter :: pair_b(npairs) = [0, -1, 1, -2, 0, 2, -3, -1, 1, -4, -2, 0]
    integer, parameter :: channel_u(nchannels) = [0, 2, 2, 2]
    integer, parameter :: channel_v(nchannels) = [0, 2, -2, 0]
    integer :: i, l, p, channel, offset, a, b, npoints, imin, thread_ix
    integer :: pair_map(nchannels, -2:2), jmin(npairs)
    real(dl) :: pair_phase(nchannels, -2:2), phase, denominator
    real(dl) :: LensAccuracyBoost, sampling_factor, range_fac, theta_max, xmin, xtaper_start
    real(dl) :: x, weight, theta, taper, apodize_theta_width, sigma2, Cg2, lambda
    real(dl) :: anisotropy, anisotropy2, damping, kernel, fac, T2, T4
    real(dl) :: chi(nchannels), contrib_sum(nchannels)
    real(dl) :: cos_half_beta, sin_half_beta
    real(dl), pointer :: xvals(:), weights(:)
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:)
    real(dl), allocatable :: source(:, :), rec_x(:, :), rec_c(:, :), rec_b(:, :)
    real(dl), allocatable :: previous2(:), previous1(:), current(:), pair_values(:, :)
    real(dl), allocatable :: lens_contrib(:, :, :)
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')
    call InitLensedClArrays(State, CLout, lmin)
    allocate(Cphil3(lmin:lmax), CTT(lmin:lmax), CTE(lmin:lmax), CEE(lmin:lmax))
    associate(CP => State%CP)
        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost
        sampling_factor = 1.4_dl*LensAccuracyBoost
        npoints = int(sampling_factor*lmax) + 1
        call GetCachedGaussLegendre(npoints, xvals, weights)

        if (.not. CP%Accuracy%AccurateBB) then
            range_fac = max(1._dl, 32._dl/LensAccuracyBoost)
            theta_max = const_pi/range_fac
            xmin = cos(theta_max)
            imin = 1
            do while (imin <= npoints .and. xvals(imin) < xmin)
                imin = imin + 1
            end do
            apodize_theta_width = min(theta_max, 48._dl*const_pi/lmax)
            xtaper_start = cos(theta_max - apodize_theta_width)
        else
            imin = 1
            apodize_theta_width = 0._dl
            xtaper_start = -1._dl
        end if

        call PrepareLensedCLSpectra(State, CL, lmin, lmax, .not. CP%Accuracy%AccurateBB, .false., &
            CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return
    end associate

    do channel = 1, nchannels
        do offset = -2, 2
            call CanonicalWignerPair(channel_u(channel) + offset, channel_v(channel) - offset, a, b, phase)
            pair_map(channel, offset) = 0
            do p = 1, npairs
                if (pair_a(p) == a .and. pair_b(p) == b) then
                    pair_map(channel, offset) = p
                    exit
                end if
            end do
            if (pair_map(channel, offset) == 0) error stop 'Missing canonical ordinary-lensing Wigner pair'
            pair_phase(channel, offset) = phase
        end do
    end do

    allocate(source(nchannels, lmin:lmax), rec_x(npairs, 0:lmax), rec_c(npairs, 0:lmax), &
        rec_b(npairs, 0:lmax))
    source(1, :) = CTT
    source(2, :) = CEE
    source(3, :) = CEE
    source(4, :) = CTE
    rec_x = 0._dl
    rec_c = 0._dl
    rec_b = 0._dl
    do p = 1, npairs
        jmin(p) = max(abs(pair_a(p)), abs(pair_b(p)))
        do l = jmin(p) + 2, lmax
            denominator = (l - 1._dl)*sqrt(real(l**2 - pair_a(p)**2, dl)* &
                real(l**2 - pair_b(p)**2, dl))
            rec_x(p, l) = (2*l - 1._dl)*l*(l - 1._dl)/denominator
            rec_c(p, l) = -(2*l - 1._dl)*pair_a(p)*pair_b(p)/denominator
            rec_b(p, l) = -l*sqrt(real((l - 1)**2 - pair_a(p)**2, dl)* &
                real((l - 1)**2 - pair_b(p)**2, dl))/denominator
        end do
    end do

    thread_ix = 1
    !$ thread_ix = OMP_GET_MAX_THREADS()
    allocate(lens_contrib(nchannels, CLout%lmax_lensed, thread_ix), source=0._dl)
    if (DebugMsgs) call Timer%Start()

    !$OMP PARALLEL DEFAULT(PRIVATE), &
    !$OMP SHARED(lmin, lmax, imin, npoints, xvals, weights, Cphil3, source, CLout), &
    !$OMP SHARED(jmin, pair_map, pair_phase, rec_x, rec_c, rec_b, lens_contrib), &
    !$OMP SHARED(apodize_theta_width, xtaper_start, theta_max)
    thread_ix = 1
    !$ thread_ix = OMP_GET_THREAD_NUM() + 1
    allocate(previous2(npairs), previous1(npairs), current(npairs), pair_values(npairs, 0:lmax))
    !$OMP DO
    do i = imin, npoints
        x = xvals(i)
        weight = weights(i)
        theta = acos(x)
        if (apodize_theta_width > 0._dl .and. x < xtaper_start) then
            taper = max(0._dl, min(1._dl, (theta_max - theta)/apodize_theta_width))
            weight = weight*taper**3*(10._dl + taper*(-15._dl + 6._dl*taper))
        end if
        cos_half_beta = sqrt(max(0._dl, (1._dl + x)/2._dl))
        sin_half_beta = sqrt(max(0._dl, (1._dl - x)/2._dl))

        previous2 = 0._dl
        previous1 = 0._dl
        pair_values = 0._dl
        sigma2 = 0._dl
        Cg2 = 0._dl
        do l = 0, lmax
            do p = 1, npairs
                if (l < jmin(p)) then
                    current(p) = 0._dl
                else if (l <= jmin(p) + 1) then
                    current(p) = LowIndexWignerDSeed(l, pair_a(p), pair_b(p), &
                        cos_half_beta, sin_half_beta)
                else
                    current(p) = (rec_x(p, l)*x + rec_c(p, l))*previous1(p) + rec_b(p, l)*previous2(p)
                end if
                pair_values(p, l) = current(p)
            end do
            if (l >= max(1, lmin)) then
                sigma2 = sigma2 + (1._dl - current(3))*Cphil3(l)
                Cg2 = Cg2 + current(2)*Cphil3(l)
            end if
            do p = 1, npairs
                if (l >= jmin(p)) then
                    previous2(p) = previous1(p)
                    previous1(p) = current(p)
                end if
            end do
        end do

        chi = 0._dl
        do l = max(1, lmin), lmax
            lambda = real(l*(l + 1), dl)
            anisotropy = 0.5_dl*lambda*Cg2
            anisotropy2 = anisotropy**2
            damping = exp(-0.5_dl*lambda*sigma2)
            do channel = 1, nchannels
                kernel = (1._dl + anisotropy2/4._dl)*pair_phase(channel, 0)* &
                    pair_values(pair_map(channel, 0), l)
                kernel = kernel + anisotropy/2._dl*( &
                    pair_phase(channel, -1)*pair_values(pair_map(channel, -1), l) + &
                    pair_phase(channel, 1)*pair_values(pair_map(channel, 1), l))
                kernel = kernel + anisotropy2/8._dl*( &
                    pair_phase(channel, -2)*pair_values(pair_map(channel, -2), l) + &
                    pair_phase(channel, 2)*pair_values(pair_map(channel, 2), l))
                chi(channel) = chi(channel) + source(channel, l)*(damping*kernel - &
                    pair_phase(channel, 0)*pair_values(pair_map(channel, 0), l))
            end do
        end do

        if (lmin <= 1 .and. CLout%lmax_lensed >= 1) then
            lens_contrib(CT_Temp, 1, thread_ix) = lens_contrib(CT_Temp, 1, thread_ix) + &
                weight*chi(1)*pair_values(pair_map(1, 0), 1)
        end if
        do l = max(2, lmin), CLout%lmax_lensed
            lens_contrib(CT_Temp, l, thread_ix) = lens_contrib(CT_Temp, l, thread_ix) + &
                weight*chi(1)*pair_values(pair_map(1, 0), l)
            T2 = 0.5_dl*weight*chi(2)*pair_values(pair_map(2, 0), l)
            T4 = 0.5_dl*weight*chi(3)*pair_values(pair_map(3, 0), l)
            lens_contrib(CT_E, l, thread_ix) = lens_contrib(CT_E, l, thread_ix) + T2 + T4
            lens_contrib(CT_B, l, thread_ix) = lens_contrib(CT_B, l, thread_ix) + T2 - T4
            lens_contrib(CT_Cross, l, thread_ix) = lens_contrib(CT_Cross, l, thread_ix) + &
                weight*chi(4)*pair_values(pair_map(4, 0), l)
        end do
    end do
    !$OMP END DO
    deallocate(previous2, previous1, current, pair_values)
    !$OMP END PARALLEL

    if (lmin <= 1 .and. CLout%lmax_lensed >= 1) then
        contrib_sum = 0._dl
        do thread_ix = 1, size(lens_contrib, 3)
            contrib_sum = contrib_sum + lens_contrib(:, 1, thread_ix)
        end do
        CLout%Cl_lensed(1, CT_Temp) = contrib_sum(CT_Temp)*2._dl*const_twopi/OutputDenominator + &
            CL%Cl_scalar(1, C_Temp)
        CLout%Cl_lensed(1, CT_E) = CL%Cl_scalar(1, C_E)
        CLout%Cl_lensed(1, CT_B) = 0._dl
        CLout%Cl_lensed(1, CT_Cross) = CL%Cl_scalar(1, C_Cross)
    end if
    do l = max(2, lmin), CLout%lmax_lensed
        contrib_sum = 0._dl
        do thread_ix = 1, size(lens_contrib, 3)
            contrib_sum = contrib_sum + lens_contrib(:, l, thread_ix)
        end do
        fac = real(l*(l + 1), dl)*const_twopi/OutputDenominator
        CLout%Cl_lensed(l, CT_Temp) = contrib_sum(CT_Temp)*fac + CL%Cl_scalar(l, C_Temp)
        CLout%Cl_lensed(l, CT_E) = contrib_sum(CT_E)*fac + CL%Cl_scalar(l, C_E)
        CLout%Cl_lensed(l, CT_B) = contrib_sum(CT_B)*fac
        CLout%Cl_lensed(l, CT_Cross) = contrib_sum(CT_Cross)*fac + CL%Cl_scalar(l, C_Cross)
    end do

    if (DebugMsgs) call Timer%WriteTime('Time for fused full corr lensing')
    deallocate(Cphil3, CTT, CTE, CEE, source, rec_x, rec_c, rec_b, lens_contrib)

    end subroutine CorrFuncFullSkyFused

    subroutine CorrFuncFullSky(State, CL, CLout, CPP, lmin, lmax)
    ! Full Gauss-Legendre implementation matching camb.correlations.lensed_cls,
    ! with the same high-L template extension used by the standard Fortran code.
    ! Uses the non-perturbative isotropic term with 2nd order expansion in C_{gl,2},
    ! with no interpolation or sub-sampling in theta or l (unlike CorrFuncFullSkyApodized).
    class(CAMBdata), target :: State
    type(TCLdata) :: CL, CLout
    real(dl) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    integer, intent(in) :: lmin, lmax
    integer :: l, i, npoints, imin, thread_ix
    real(dl) :: LensAccuracyBoost, sampling_factor, range_fac, theta_max, xmin, xtaper_start
    real(dl) :: fac, weight, theta, taper, apodize_theta_width
    real(dl) :: contrib_sum(4)
    real(dl), pointer :: xvals(:), weights(:)
    ! x-independent l factors shared by all integration points
    real(dl), allocatable :: lfacs(:), lfacs2(:), invlfacs(:), invlfacs2(:), invlrootfacs(:)
    real(dl), allocatable :: rootfac1(:), invrootfac1(:), rootfac2(:), invrootfac2(:)
    real(dl), allocatable :: invrootfac3(:), rootrat(:), invlfacsm12(:), theta_cut(:)
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:)
    ! per-point work arrays, private to each OpenMP thread
    real(dl), allocatable :: P(:), dP(:), d11(:), dm11(:), d20(:), d22(:), d2m2(:)
    real(dl) :: x, sin2, rsin2, sinth, sinfac, fac1, fac2, ffac, rfac
    real(dl) :: tfac1, tfac2, d2m4fac, d4m4fac, c22fac, c2m2fac
    real(dl) :: sigma2, Cg2, pmm, pmmp1, expsig, expl, facexp, c2fac, c2fac2, fEE, fTE
    real(dl) :: d1m2, d12, d1m3, d2m3, d3m3, d13, d04, d2m4, d4m4
    real(dl) :: corr(4), wcorr1, wcorr2, wcorr3, wcorr4, T2, T4
    real(dl), allocatable :: lens_contrib(:, :, :)
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')
    allocate(lfacs(lmax), lfacs2(lmax), invlfacs(lmax), invlfacs2(lmax), invlrootfacs(lmax))
    allocate(rootfac1(lmax), invrootfac1(lmax), rootfac2(lmax), invrootfac2(lmax))
    allocate(invrootfac3(lmax), rootrat(lmax), invlfacsm12(lmax), theta_cut(lmax))
    allocate(Cphil3(lmin:lmax), CTT(lmin:lmax), CTE(lmin:lmax), CEE(lmin:lmax))
    associate(CP => State%CP)

        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost
        call InitLensedClArrays(State, CLout, lmin)

        sampling_factor = 1.4_dl*LensAccuracyBoost
        npoints = int(sampling_factor*lmax) + 1
        call GetCachedGaussLegendre(npoints, xvals, weights)

        if (.not. CP%Accuracy%AccurateBB) then
            range_fac = max(1._dl, 32._dl/LensAccuracyBoost)
            theta_max = const_pi/range_fac
            xmin = cos(theta_max)
            imin = 1
            do while (imin <= npoints .and. xvals(imin) < xmin)
                imin = imin + 1
            end do
            ! C2 taper over a fixed angular width. This damps short-range ringing
            ! without tying the window shape to the local Gauss-Legendre point spacing.
            apodize_theta_width = min(theta_max, 48._dl*const_pi/lmax)
            xtaper_start = cos(theta_max - apodize_theta_width)
        else
            imin = 1
            apodize_theta_width = 0._dl
            xtaper_start = -1._dl
        end if

        lfacs(1) = 2._dl
        invlfacs(1) = 0.5_dl
        do l = 2, lmax
            lfacs(l) = real(l*(l + 1), dl)
            lfacs2(l) = real((l + 2)*(l - 1), dl)
            invlfacs(l) = 1._dl/lfacs(l)
            invlfacs2(l) = 1._dl/lfacs2(l)
            invlrootfacs(l) = 1._dl/sqrt(lfacs(l)*lfacs2(l))
            rootfac1(l) = sqrt(lfacs2(l))
            invrootfac1(l) = 1._dl/rootfac1(l)
            ! Same stability switch as correlations.py, expressed as a per-l cutoff in theta.
            theta_cut(l) = 0.244949_dl/sqrt(3._dl*lfacs(l) - 8._dl)
        end do
        do l = 3, lmax
            rootfac2(l) = sqrt(real((l + 3)*(l - 2), dl))
            invrootfac2(l) = 1._dl/rootfac2(l)
            rootrat(l) = rootfac1(l)*invrootfac2(l)
        end do
        do l = 4, lmax
            invrootfac3(l) = 1._dl/sqrt(real((l - 3)*(l + 4), dl))
            invlfacsm12(l) = 1._dl/(lfacs(l) - 12._dl)
        end do

        ! Taper the reionization-bump EE out of the kernel in the truncated mode: its
        ! low-L lensed BB contribution is otherwise window-sensitive (does not converge
        ! with the integration range for high tau). The full-range AccurateBB=T mode
        ! keeps it. Matches python lensed_cls with low_l_ee_taper=True.
        call PrepareLensedCLSpectra(State, CL, lmin, lmax, .not. CP%Accuracy%AccurateBB, .false., &
            CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        thread_ix = 1
        !$ thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(4, CLout%lmax_lensed, thread_ix), source=0._dl)

        if (DebugMsgs) call Timer%Start()

        !$OMP PARALLEL DEFAULT(PRIVATE), &
        !$OMP SHARED(lmin, lmax, imin, npoints, xvals, weights, lens_contrib, CLout), &
        !$OMP SHARED(Cphil3, CTT, CEE, CTE, lfacs, lfacs2, invlfacs, invlfacs2, invlrootfacs), &
        !$OMP SHARED(rootfac1, invrootfac1, rootfac2, invrootfac2, invrootfac3, rootrat, invlfacsm12), &
        !$OMP SHARED(theta_cut, apodize_theta_width, xtaper_start, theta_max)
        thread_ix = 1
        !$ thread_ix = OMP_GET_THREAD_NUM() + 1
        allocate(P(lmax), dP(lmax), d11(lmax), dm11(lmax), d20(lmax), d22(lmax), d2m2(lmax))
        !$OMP DO
        do i = imin, npoints
            x = xvals(i)
            weight = weights(i)
            theta = acos(x)
            if (apodize_theta_width > 0._dl .and. x < xtaper_start) then
                taper = max(0._dl, min(1._dl, (theta_max - theta)/apodize_theta_width))
                weight = weight*taper**3*(10._dl + taper*(-15._dl + 6._dl*taper))
            end if

            fac1 = 1._dl - x
            fac2 = 1._dl + x
            sin2 = max(1e-30_dl, 1._dl - x**2)
            rsin2 = 1._dl/sin2
            sinth = sqrt(sin2)
            sinfac = 4._dl/sinth
            ffac = fac1/fac2
            rfac = fac2/fac1
            tfac1 = 2._dl/fac1
            tfac2 = 2._dl/fac2
            c22fac = (4._dl*x - 8._dl)/fac2
            c2m2fac = (4._dl*x + 8._dl)/fac1
            d2m4fac = (6._dl*x + 4._dl)/sinth
            d4m4fac = (9._dl*x + 26._dl)/fac1

            P(1) = x
            dP(1) = 1._dl
            d11(1) = fac1*dP(1)*invlfacs(1) + P(1)
            dm11(1) = fac2*dP(1)*invlfacs(1) - P(1)
            sigma2 = 0._dl
            Cg2 = 0._dl
            if (lmin <= 1) then
                sigma2 = (1._dl - d11(1))*Cphil3(1)
                Cg2 = dm11(1)*Cphil3(1)
            end if
            pmm = 1._dl
            pmmp1 = x
            do l = 2, lmax
                P(l) = ((2*l - 1)*x*pmmp1 - (l - 1)*pmm)/l
                dP(l) = l*(pmmp1 - x*P(l))*rsin2
                pmm = pmmp1
                pmmp1 = P(l)

                d11(l) = fac1*dP(l)*invlfacs(l) + P(l)
                dm11(l) = fac2*dP(l)*invlfacs(l) - P(l)

                sigma2 = sigma2 + (1._dl - d11(l))*Cphil3(l)
                Cg2 = Cg2 + dm11(l)*Cphil3(l)

                d22(l) = ((c22fac + lfacs(l))*P(l) + 4._dl*ffac*(fac2 + (x - 2._dl)*invlfacs(l))*dP(l))*invlfacs2(l)
                ! For small theta use Taylor expansion for better stability
                if (theta > theta_cut(l)) then
                    d2m2(l) = ((lfacs(l) - c2m2fac)*P(l) &
                        + 4._dl*rfac*(-fac1 + (x + 2._dl)*invlfacs(l))*dP(l))*invlfacs2(l)
                else
                    d2m2(l) = lfacs(l)*lfacs2(l)*sin2**2/7680._dl*(20._dl + sin2*(16._dl - lfacs(l)))
                end if
                d20(l) = (2._dl*x*dP(l) - lfacs(l)*P(l))*invlrootfacs(l)
            end do

            ! Non-perturbative isotropic factor exp(-l(l+1)sigma2/2) by multiplicative
            ! recurrence: one exp per point rather than per l, with relative error
            ! growing only like l*epsilon (and harmless gradual underflow to zero).
            corr = 0._dl
            expsig = exp(-sigma2)
            expl = expsig ! exp(-l*sigma2)
            facexp = expsig ! exp(-lfacs(l)*sigma2/2), starting at l=1
            if (lmin <= 1) then
                c2fac = lfacs(1)*Cg2/2._dl
                corr(1) = CTT(1)*((facexp - 1._dl)*P(1) + facexp*c2fac*(dm11(1) + c2fac*P(1)/4._dl))
            end if
            do l = 2, lmax
                expl = expl*expsig
                facexp = facexp*expl
                c2fac = lfacs(l)*Cg2/2._dl
                c2fac2 = c2fac**2
                corr(1) = corr(1) + CTT(l)*((facexp - 1._dl)*P(l) + &
                    facexp*(c2fac*(dm11(l) + c2fac*P(l)/4._dl) + c2fac2*d2m2(l)/4._dl))
                fEE = CEE(l)*facexp
                fTE = CTE(l)*facexp
                corr(2) = corr(2) + CEE(l)*(facexp - 1._dl)*d22(l) + fEE*c2fac2*d22(l)/4._dl
                corr(3) = corr(3) + CEE(l)*(facexp - 1._dl)*d2m2(l) + &
                    fEE*(c2fac*dm11(l)/2._dl + c2fac2*(2._dl*d2m2(l) + P(l))/8._dl)
                corr(4) = corr(4) + CTE(l)*(facexp - 1._dl)*d20(l) + &
                    fTE*(c2fac*d11(l)/2._dl + 3._dl*c2fac2*d20(l)/8._dl)
                if (l >= 3) then
                    ! Higher d's are only needed pointwise, computed here from the stored arrays
                    d1m2 = sinth*invrootfac1(l)*(dP(l) - tfac1*dm11(l))
                    d12 = sinth*invrootfac1(l)*(dP(l) - tfac2*d11(l))
                    d1m3 = -(x + 0.5_dl)*sinfac*d1m2*invrootfac2(l) - rootrat(l)*dm11(l)
                    d2m3 = (-fac2*d2m2(l)*sinfac - rootfac1(l)*d1m2)*invrootfac2(l)
                    d3m3 = (-(x + 1.5_dl)*d2m3*sinfac - rootfac1(l)*d1m3)*invrootfac2(l)
                    d13 = (x - 0.5_dl)*sinfac*d12*invrootfac2(l) - rootrat(l)*d11(l)
                    corr(2) = corr(2) + fEE*c2fac*d13
                    corr(3) = corr(3) + fEE*c2fac*d3m3/2._dl
                    corr(4) = corr(4) + fTE*c2fac*d1m3/2._dl
                    if (l >= 4) then
                        d04 = ((-lfacs(l) + (18._dl*x**2 + 6._dl)*rsin2)*d20(l) - &
                            6._dl*x*lfacs2(l)*dP(l)*invlrootfacs(l))*(invrootfac2(l)*invrootfac3(l))
                        d2m4 = (-d2m4fac*d2m3 - rootfac2(l)*d2m2(l))*invrootfac3(l)
                        d4m4 = (-7._dl/5._dl*(lfacs(l) - 6._dl)*d2m2(l) + &
                            12._dl/5._dl*(-lfacs(l) + d4m4fac)*d3m3)*invlfacsm12(l)
                        corr(2) = corr(2) + fEE*c2fac2*d04/4._dl
                        corr(3) = corr(3) + fEE*c2fac2*d4m4/8._dl
                        corr(4) = corr(4) + fTE*c2fac2*d2m4/8._dl
                    end if
                end if
            end do

            wcorr1 = weight*corr(1)
            wcorr2 = weight*corr(2)/2._dl
            wcorr3 = weight*corr(3)/2._dl
            wcorr4 = weight*corr(4)
            if (lmin <= 1 .and. CLout%lmax_lensed >= 1) then
                lens_contrib(CT_Temp, 1, thread_ix) = lens_contrib(CT_Temp, 1, thread_ix) + wcorr1*P(1)
            end if
            do l = max(2, lmin), CLout%lmax_lensed
                lens_contrib(CT_Temp, l, thread_ix) = lens_contrib(CT_Temp, l, thread_ix) + wcorr1*P(l)
                T2 = wcorr2*d22(l)
                T4 = wcorr3*d2m2(l)
                lens_contrib(CT_E, l, thread_ix) = lens_contrib(CT_E, l, thread_ix) + T2 + T4
                lens_contrib(CT_B, l, thread_ix) = lens_contrib(CT_B, l, thread_ix) + T2 - T4
                lens_contrib(CT_Cross, l, thread_ix) = lens_contrib(CT_Cross, l, thread_ix) + wcorr4*d20(l)
            end do

        end do
        !$OMP END DO
        !$OMP END PARALLEL

        if (lmin <= 1 .and. CLout%lmax_lensed >= 1) then
            contrib_sum = 0._dl
            do thread_ix = 1, size(lens_contrib, 3)
                contrib_sum = contrib_sum + lens_contrib(:, 1, thread_ix)
            end do
            CLout%Cl_lensed(1, CT_Temp) = contrib_sum(CT_Temp)*2._dl*const_twopi/OutputDenominator &
                + CL%Cl_scalar(1, C_Temp)
            CLout%Cl_lensed(1, CT_E) = CL%Cl_scalar(1, C_E)
            CLout%Cl_lensed(1, CT_B) = 0._dl
            CLout%Cl_lensed(1, CT_Cross) = CL%Cl_scalar(1, C_Cross)
        end if
        do l = max(2, lmin), CLout%lmax_lensed
            contrib_sum = 0._dl
            do thread_ix = 1, size(lens_contrib, 3)
                contrib_sum = contrib_sum + lens_contrib(:, l, thread_ix)
            end do
            fac = lfacs(l)*const_twopi/OutputDenominator
            CLout%Cl_lensed(l, CT_Temp) = contrib_sum(CT_Temp)*fac + CL%Cl_scalar(l, C_Temp)
            CLout%Cl_lensed(l, CT_E) = contrib_sum(CT_E)*fac + CL%Cl_scalar(l, C_E)
            CLout%Cl_lensed(l, CT_B) = contrib_sum(CT_B)*fac
            CLout%Cl_lensed(l, CT_Cross) = contrib_sum(CT_Cross)*fac + CL%Cl_scalar(l, C_Cross)
        end do

        if (DebugMsgs) call Timer%WriteTime('Time for full corr lensing')
    end associate

    end subroutine CorrFuncFullSky

    subroutine CorrFuncFlatSky(State)
    ! Do flat sky approx partially non-perturbative lensing, lensing_method=2
    class(CAMBdata), target :: State
    integer l, i
    integer :: npoints, lmax
    real(dl) Cgl2, sigmasq, theta
    real(dl) dtheta
    real(dl) dbessfac, fac, fac1, fac2, C2term, expsig, corr(4)
    real(dl), allocatable :: Bessel(:, :)
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:), lfacs(:)
    real(dl) CPP(0:State%CP%Max_l)
    integer b_lo, ix
    real(dl) T2, T4, a0, b0
    real(dl) LensAccuracyBoost
    real(dl), allocatable, dimension(:, :, :) :: lens_contrib(:, :, :)
    integer, parameter :: bess_need(4) = [0, 2, 4, 6]
    integer thread_ix
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')

    associate(CP => State%CP, CL => State%CLdata, lmin => State%CP%Min_l)

        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost

        ! Extend the l sums above CP%Max_l using the high-L template, as in the curved-sky
        ! routines, so lmax_lensed can use the same margin as the curved-sky methods
        lmax = LensingExtrapLmax(State)
        call InitLensedClArrays(State, CL, lmin)
        allocate(Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax), CTE(lmin:lmax), lfacs(lmin:lmax))

        npoints = CP%Max_l*2
        if (CP%Accuracy%AccurateBB) npoints = npoints*2

        dtheta = const_pi/npoints
        if (.not. CP%Accuracy%AccurateBB) then
            npoints = int(npoints/32*min(32._dl, LensAccuracyBoost))
            ! OK for TT, EE, TE but inaccurate for low l BB
            ! this induces high frequency ringing on very small scales
        end if

        call GetBessels(npoints*dtheta*lmax)

        if (DebugMsgs) call Timer%Start()

        dbessfac = dbessel**2/6

        thread_ix = 1
        !$  thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(4, CL%lmax_lensed, thread_ix), source=0._dl)

        call SetLensingPotentialSpectrum(State, CPP)
        call PrepareLensedCLSpectra(State, CL, lmin, lmax, .false., .true., CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        do l = lmin, lmax
            lfacs(l) = l**2*0.5_dl
        end do

        !$OMP PARALLEL DEFAULT(SHARED), &
        !$OMP PRIVATE(theta, sigmasq, cgl2, b_lo, a0, b0, fac, fac1, fac2), &
        !$OMP PRIVATE(Bessel, ix, corr, expsig, C2term, T2, T4, i, l, thread_ix)
        thread_ix = 1
        !$ thread_ix = OMP_GET_THREAD_NUM() + 1
        allocate(Bessel(lmin:lmax, 0:maxbessel))
        !$OMP DO
        do i = 1, npoints - 1

            theta = i*dtheta
            sigmasq = 0
            Cgl2 = 0
            fac = theta/dbessel

            do l = lmin, lmax

                ! Interpolate the Bessel functions, and compute sigma^2 and C_{gl,2}
                b0 = l*fac
                b_lo = int(b0) + 1
                a0 = b_lo - b0
                b0 = 1._dl - a0
                fac1 = a0*b0*dbessfac
                fac2 = fac1*(a0 - 2)
                fac1 = fac1*(b0 - 2)

                do ix = 1, size(bess_need)
                    Bessel(l, bess_need(ix)) = a0*Bess(b_lo, bess_need(ix)) + b0*Bess(b_lo + 1, bess_need(ix)) &
                        + fac1*ddBess(b_lo, bess_need(ix)) + fac2*ddBess(b_lo + 1, bess_need(ix))
                end do
                sigmasq = sigmasq + (1 - Bessel(l, 0))*Cphil3(l)
                Cgl2 = Cgl2 + Bessel(l, 2)*Cphil3(l)

            end do

            ! Get difference between lensed and unlensed correlation function
            corr = 0
            do l = lmin, lmax
                ! For 2nd order perturbative result use
                !         expsig = 1 -sigmasq*l**2/2._dl
                !         C2term = l**2*Cgl2/2._dl
                fac = sigmasq*lfacs(l)
                expsig = exp(-fac)
                C2term = Cgl2*lfacs(l)
                ! Put theta factor later  in here
                fac1 = expsig*theta
                fac2 = C2term*fac1
                fac1 = fac1 - theta ! we want expsig-1 to get lensing difference

                fac = fac1*Bessel(l, 0) + fac2*Bessel(l, 2)

                ! TT
                corr(1) = corr(1) + CTT(l)*fac

                ! Q + U
                corr(2) = corr(2) + CEE(l)*fac
                fac2 = fac2*0.5_dl
                ! Q-U
                corr(3) = corr(3) + CEE(l)* &
                    (fac1*Bessel(l, 4) + fac2*(Bessel(l, 2) + Bessel(l, 6)))
                ! Cross
                corr(4) = corr(4) + CTE(l)* &
                    (fac1*Bessel(l, 2) + fac2*(Bessel(l, 0) + Bessel(l, 4)))

            end do

            do l = lmin, CL%lmax_lensed
                ! theta factors were put in earlier (already in corr)
                lens_contrib(C_Temp, l, thread_ix) = lens_contrib(C_Temp, l, thread_ix) + &
                    corr(1)*Bessel(l, 0)
                T2 = corr(2)*Bessel(l, 0)
                T4 = corr(3)*Bessel(l, 4)
                lens_contrib(CT_E, l, thread_ix) = lens_contrib(CT_E, l, thread_ix) + T2 + T4
                lens_contrib(CT_B, l, thread_ix) = lens_contrib(CT_B, l, thread_ix) + T2 - T4
                lens_contrib(CT_Cross, l, thread_ix) = lens_contrib(CT_Cross, l, thread_ix) + &
                    corr(4)*Bessel(l, 2)
            end do

        end do
        !$OMP END DO
        deallocate(Bessel)
        !$OMP END PARALLEL

        do l = lmin, CL%lmax_lensed
            corr = 0._dl
            do thread_ix = 1, size(lens_contrib, 3)
                corr = corr + lens_contrib(:, l, thread_ix)
            end do
            fac = l*(l + 1)*const_twopi/OutputDenominator*dtheta
            CL%Cl_lensed(l, CT_Temp) = corr(CT_Temp)*fac + CL%Cl_scalar(l, CT_Temp)
            CL%Cl_lensed(l, CT_Cross) = corr(CT_Cross)*fac + CL%Cl_scalar(l, C_Cross)
            fac = fac/2 ! (factor of 1/2 should have been in T2+/-T4 above
            CL%Cl_lensed(l, CT_E) = corr(CT_E)*fac + CL%Cl_scalar(l, CT_E)
            CL%Cl_lensed(l, CT_B) = corr(CT_B)*fac
        end do

        deallocate(lens_contrib)

        if (DebugMsgs) call Timer%WriteTime('Time for corr lensing')
    end associate

    end subroutine CorrFuncFlatSky

    pure function SmallFactorial(n) result(value)
    ! Factorials needed by the fixed-index Wigner-d seeds below. All-order LC1
    ! enlarges the index range according to its selected Bessel cutoff.
    integer, intent(in) :: n
    integer :: k
    real(dl) :: value

    value = 1._dl
    do k = 2, n
        value = value*k
    end do

    end function SmallFactorial

    pure function LowIndexWignerDSeed(j, mp, m, cos_half_beta, sin_half_beta) result(value)
    ! Closed finite sum for d^j_{mp,m}(beta), used only at j=max(|mp|,|m|)
    ! and j+1 before the stable upward recurrence in j takes over.
    integer, intent(in) :: j, mp, m
    real(dl), intent(in) :: cos_half_beta, sin_half_beta
    integer :: k, kmin, kmax, cos_power, sin_power
    real(dl) :: prefactor, term, value

    prefactor = sqrt(SmallFactorial(j + mp)*SmallFactorial(j - mp)* &
        SmallFactorial(j + m)*SmallFactorial(j - m))
    kmin = max(0, m - mp)
    kmax = min(j + m, j - mp)
    value = 0._dl
    do k = kmin, kmax
        term = prefactor/(SmallFactorial(j + m - k)*SmallFactorial(k)* &
            SmallFactorial(mp - m + k)*SmallFactorial(j - mp - k))
        if (mod(mp - m + k, 2) /= 0) term = -term
        cos_power = 2*j + m - mp - 2*k
        sin_power = mp - m + 2*k
        if (cos_power > 0) term = term*cos_half_beta**cos_power
        if (sin_power > 0) term = term*sin_half_beta**sin_power
        value = value + term
    end do

    end function LowIndexWignerDSeed

    pure subroutine CanonicalWignerPair(a_in, b_in, a, b, phase)
    ! d_ab = (-1)^(a-b)d_ba = (-1)^(a-b)d_-a,-b = d_-b,-a. Combining
    ! transpose and reflection first, then reflecting if necessary, maps all
    ! gradient-kernel pairs onto a>=|b|>=0 without changing their geometry.
    integer, intent(in) :: a_in, b_in
    integer, intent(out) :: a, b
    real(dl), intent(out) :: phase
    integer :: old_a

    a = a_in
    b = b_in
    phase = 1._dl
    if (abs(b) > abs(a)) then
        old_a = a
        a = -b
        b = -old_a
    end if
    if (a < 0) then
        if (mod(a - b, 2) /= 0) phase = -1._dl
        a = -a
        b = -b
    end if

    end subroutine CanonicalWignerPair

    pure subroutine CurvedDeflectionCovarianceAtX(lmin, lmax, x, Cphil3, sigma2, Cg2)
    integer, intent(in) :: lmin, lmax
    real(dl), intent(in) :: x, Cphil3(lmin:lmax)
    real(dl), intent(out) :: sigma2, Cg2
    integer :: l
    real(dl) :: sin2, p_lm2, p_lm1, p_l, dp_l, d11, dm11, lambda

    sin2 = max(1e-30_dl, 1._dl - x**2)
    sigma2 = 0._dl
    Cg2 = 0._dl
    p_lm2 = 1._dl
    p_lm1 = x
    if (lmin <= 1) then
        d11 = (1._dl - x)/2._dl + x
        dm11 = (1._dl + x)/2._dl - x
        sigma2 = (1._dl - d11)*Cphil3(1)
        Cg2 = dm11*Cphil3(1)
    end if
    do l = 2, lmax
        p_l = ((2*l - 1)*x*p_lm1 - (l - 1)*p_lm2)/l
        dp_l = l*(p_lm1 - x*p_l)/sin2
        if (l >= lmin) then
            lambda = real(l*(l + 1), dl)
            d11 = (1._dl - x)*dp_l/lambda + p_l
            dm11 = (1._dl + x)*dp_l/lambda - p_l
            sigma2 = sigma2 + (1._dl - d11)*Cphil3(l)
            Cg2 = Cg2 + dm11*Cphil3(l)
        end if
        p_lm2 = p_lm1
        p_lm1 = p_l
    end do

    end subroutine CurvedDeflectionCovarianceAtX

    pure subroutine ScaledModifiedBesselValues(x, nmax, values)
    ! Exponentially scaled integer-order I_n(x), evaluated by its rapidly
    ! convergent power series. The LC1 anisotropy arguments are order unity in
    ! the tested CMB applications, so this avoids an external special-function
    ! dependency and is stable for the tail orders.
    real(dl), intent(in) :: x
    integer, intent(in) :: nmax
    real(dl), intent(out) :: values(0:nmax)
    integer :: n, k
    real(dl) :: base, term, total, x2_over_4, scale

    x2_over_4 = x*x/4._dl
    scale = exp(-abs(x))
    base = 1._dl
    do n = 0, nmax
        if (n > 0) base = base*(x/2._dl)/n
        term = base
        total = term
        do k = 1, 200
            term = term*x2_over_4/(real(k, dl)*real(n + k, dl))
            total = total + term
            if (abs(term) <= epsilon(1._dl)*max(1._dl, abs(total))) exit
        end do
        values(n) = scale*total
    end do

    end subroutine ScaledModifiedBesselValues

    function ModifiedBesselCutoff(max_argument, tolerance, max_order) result(nmax)
    real(dl), intent(in) :: max_argument, tolerance
    integer, intent(in) :: max_order
    integer :: nmax, n, first_small
    real(dl), allocatable :: values(:)

    if (tolerance <= 0._dl) error stop 'LC1 Bessel tolerance must be positive'
    if (max_order < 0) error stop 'LC1 Bessel maximum order must be non-negative'
    if (max_argument == 0._dl) then
        nmax = 0
        return
    end if
    allocate(values(0:max_order + 2))
    call ScaledModifiedBesselValues(max_argument, max_order + 2, values)
    first_small = -1
    do n = 0, max_order + 2
        if (real(n, dl) >= max_argument .and. abs(values(n)) < tolerance) then
            if (first_small < 0) first_small = n
            if (n - first_small == 2) then
                nmax = max(0, first_small - 1)
                deallocate(values)
                return
            end if
        else
            first_small = -1
        end if
    end do
    error stop 'LC1 modified-Bessel sum did not converge by the requested maximum order'

    end function ModifiedBesselCutoff

    subroutine CurvedGradientCore(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, CGrads)
    ! Fused full-sky source-gradient transform. It evaluates all six Appendix-C
    ! spectra in one Gauss-Legendre sweep, retaining the exact fixed-index
    ! Wigner-d geometry and the common-damping O(C_gl,2^2) remapping kernel.
    ! Reflection and transpose identities reduce 35 nominal input d sequences
    ! (seven independent helicity channels times five offsets) to 12 recurrences.
    integer, intent(in) :: lmin, lmax, lmax_out
    real(dl), intent(in) :: sampling_factor
    real(dl), intent(in) :: Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax)
    real(dl), intent(in) :: CBB(lmin:lmax), CTE(lmin:lmax)
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)
    integer, parameter :: nchannels = 7, npairs = 12
    integer, parameter :: pair_a(npairs) = [1, 2, 2, 3, 3, 3, 4, 4, 4, 5, 5, 5]
    integer, parameter :: pair_b(npairs) = [0, -1, 1, -2, 0, 2, -3, -1, 1, -4, -2, 0]
    ! Independent channels: T(+); PP(t=2,+/-); PP(t=-2,+/-); TP(+/-).
    integer, parameter :: channel_u(nchannels) = [1, -1, -3, -1, -3, -1, -3]
    integer, parameter :: channel_v(nchannels) = [0, 2, 2, -2, -2, 0, 0]
    integer, parameter :: channel_s(nchannels) = [0, -2, -2, -2, -2, -2, -2]
    integer, parameter :: channel_r(nchannels) = [1, 1, -1, 1, -1, 1, -1]
    integer :: i, l, p, channel, offset, a, b, pair_ix, npoints, thread_ix
    integer :: pair_map(nchannels, -2:2), jmin(npairs)
    real(dl) :: pair_phase(nchannels, -2:2), output_phase(nchannels)
    real(dl) :: phase, lambda, derivative_weight, source_pp_minus, source_pp_plus
    real(dl) :: x, sin2, p_lm2, p_lm1, p_l, dp_l, d11, dm11, sigma2, Cg2
    real(dl) :: cos_half_beta, sin_half_beta, denominator, anisotropy, anisotropy2, damping, kernel
    real(dl) :: chi(nchannels), channel_cls(nchannels), weight
    real(dl), pointer :: xvals(:), weights(:)
    real(dl), allocatable :: source(:, :), rec_x(:, :), rec_c(:, :), rec_b(:, :)
    real(dl), allocatable :: lens_contrib(:, :, :)
    real(dl), allocatable :: previous2(:), previous1(:), current(:), output_d(:, :)

    if (lmax_out > lmax) error stop 'CurvedGradientCore requires lmax_out <= lmax'
    CGrads = 0._dl
    npoints = int(sampling_factor*lmax) + 1
    call GetCachedGaussLegendre(npoints, xvals, weights)

    ! Map every requested d_{u+nu,v-nu} to the 12 canonical recurrences.
    do channel = 1, nchannels
        do offset = -2, 2
            call CanonicalWignerPair(channel_u(channel) + offset, channel_v(channel) - offset, a, b, phase)
            pair_map(channel, offset) = 0
            do p = 1, npairs
                if (pair_a(p) == a .and. pair_b(p) == b) then
                    pair_map(channel, offset) = p
                    exit
                end if
            end do
            if (pair_map(channel, offset) == 0) error stop 'Missing canonical curved-gradient Wigner pair'
            pair_phase(channel, offset) = phase
        end do
        output_phase(channel) = pair_phase(channel, 0)
    end do

    allocate(source(nchannels, lmin:lmax), rec_x(npairs, 0:lmax), rec_c(npairs, 0:lmax), &
        rec_b(npairs, 0:lmax))
    source = 0._dl
    rec_x = 0._dl
    rec_c = 0._dl
    rec_b = 0._dl
    do p = 1, npairs
        jmin(p) = max(abs(pair_a(p)), abs(pair_b(p)))
        do l = jmin(p) + 2, lmax
            denominator = (l - 1._dl)*sqrt(real(l**2 - pair_a(p)**2, dl)* &
                real(l**2 - pair_b(p)**2, dl))
            rec_x(p, l) = (2*l - 1._dl)*l*(l - 1._dl)/denominator
            rec_c(p, l) = -(2*l - 1._dl)*pair_a(p)*pair_b(p)/denominator
            rec_b(p, l) = -l*sqrt(real((l - 1)**2 - pair_a(p)**2, dl)* &
                real((l - 1)**2 - pair_b(p)**2, dl))/denominator
        end do
    end do

    do l = max(1, lmin), lmax
        lambda = real(l*(l + 1), dl)
        derivative_weight = sqrt(lambda)
        source(1, l) = CTT(l)*derivative_weight
        source_pp_minus = CEE(l) - CBB(l)
        source_pp_plus = CEE(l) + CBB(l)
        derivative_weight = sqrt(max(0._dl, lambda - 2._dl))
        source(2, l) = source_pp_minus*derivative_weight
        source(4, l) = source_pp_plus*derivative_weight
        source(6, l) = CTE(l)*derivative_weight
        derivative_weight = -sqrt(max(0._dl, lambda - 6._dl))
        source(3, l) = source_pp_minus*derivative_weight
        source(5, l) = source_pp_plus*derivative_weight
        source(7, l) = CTE(l)*derivative_weight
    end do

    thread_ix = 1
    !$ thread_ix = OMP_GET_MAX_THREADS()
    allocate(lens_contrib(nchannels, 0:lmax_out, thread_ix), source=0._dl)

    !$OMP PARALLEL DEFAULT(PRIVATE), &
    !$OMP SHARED(lmin, lmax, lmax_out, npoints, xvals, weights, Cphil3, source), &
    !$OMP SHARED(jmin, pair_map, pair_phase, output_phase, rec_x, rec_c, rec_b, lens_contrib)
    thread_ix = 1
    !$ thread_ix = OMP_GET_THREAD_NUM() + 1
    allocate(previous2(npairs), previous1(npairs), current(npairs), output_d(nchannels, 0:lmax_out))
    !$OMP DO
    do i = 1, npoints
        x = xvals(i)
        weight = weights(i)
        sin2 = max(1e-30_dl, 1._dl - x**2)

        ! First pass: exact curved-sky deflection covariance from d_l,11 and d_l,-11.
        sigma2 = 0._dl
        Cg2 = 0._dl
        p_lm2 = 1._dl
        p_lm1 = x
        if (lmin <= 1) then
            d11 = (1._dl - x)/2._dl + x
            dm11 = (1._dl + x)/2._dl - x
            sigma2 = (1._dl - d11)*Cphil3(1)
            Cg2 = dm11*Cphil3(1)
        end if
        do l = 2, lmax
            p_l = ((2*l - 1)*x*p_lm1 - (l - 1)*p_lm2)/l
            dp_l = l*(p_lm1 - x*p_l)/sin2
            if (l >= lmin) then
                lambda = real(l*(l + 1), dl)
                d11 = (1._dl - x)*dp_l/lambda + p_l
                dm11 = (1._dl + x)*dp_l/lambda - p_l
                sigma2 = sigma2 + (1._dl - d11)*Cphil3(l)
                Cg2 = Cg2 + dm11*Cphil3(l)
            end if
            p_lm2 = p_lm1
            p_lm1 = p_l
        end do

        ! Second pass: all source helicities share the same 12 Wigner recurrences.
        cos_half_beta = sqrt(max(0._dl, (1._dl + x)/2._dl))
        sin_half_beta = sqrt(max(0._dl, (1._dl - x)/2._dl))
        previous2 = 0._dl
        previous1 = 0._dl
        output_d = 0._dl
        chi = 0._dl
        do l = 0, lmax
            do p = 1, npairs
                if (l < jmin(p)) then
                    current(p) = 0._dl
                else if (l <= jmin(p) + 1) then
                    current(p) = LowIndexWignerDSeed(l, pair_a(p), pair_b(p), &
                        cos_half_beta, sin_half_beta)
                else
                    current(p) = (rec_x(p, l)*x + rec_c(p, l))*previous1(p) + rec_b(p, l)*previous2(p)
                end if
            end do

            if (l <= lmax_out) then
                do channel = 1, nchannels
                    output_d(channel, l) = output_phase(channel)*current(pair_map(channel, 0))
                end do
            end if
            if (l >= lmin) then
                lambda = real(l*(l + 1), dl)
                anisotropy = 0.5_dl*lambda*Cg2
                anisotropy2 = anisotropy**2
                damping = exp(-0.5_dl*lambda*sigma2)
                do channel = 1, nchannels
                    kernel = (1._dl + anisotropy2/4._dl)*pair_phase(channel, 0)* &
                        current(pair_map(channel, 0))
                    kernel = kernel + anisotropy/2._dl*( &
                        pair_phase(channel, -1)*current(pair_map(channel, -1)) + &
                        pair_phase(channel, 1)*current(pair_map(channel, 1)))
                    kernel = kernel + anisotropy2/8._dl*( &
                        pair_phase(channel, -2)*current(pair_map(channel, -2)) + &
                        pair_phase(channel, 2)*current(pair_map(channel, 2)))
                    chi(channel) = chi(channel) + source(channel, l)*damping*kernel
                end do
            end if
            do p = 1, npairs
                if (l >= jmin(p)) then
                    previous2(p) = previous1(p)
                    previous1(p) = current(p)
                end if
            end do
        end do

        do l = 1, lmax_out
            do channel = 1, nchannels
                lens_contrib(channel, l, thread_ix) = lens_contrib(channel, l, thread_ix) + &
                    weight*chi(channel)*output_d(channel, l)
            end do
        end do
    end do
    !$OMP END DO
    deallocate(previous2, previous1, current, output_d)
    !$OMP END PARALLEL

    do l = 1, lmax_out
        channel_cls = 0._dl
        do thread_ix = 1, size(lens_contrib, 3)
            channel_cls = channel_cls + lens_contrib(:, l, thread_ix)
        end do
        lambda = real(l*(l + 1), dl)
        channel_cls(1) = channel_cls(1)*lambda/sqrt(lambda)
        derivative_weight = sqrt(max(0._dl, lambda - 2._dl))
        if (derivative_weight > 0._dl) then
            channel_cls([2, 4, 6]) = channel_cls([2, 4, 6])*lambda/derivative_weight
        else
            channel_cls([2, 4, 6]) = 0._dl
        end if
        derivative_weight = -sqrt(max(0._dl, lambda - 6._dl))
        if (derivative_weight /= 0._dl) then
            channel_cls([3, 5, 7]) = channel_cls([3, 5, 7])*lambda/derivative_weight
        else
            channel_cls([3, 5, 7]) = 0._dl
        end if

        CGrads(1, l) = channel_cls(1)
        CGrads(2, l) = (channel_cls(2) + channel_cls(3) + channel_cls(4) + channel_cls(5))/4._dl
        CGrads(3, l) = (-channel_cls(2) - channel_cls(3) + channel_cls(4) + channel_cls(5))/4._dl
        CGrads(4, l) = (channel_cls(3) - channel_cls(2))/2._dl
        CGrads(5, l) = (channel_cls(6) + channel_cls(7))/2._dl
        CGrads(6, l) = (channel_cls(7) - channel_cls(6))/2._dl
    end do
    CGrads(2:6, 0:min(2, lmax_out)) = 0._dl

    deallocate(source, rec_x, rec_c, rec_b, lens_contrib)

    end subroutine CurvedGradientCore

    subroutine CurvedGradientBesselCore(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, common_mode_shift, CGrads)
    ! All-order LC1/LC2 version of CurvedGradientCore. It selects global
    ! active offset ranges from scaled I_n coefficients, canonicalizes the
    ! resulting Wigner pairs, and streams the enlarged recurrence pool. LC2
    ! retains the independent common-mode index mu; LC1 fixes mu=0 after its
    ! analytic sum has been absorbed into the sigma2 damping.
    integer, intent(in) :: lmin, lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: sampling_factor, bessel_tolerance
    logical, intent(in) :: common_mode_shift
    real(dl), intent(in) :: Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax)
    real(dl), intent(in) :: CBB(lmin:lmax), CTE(lmin:lmax)
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)
    integer, parameter :: nchannels = 7
    integer, parameter :: channel_u(nchannels) = [1, -1, -3, -1, -3, -1, -3]
    integer, parameter :: channel_v(nchannels) = [0, 2, 2, -2, -2, 0, 0]
    integer :: i, l, p, channel, term, mu, nu, a, b, pair_ix, npoints, thread_ix
    integer :: mu_max, nu_max, nterms, zero_term, maxpairs, npairs
    integer, allocatable :: term_mu(:), term_nu(:), pair_a(:), pair_b(:), pair_map(:, :), jmin(:)
    real(dl), allocatable :: pair_phase(:, :), output_phase(:)
    real(dl) :: phase, lambda, derivative_weight, source_pp_minus, source_pp_plus
    real(dl) :: x, sigma2, Cg2, cos_half_beta, sin_half_beta, denominator
    real(dl) :: anisotropy, common_argument, damping, kernel, cgl0, max_argument
    real(dl) :: chi(nchannels), channel_cls(nchannels), weight
    real(dl), pointer :: xvals(:), weights(:)
    real(dl), allocatable :: source(:, :), rec_x(:, :), rec_c(:, :), rec_b(:, :)
    real(dl), allocatable :: lens_contrib(:, :, :), sigma2_values(:), Cg2_values(:)
    real(dl), allocatable :: previous2(:), previous1(:), current(:), output_d(:, :)
    real(dl), allocatable :: bessel_values(:), common_bessel_values(:), term_weights(:)

    if (lmax_out > lmax) error stop 'CurvedGradientLC1Core requires lmax_out <= lmax'
    CGrads = 0._dl
    npoints = int(sampling_factor*lmax) + 1
    call GetCachedGaussLegendre(npoints, xvals, weights)

    ! The active Wigner pool must be known before the main angular sweep. A
    ! cheap two-sequence pass supplies the actual maximum anisotropy argument;
    ! retaining these O(N_beta) covariance arrays is within the streaming
    ! memory contract and avoids a conservative C_gl(0)-based cutoff.
    allocate(sigma2_values(npoints), Cg2_values(npoints))
    !$OMP PARALLEL DO DEFAULT(PRIVATE), SHARED(lmin, lmax, npoints, xvals, Cphil3, sigma2_values, Cg2_values)
    do i = 1, npoints
        call CurvedDeflectionCovarianceAtX(lmin, lmax, xvals(i), Cphil3, sigma2_values(i), Cg2_values(i))
    end do
    !$OMP END PARALLEL DO
    cgl0 = sum(Cphil3)
    max_argument = 0.5_dl*real(lmax, dl)*real(lmax + 1, dl)*maxval(abs(Cg2_values))
    nu_max = ModifiedBesselCutoff(max_argument, bessel_tolerance, bessel_max_order)
    if (common_mode_shift) then
        max_argument = 0.5_dl*real(lmax, dl)*real(lmax + 1, dl)* &
            maxval(abs(cgl0 - sigma2_values))
        mu_max = ModifiedBesselCutoff(max_argument, bessel_tolerance, bessel_max_order)
    else
        mu_max = 0
    end if

    nterms = (2*mu_max + 1)*(2*nu_max + 1)
    allocate(term_mu(nterms), term_nu(nterms))
    term = 0
    zero_term = 0
    do mu = -mu_max, mu_max
        do nu = -nu_max, nu_max
            term = term + 1
            term_mu(term) = mu
            term_nu(term) = nu
            if (mu == 0 .and. nu == 0) zero_term = term
        end do
    end do

    maxpairs = nchannels*nterms
    allocate(pair_a(maxpairs), pair_b(maxpairs), pair_map(nchannels, nterms), &
        pair_phase(nchannels, nterms), output_phase(nchannels))
    npairs = 0
    do channel = 1, nchannels
        do term = 1, nterms
            call CanonicalWignerPair(channel_u(channel) + term_mu(term) + term_nu(term), &
                channel_v(channel) + term_mu(term) - term_nu(term), a, b, phase)
            pair_ix = 0
            do p = 1, npairs
                if (pair_a(p) == a .and. pair_b(p) == b) then
                    pair_ix = p
                    exit
                end if
            end do
            if (pair_ix == 0) then
                npairs = npairs + 1
                pair_a(npairs) = a
                pair_b(npairs) = b
                pair_ix = npairs
            end if
            pair_map(channel, term) = pair_ix
            pair_phase(channel, term) = phase
        end do
        output_phase(channel) = pair_phase(channel, zero_term)
    end do

    allocate(jmin(npairs), source(nchannels, lmin:lmax), rec_x(npairs, 0:lmax), &
        rec_c(npairs, 0:lmax), rec_b(npairs, 0:lmax))
    source = 0._dl
    rec_x = 0._dl
    rec_c = 0._dl
    rec_b = 0._dl
    do p = 1, npairs
        jmin(p) = max(abs(pair_a(p)), abs(pair_b(p)))
        do l = jmin(p) + 2, lmax
            denominator = (l - 1._dl)*sqrt(real(l**2 - pair_a(p)**2, dl)* &
                real(l**2 - pair_b(p)**2, dl))
            rec_x(p, l) = (2*l - 1._dl)*l*(l - 1._dl)/denominator
            rec_c(p, l) = -(2*l - 1._dl)*pair_a(p)*pair_b(p)/denominator
            rec_b(p, l) = -l*sqrt(real((l - 1)**2 - pair_a(p)**2, dl)* &
                real((l - 1)**2 - pair_b(p)**2, dl))/denominator
        end do
    end do

    do l = max(1, lmin), lmax
        lambda = real(l*(l + 1), dl)
        derivative_weight = sqrt(lambda)
        source(1, l) = CTT(l)*derivative_weight
        source_pp_minus = CEE(l) - CBB(l)
        source_pp_plus = CEE(l) + CBB(l)
        derivative_weight = sqrt(max(0._dl, lambda - 2._dl))
        source(2, l) = source_pp_minus*derivative_weight
        source(4, l) = source_pp_plus*derivative_weight
        source(6, l) = CTE(l)*derivative_weight
        derivative_weight = -sqrt(max(0._dl, lambda - 6._dl))
        source(3, l) = source_pp_minus*derivative_weight
        source(5, l) = source_pp_plus*derivative_weight
        source(7, l) = CTE(l)*derivative_weight
    end do

    thread_ix = 1
    !$ thread_ix = OMP_GET_MAX_THREADS()
    allocate(lens_contrib(nchannels, 0:lmax_out, thread_ix), source=0._dl)

    !$OMP PARALLEL DEFAULT(PRIVATE), &
    !$OMP SHARED(lmin, lmax, lmax_out, npoints, xvals, weights, source, sigma2_values, Cg2_values), &
    !$OMP SHARED(mu_max, nu_max, nterms, zero_term, npairs, jmin, term_mu, term_nu), &
    !$OMP SHARED(pair_map, pair_phase, output_phase, pair_a, pair_b, common_mode_shift, cgl0), &
    !$OMP SHARED(rec_x, rec_c, rec_b, lens_contrib)
    thread_ix = 1
    !$ thread_ix = OMP_GET_THREAD_NUM() + 1
    allocate(previous2(npairs), previous1(npairs), current(npairs), output_d(nchannels, 0:lmax_out), &
        bessel_values(0:nu_max), common_bessel_values(0:mu_max), term_weights(nterms))
    !$OMP DO
    do i = 1, npoints
        x = xvals(i)
        weight = weights(i)
        sigma2 = sigma2_values(i)
        Cg2 = Cg2_values(i)
        cos_half_beta = sqrt(max(0._dl, (1._dl + x)/2._dl))
        sin_half_beta = sqrt(max(0._dl, (1._dl - x)/2._dl))
        previous2 = 0._dl
        previous1 = 0._dl
        output_d = 0._dl
        chi = 0._dl
        do l = 0, lmax
            do p = 1, npairs
                if (l < jmin(p)) then
                    current(p) = 0._dl
                else if (l <= jmin(p) + 1) then
                    current(p) = LowIndexWignerDSeed(l, pair_a(p), pair_b(p), &
                        cos_half_beta, sin_half_beta)
                else
                    current(p) = (rec_x(p, l)*x + rec_c(p, l))*previous1(p) + rec_b(p, l)*previous2(p)
                end if
            end do

            if (l <= lmax_out) then
                do channel = 1, nchannels
                    output_d(channel, l) = output_phase(channel)*current(pair_map(channel, zero_term))
                end do
            end if
            if (l >= lmin) then
                lambda = real(l*(l + 1), dl)
                anisotropy = 0.5_dl*lambda*Cg2
                call ScaledModifiedBesselValues(anisotropy, nu_max, bessel_values)
                if (common_mode_shift) then
                    common_argument = 0.5_dl*lambda*(cgl0 - sigma2)
                    call ScaledModifiedBesselValues(common_argument, mu_max, common_bessel_values)
                    damping = exp(-0.5_dl*lambda*cgl0 + abs(common_argument) + abs(anisotropy))
                else
                    common_bessel_values = 1._dl
                    damping = exp(-0.5_dl*lambda*sigma2 + abs(anisotropy))
                end if
                do term = 1, nterms
                    term_weights(term) = common_bessel_values(abs(term_mu(term)))* &
                        bessel_values(abs(term_nu(term)))
                end do
                do channel = 1, nchannels
                    kernel = 0._dl
                    do term = 1, nterms
                        kernel = kernel + term_weights(term)*pair_phase(channel, term)* &
                            current(pair_map(channel, term))
                    end do
                    chi(channel) = chi(channel) + source(channel, l)*damping*kernel
                end do
            end if
            do p = 1, npairs
                if (l >= jmin(p)) then
                    previous2(p) = previous1(p)
                    previous1(p) = current(p)
                end if
            end do
        end do

        do l = 1, lmax_out
            do channel = 1, nchannels
                lens_contrib(channel, l, thread_ix) = lens_contrib(channel, l, thread_ix) + &
                    weight*chi(channel)*output_d(channel, l)
            end do
        end do
    end do
    !$OMP END DO
    deallocate(previous2, previous1, current, output_d, bessel_values, common_bessel_values, term_weights)
    !$OMP END PARALLEL

    do l = 1, lmax_out
        channel_cls = 0._dl
        do thread_ix = 1, size(lens_contrib, 3)
            channel_cls = channel_cls + lens_contrib(:, l, thread_ix)
        end do
        lambda = real(l*(l + 1), dl)
        channel_cls(1) = channel_cls(1)*lambda/sqrt(lambda)
        derivative_weight = sqrt(max(0._dl, lambda - 2._dl))
        if (derivative_weight > 0._dl) then
            channel_cls([2, 4, 6]) = channel_cls([2, 4, 6])*lambda/derivative_weight
        else
            channel_cls([2, 4, 6]) = 0._dl
        end if
        derivative_weight = -sqrt(max(0._dl, lambda - 6._dl))
        if (derivative_weight /= 0._dl) then
            channel_cls([3, 5, 7]) = channel_cls([3, 5, 7])*lambda/derivative_weight
        else
            channel_cls([3, 5, 7]) = 0._dl
        end if

        CGrads(1, l) = channel_cls(1)
        CGrads(2, l) = (channel_cls(2) + channel_cls(3) + channel_cls(4) + channel_cls(5))/4._dl
        CGrads(3, l) = (-channel_cls(2) - channel_cls(3) + channel_cls(4) + channel_cls(5))/4._dl
        CGrads(4, l) = (channel_cls(3) - channel_cls(2))/2._dl
        CGrads(5, l) = (channel_cls(6) + channel_cls(7))/2._dl
        CGrads(6, l) = (channel_cls(7) - channel_cls(6))/2._dl
    end do
    CGrads(2:6, 0:min(2, lmax_out)) = 0._dl

    deallocate(term_mu, term_nu, pair_a, pair_b, pair_map, pair_phase, output_phase, jmin, source, &
        rec_x, rec_c, rec_b, lens_contrib, sigma2_values, Cg2_values)

    end subroutine CurvedGradientBesselCore

    subroutine CurvedGradientLC1Core(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, CGrads)
    integer, intent(in) :: lmin, lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: sampling_factor, bessel_tolerance
    real(dl), intent(in) :: Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax)
    real(dl), intent(in) :: CBB(lmin:lmax), CTE(lmin:lmax)
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)

    call CurvedGradientBesselCore(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, .false., CGrads)

    end subroutine CurvedGradientLC1Core

    subroutine CurvedGradientLC2Core(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, CGrads)
    integer, intent(in) :: lmin, lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: sampling_factor, bessel_tolerance
    real(dl), intent(in) :: Cphil3(lmin:lmax), CTT(lmin:lmax), CEE(lmin:lmax)
    real(dl), intent(in) :: CBB(lmin:lmax), CTE(lmin:lmax)
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)

    call CurvedGradientBesselCore(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, .true., CGrads)

    end subroutine CurvedGradientLC2Core

    subroutine CurvedScalarSecondCore(lmin, lmax, lmax_out, sampling_factor, Cphil3, CTT, &
        bessel_tolerance, bessel_max_order, kernel_order, CSecond)
    ! Fused scalar N=2 source-descendant transform. The four channels are the
    ! allocation-resolved H0, H2, G0 and G2 spectra. kernel_order=0 evaluates
    ! the common-damping quadratic kernel, 1 evaluates all-order LC1, and 2
    ! evaluates the literal finite-support two-index LC2 approximation.
    integer, intent(in) :: lmin, lmax, lmax_out, bessel_max_order, kernel_order
    real(dl), intent(in) :: sampling_factor, bessel_tolerance
    real(dl), intent(in) :: Cphil3(lmin:lmax), CTT(lmin:lmax)
    real(dl), intent(out) :: CSecond(4, 0:lmax_out)
    integer, parameter :: nchannels = 4
    integer, parameter :: channel_u(nchannels) = [0, 2, 1, 1]
    integer, parameter :: channel_v(nchannels) = [0, 0, 1, -1]
    integer :: i, l, p, channel, term, mu, nu, a, b, pair_ix, npoints, thread_ix
    integer :: mu_max, nu_max, nterms, zero_term, maxpairs, npairs
    integer, allocatable :: term_mu(:), term_nu(:), pair_a(:), pair_b(:), pair_map(:, :), jmin(:)
    real(dl), allocatable :: pair_phase(:, :), output_phase(:)
    real(dl) :: phase, lambda, mu_weight, x, sigma2, Cg2, cos_half_beta, sin_half_beta, denominator
    real(dl) :: anisotropy, anisotropy2, common_argument, damping, kernel, cgl0, max_argument, weight
    real(dl) :: chi(nchannels), channel_cls(nchannels)
    real(dl), pointer :: xvals(:), weights(:)
    real(dl), allocatable :: source(:, :), rec_x(:, :), rec_c(:, :), rec_b(:, :)
    real(dl), allocatable :: lens_contrib(:, :, :), sigma2_values(:), Cg2_values(:)
    real(dl), allocatable :: previous2(:), previous1(:), current(:), output_d(:, :)
    real(dl), allocatable :: bessel_values(:), common_bessel_values(:), term_weights(:)

    if (lmax_out > lmax) error stop 'CurvedScalarSecondCore requires lmax_out <= lmax'
    if (kernel_order < 0 .or. kernel_order > 2) error stop 'Invalid scalar N=2 remapping kernel'
    CSecond = 0._dl
    npoints = int(sampling_factor*lmax) + 1
    call GetCachedGaussLegendre(npoints, xvals, weights)

    allocate(sigma2_values(npoints), Cg2_values(npoints))
    !$OMP PARALLEL DO DEFAULT(PRIVATE), SHARED(lmin, lmax, npoints, xvals, Cphil3, sigma2_values, Cg2_values)
    do i = 1, npoints
        call CurvedDeflectionCovarianceAtX(lmin, lmax, xvals(i), Cphil3, sigma2_values(i), Cg2_values(i))
    end do
    !$OMP END PARALLEL DO
    cgl0 = sum(Cphil3)

    if (kernel_order == 0) then
        mu_max = 0
        nu_max = 2
    else
        max_argument = 0.5_dl*real(lmax, dl)*real(lmax + 1, dl)*maxval(abs(Cg2_values))
        nu_max = ModifiedBesselCutoff(max_argument, bessel_tolerance, bessel_max_order)
        if (kernel_order == 2) then
            max_argument = 0.5_dl*real(lmax, dl)*real(lmax + 1, dl)* &
                maxval(abs(cgl0 - sigma2_values))
            mu_max = ModifiedBesselCutoff(max_argument, bessel_tolerance, bessel_max_order)
        else
            mu_max = 0
        end if
    end if

    nterms = (2*mu_max + 1)*(2*nu_max + 1)
    allocate(term_mu(nterms), term_nu(nterms))
    term = 0
    zero_term = 0
    do mu = -mu_max, mu_max
        do nu = -nu_max, nu_max
            term = term + 1
            term_mu(term) = mu
            term_nu(term) = nu
            if (mu == 0 .and. nu == 0) zero_term = term
        end do
    end do

    maxpairs = nchannels*nterms
    allocate(pair_a(maxpairs), pair_b(maxpairs), pair_map(nchannels, nterms), &
        pair_phase(nchannels, nterms), output_phase(nchannels))
    npairs = 0
    do channel = 1, nchannels
        do term = 1, nterms
            call CanonicalWignerPair(channel_u(channel) + term_mu(term) + term_nu(term), &
                channel_v(channel) + term_mu(term) - term_nu(term), a, b, phase)
            pair_ix = 0
            do p = 1, npairs
                if (pair_a(p) == a .and. pair_b(p) == b) then
                    pair_ix = p
                    exit
                end if
            end do
            if (pair_ix == 0) then
                npairs = npairs + 1
                pair_a(npairs) = a
                pair_b(npairs) = b
                pair_ix = npairs
            end if
            pair_map(channel, term) = pair_ix
            pair_phase(channel, term) = phase
        end do
        output_phase(channel) = pair_phase(channel, zero_term)
    end do

    allocate(jmin(npairs), source(nchannels, lmin:lmax), rec_x(npairs, 0:lmax), &
        rec_c(npairs, 0:lmax), rec_b(npairs, 0:lmax))
    source = 0._dl
    rec_x = 0._dl
    rec_c = 0._dl
    rec_b = 0._dl
    do p = 1, npairs
        jmin(p) = max(abs(pair_a(p)), abs(pair_b(p)))
        do l = jmin(p) + 2, lmax
            denominator = (l - 1._dl)*sqrt(real(l**2 - pair_a(p)**2, dl)* &
                real(l**2 - pair_b(p)**2, dl))
            rec_x(p, l) = (2*l - 1._dl)*l*(l - 1._dl)/denominator
            rec_c(p, l) = -(2*l - 1._dl)*pair_a(p)*pair_b(p)/denominator
            rec_b(p, l) = -l*sqrt(real((l - 1)**2 - pair_a(p)**2, dl)* &
                real((l - 1)**2 - pair_b(p)**2, dl))/denominator
        end do
    end do

    do l = max(1, lmin), lmax
        lambda = real(l*(l + 1), dl)
        mu_weight = sqrt(max(0._dl, lambda*(lambda - 2._dl)))
        source(1, l) = -CTT(l)*lambda
        source(2, l) = CTT(l)*mu_weight
        source(3, l) = CTT(l)*lambda
        source(4, l) = -CTT(l)*lambda
    end do

    thread_ix = 1
    !$ thread_ix = OMP_GET_MAX_THREADS()
    allocate(lens_contrib(nchannels, 0:lmax_out, thread_ix), source=0._dl)

    !$OMP PARALLEL DEFAULT(PRIVATE), &
    !$OMP SHARED(lmin, lmax, lmax_out, npoints, xvals, weights, source, sigma2_values, Cg2_values), &
    !$OMP SHARED(kernel_order, mu_max, nu_max, nterms, zero_term, npairs, jmin, term_mu, term_nu), &
    !$OMP SHARED(pair_map, pair_phase, output_phase, pair_a, pair_b, cgl0), &
    !$OMP SHARED(rec_x, rec_c, rec_b, lens_contrib)
    thread_ix = 1
    !$ thread_ix = OMP_GET_THREAD_NUM() + 1
    allocate(previous2(npairs), previous1(npairs), current(npairs), output_d(nchannels, 0:lmax_out), &
        bessel_values(0:nu_max), common_bessel_values(0:mu_max), term_weights(nterms))
    !$OMP DO
    do i = 1, npoints
        x = xvals(i)
        weight = weights(i)
        sigma2 = sigma2_values(i)
        Cg2 = Cg2_values(i)
        cos_half_beta = sqrt(max(0._dl, (1._dl + x)/2._dl))
        sin_half_beta = sqrt(max(0._dl, (1._dl - x)/2._dl))
        previous2 = 0._dl
        previous1 = 0._dl
        output_d = 0._dl
        chi = 0._dl
        do l = 0, lmax
            do p = 1, npairs
                if (l < jmin(p)) then
                    current(p) = 0._dl
                else if (l <= jmin(p) + 1) then
                    current(p) = LowIndexWignerDSeed(l, pair_a(p), pair_b(p), &
                        cos_half_beta, sin_half_beta)
                else
                    current(p) = (rec_x(p, l)*x + rec_c(p, l))*previous1(p) + rec_b(p, l)*previous2(p)
                end if
            end do

            if (l <= lmax_out) then
                do channel = 1, nchannels
                    output_d(channel, l) = output_phase(channel)*current(pair_map(channel, zero_term))
                end do
            end if
            if (l >= lmin) then
                lambda = real(l*(l + 1), dl)
                anisotropy = 0.5_dl*lambda*Cg2
                if (kernel_order == 0) then
                    anisotropy2 = anisotropy**2
                    do term = 1, nterms
                        select case (abs(term_nu(term)))
                        case (0)
                            term_weights(term) = 1._dl + anisotropy2/4._dl
                        case (1)
                            term_weights(term) = anisotropy/2._dl
                        case default
                            term_weights(term) = anisotropy2/8._dl
                        end select
                    end do
                    damping = exp(-0.5_dl*lambda*sigma2)
                else
                    call ScaledModifiedBesselValues(anisotropy, nu_max, bessel_values)
                    if (kernel_order == 2) then
                        common_argument = 0.5_dl*lambda*(cgl0 - sigma2)
                        call ScaledModifiedBesselValues(common_argument, mu_max, common_bessel_values)
                        damping = exp(-0.5_dl*lambda*cgl0 + abs(common_argument) + abs(anisotropy))
                    else
                        common_bessel_values = 1._dl
                        damping = exp(-0.5_dl*lambda*sigma2 + abs(anisotropy))
                    end if
                    do term = 1, nterms
                        term_weights(term) = common_bessel_values(abs(term_mu(term)))* &
                            bessel_values(abs(term_nu(term)))
                    end do
                end if
                do channel = 1, nchannels
                    kernel = 0._dl
                    do term = 1, nterms
                        kernel = kernel + term_weights(term)*pair_phase(channel, term)* &
                            current(pair_map(channel, term))
                    end do
                    chi(channel) = chi(channel) + source(channel, l)*damping*kernel
                end do
            end if
            do p = 1, npairs
                if (l >= jmin(p)) then
                    previous2(p) = previous1(p)
                    previous1(p) = current(p)
                end if
            end do
        end do

        do l = 1, lmax_out
            do channel = 1, nchannels
                lens_contrib(channel, l, thread_ix) = lens_contrib(channel, l, thread_ix) + &
                    weight*chi(channel)*output_d(channel, l)
            end do
        end do
    end do
    !$OMP END DO
    deallocate(previous2, previous1, current, output_d, bessel_values, common_bessel_values, term_weights)
    !$OMP END PARALLEL

    do l = 1, lmax_out
        channel_cls = 0._dl
        do thread_ix = 1, size(lens_contrib, 3)
            channel_cls = channel_cls + lens_contrib(:, l, thread_ix)
        end do
        lambda = real(l*(l + 1), dl)
        mu_weight = sqrt(max(0._dl, lambda*(lambda - 2._dl)))
        CSecond(1, l) = -channel_cls(1)
        if (mu_weight > 0._dl) CSecond(2, l) = channel_cls(2)*lambda/mu_weight
        CSecond(3, l) = channel_cls(3)
        CSecond(4, l) = -channel_cls(4)
    end do

    deallocate(term_mu, term_nu, pair_a, pair_b, pair_map, pair_phase, output_phase, jmin, source, &
        rec_x, rec_c, rec_b, lens_contrib, sigma2_values, Cg2_values)

    end subroutine CurvedScalarSecondCore

    subroutine CurvedSkyCGradsFromCls(Cls, CPP, lmax, lmax_out, sampling_factor, CGrads)
    ! Array API used by camb.correlations. Inputs and outputs use the public
    ! D_l conventions: l(l+1)C_l/2pi for CMB and [l(l+1)]^2C_l^phiphi/2pi.
    integer, intent(in) :: lmax, lmax_out
    real(dl), intent(in) :: Cls(4, 0:lmax), CPP(0:lmax), sampling_factor
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)
    integer :: l
    real(dl) :: base_weight
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    allocate(Cphil3(1:lmax), CTT(1:lmax), CEE(1:lmax), CBB(1:lmax), CTE(1:lmax))
    do l = 1, lmax
        Cphil3(l) = CPP(l)*(l + 0.5_dl)/real(l*(l + 1), dl)
        base_weight = (2*l + 1._dl)/(2._dl*l*(l + 1._dl))
        CTT(l) = Cls(1, l)*base_weight
        CEE(l) = Cls(2, l)*base_weight
        CBB(l) = Cls(3, l)*base_weight
        CTE(l) = Cls(4, l)*base_weight
    end do
    call CurvedGradientCore(1, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine CurvedSkyCGradsFromCls

    subroutine CurvedSkyCGradsFromClsLC1(Cls, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, CGrads)
    ! Array API for the all-order one-index LC1 fused transform.
    integer, intent(in) :: lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: Cls(4, 0:lmax), CPP(0:lmax), sampling_factor, bessel_tolerance
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)
    integer :: l
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    if (lmax < 1) error stop 'CurvedSkyCGradsFromClsLC1 requires lmax >= 1'
    allocate(Cphil3(1:lmax), CTT(1:lmax), CEE(1:lmax), CBB(1:lmax), CTE(1:lmax))
    do l = 1, lmax
        Cphil3(l) = (2*l + 1._dl)*CPP(l)/(2._dl*l*(l + 1._dl))
        CTT(l) = (2*l + 1._dl)*Cls(1, l)/(2._dl*l*(l + 1._dl))
        CEE(l) = (2*l + 1._dl)*Cls(2, l)/(2._dl*l*(l + 1._dl))
        CBB(l) = (2*l + 1._dl)*Cls(3, l)/(2._dl*l*(l + 1._dl))
        CTE(l) = (2*l + 1._dl)*Cls(4, l)/(2._dl*l*(l + 1._dl))
    end do
    call CurvedGradientLC1Core(1, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine CurvedSkyCGradsFromClsLC1

    subroutine CurvedSkyCGradsFromClsLC2(Cls, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, CGrads)
    ! Array API for the all-order two-index LC2 fused transform.
    integer, intent(in) :: lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: Cls(4, 0:lmax), CPP(0:lmax), sampling_factor, bessel_tolerance
    real(dl), intent(out) :: CGrads(6, 0:lmax_out)
    integer :: l
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    if (lmax < 1) error stop 'CurvedSkyCGradsFromClsLC2 requires lmax >= 1'
    allocate(Cphil3(1:lmax), CTT(1:lmax), CEE(1:lmax), CBB(1:lmax), CTE(1:lmax))
    do l = 1, lmax
        Cphil3(l) = (2*l + 1._dl)*CPP(l)/(2._dl*l*(l + 1._dl))
        CTT(l) = (2*l + 1._dl)*Cls(1, l)/(2._dl*l*(l + 1._dl))
        CEE(l) = (2*l + 1._dl)*Cls(2, l)/(2._dl*l*(l + 1._dl))
        CBB(l) = (2*l + 1._dl)*Cls(3, l)/(2._dl*l*(l + 1._dl))
        CTE(l) = (2*l + 1._dl)*Cls(4, l)/(2._dl*l*(l + 1._dl))
    end do
    call CurvedGradientLC2Core(1, lmax, lmax_out, sampling_factor, Cphil3, CTT, CEE, CBB, CTE, &
        bessel_tolerance, bessel_max_order, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine CurvedSkyCGradsFromClsLC2

    subroutine CurvedSkyScalarSecondFromClsKernel(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, kernel_order, CSecond)
    integer, intent(in) :: lmax, lmax_out, bessel_max_order, kernel_order
    real(dl), intent(in) :: ClTT(0:lmax), CPP(0:lmax), sampling_factor, bessel_tolerance
    real(dl), intent(out) :: CSecond(4, 0:lmax_out)
    integer :: l
    real(dl), allocatable :: Cphil3(:), CTT(:)

    if (lmax < 1) error stop 'CurvedSkyScalarSecondFromCls requires lmax >= 1'
    allocate(Cphil3(1:lmax), CTT(1:lmax))
    do l = 1, lmax
        Cphil3(l) = (2*l + 1._dl)*CPP(l)/(2._dl*l*(l + 1._dl))
        CTT(l) = (2*l + 1._dl)*ClTT(l)/(2._dl*l*(l + 1._dl))
    end do
    call CurvedScalarSecondCore(1, lmax, lmax_out, sampling_factor, Cphil3, CTT, &
        bessel_tolerance, bessel_max_order, kernel_order, CSecond)
    deallocate(Cphil3, CTT)

    end subroutine CurvedSkyScalarSecondFromClsKernel

    subroutine CurvedSkyScalarSecondFromCls(ClTT, CPP, lmax, lmax_out, sampling_factor, CSecond)
    integer, intent(in) :: lmax, lmax_out
    real(dl), intent(in) :: ClTT(0:lmax), CPP(0:lmax), sampling_factor
    real(dl), intent(out) :: CSecond(4, 0:lmax_out)

    call CurvedSkyScalarSecondFromClsKernel(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        1e-12_dl, 32, 0, CSecond)

    end subroutine CurvedSkyScalarSecondFromCls

    subroutine CurvedSkyScalarSecondFromClsLC1(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, CSecond)
    integer, intent(in) :: lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: ClTT(0:lmax), CPP(0:lmax), sampling_factor, bessel_tolerance
    real(dl), intent(out) :: CSecond(4, 0:lmax_out)

    call CurvedSkyScalarSecondFromClsKernel(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, 1, CSecond)

    end subroutine CurvedSkyScalarSecondFromClsLC1

    subroutine CurvedSkyScalarSecondFromClsLC2(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, CSecond)
    integer, intent(in) :: lmax, lmax_out, bessel_max_order
    real(dl), intent(in) :: ClTT(0:lmax), CPP(0:lmax), sampling_factor, bessel_tolerance
    real(dl), intent(out) :: CSecond(4, 0:lmax_out)

    call CurvedSkyScalarSecondFromClsKernel(ClTT, CPP, lmax, lmax_out, sampling_factor, &
        bessel_tolerance, bessel_max_order, 2, CSecond)

    end subroutine CurvedSkyScalarSecondFromClsLC2

    subroutine GetCurvedSkyCGrads(State, lmax, CGrads)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)

    end subroutine GetCurvedSkyCGrads

    subroutine GetCurvedSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    integer :: lmax_sum
    real(dl) :: sampling_factor
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    lmax_sum = LensingExtrapLmax(State)
    allocate(Cphil3(State%CP%Min_l:lmax_sum), CTT(State%CP%Min_l:lmax_sum))
    allocate(CEE(State%CP%Min_l:lmax_sum), CBB(State%CP%Min_l:lmax_sum), CTE(State%CP%Min_l:lmax_sum))
    call PrepareLensedCLSpectra(State, State%CLdata, State%CP%Min_l, lmax_sum, .false., .false., &
        CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return
    CBB = 0._dl
    sampling_factor = 1.4_dl*State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    call CurvedGradientCore(State%CP%Min_l, lmax_sum, lmax, sampling_factor, &
        Cphil3, CTT, CEE, CBB, CTE, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine GetCurvedSkyCGradsWithSpectrum

    subroutine GetCurvedSkyCGradsLC1(State, lmax, bessel_tolerance, bessel_max_order, CGrads)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(in) :: bessel_tolerance
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyCGradsWithSpectrumLC1(State, CPP, lmax, bessel_tolerance, bessel_max_order, CGrads)

    end subroutine GetCurvedSkyCGradsLC1

    subroutine GetCurvedSkyCGradsWithSpectrumLC1(State, CPP, lmax, bessel_tolerance, bessel_max_order, CGrads)
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l), bessel_tolerance
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    integer :: lmax_sum
    real(dl) :: sampling_factor
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    lmax_sum = LensingExtrapLmax(State)
    allocate(Cphil3(State%CP%Min_l:lmax_sum), CTT(State%CP%Min_l:lmax_sum))
    allocate(CEE(State%CP%Min_l:lmax_sum), CBB(State%CP%Min_l:lmax_sum), CTE(State%CP%Min_l:lmax_sum))
    call PrepareLensedCLSpectra(State, State%CLdata, State%CP%Min_l, lmax_sum, .false., .false., &
        CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return
    CBB = 0._dl
    sampling_factor = 1.4_dl*State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    call CurvedGradientLC1Core(State%CP%Min_l, lmax_sum, lmax, sampling_factor, &
        Cphil3, CTT, CEE, CBB, CTE, bessel_tolerance, bessel_max_order, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine GetCurvedSkyCGradsWithSpectrumLC1

    subroutine GetCurvedSkyCGradsLC2(State, lmax, bessel_tolerance, bessel_max_order, CGrads)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(in) :: bessel_tolerance
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyCGradsWithSpectrumLC2(State, CPP, lmax, bessel_tolerance, bessel_max_order, CGrads)

    end subroutine GetCurvedSkyCGradsLC2

    subroutine GetCurvedSkyCGradsWithSpectrumLC2(State, CPP, lmax, bessel_tolerance, bessel_max_order, CGrads)
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l), bessel_tolerance
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(out) :: CGrads(6, 0:lmax)
    integer :: lmax_sum
    real(dl) :: sampling_factor
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CBB(:), CTE(:)

    lmax_sum = LensingExtrapLmax(State)
    allocate(Cphil3(State%CP%Min_l:lmax_sum), CTT(State%CP%Min_l:lmax_sum))
    allocate(CEE(State%CP%Min_l:lmax_sum), CBB(State%CP%Min_l:lmax_sum), CTE(State%CP%Min_l:lmax_sum))
    call PrepareLensedCLSpectra(State, State%CLdata, State%CP%Min_l, lmax_sum, .false., .false., &
        CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return
    CBB = 0._dl
    sampling_factor = 1.4_dl*State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    call CurvedGradientLC2Core(State%CP%Min_l, lmax_sum, lmax, sampling_factor, &
        Cphil3, CTT, CEE, CBB, CTE, bessel_tolerance, bessel_max_order, CGrads)
    deallocate(Cphil3, CTT, CEE, CBB, CTE)

    end subroutine GetCurvedSkyCGradsWithSpectrumLC2

    subroutine GetCurvedSkyScalarSecondWithSpectrumKernel(State, CPP, lmax, bessel_tolerance, &
        bessel_max_order, kernel_order, CSecond)
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l), bessel_tolerance
    integer, intent(in) :: lmax, bessel_max_order, kernel_order
    real(dl), intent(out) :: CSecond(4, 0:lmax)
    integer :: lmax_sum
    real(dl) :: sampling_factor
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CTE(:)

    lmax_sum = LensingExtrapLmax(State)
    allocate(Cphil3(State%CP%Min_l:lmax_sum), CTT(State%CP%Min_l:lmax_sum))
    allocate(CEE(State%CP%Min_l:lmax_sum), CTE(State%CP%Min_l:lmax_sum))
    call PrepareLensedCLSpectra(State, State%CLdata, State%CP%Min_l, lmax_sum, .false., .false., &
        CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return
    sampling_factor = 1.4_dl*State%CP%Accuracy%AccuracyBoost*State%CP%Accuracy%LensingBoost
    call CurvedScalarSecondCore(State%CP%Min_l, lmax_sum, lmax, sampling_factor, Cphil3, CTT, &
        bessel_tolerance, bessel_max_order, kernel_order, CSecond)
    deallocate(Cphil3, CTT, CEE, CTE)

    end subroutine GetCurvedSkyScalarSecondWithSpectrumKernel

    subroutine GetCurvedSkyScalarSecond(State, lmax, CSecond)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    real(dl), intent(out) :: CSecond(4, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyScalarSecondWithSpectrum(State, CPP, lmax, CSecond)

    end subroutine GetCurvedSkyScalarSecond

    subroutine GetCurvedSkyScalarSecondWithSpectrum(State, CPP, lmax, CSecond)
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    real(dl), intent(out) :: CSecond(4, 0:lmax)

    call GetCurvedSkyScalarSecondWithSpectrumKernel(State, CPP, lmax, 1e-12_dl, 32, 0, CSecond)

    end subroutine GetCurvedSkyScalarSecondWithSpectrum

    subroutine GetCurvedSkyScalarSecondLC1(State, lmax, bessel_tolerance, bessel_max_order, CSecond)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(in) :: bessel_tolerance
    real(dl), intent(out) :: CSecond(4, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyScalarSecondWithSpectrumLC1(State, CPP, lmax, bessel_tolerance, bessel_max_order, CSecond)

    end subroutine GetCurvedSkyScalarSecondLC1

    subroutine GetCurvedSkyScalarSecondWithSpectrumLC1(State, CPP, lmax, bessel_tolerance, bessel_max_order, CSecond)
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l), bessel_tolerance
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(out) :: CSecond(4, 0:lmax)

    call GetCurvedSkyScalarSecondWithSpectrumKernel(State, CPP, lmax, bessel_tolerance, &
        bessel_max_order, 1, CSecond)

    end subroutine GetCurvedSkyScalarSecondWithSpectrumLC1

    subroutine GetCurvedSkyScalarSecondLC2(State, lmax, bessel_tolerance, bessel_max_order, CSecond)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(in) :: bessel_tolerance
    real(dl), intent(out) :: CSecond(4, 0:lmax)
    real(dl) :: CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetCurvedSkyScalarSecondWithSpectrumLC2(State, CPP, lmax, bessel_tolerance, bessel_max_order, CSecond)

    end subroutine GetCurvedSkyScalarSecondLC2

    subroutine GetCurvedSkyScalarSecondWithSpectrumLC2(State, CPP, lmax, bessel_tolerance, bessel_max_order, CSecond)
    type(CAMBdata) :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l), bessel_tolerance
    integer, intent(in) :: lmax, bessel_max_order
    real(dl), intent(out) :: CSecond(4, 0:lmax)

    call GetCurvedSkyScalarSecondWithSpectrumKernel(State, CPP, lmax, bessel_tolerance, &
        bessel_max_order, 2, CSecond)

    end subroutine GetCurvedSkyScalarSecondWithSpectrumLC2

    subroutine GetFlatSkyCGrads(State, lmax, CGrads)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    integer, parameter :: ncorr = 8
    real(dl) :: CGrads(ncorr, 0:lmax)
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetFlatSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)

    end subroutine GetFlatSkyCGrads

    subroutine GetFlatSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)
    ! Do flat sky approx calculation of gradient spectra C^(T\grad T) etc.
    ! See Appendix C of https://arxiv.org/abs/1101.2234 for the first six spectra, and
    ! Appendix B of https://arxiv.org/abs/1906.08760 for the last two.
    ! Accurate to O(C_{gl,2}^2) for the first four spectra, O(C_{gl,2}) for the others
    !
    ! Sign convention for the transverse ("perp") spectra: the perpendicular parts of
    ! (C16) and (C17) are defined with the transverse covector eps_{ji} l^j (eps_{12}=+1).
    ! Projecting (C13) and (C14) on that direction gives an overall -2pi in both (C20) and
    ! (C22); the printed (C20) has +2pi, which is a typo (it is inconsistent with (C22),
    ! which is derived identically). Both perp outputs here follow the corrected
    ! Appendix C definitions. Before CAMB 2.0.5 both columns had the opposite overall sign.
    ! Their common sign is orientation-dependent: the opposite handedness flips both
    ! together, and the curved-sky (e_theta, e_phi) basis is not the flat-sky (e_x, e_y).
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    integer, parameter :: ncorr = 8
    real(dl) :: CGrads(ncorr, 0:lmax)
    integer l, i
    integer :: npoints, lmax_sum
    real(dl) Cgl2, sigmasq, theta
    real(dl) dtheta
    real(dl) dbessfac, fac, fac1, fac2, C2term, expsig, corr(ncorr)
    real(dl), allocatable :: Bessel(:, :)
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:), lfacs(:)
    integer b_lo, ix
    real(dl) T2, T4, a0, b0
    real(dl) LensAccuracyBoost
    real(dl), allocatable, dimension(:, :, :) :: lens_contrib(:, :, :)
    integer, parameter :: bess_need(8) = [0, 1, 2, 3, 4, 5, 7, 9]
    integer thread_ix
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')

    associate(CP => State%CP, CL => State%CLdata, lmin => State%CP%Min_l)

        CGrads = 0
        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost

        ! Extend the l sums above CP%Max_l using the high-L template, as in the curved-sky
        ! routines, so results near CL%lmax_lensed are not sensitive to Max_l
        lmax_sum = LensingExtrapLmax(State)
        allocate(Cphil3(lmin:lmax_sum), CTT(lmin:lmax_sum), CEE(lmin:lmax_sum), &
            CTE(lmin:lmax_sum), lfacs(lmin:lmax_sum))

        npoints = nint(CP%Max_l*4*LensAccuracyBoost)

        dtheta = const_pi/npoints

        call GetBessels(npoints*dtheta*lmax_sum)

        if (DebugMsgs) call Timer%Start()

        dbessfac = dbessel**2/6

        thread_ix = 1
        !$  thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(ncorr, CL%lmax_lensed, thread_ix), source=0._dl)

        call PrepareLensedCLSpectra(State, CL, lmin, lmax_sum, .false., .true., CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        do l = lmin, lmax_sum
            lfacs(l) = l**2*0.5_dl
        end do

        !$OMP PARALLEL DEFAULT(SHARED), &
        !$OMP PRIVATE(theta, sigmasq, cgl2, b_lo, a0, b0, fac, fac1, fac2), &
        !$OMP PRIVATE(Bessel, ix, corr, expsig, C2term, T2, T4, i, l, thread_ix)
        thread_ix = 1
        !$ thread_ix = OMP_GET_THREAD_NUM() + 1
        allocate(Bessel(lmin:lmax_sum, 0:maxbessel))
        !$OMP DO
        do i = 1, npoints - 1

            theta = i*dtheta
            sigmasq = 0
            Cgl2 = 0
            fac = theta/dbessel

            do l = lmin, lmax_sum

                ! Interpolate the Bessel functions, and compute sigma^2 and C_{gl,2}
                b0 = l*fac
                b_lo = int(b0) + 1
                a0 = b_lo - b0
                b0 = 1._dl - a0
                fac1 = a0*b0*dbessfac
                fac2 = fac1*(a0 - 2)
                fac1 = fac1*(b0 - 2)

                do ix = 1, size(bess_need)
                    Bessel(l, bess_need(ix)) = a0*Bess(b_lo, bess_need(ix)) + b0*Bess(b_lo + 1, bess_need(ix)) &
                        + fac1*ddBess(b_lo, bess_need(ix)) + fac2*ddBess(b_lo + 1, bess_need(ix))
                end do
                sigmasq = sigmasq + (1 - Bessel(l, 0))*Cphil3(l)
                Cgl2 = Cgl2 + Bessel(l, 2)*Cphil3(l)

            end do

            ! Get difference between lensed and unlensed correlation function
            corr = 0
            do l = lmin, lmax_sum
                ! For 2nd order perturbative result use
                !         expsig = 1 -sigmasq*l**2/2._dl
                !         C2term = l**2*Cgl2/2._dl
                fac = sigmasq*lfacs(l)
                expsig = exp(-fac)
                C2term = Cgl2*lfacs(l)
                ! Put theta factor later  in here
                fac1 = expsig*theta
                fac2 = C2term*fac1
                fac1 = fac1 - theta ! we want expsig-1 to get lensing difference

                fac = -(l*theta)*(fac1*Bessel(l, 1) + fac2*(Bessel(l, 3) - Bessel(l, 1))/2 &
                    + (Bessel(l, 5) - Bessel(l, 3) + 2*Bessel(l, 1))/8*fac2*C2term)

                ! Tgrad T
                corr(1) = corr(1) + CTT(l)*fac

                ! \gradT\cdot\grad T
                corr(7) = corr(7) + CTT(l)*l**2*(fac1*Bessel(l, 0) + fac2*Bessel(l, 2))
                ! \gradT_{<a}\grad T_{b>}
                corr(8) = corr(8) + CTT(l)*l**2*(fac1*Bessel(l, 2) + fac2/2*(Bessel(l, 0) + Bessel(l, 4)))

                ! chi_+, from <grad P P^*>; C^EE + C^BB, with unlensed B zero here
                corr(2) = corr(2) + CEE(l)*fac
                fac2 = fac2*0.5_dl

                corr(3) = corr(3) - CEE(l)*(l*theta)*(fac1*(Bessel(l, 5)) + &
                    fac2*(Bessel(l, 3) + Bessel(l, 7)) + fac2*C2term*(Bessel(l, 1) + Bessel(l, 9) + 2*Bessel(l, 5))/4)

                corr(4) = corr(4) + CEE(l)*(l*theta)*(fac1*(Bessel(l, 3)) + &
                    fac2*(Bessel(l, 1) + Bessel(l, 5)) + fac2*C2term*(-Bessel(l, 1) + Bessel(l, 7) + 2*Bessel(l, 3))/4)

                corr(5) = corr(5) + CTE(l)*(l*theta)*(fac1*(Bessel(l, 3)) + &
                    fac2*(Bessel(l, 5) + Bessel(l, 1)))

                corr(6) = corr(6) - CTE(l)*(l*theta)*(fac1*(Bessel(l, 1)) + &
                    fac2*(Bessel(l, 3) - Bessel(l, 1)))

            end do

            do l = lmin, CL%lmax_lensed
                ! theta factors were put in earlier (already in corr)

                lens_contrib(1, l, thread_ix) = lens_contrib(1, l, thread_ix) - &
                    corr(1)*Bessel(l, 1)/(l*theta)

                lens_contrib(7, l, thread_ix) = lens_contrib(7, l, thread_ix) + &
                    corr(7)*Bessel(l, 0)/(l**2)

                lens_contrib(8, l, thread_ix) = lens_contrib(8, l, thread_ix) + &
                    corr(8)*Bessel(l, 2)/(l**2)

                T2 = -corr(2)*Bessel(l, 1)/(l*theta)
                T4 = (corr(4)*(Bessel(l, 3)) - corr(3)*(Bessel(l, 5)))/(l*theta)/2
                lens_contrib(2, l, thread_ix) = lens_contrib(2, l, thread_ix) + (T2 + T4)/2
                lens_contrib(3, l, thread_ix) = lens_contrib(3, l, thread_ix) + (T2 - T4)/2

                ! PP\perp, corrected (C20) (printed sign is a typo, see header)
                lens_contrib(4, l, thread_ix) = lens_contrib(4, l, thread_ix) - &
                    (corr(4)*(Bessel(l, 3)) + corr(3)*(Bessel(l, 5)))/(l*theta)/2

                ! T\grad E, (C21)
                lens_contrib(5, l, thread_ix) = lens_contrib(5, l, thread_ix) + &
                    (corr(5)*Bessel(l, 3) - corr(6)*(Bessel(l, 1)))/(l*theta)/2
                ! TP\perp, (C22); corr(5), corr(6) already carry the minus sign of (C14)
                lens_contrib(6, l, thread_ix) = lens_contrib(6, l, thread_ix) + &
                    (corr(5)*Bessel(l, 3) + corr(6)*(Bessel(l, 1)))/(l*theta)/2
            end do

        end do
        !$OMP END DO
        deallocate(Bessel)
        !$OMP END PARALLEL

        do l = lmin, min(CL%lmax_lensed, lmax)
            corr = 0._dl
            do thread_ix = 1, size(lens_contrib, 3)
                corr = corr + lens_contrib(:, l, thread_ix)
            end do
            fac = l*(l + 1)*const_twopi/OutputDenominator*dtheta
            CGrads(1, l) = corr(1)*fac + CL%Cl_scalar(l, CT_Temp)
            CGrads(2, l) = corr(2)*fac + CL%Cl_scalar(l, CT_E)
            CGrads(3, l) = corr(3)*fac ! BB
            CGrads(4, l) = corr(4)*fac ! PP_perp, no unlensed part
            CGrads(5, l) = corr(5)*fac + CL%Cl_scalar(l, C_Cross)
            CGrads(6, l) = corr(6)*fac ! TP_perp, no unlensed part
            CGrads(7, l) = corr(7)*fac + CL%Cl_scalar(l, CT_Temp)
            CGrads(8, l) = corr(8)*fac + CL%Cl_scalar(l, CT_Temp)
        end do

        deallocate(lens_contrib)

        if (DebugMsgs) call Timer%WriteTime('Time for GetFlatSkyCGrads')
    end associate

    end subroutine GetFlatSkyCGradsWithSpectrum

    subroutine BadHarmonic(State)
    use MathUtils
    class(CAMBdata) :: State
    integer maxl, i, almin, max_lensed_ix, maxl_phi
    real(dl), dimension(:, :), allocatable :: bare_cls
    real(dl) pp(State%CP%Max_l)
    real(dl) asum, RR, roots(State%CP%Max_l)
    real(dl) asum_TE, asum_EE, asum_BB
    integer l1, l2, al, j, j1, k, hk, llp_1, llp_al, g1
    real(dl) F, fct
    real(dl) g2l, g2l1, norm
    real(dl) a3j(State%CP%Max_l*2 + 1), tF, expF
    logical DoPol
    real(dl), allocatable :: iContribs(:, :), intcontrib(:)
    real(dl), dimension(:, :), allocatable :: iCl_lensed
    integer max_j_contribs

    ! Otherwise use second order perturbative harmonic method

    associate(lSamp => State%CLdata%CTransScal%ls, CP => State%CP, CL => State%CLdata, lmin => State%CP%Min_l)

        DoPol = CP%Accuracy%AccuratePolarization

        maxl = CP%Max_l

        if (allocated(CL%Cl_lensed)) deallocate(CL%Cl_lensed)

        allocate(iContribs(lSamp%nl, 1:4), intcontrib(lmin:lSamp%l(lSamp%nl)))

        allocate(bare_cls(maxl, 1:4))

        RR = 0
        do j = lmin, maxl
            norm = OutputDenominator/(j*(j + 1))
            if (lensing_includes_tensors .and. CP%WantTensors .and. j <= CP%Max_l_tensor) then ! Use total Cls
                bare_cls(j, CT_Temp:CT_E) = (CL%Cl_scalar(j, C_Temp:C_E) + &
                    CL%Cl_tensor(j, CT_Temp:CT_E))*norm
                bare_cls(j, CT_B) = CL%Cl_tensor(j, CT_B)*norm
                bare_cls(j, CT_Cross) = (CL%Cl_scalar(j, C_Cross) + &
                    CL%Cl_tensor(j, CT_Cross))*norm
            else
                bare_cls(j, CT_Temp:CT_E) = CL%Cl_scalar(j, C_Temp:C_E)*norm
                bare_cls(j, CT_B) = 0
                bare_cls(j, CT_Cross) = CL%Cl_scalar(j, C_Cross)*norm
            end if
            pp(j) = CL%Cl_scalar(j, C_Phi)/real(j**2, dl)**2
            RR = RR + j*(j + 1)*real(2*j + 1, dl)*pp(j)
            roots(j) = sqrt(real(2*j + 1, dl))
        end do

        RR = RR/2/const_fourpi
        if (RR > 1e-5) then
            write(*, *) 'You need to normalize realistically to use lensing.'
            write(*, *) 'see http://cosmocoffee.info/viewtopic.php?t=94'
            call MpiStop('Lensing error')
        end if
        if (maxl > lmax_donelnfa) then
            ! Get ln factorials
            if (allocated(lnfa)) deallocate(lnfa)
            allocate(lnfa(0:maxl*3 + 1))
            lmax_donelnfa = maxl
            lnfa(0) = 0
            do i = 1, CP%Max_l*3 + 1
                lnfa(i) = lnfa(i - 1) + log(real(i, dl))
            end do
        end if

        max_lensed_ix = lSamp%nl - 1
        do while (lSamp%l(max_lensed_ix) > maxl - (CP%lens_output_margin - lens_convolution_gap))
            max_lensed_ix = max_lensed_ix - 1
        end do
        CL%lmax_lensed = lSamp%l(max_lensed_ix)

        allocate(iCl_lensed(max_lensed_ix, 1:4))

        max_j_contribs = lSamp%nl - 1
        if (.not. DoPol) then
            maxl_phi = min(maxl, nint(max(600, (maxl*2)/5)*State%scale*CP%Accuracy%AccuracyBoost))
            do while (lSamp%l(max_j_contribs) > maxl_phi)
                max_j_contribs = max_j_contribs - 1
            end do
        end if

        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), SHARED(max_j_contribs) &
        !$OMP PRIVATE(al, g1, llp_al, llp_1, g2l, asum, l1, g2l1, l2, k, hk, F, fct, almin), &
        !$OMP PRIVATE(asum_EE, asum_BB, asum_TE, expF, tF, a3j, iContribs, intcontrib)
        do j = max_lensed_ix, 1, -1
            ! Only compute lensed spectra at lSamp%l(j). Start with slow ones.

            al = lSamp%l(j)

            llp_al = al*(al + 1)
            g2l = sqrt((2*al + 1)/const_fourpi)

            asum = 0
            asum_EE = 0
            asum_BB = 0
            asum_TE = 0

            do j1 = 1, max_j_contribs
                ! Contributions to C_al are a smooth function of l_1 - so interpolate
                l1 = lSamp%l(j1)

                llp_1 = l1*(l1 + 1)
                g2l1 = roots(l1)

                almin = max(abs(al - l1), 2)

                if (DoPol) then
                    call GetThreeJs(a3j(almin), l1, al, 0, 2)
                    do l2 = almin, min(maxl, al + l1)
                        g1 = llp_1 + l2*(l2 + 1) - llp_al
                        if (g1 == 0) cycle

                        k = al + l1 + l2
                        fct = g1*g2l*g2l1*roots(l2)/2
                        tF = fct*a3j(l2)

                        if (mod(k, 2) == 0) then

                            hk = k/2
                            F = lnfa(hk) - lnfa(hk - al) - lnfa(hk - l1) - lnfa(hk - l2) + &
                                (lnfa(k - 2*al) + lnfa(k - 2*l1) + lnfa(k - 2*l2) - lnfa(k + 1))/2

                            expF = exp(F)

                            asum = asum + bare_cls(l2, C_Temp)*(expF*fct)**2

                            asum_EE = asum_EE + bare_cls(l2, CT_E)*tF**2
                            asum_BB = asum_BB + bare_cls(l2, CT_B)*tF**2
                            if (mod(hk, 2) /= 0) tF = -tF
                            asum_TE = asum_TE + bare_cls(l2, CT_Cross)*expF*fct*tF

                        else

                            asum_BB = asum_BB + bare_cls(l2, CT_E)*tF**2
                            asum_EE = asum_EE + bare_cls(l2, CT_B)*tF**2

                        end if

                    end do

                else ! No polarization
                    do l2 = almin + mod(al + l1 + almin, 2), min(maxl, al + l1), 2
                        ! Only do lSamp%l's where al + l1 + l2 is even

                        g1 = llp_1 + l2*(l2 + 1) - llp_al

                        if (g1 == 0) cycle ! Contribution is zero

                        k = al + l1 + l2
                        hk = k/2

                        fct = g1*g2l*g2l1*roots(l2)/2
                        expF = exp(2*(lnfa(hk) - lnfa(hk - al) - lnfa(hk - l1) - lnfa(hk - l2)) + lnfa(k - 2*al) + &
                            lnfa(k - 2*l1) + lnfa(k - 2*l2) - lnfa(k + 1))
                        asum = asum + bare_cls(l2, CT_Temp)*expF*fct**2

                    end do
                end if ! No polarization

                iContribs(j1, CT_Temp) = asum*pp(l1)
                if (DoPol) then
                    iContribs(j1, CT_E) = asum_EE*pp(l1)
                    iContribs(j1, CT_B) = asum_BB*pp(l1)
                    iContribs(j1, CT_Cross) = asum_TE*pp(l1)
                end if
                asum = 0
                asum_EE = 0
                asum_BB = 0
                asum_TE = 0

            end do

            ! Interpolate contributions to sum and add up

            call InterpolateClArr(lSamp, iContribs(1, CT_Temp), intcontrib, max_j_contribs)
            asum = sum(intcontrib(lmin:lSamp%l(max_j_contribs)))
            if (DoPol) then
                call lSamp%InterpolateClArr(iContribs(1, CT_E), intcontrib, max_j_contribs)
                asum_EE = sum(intcontrib(lmin:lSamp%l(max_j_contribs)))
                call lSamp%InterpolateClArr(iContribs(1, CT_B), intcontrib, max_j_contribs)
                asum_BB = sum(intcontrib(lmin:lSamp%l(max_j_contribs)))
                call lSamp%InterpolateClArr(iContribs(1, CT_Cross), intcontrib, max_j_contribs)
                asum_TE = sum(intcontrib(lmin:lSamp%l(max_j_contribs)))
            end if

            iCl_lensed(j, CT_Temp) = ((1 - al*(al + 1)*RR)*bare_cls(al, CT_Temp) & ! Linear part
                + asum/(2*al + 1))*llp_al/OutputDenominator ! add quadratic part and *l(l+1)/2pi
            if (DoPol) then
                iCl_lensed(j, CT_E) = ((1 - (al**2 + al - 4)*RR)*bare_cls(al, CT_E) &
                    + asum_EE/(2*al + 1))*llp_al/OutputDenominator
                iCl_lensed(j, CT_B) = ((1 - (al**2 + al - 4)*RR)*bare_cls(al, CT_B) &
                    + asum_BB/(2*al + 1))*llp_al/OutputDenominator
                iCl_lensed(j, CT_Cross) = ((1 - (al**2 + al - 2)*RR)*bare_cls(al, CT_Cross) &
                    + asum_TE/(2*al + 1))*llp_al/OutputDenominator

            else
                iCl_lensed(j, CT_E:CT_Cross) = bare_cls(al, CT_E:CT_Cross)
            end if

        end do
        !$OMP END PARALLEL DO

        deallocate(bare_cls)

        allocate(CL%Cl_lensed(lmin:CL%lmax_lensed, 1:4))

        ! Interpolate to get final spectrum
        do j = CT_Temp, CT_Cross
            call lSamp%InterpolateClArr(iCl_lensed(1, j), CL%Cl_lensed(lmin, j), max_lensed_ix)
        end do

    end associate

    end subroutine BadHarmonic

    subroutine GetBessels(MaxArg)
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

    end module lensing
