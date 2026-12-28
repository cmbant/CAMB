    ! Lensing the C_l using the deflection angle from the computed lensing potential
    ! power spectrum.
    ! lensing_method = 1: using an accurate curved-sky correlation function method
    ! lensing_method = 2: using the flat-sky lower order result of astro-ph/9505109
    !                  and astro-ph/9803150 as in CMBFAST
    ! lensing_method = 3: using inaccurate full sky harmonic method of astro-ph/0001303
    ! lensing_method = 4: using full Gauss-Legendre curved-sky integration following
    !                  the structure of camb.correlations.lensed_cls
    ! lensing_method = 5: default; currently the same as method 4, which with vectorized Wigner recurrences is
    !                  faster and more accurate than method 1 also when AccurateBB = F

    ! The flat sky result agrees with method 4 to about 0.5% in TT and 0.3% in EE (100 < L < 3000), and is no faster.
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
    use MathUtils, only: Gauss_Legendre_Outer
    !$ use omp_lib, only: omp_get_thread_num, omp_get_max_threads
    implicit none
    integer, parameter :: lensing_method_curv_corr = 1, lensing_method_flat_corr = 2, &
        lensing_method_harmonic = 3, lensing_method_curv_corr_full = 4, lensing_method_optimized = 5

    integer :: lensing_method = lensing_method_optimized

    real(dl) :: lensing_sanity_check_amplitude = 1e-7_dl

    real(dl) :: ALens_Fiducial = 0._dl
    ! Change from zero to set lensing smoothing by scaling amplitude of fiducial template

    private

    logical :: lensing_includes_tensors = .false.
    real(dl), parameter :: low_l_ee_lensing_taper_lmin = 2._dl
    real(dl), parameter :: low_l_ee_lensing_taper_lmax = 20._dl
    integer, parameter :: default_lensing_extrap_lmax_margin = 750
    integer, parameter :: lensing_extrap_lmax_min = 3000

    ! flat method stores
    real(dl), parameter :: dbessel = 0.05_dl
    integer, parameter :: maxbessel = 10
    real(dl), dimension(:, :), allocatable :: Bess, ddBess

    ! Gradient-gradient channels (GetFullSkyCGradGrads): spins (u, v) of the remapped derivative fields V and W, and
    ! the unlensed spectrum <V^*_lm W_lm>/(nu^(1)_l nu^(2)_l): 1 TT, 2 EE-BB, 3 EE+BB, 4 TE (fields T, P^* = -(Q-iU)
    ! with spin -2 and harmonic coefficients E-iB, and P = -(Q+iU) with spin 2; the first leg is T for TT and P^*
    ! otherwise, the second T, P, P^* or T by kind).
    integer, parameter :: n_gradgrad = 12
    integer, parameter :: gradgrad_u(n_gradgrad) = [1, 1, -1, -3, -1, -1, -1, -3, -1, -1, -3, -3]
    integer, parameter :: gradgrad_v(n_gradgrad) = [1, -1, -1, -3, -3, 1, 3, 3, -1, 1, -1, 1]
    integer, parameter :: gradgrad_kind(n_gradgrad) = [1, 1, 3, 3, 3, 2, 2, 2, 4, 4, 4, 4]
    ! spin of the undifferentiated field on each leg, by kind
    integer, parameter :: gradgrad_s1(4) = [0, -2, -2, -2], gradgrad_s2(4) = [0, 2, -2, 0]
    ! at L = 2 the spin +-3 fields have no modes; their channels are set equal to these
    integer, parameter :: gradgrad_l2(n_gradgrad) = [1, 2, 3, 3, 3, 6, 6, 6, 9, 10, 9, 10]

    ! Harmonic method stores
    integer :: lmax_donelnfa = 0
    real(dl), dimension(:), allocatable :: lnfa

    integer :: gauss_legendre_cache_npoints = 0
    real(dl) :: gauss_legendre_cache_xmin = 0._dl
    real(dl), dimension(:), allocatable, target :: gauss_legendre_cache_xvals, gauss_legendre_cache_weights

    public lens_Cls, lensing_includes_tensors, lensing_method, lensing_method_flat_corr, &
        lensing_method_curv_corr, lensing_method_harmonic, lensing_method_curv_corr_full, lensing_method_optimized, &
        ALens_Fiducial, lensing_sanity_check_amplitude, lensClsWithSpectrum, LensClsAdjoint, &
        GetFlatSkyCGrads, GetFlatSkyCGradsWithSpectrum, GetFullSkyCGrads, GetFullSkyCGradsWithSpectrum, &
        GetFlatSkyCGradGrads, GetFlatSkyCGradGradsWithSpectrum, GetFullSkyCGradGrads, GetFullSkyCGradGradsWithSpectrum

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
    if (method == lensing_method_optimized) method = lensing_method_curv_corr_full

    end function effective_lensing_method

    subroutine lens_Cls(State)
    class(CAMBdata) :: State
    integer :: method

    method = effective_lensing_method(State%CP)

    if (method == lensing_method_curv_corr .or. method == lensing_method_curv_corr_full) then
        call LensClsWithDefaultSpectrum(State, method == lensing_method_curv_corr_full)
    else if (method == lensing_method_flat_corr) then
        call CorrFuncFlatSky(State)
    else if (method == lensing_method_harmonic) then
        call BadHarmonic(State)
    else
        error stop 'Unknown lensing method'
    end if

    end subroutine lens_Cls

    subroutine LensClsAdjoint(State, lmin, lmax_lensed, Lensed_bar, lmax, Cl_bar, scale_bar)
    ! Transpose of lensing with the full-sky correlation function method: from the cotangent of
    ! CLdata%Cl_lensed(lmin:lmax_lensed, TT EE BB TE), those of CLdata%Cl_scalar(lmin:Max_l, TT EE TE PP), where PP is
    ! the lensing potential, and of the l shift of the C_l template used above Max_l
    type(CAMBdata), target :: State
    integer, intent(in) :: lmin, lmax_lensed, lmax
    real(dl), intent(in) :: Lensed_bar(lmin:lmax_lensed, 4)
    real(dl), intent(out) :: Cl_bar(lmin:lmax, 4), scale_bar
    type(TCLdata) :: CLout
    real(dl) :: CPP(0:State%CP%Max_l), CPP_bar(0:State%CP%Max_l)
    integer :: l, method

    Cl_bar = 0
    scale_bar = 0
    method = effective_lensing_method(State%CP)
    if (method /= lensing_method_curv_corr_full .or. .not. allocated(State%CLdata%Cl_lensed)) then
        call GlobalError('Adjoint of lensing: needs lensed C_l from the full-sky correlation function method', &
            error_unsupported_params)
        return
    end if
    if (lmin /= State%CP%Min_l .or. lmax /= State%CP%Max_l .or. lmax_lensed /= State%CLdata%lmax_lensed) then
        call GlobalError('Adjoint of lensing: array sizes do not match the calculation', error_unsupported_params)
        return
    end if
    call SetLensingPotentialSpectrum(State, CPP)
    call CorrFuncFullSky(State, State%CLdata, CLout, CPP, lmin, LensingExtrapLmax(State), Lensed_bar, Cl_bar, &
        CPP_bar, scale_bar)
    do l = lmin, lmax
        ! (the transpose of SetLensingPotentialSpectrum)
        Cl_bar(l, C_Phi) = CPP_bar(l)*(l + 1)**2/real(l, dl)**2/const_twopi
    end do

    end subroutine LensClsAdjoint

    subroutine LensClsWithDefaultSpectrum(State, full_range)
    class(CAMBdata) :: State
    logical, intent(in) :: full_range
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call CorrFuncFullSkyWithSpectrum(State, State%CLdata, CPP, full_range)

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
    call CorrFuncFullSkyWithSpectrum(State, CLout, CPP, method == lensing_method_curv_corr_full)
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
    ! B modes at all L are generated from the peak of the E-mode power, even if output_lmax is small
    if (AccuracyTarget > 0) lmax = max(lmax, lensing_extrap_lmax_min)
    lmax = min(lmax_extrap_lensing, lmax)
    lmax = max(lmax, State%CP%Max_l)

    end function LensingExtrapLmax

    integer function LensingSampleLmax(State) result(lmax)
    ! L that sets the angular sampling when summing spectra up to LensingExtrapLmax: at least lensing_extrap_lmax_min if
    ! they are extended that far
    class(CAMBdata), intent(in) :: State

    lmax = max(State%CP%Max_l, min(LensingExtrapLmax(State), lensing_extrap_lmax_min))

    end function LensingSampleLmax

    integer function LensingPhiLmax(lmax_sum) result(lmax_phi)
    ! Largest L of the lensing potential for the deflection correlations sigma^2 and C_gl,2 in the curved-sky
    ! correlation-function methods. This is larger than the lmax_sum of the unlensed spectra, as the deflection
    ! variance sigma_>^2 from smaller-scale lenses reduces the lensed C_l by a fraction l(l+1) sigma_>^2/2, which
    ! decreases slowly with lmax_phi (as about 1/lmax_phi^1.6, 1e-3 at l = 3500 for lmax_phi = 7000).
    ! LensedSpinCorrelationTransforms only uses the total variance from the highest L.
    integer, intent(in) :: lmax_sum

    lmax_phi = lmax_sum
    if (AccuracyTarget > 0) lmax_phi = max(lmax_sum, lmax_extrap_lensing)

    end function LensingPhiLmax

    subroutine SetLensingPotentialSpectrum(State, CPP)
    class(CAMBdata), intent(in) :: State
    real(dl), intent(out) :: CPP(0:State%CP%Max_l)
    integer :: l

    do l = State%CP%Min_l, State%CP%Max_l
        ! Cl_scalar(l,1,C_Phi) is l^4 C_phi_phi.
        CPP(l) = State%CLdata%Cl_scalar(l, C_Phi)*(l + 1)**2/real(l, dl)**2/const_twopi
    end do

    end subroutine SetLensingPotentialSpectrum

    subroutine CorrFuncFullSkyWithSpectrum(State, CLout, CPP, full_range)
    class(CAMBdata), target :: State
    type(TCLdata) :: CLout
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    logical, intent(in) :: full_range

    if (full_range) then
        call CorrFuncFullSky(State, State%CLdata, CLout, CPP, State%CP%Min_l, LensingExtrapLmax(State))
    else
        call CorrFuncFullSkyApodized(State, State%CLdata, CLout, CPP, State%CP%Min_l, LensingExtrapLmax(State))
    end if

    end subroutine CorrFuncFullSkyWithSpectrum

    subroutine AmplitudeError

    call GlobalError('You need to normalize realistically to use lensing. ' &
        // 'See https://cosmocoffee.info/viewtopic.php?t=94')

    end subroutine AmplitudeError

    subroutine GetCachedGaussLegendre(npoints, xmin, xvals, weights)
    ! Gauss-Legendre nodes and weights, valid at least for x >= xmin (only these are calculated
    ! if xmin > 0, since the root finding costs O(npoints) per node; the others are zero).
    ! Note the module-level cache means this is not safe for concurrent use from
    ! different threads/States (the returned pointers are invalidated by a call
    ! with a different npoints or lower xmin)
    integer, intent(in) :: npoints
    real(dl), intent(in) :: xmin
    real(dl), pointer :: xvals(:), weights(:)

    if (.not. allocated(gauss_legendre_cache_xvals) .or. gauss_legendre_cache_npoints /= npoints &
        .or. xmin < gauss_legendre_cache_xmin) then
        if (allocated(gauss_legendre_cache_xvals)) deallocate(gauss_legendre_cache_xvals, gauss_legendre_cache_weights)
        allocate(gauss_legendre_cache_xvals(npoints), gauss_legendre_cache_weights(npoints))
        call Gauss_Legendre_Outer(gauss_legendre_cache_xvals, gauss_legendre_cache_weights, npoints, xmin)
        gauss_legendre_cache_npoints = npoints
        gauss_legendre_cache_xmin = merge(xmin, -1._dl, xmin > 0._dl)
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
    type(lSamples) :: lSamp

    ! (the samples of the CMB spectra, not those only added for redshift windows)
    lSamp = State%CLdata%CTransScal%ls%CMBSamples()
    associate(CP => State%CP)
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

    subroutine PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax_phi, ee_taper, flat_sky, CPP, Cphil3, CTT, &
        CEE, CTE, Cphil3_bar, CTT_bar, CEE_bar, CTE_bar, CPP_bar, Cl_bar, scale_bar)
    ! Weighted unlensed spectra and lensing potential entering the correlation function
    ! integrands, extended above CP%Max_l using the (rescaled) high-L template. The unlensed spectra are for l <= lmax,
    ! the lensing potential for l <= lmax_phi, where lmax_phi >= lmax (see LensingPhiLmax).
    ! Sets global error (via AmplitudeError) if the lensing spectrum is unrealistically large.
    ! With the cotangents Cphil3_bar, CTT_bar, CEE_bar, CTE_bar of the outputs, also add to CPP_bar and Cl_bar (TT, EE,
    ! TE) those of the inputs, and set scale_bar, that of the template l shift.
    class(CAMBdata), target :: State
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: lmin, lmax, lmax_phi
    logical, intent(in) :: ee_taper
    logical, intent(in) :: flat_sky ! use the flat-sky rather than curved-sky l weights
    real(dl), intent(in) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    real(dl), intent(out) :: Cphil3(lmin:lmax_phi), CTT(lmin:lmax), CEE(lmin:lmax), CTE(lmin:lmax)
    real(dl), intent(in), optional :: Cphil3_bar(lmin:lmax_phi)
    real(dl), intent(in), optional :: CTT_bar(lmin:lmax), CEE_bar(lmin:lmax), CTE_bar(lmin:lmax)
    real(dl), intent(inout), optional :: CPP_bar(0:State%CP%Max_l), Cl_bar(lmin:State%CP%Max_l, C_Temp:C_Cross)
    real(dl), intent(out), optional :: scale_bar
    integer :: l
    real(dl) :: sc, fac, fac2, fac3, tail_te_fac, template_l_scale, template_tt, template_ee, r_cut, shift
    real(dl) :: tail(State%CP%Max_l + 1:max(lmax, State%CP%Max_l + 1), 3)
    real(dl) :: phi_tail(State%CP%Max_l + 1:max(lmax_phi, State%CP%Max_l + 1))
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
            call FitTemplateTail(CL, CP%Max_l, template_l_scale, tail, fitted, ee_shift=shift)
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
    if (present(Cl_bar)) call TransposePrepare

    contains

    subroutine TransposePrepare
    real(dl), parameter :: dshift = 1e-3_dl, dscale = 1e-6_dl
    real(dl), allocatable :: phi_bar(:), tail_bar(:, :), shifted(:, :), Fit_bar(:, :)
    real(dl) :: shift_bar, total
    integer :: l, l0, sgn, i
    logical :: ok

    scale_bar = 0
    associate(CP => State%CP)
        allocate(phi_bar(lmin:lmax_phi))
        phi_bar = Cphil3_bar
        if (ALens_Fiducial > 0) phi_bar(2:min(lmax_phi, lmax_extrap_lensing)) = 0
        do l = lmin, CP%Max_l
            CPP_bar(l) = CPP_bar(l) + phi_bar(l)*LensingPhiWeight(l, flat_sky)
            fac = LensingClWeight(l, flat_sky)
            Cl_bar(l, C_Temp) = Cl_bar(l, C_Temp) + CTT_bar(l)*fac
            if (ee_taper) fac = fac*LowLEELensingTaper(l)
            Cl_bar(l, C_E) = Cl_bar(l, C_E) + CEE_bar(l)*fac
            Cl_bar(l, C_Cross) = Cl_bar(l, C_Cross) + CTE_bar(l)*LensingClWeight(l, flat_sky)
        end do
        if (lmax_phi > CP%Max_l) then
            if (phi_fitted) then
                do l = CP%Max_l + 1, lmax_phi
                    phi_bar(l) = phi_bar(l)*LensingPhiWeight(l, flat_sky)
                end do
                call FitPhiTail(CPP, CP%Max_l, lmax_phi, phi_tail, phi_fitted, phi_bar(CP%Max_l + 1:), CPP_bar)
            else if (highL_CL_template(CP%Max_l, C_Phi) > 0) then
                ! Cphil3 is proportional to CPP(Max_l)
                total = 0
                do l = CP%Max_l + 1, lmax_phi
                    total = total + phi_bar(l)*highL_CL_template(l, C_Phi)*LensingPhiWeight(l, flat_sky)
                end do
                CPP_bar(CP%Max_l) = CPP_bar(CP%Max_l) + total/highL_CL_template(CP%Max_l, C_Phi)
            end if
        end if
        if (lmax <= CP%Max_l) return
        if (.not. fitted) then
            call GlobalError('Adjoint of lensing: max_l is too low to fit the C_l template', error_unsupported_params)
            return
        end if
        allocate(tail_bar(CP%Max_l + 1:lmax, 3), shifted(CP%Max_l + 1:lmax, 3))
        do l = CP%Max_l + 1, lmax
            sc = LensingClWeight(l, flat_sky)
            tail_bar(l, 1) = CTT_bar(l)*sc
            tail_bar(l, 2) = CEE_bar(l)*sc
            tail_bar(l, 3) = CTE_bar(l)*sc
        end do
        ! the dependence of the fit on the two l shifts by differences (one-sided for that of the template, which is
        ! only used for the small dependence on the background)
        shift_bar = 0
        do sgn = -1, 1, 2
            call FitTemplateTail(CL, CP%Max_l, template_l_scale, shifted, ok, fixed_shift=shift + sgn*dshift)
            shift_bar = shift_bar + sgn*sum(tail_bar*shifted)/(2*dshift)
        end do
        call FitTemplateTail(CL, CP%Max_l, template_l_scale + dscale, shifted, ok)
        scale_bar = sum(tail_bar*(shifted - tail))/dscale
        l0 = max(200, CP%Max_l - 600)
        allocate(Fit_bar(l0:CP%Max_l, 3), source=0._dl)
        call FitTemplateTail(CL, CP%Max_l, template_l_scale, tail, ok, tail_bar=tail_bar, shift_bar=shift_bar, &
            Cl_bar=Fit_bar)
        do i = 1, 3
            Cl_bar(l0:CP%Max_l, i) = Cl_bar(l0:CP%Max_l, i) + Fit_bar(:, i)
        end do
    end associate

    end subroutine TransposePrepare

    end subroutine PrepareLensedCLSpectra

    subroutine FitPhiTail(CPP, lcut, lmax, tail, fitted, tail_bar, CPP_bar)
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
    ! With tail_bar, the cotangent of tail, add to CPP_bar that of CPP (tail is also set).
    integer, intent(in) :: lcut, lmax
    real(dl), intent(in) :: CPP(0:lcut)
    real(dl), intent(inout) :: tail(lcut + 1:)
    logical, intent(out) :: fitted
    real(dl), intent(in), optional :: tail_bar(lcut + 1:)
    real(dl), intent(inout), optional :: CPP_bar(0:lcut)
    integer, parameter :: fit_window = 600, min_fit_l = 200
    real(dl), parameter :: blend_l = 150._dl, max_index = 3._dl, far_fac = 1.2_dl, max_far_index = 0.25_dl
    integer :: l0, l
    real(dl) :: x, y, sx, sxx, sy, sxy, n, b, c0, jump
    real(dl) :: u, c0_bar, b_bar, jump_bar, y_bar
    logical :: clipped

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
    clipped = abs(b) > max_index
    b = max(-max_index, min(max_index, b))
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do l = lcut + 1, ubound(tail, 1)
        tail(l) = highL_CL_template(min(l, lmax_extrap_lensing), C_Phi)* &
            exp(c0 + b*log(min(real(l, dl)/lcut, far_fac)) &
            + min(b, max_far_index)*log(max(real(l, dl)/lcut, far_fac)/far_fac) + jump*exp(-(l - lcut)/blend_l))
    end do
    !$OMP END PARALLEL DO

    if (.not. present(tail_bar)) return
    c0_bar = 0
    b_bar = 0
    jump_bar = 0
    do l = lcut + 1, ubound(tail, 1)
        u = tail_bar(l)*tail(l) ! cotangent of the exponent
        c0_bar = c0_bar + u
        b_bar = b_bar + u*log(min(real(l, dl)/lcut, far_fac))
        if (b < max_far_index) b_bar = b_bar + u*log(max(real(l, dl)/lcut, far_fac)/far_fac)
        jump_bar = jump_bar + u*exp(-(l - lcut)/blend_l)
    end do
    ! jump = y(lcut) - c0, b clipped, c0 = (sy - b_unclipped*sx)/n
    c0_bar = c0_bar - jump_bar
    if (clipped) b_bar = 0
    b_bar = b_bar - c0_bar*sx/n
    do l = l0, lcut
        x = log(real(l, dl)/lcut)
        y_bar = c0_bar/n + b_bar*(n*x - sx)/(n*sxx - sx**2)
        if (l == lcut) y_bar = y_bar + jump_bar
        CPP_bar(l) = CPP_bar(l) + y_bar/CPP(l)
    end do

    end subroutine FitPhiTail

    subroutine FitTemplateTail(CL, lcut, s, tail, fitted, fixed_shift, ee_shift, tail_bar, shift_bar, Cl_bar)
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
    ! ee_shift returns the fitted shift, and fixed_shift sets it instead of fitting it. With tail_bar, the cotangent of
    ! tail, and shift_bar, the derivative of sum(tail_bar*tail) with respect to the shift, add to Cl_bar (TT, EE, TE
    ! below lcut) the cotangent of the unlensed spectra (tail is also set).
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: lcut
    real(dl), intent(in) :: s
    real(dl), intent(inout) :: tail(lcut + 1:, :)
    logical, intent(out) :: fitted
    real(dl), intent(in), optional :: fixed_shift, tail_bar(lcut + 1:, :), shift_bar
    real(dl), intent(out), optional :: ee_shift
    real(dl), intent(inout), optional :: Cl_bar(:, :) ! (first index from max(200, lcut - 600), TT EE TE)
    integer, parameter :: fit_window = 600, min_fit_l = 200, max_shift = 40
    real(dl), parameter :: blend_l = 150._dl, max_slope = 3e-3_dl
    integer :: l0, l, i, k
    real(dl) :: c0(2), b(2), jump(2), shift(2), rss(-1:1), best, den, w, r_jump, r_pred
    real(dl) :: A(3, 3), rhs(3), basis(3), coef(3)
    real(dl), allocatable :: log_cl(:), log_template(:)
    integer :: grid_shift

    fitted = .false.
    if (present(ee_shift)) ee_shift = 0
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
        log_template(l) = log(TemplateCl(l/s, 2))
    end do
    den = 0
    if (present(fixed_shift)) then
        shift(2) = fixed_shift
    else
        best = huge(1._dl)
        shift(2) = -max_shift
        do i = -max_shift, max_shift
            call LineFit(log_cl - log_template(l0 - i:lcut - i), c0(2), b(2), rss(0))
            if (rss(0) < best) then
                best = rss(0)
                shift(2) = i
            end if
        end do
        grid_shift = nint(shift(2))
        if (abs(shift(2)) < max_shift) then
            do i = -1, 1
                k = grid_shift + i
                call LineFit(log_cl - log_template(l0 - k:lcut - k), c0(2), b(2), rss(i))
            end do
            den = rss(-1) - 2*rss(0) + rss(1)
            if (den > 0) shift(2) = shift(2) + (rss(-1) - rss(1))/(2*den)
        end if
    end if
    if (present(ee_shift)) ee_shift = shift(2)
    do k = 1, 2
        do l = l0, lcut
            log_cl(l) = log(CL%Cl_scalar(l, merge(C_Temp, C_E, k == 1))/TemplateCl((l - shift(k))/s, k))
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
            tail(l, k) = TemplateCl((l - shift(k))/s, k)*exp(c0(k) + b(k)*(l - lcut) + jump(k)*w)
        end do
        call TEBasis((l - shift(2))/s, basis)
        r_pred = dot_product(basis, coef) + r_jump*w
        r_pred = max(-0.99_dl, min(0.99_dl, r_pred))
        tail(l, 3) = r_pred*sqrt(max(0._dl, tail(l, 1)*tail(l, 2)))
    end do
    !$OMP END PARALLEL DO

    if (present(tail_bar)) call TransposeFit

    contains

    subroutine TransposeFit
    ! Cotangents of the fitted parameters from tail_bar, then of the spectra in the fit range
    real(dl) :: coef_bar(3), rhs_bar(3), r_jump_bar, c0_bar(2), b_bar(2), jump_bar(2), u(2), sq, t_bar(2), r
    real(dl) :: x, sx, sxx, n, y_bar, b_raw_bar, rss_bar(-1:1), resid_c0, resid_b, resid_rss
    real(dl) :: r_l, r_bar
    integer :: l, i, k, m

    coef_bar = 0
    r_jump_bar = 0
    c0_bar = 0
    b_bar = 0
    jump_bar = 0
    do l = lcut + 1, ubound(tail, 1)
        w = exp(-(l - lcut)/blend_l)
        call TEBasis((l - shift(2))/s, basis)
        r = dot_product(basis, coef) + r_jump*w
        sq = sqrt(max(0._dl, tail(l, 1)*tail(l, 2)))
        t_bar = tail_bar(l, 1:2)
        if (sq > 0) t_bar = t_bar + tail_bar(l, 3)*max(-0.99_dl, min(0.99_dl, r))*tail(l, 2:1:-1)/(2*sq)
        if (abs(r) < 0.99_dl) then
            coef_bar = coef_bar + tail_bar(l, 3)*sq*basis
            r_jump_bar = r_jump_bar + tail_bar(l, 3)*sq*w
        end if
        u = t_bar*tail(l, 1:2) ! cotangents of the exponents
        c0_bar = c0_bar + u
        b_bar = b_bar + u*(l - lcut)
        jump_bar = jump_bar + u*w
    end do

    ! TE: r_jump = r(lcut) - basis(lcut).coef, coef = A^-1 rhs with A independent of the spectra
    call TEBasis((lcut - shift(2))/s, basis)
    coef_bar = coef_bar - r_jump_bar*basis
    call Solve3(A, coef_bar, rhs_bar)
    do m = l0, lcut
        call TEBasis((m - shift(2))/s, basis)
        r_bar = dot_product(basis, rhs_bar)
        if (m == lcut) r_bar = r_bar + r_jump_bar
        i = m - l0 + 1
        r_l = CL%Cl_scalar(m, C_Cross)/sqrt(CL%Cl_scalar(m, C_Temp)*CL%Cl_scalar(m, C_E))
        Cl_bar(i, 3) = Cl_bar(i, 3) + r_bar/sqrt(CL%Cl_scalar(m, C_Temp)*CL%Cl_scalar(m, C_E))
        Cl_bar(i, 1) = Cl_bar(i, 1) - r_bar*r_l/(2*CL%Cl_scalar(m, C_Temp))
        Cl_bar(i, 2) = Cl_bar(i, 2) - r_bar*r_l/(2*CL%Cl_scalar(m, C_E))
    end do

    ! straight line fits of log(C_l/template), x = l - lcut
    n = lcut - l0 + 1
    sx = 0
    sxx = 0
    do l = l0, lcut
        x = l - lcut
        sx = sx + x
        sxx = sxx + x**2
    end do
    do k = 1, 2
        do l = l0, lcut
            log_cl(l) = log(CL%Cl_scalar(l, merge(C_Temp, C_E, k == 1))/TemplateCl((l - shift(k))/s, k))
        end do
        call LineFit(log_cl, resid_c0, resid_b, resid_rss)
        ! jump = y(lcut) - c0, b clipped, c0 = (sy - b_unclipped*sx)/n
        c0_bar(k) = c0_bar(k) - jump_bar(k)
        b_raw_bar = 0
        if (abs(resid_b) <= max_slope) b_raw_bar = b_bar(k)
        b_raw_bar = b_raw_bar - c0_bar(k)*sx/n
        do l = l0, lcut
            x = l - lcut
            y_bar = c0_bar(k)/n + b_raw_bar*(n*x - sx)/(n*sxx - sx**2)
            if (l == lcut) y_bar = y_bar + jump_bar(k)
            Cl_bar(l - l0 + 1, k) = Cl_bar(l - l0 + 1, k) + y_bar/CL%Cl_scalar(l, merge(C_Temp, C_E, k == 1))
        end do
    end do

    ! EE shift: parabola through the residuals of the line fits at the neighbouring integer shifts, so that the
    ! derivative of each residual is twice itself
    if (den > 0 .and. abs(grid_shift) < max_shift) then
        rss_bar(-1) = 1/(2*den) - (rss(-1) - rss(1))/(2*den**2)
        rss_bar(0) = (rss(-1) - rss(1))/den**2
        rss_bar(1) = -1/(2*den) - (rss(-1) - rss(1))/(2*den**2)
        do l = l0, lcut
            log_cl(l) = log(CL%Cl_scalar(l, C_E))
        end do
        do i = -1, 1
            k = grid_shift + i
            call LineFit(log_cl - log_template(l0 - k:lcut - k), resid_c0, resid_b, resid_rss)
            do l = l0, lcut
                y_bar = 2*(log_cl(l) - log_template(l - k) - resid_c0 - resid_b*(l - lcut))
                Cl_bar(l - l0 + 1, 2) = Cl_bar(l - l0 + 1, 2) + shift_bar*rss_bar(i)*y_bar/CL%Cl_scalar(l, C_E)
            end do
        end do
    end if

    end subroutine TransposeFit

    real(dl) function TemplateCl(lt, k)
    real(dl), intent(in) :: lt
    integer, intent(in) :: k

    if (k == 1) then
        TemplateCl = HighLTemplateAt(lt, C_Temp)
    else
        TemplateCl = HighLTemplateAt(lt, C_E)
    end if

    end function TemplateCl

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

        npoints = LensingSampleLmax(State)*2*ThetaSampleBoost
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

        call PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax, .true., .false., CPP, Cphil3, CTT, CEE, CTE)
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

                if (l > 15) then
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

    subroutine CorrFuncFullSky(State, CL, CLout, CPP, lmin, lmax, Lensed_bar, Cl_bar, CPP_bar, scale_bar)
    ! Full Gauss-Legendre implementation matching camb.correlations.lensed_cls,
    ! with the same high-L template extension used by the standard Fortran code.
    ! Uses the non-perturbative isotropic term with 2nd order expansion in C_{gl,2},
    ! with no interpolation or sub-sampling in theta or l (unlike CorrFuncFullSkyApodized).
    ! The correlation functions are xi_TT (spins 0,0), xi_+ and xi_- (2,2 and 2,-2, from EE) and xi_TE (2,0),
    ! computed by LensedSpinCorrelationTransforms.
    ! With Lensed_bar, the cotangent of CLout%Cl_lensed, apply instead the transpose: set the cotangents Cl_bar (TT, EE,
    ! BB (zero), TE) of the unlensed CL%Cl_scalar, CPP_bar of CPP and scale_bar of the template l shift.
    class(CAMBdata), target :: State
    type(TCLdata) :: CL, CLout
    real(dl) :: CPP(0:State%CP%Max_l) ! [L(L+1)]^2 C_L_phi_phi/2pi
    integer, intent(in) :: lmin, lmax
    real(dl), intent(in), optional :: Lensed_bar(:, :) ! (from lmin)
    real(dl), intent(inout), optional :: Cl_bar(lmin:, :), CPP_bar(0:), scale_bar
    integer, parameter :: nchannels = 4
    integer, parameter :: channel_u(nchannels) = [0, 2, 2, 2], channel_v(nchannels) = [0, 2, -2, 0]
    integer :: l, lmax_phi
    real(dl) :: fac
    real(dl), allocatable :: Cphil3(:), CTT(:), CTE(:), CEE(:), source(:, :), transforms(:, :)

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')
    lmax_phi = LensingPhiLmax(lmax)
    allocate(Cphil3(lmin:lmax_phi), CTT(lmin:lmax), CTE(lmin:lmax), CEE(lmin:lmax))
    call InitLensedClArrays(State, CLout, lmin)

    ! Taper the reionization-bump EE out of the kernel in the truncated mode: its
    ! low-L lensed BB contribution is otherwise window-sensitive (does not converge
    ! with the integration range for high tau). The full-range AccurateBB=T mode
    ! keeps it. Matches python lensed_cls with low_l_ee_taper=True.
    call PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax_phi, .not. State%CP%Accuracy%AccurateBB, .false., &
        CPP, Cphil3, CTT, CEE, CTE)
    if (global_error_flag /= 0) return
    if (present(Lensed_bar)) then
        call TransposeCorrFunc
        return
    end if

    allocate(source(nchannels, 0:lmax), source=0._dl)
    source(1, lmin:) = CTT
    do l = max(2, lmin), lmax
        source(2:3, l) = CEE(l)
        source(4, l) = CTE(l)
    end do
    allocate(transforms(0:CLout%lmax_lensed, nchannels))
    call LensedSpinCorrelationTransforms(State, nchannels, channel_u, channel_v, source, Cphil3, lmin, lmax, &
        lmax_phi, CLout%lmax_lensed, transforms)

    if (lmin <= 1 .and. CLout%lmax_lensed >= 1) then
        CLout%Cl_lensed(1, CT_Temp) = transforms(1, 1)*2._dl*const_twopi/OutputDenominator &
            + CL%Cl_scalar(1, C_Temp)
        CLout%Cl_lensed(1, CT_E) = CL%Cl_scalar(1, C_E)
        CLout%Cl_lensed(1, CT_B) = 0._dl
        CLout%Cl_lensed(1, CT_Cross) = CL%Cl_scalar(1, C_Cross)
    end if
    do l = max(2, lmin), CLout%lmax_lensed
        fac = real(l, dl)*(l + 1)*const_twopi/OutputDenominator
        CLout%Cl_lensed(l, CT_Temp) = transforms(l, 1)*fac + CL%Cl_scalar(l, C_Temp)
        CLout%Cl_lensed(l, CT_E) = (transforms(l, 2) + transforms(l, 3))/2*fac + CL%Cl_scalar(l, C_E)
        CLout%Cl_lensed(l, CT_B) = (transforms(l, 2) - transforms(l, 3))/2*fac
        CLout%Cl_lensed(l, CT_Cross) = transforms(l, 4)*fac + CL%Cl_scalar(l, C_Cross)
    end do

    contains

    subroutine TransposeCorrFunc
    real(dl), allocatable :: transforms_bar(:, :), source_bar(:, :), Cphil3_bar(:), CTT_bar(:), CEE_bar(:), CTE_bar(:)
    real(dl), allocatable :: prepare_bar(:, :)
    real(dl) :: fac, Lbar(4)
    integer :: l, i

    allocate(transforms_bar(0:CLout%lmax_lensed, nchannels), source=0._dl)
    Cl_bar = 0
    CPP_bar = 0
    do l = max(1, lmin), CLout%lmax_lensed
        Lbar = Lensed_bar(l - lmin + 1, :)
        if (l == 1) then
            transforms_bar(1, 1) = Lbar(CT_Temp)*2._dl*const_twopi/OutputDenominator
            Lbar(CT_B) = 0
        else
            fac = real(l, dl)*(l + 1)*const_twopi/OutputDenominator
            transforms_bar(l, 1) = Lbar(CT_Temp)*fac
            transforms_bar(l, 2) = (Lbar(CT_E) + Lbar(CT_B))/2*fac
            transforms_bar(l, 3) = (Lbar(CT_E) - Lbar(CT_B))/2*fac
            transforms_bar(l, 4) = Lbar(CT_Cross)*fac
        end if
        Cl_bar(l, C_Temp) = Cl_bar(l, C_Temp) + Lbar(CT_Temp)
        Cl_bar(l, C_E) = Cl_bar(l, C_E) + Lbar(CT_E)
        Cl_bar(l, C_Cross) = Cl_bar(l, C_Cross) + Lbar(CT_Cross)
    end do

    ! (the arguments of the forward calculation: the transpose does not depend on the values of source)
    allocate(source(nchannels, 0:lmax), source=0._dl)
    source(1, lmin:) = CTT
    do l = max(2, lmin), lmax
        source(2:3, l) = CEE(l)
        source(4, l) = CTE(l)
    end do
    allocate(transforms(0:CLout%lmax_lensed, nchannels))
    allocate(source_bar(nchannels, 0:lmax), Cphil3_bar(lmin:lmax_phi))
    call LensedSpinCorrelationTransforms(State, nchannels, channel_u, channel_v, source, Cphil3, lmin, lmax, &
        lmax_phi, CLout%lmax_lensed, transforms, transforms_bar, source_bar, Cphil3_bar)

    allocate(CTT_bar(lmin:lmax), CEE_bar(lmin:lmax), CTE_bar(lmin:lmax))
    CTT_bar = source_bar(1, lmin:)
    CEE_bar = 0
    CTE_bar = 0
    do l = max(2, lmin), lmax
        CEE_bar(l) = source_bar(2, l) + source_bar(3, l)
        CTE_bar(l) = source_bar(4, l)
    end do
    allocate(prepare_bar(lmin:State%CP%Max_l, C_Temp:C_Cross), source=0._dl)
    call PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax_phi, .not. State%CP%Accuracy%AccurateBB, .false., &
        CPP, Cphil3, CTT, CEE, CTE, Cphil3_bar, CTT_bar, CEE_bar, CTE_bar, CPP_bar, prepare_bar, scale_bar)
    do i = C_Temp, C_Cross
        Cl_bar(lmin:State%CP%Max_l, i) = Cl_bar(lmin:State%CP%Max_l, i) + prepare_bar(:, i)
    end do

    end subroutine TransposeCorrFunc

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

        npoints = LensingSampleLmax(State)*2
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
        call PrepareLensedCLSpectra(State, CL, lmin, lmax, lmax, .false., .true., CPP, Cphil3, CTT, CEE, CTE)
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
            fac = real(l, dl)*(l + 1)*const_twopi/OutputDenominator*dtheta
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
    ! Appendix C definitions. Before CAMB 2.1.0 both columns had the opposite overall sign: PP\perp
    ! followed the printed (C20), and TP\perp had an extra minus sign in the code (corr(5), corr(6) below).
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

        npoints = nint(LensingSampleLmax(State)*4*LensAccuracyBoost)

        dtheta = const_pi/npoints

        call GetBessels(npoints*dtheta*lmax_sum)

        if (DebugMsgs) call Timer%Start()

        dbessfac = dbessel**2/6

        thread_ix = 1
        !$  thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(ncorr, CL%lmax_lensed, thread_ix), source=0._dl)

        call PrepareLensedCLSpectra(State, CL, lmin, lmax_sum, lmax_sum, .false., .true., CPP, Cphil3, CTT, CEE, CTE)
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
            fac = real(l, dl)*(l + 1)*const_twopi/OutputDenominator*dtheta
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

    subroutine GetFullSkyCGrads(State, lmax, CGrads)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    real(dl) :: CGrads(8, 0:lmax)
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetFullSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)

    end subroutine GetFullSkyCGrads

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

    subroutine LensedSpinCorrelationTransforms(State, nchannels, channel_u, channel_v, source, Cphil3, lmin, &
        lmax_sum, lmax_phi, lmax_out, transforms, transforms_bar, source_bar, Cphil3_bar)
    ! Shared kernel of the curved-sky correlation-function lensing (CorrFuncFullSky, GetFullSkyCGrads,
    ! GetFullSkyCGradGrads).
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
    ! With transforms_bar, apply instead the transpose (TransposeBlocks): from the cotangent of transforms those of
    ! source and Cphil3, leaving transforms unset.
    type(CAMBdata), target :: State
    integer, intent(in) :: nchannels, lmin, lmax_sum, lmax_phi, lmax_out
    integer, intent(in) :: channel_u(nchannels), channel_v(nchannels)
    real(dl), intent(in) :: source(nchannels, 0:lmax_sum), Cphil3(lmin:lmax_phi)
    real(dl), intent(out) :: transforms(0:lmax_out, nchannels)
    real(dl), intent(in), optional :: transforms_bar(0:lmax_out, nchannels)
    real(dl), intent(out), optional :: source_bar(nchannels, 0:lmax_sum), Cphil3_bar(lmin:lmax_phi)
    integer, parameter :: nblock = 32 ! integration points processed together (vectorized)
    ! Largest number of groups of blocks, each summed separately. The groups do not depend on the number of threads, so
    ! neither does the order of the sums, and they can be given to threads dynamically (cores may have different speeds).
    integer, parameter :: max_groups = 64
    integer :: l, j, c, n, p, k, s, ib, nblocks, ngroups, group, npairs, npoints, imin
    integer :: a, b, amax, nout, max_pairs, lmax_defl
    integer :: ix(-2:2), pair_ix(nchannels, -2:2), out_pair(nchannels)
    integer, allocatable :: pair_a(:), pair_b(:)
    real(dl) :: pair_phase(nchannels, -2:2), phase, w(-2:2)
    real(dl) :: LensAccuracyBoost, sampling_factor, range_fac, theta_max, xmin, xtaper_start, apodize_theta_width
    real(dl) :: fac, sigma2_highl
    real(dl), dimension(nblock) :: x, weight, cos_half, sin_half, sigma2, Cg2, expsig, expl, facexp, aniso, k0, k1, k2
    real(dl), pointer :: xvals(:), weights(:)
    real(dl), allocatable :: lfacs(:), pair_norm(:), rec_x(:, :), rec_c(:, :), rec_b(:, :), d(:, :, :), chi(:, :)
    real(dl), allocatable :: defl_x(:), defl_c(:), defl_b(:)
    real(dl), allocatable :: lens_contrib(:, :, :)
    type(TTimer) :: Timer

    associate(CP => State%CP)
        ! (fewer points than lmax_sum would be aliased)
        LensAccuracyBoost = max(0.8_dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost)
        sampling_factor = 1.4_dl*LensAccuracyBoost
        npoints = int(sampling_factor*lmax_sum) + 1
        if (.not. CP%Accuracy%AccurateBB) then
            range_fac = max(1._dl, 32._dl/LensAccuracyBoost)
            theta_max = const_pi/range_fac
            xmin = cos(theta_max)
            call GetCachedGaussLegendre(npoints, xmin, xvals, weights)
            ! nodes increase with index; those below xmin may not have been calculated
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
            call GetCachedGaussLegendre(npoints, -1._dl, xvals, weights)
            imin = 1
            theta_max = const_pi
            apodize_theta_width = 0._dl
            xtaper_start = -1._dl
        end if
    end associate

    allocate(lfacs(0:lmax_sum))
    do l = 0, lmax_sum
        lfacs(l) = real(l, dl)*(l + 1)
    end do

    ! The kernel needs d^l_{u+n,v-n}, |n| <= 2, for each channel; map these to distinct canonical d^l_{ab}, a >= |b|,
    ! each computed by the recurrence in l.
    max_pairs = 5*nchannels
    allocate(pair_a(max_pairs), pair_b(max_pairs), pair_norm(max_pairs))
    npairs = 0
    do c = 1, nchannels
        do n = -2, 2
            call CanonicalWignerIndices(channel_u(c) + n, channel_v(c) - n, a, b, phase)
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
    if (present(transforms_bar)) then
        call TransposeBlocks
        return
    end if
    allocate(lens_contrib(0:lmax_out, nchannels, ngroups))
    if (DebugMsgs) call Timer%Start()

    ! Integration points are processed in blocks of nblock so that the recurrences vectorize over points;
    ! padding points at the end of the last block have zero weight.
    !$OMP PARALLEL DEFAULT(NONE), &
    !$OMP PRIVATE(l, j, c, p, k, s, ib, group, w, ix, fac, d, chi), &
    !$OMP PRIVATE(x, weight, cos_half, sin_half, sigma2, Cg2, expsig, expl, facexp, aniso, k0, k1, k2), &
    !$OMP SHARED(nchannels, lmin, lmax_sum, lmax_defl, lmax_out, imin, npoints, nblocks, ngroups, xvals, weights), &
    !$OMP SHARED(Cphil3, sigma2_highl, lfacs, source, defl_x, defl_c, defl_b), &
    !$OMP SHARED(npairs, amax, pair_a, pair_b, pair_ix, pair_phase, pair_norm, rec_x, rec_c, rec_b), &
    !$OMP SHARED(nout, out_pair, lens_contrib, theta_max, apodize_theta_width, xtaper_start)
    ! d(:, p, mod(l, 2)) holds d^l_{ab}(x) for pair p, the other slot d^{l-1}_{ab}
    allocate(d(nblock, npairs, 0:1), chi(nblock, nchannels))
    !$OMP DO SCHEDULE(DYNAMIC)
    do group = 1, ngroups
        lens_contrib(:, :, group) = 0
        do ib = (group - 1)*nblocks/ngroups + 1, group*nblocks/ngroups
            call BlockPoints(ib, x, weight, cos_half, sin_half)

            call DeflectionCorrelations(x, sigma2, Cg2)

            d = 0._dl
            chi = 0._dl
            expsig = exp(-sigma2)
            expl = 1._dl
            facexp = 1._dl ! exp(-l(l+1) sigma^2/2) by recurrence
            do l = 0, lmax_sum
                s = mod(l, 2)
                if (l > 0) then
                    ! rec_* vanish for l <= a, so this keeps d^l_{ab} = 0 until it is seeded at l = a
                    ! (explicit loops over j: array syntax with d on both sides is several times slower)
                    do p = 1, npairs
                        do j = 1, nblock
                            d(j, p, s) = (rec_x(p, l - 1)*x(j) + rec_c(p, l - 1))*d(j, p, 1 - s) &
                                + rec_b(p, l - 1)*d(j, p, s)
                        end do
                    end do
                    expl = expl*expsig
                    facexp = facexp*expl
                end if
                if (l <= amax) then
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

    subroutine BlockPoints(ib, x, weight, cos_half, sin_half)
    ! Nodes and weights of the quadrature points of block ib
    integer, intent(in) :: ib
    real(dl), intent(out), dimension(nblock) :: x, weight, cos_half, sin_half
    real(dl) :: theta, taper
    integer :: i, j

    do j = 1, nblock
        i = min(imin + (ib - 1)*nblock + j - 1, npoints)
        x(j) = xvals(i)
        weight(j) = weights(i)
        if (imin + (ib - 1)*nblock + j - 1 > npoints) weight(j) = 0._dl
        if (apodize_theta_width > 0._dl .and. x(j) < xtaper_start) then
            theta = acos(x(j))
            taper = max(0._dl, min(1._dl, (theta_max - theta)/apodize_theta_width))
            weight(j) = weight(j)*taper**3*(10._dl + taper*(-15._dl + 6._dl*taper))
        end if
    end do
    cos_half = sqrt((1._dl + x)/2)
    sin_half = sqrt((1._dl - x)/2)

    end subroutine BlockPoints

    subroutine DeflectionCorrelations(x, sigma2, Cg2)
    real(dl), intent(in) :: x(nblock)
    real(dl), intent(out), dimension(nblock) :: sigma2, Cg2
    real(dl) :: d11(nblock, 0:1), dm11(nblock, 0:1)
    integer :: l, j, s

    ! sigma^2 = C_gl(0) - C_gl(beta) and C_gl,2, from d^l_{11} and d^l_{1,-1} (seeded at l = 1)
    d11(:, 0) = 0._dl
    d11(:, 1) = (1._dl + x)/2
    dm11(:, 0) = 0._dl
    dm11(:, 1) = (1._dl - x)/2
    sigma2 = sigma2_highl
    Cg2 = 0._dl
    do l = 1, lmax_defl
        s = mod(l, 2)
        if (l > 1) then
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

    end subroutine DeflectionCorrelations

    subroutine TransposeBlocks
    ! Transpose of the loop over blocks of quadrature points: from the cotangent of transforms, those of source and
    ! Cphil3 (which enters through sigma^2 and C_gl,2), with the same recurrences
    real(dl) :: x(nblock), weight(nblock), cos_half(nblock), sin_half(nblock), sigma2(nblock), Cg2(nblock)
    real(dl) :: sigma2_bar(nblock), Cg2_bar(nblock), expsig(nblock), expl(nblock), facexp(nblock), aniso(nblock)
    real(dl) :: k0(nblock), k1(nblock), k2(nblock), g0(nblock), g1(nblock), g2(nblock)
    real(dl) :: d11(nblock, 0:1), dm11(nblock, 0:1), w(-2:2), e0, e1, e2, t0, t1, t2
    real(dl), allocatable :: d(:, :, :), chi_bar(:, :), source_part(:, :, :), phi_part(:, :)
    real(dl) :: highl_part(max_groups)
    integer :: ix(-2:2), l, j, c, p, k, s, ib, group

    allocate(source_part(nchannels, 0:lmax_sum, ngroups), phi_part(lmax_defl, ngroups))
    source_part = 0
    phi_part = 0
    highl_part = 0
    !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(x, weight, cos_half, sin_half, sigma2, Cg2, sigma2_bar, Cg2_bar), &
    !$OMP PRIVATE(expsig, expl, facexp, aniso, k0, k1, k2, g0, g1, g2, d11, dm11, w, e0, e1, e2, t0, t1, t2), &
    !$OMP PRIVATE(d, chi_bar, ix, l, j, c, p, k, s, ib, group)
    allocate(d(nblock, npairs, 0:1), chi_bar(nblock, nchannels))
    !$OMP DO SCHEDULE(DYNAMIC)
    do group = 1, ngroups
        do ib = (group - 1)*nblocks/ngroups + 1, group*nblocks/ngroups
            call BlockPoints(ib, x, weight, cos_half, sin_half)
            call DeflectionCorrelations(x, sigma2, Cg2)

            ! transpose of the back-transform
            d = 0._dl
            chi_bar = 0._dl
            do l = 0, lmax_out
                s = mod(l, 2)
                do k = 1, nout
                    p = out_pair(k)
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
                    do j = 1, nblock
                        chi_bar(j, c) = chi_bar(j, c) + transforms_bar(l, c)*d(j, p, s)
                    end do
                end do
            end do
            do c = 1, nchannels
                chi_bar(:, c) = chi_bar(:, c)*weight*pair_phase(c, 0)
            end do

            ! transpose of the sums over l for chi
            d = 0._dl
            sigma2_bar = 0._dl
            Cg2_bar = 0._dl
            expsig = exp(-sigma2)
            expl = 1._dl
            facexp = 1._dl
            do l = 0, lmax_sum
                s = mod(l, 2)
                if (l > 0) then
                    do p = 1, npairs
                        do j = 1, nblock
                            d(j, p, s) = (rec_x(p, l - 1)*x(j) + rec_c(p, l - 1))*d(j, p, 1 - s) &
                                + rec_b(p, l - 1)*d(j, p, s)
                        end do
                    end do
                    expl = expl*expsig
                    facexp = facexp*expl
                end if
                if (l <= amax) then
                    do p = 1, npairs
                        if (l == pair_a(p)) d(:, p, s) = &
                            pair_norm(p)*cos_half**(l + pair_b(p))*sin_half**(l - pair_b(p))
                    end do
                end if
                if (l < lmin) cycle
                do j = 1, nblock
                    aniso(j) = lfacs(l)*Cg2(j)/2
                    k0(j) = facexp(j)*(1._dl + aniso(j)**2/4) - 1._dl
                    k1(j) = facexp(j)*aniso(j)/2
                    k2(j) = facexp(j)*aniso(j)**2/8
                end do
                g0 = 0._dl
                g1 = 0._dl
                g2 = 0._dl
                do c = 1, nchannels
                    w = source(c, l)*pair_phase(c, :)
                    ix = pair_ix(c, :)
                    t0 = 0._dl
                    t1 = 0._dl
                    t2 = 0._dl
                    !$OMP SIMD PRIVATE(e0, e1, e2), REDUCTION(+:t0, t1, t2)
                    do j = 1, nblock
                        e0 = chi_bar(j, c)*pair_phase(c, 0)*d(j, ix(0), s)
                        e1 = chi_bar(j, c)*(pair_phase(c, -1)*d(j, ix(-1), s) + pair_phase(c, 1)*d(j, ix(1), s))
                        e2 = chi_bar(j, c)*(pair_phase(c, -2)*d(j, ix(-2), s) + pair_phase(c, 2)*d(j, ix(2), s))
                        t0 = t0 + k0(j)*e0
                        t1 = t1 + k1(j)*e1
                        t2 = t2 + k2(j)*e2
                        g0(j) = g0(j) + source(c, l)*e0
                        g1(j) = g1(j) + source(c, l)*e1
                        g2(j) = g2(j) + source(c, l)*e2
                    end do
                    source_part(c, l, group) = source_part(c, l, group) + t0 + t1 + t2
                end do
                do j = 1, nblock
                    sigma2_bar(j) = sigma2_bar(j) - lfacs(l)/2*facexp(j)* &
                        ((1._dl + aniso(j)**2/4)*g0(j) + aniso(j)/2*g1(j) + aniso(j)**2/8*g2(j))
                    Cg2_bar(j) = Cg2_bar(j) + lfacs(l)/2*facexp(j)* &
                        (aniso(j)/2*g0(j) + g1(j)/2 + aniso(j)/4*g2(j))
                end do
            end do

            ! transpose of DeflectionCorrelations
            d11(:, 0) = 0._dl
            d11(:, 1) = (1._dl + x)/2
            dm11(:, 0) = 0._dl
            dm11(:, 1) = (1._dl - x)/2
            do l = 1, lmax_defl
                s = mod(l, 2)
                if (l > 1) then
                    do j = 1, nblock
                        d11(j, s) = (defl_x(l - 1)*x(j) + defl_c(l - 1))*d11(j, 1 - s) + defl_b(l - 1)*d11(j, s)
                        dm11(j, s) = (defl_x(l - 1)*x(j) - defl_c(l - 1))*dm11(j, 1 - s) + defl_b(l - 1)*dm11(j, s)
                    end do
                end if
                if (l >= lmin) then
                    t0 = 0._dl
                    do j = 1, nblock
                        t0 = t0 + (1._dl - d11(j, s))*sigma2_bar(j) + dm11(j, s)*Cg2_bar(j)
                    end do
                    phi_part(l, group) = phi_part(l, group) + t0
                end if
            end do
            highl_part(group) = highl_part(group) + sum(sigma2_bar)
        end do
    end do
    !$OMP END DO
    deallocate(d, chi_bar)
    !$OMP END PARALLEL

    source_bar = 0
    Cphil3_bar = 0
    do group = 1, ngroups
        source_bar = source_bar + source_part(:, :, group)
        Cphil3_bar(lmin:lmax_defl) = Cphil3_bar(lmin:lmax_defl) + phi_part(lmin:lmax_defl, group)
        Cphil3_bar(lmax_defl + 1:lmax_phi) = Cphil3_bar(lmax_defl + 1:lmax_phi) + highl_part(group)
    end do

    end subroutine TransposeBlocks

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

    end subroutine LensedSpinCorrelationTransforms

    subroutine GetFullSkyCGradsWithSpectrum(State, CPP, lmax, CGrads)
    ! Full-sky lensed gradient spectra: the eight spectra of GetFlatSkyCGradsWithSpectrum (same order, units and
    ! sign conventions) from the curved-sky correlation-function method of CorrFuncFullSky (deflection variance
    ! kept non-perturbatively, anisotropic deflection correlation C_{gl,2} to second order, exact Wigner d).
    !
    ! For a spin-s field X, the spin-raised and lowered derivatives eth X and ethbar X have spins s+1 and s-1 and
    ! harmonic coefficients kappa^+_{l,s} X_lm and kappa^-_{l,s} X_lm, with kappa^+_{l,s} = sqrt(l(l+1)-s(s+1)) and
    ! kappa^-_{l,s} = -sqrt(l(l+1)-s(s-1)). Remapped by the deflection of X, their lensed cross-spectra with Y,
    ! divided by kappa_L, give C^+_L and C^-_L, for X = T and the spin -2 polarization P^* = -(Q-iU) (harmonic
    ! coefficients E-iB; eth P^* has spin -1, ethbar P^* spin -3). Then C_par = (C^+ + C^-)/2 and
    ! C_perp = (C^- - C^+)/2 are the full-sky versions of the Appendix C spectra of 1101.2234 (C_perp with the sign
    ! of the printed Eq. C20 corrected, as in GetFlatSkyCGradsWithSpectrum). The last two columns are the lensed
    ! spectra of eth T with eth T (trace) and with ethbar T (symmetric trace-free part), divided by L(L+1) and
    ! -L(L+1) respectively, as in Appendix B of 1906.08760.
    !
    ! Each lensed spectrum is a lensed spin correlation function chi_uv (u, v the spins of the two fields with
    ! the sign convention of CorrFuncFullSky) transformed with d^L_{uv}; the lensed-minus-unlensed part is
    ! integrated by Gauss-Legendre quadrature, over small angles only (with a taper) unless AccurateBB.
    ! At L = 2 the spin -3 field ethbar P^* has no modes (kappa^-_2 = 0 for s = -2), so its channels are set
    ! equal to those of eth P^*: C_par = C^+ and C_perp = 0 there (C^- always enters responses times kappa^-_2).
    ! Polarization columns are zero at L < 2.
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    integer, parameter :: ncorr = 8, nchannels = 9
    ! Channel spins (u, v) of the derivative field and the undifferentiated field
    integer, parameter :: channel_u(nchannels) = [1, -1, -3, -1, -3, -1, -3, 1, 1]
    integer, parameter :: channel_v(nchannels) = [0, 2, 2, -2, -2, 0, 0, 1, -1]
    real(dl) :: CGrads(ncorr, 0:lmax)
    integer :: lmin, l, lmax_sum, lmax_phi, lmax_out
    real(dl) :: fac, corr(nchannels)
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CTE(:), lfacs(:), source(:, :), kappa_out(:, :)
    real(dl), allocatable :: transforms(:, :)

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')

    associate(CP => State%CP, CL => State%CLdata)

        lmin = CP%Min_l
        CGrads = 0
        lmax_sum = LensingExtrapLmax(State)
        lmax_phi = LensingPhiLmax(lmax_sum)
        lmax_out = min(CL%lmax_lensed, lmax)
        allocate(Cphil3(lmin:lmax_phi), CTT(lmin:lmax_sum), CEE(lmin:lmax_sum), CTE(lmin:lmax_sum))
        call PrepareLensedCLSpectra(State, CL, lmin, lmax_sum, lmax_phi, .not. CP%Accuracy%AccurateBB, .false., &
            CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        ! Unlensed source spectra of the derivative fields, kappa_l C_l, and output normalization kappa_L
        allocate(lfacs(0:lmax_sum), source(nchannels, 0:lmax_sum), kappa_out(nchannels, 0:lmax_out))
        source = 0._dl
        do l = 0, lmax_sum
            lfacs(l) = real(l, dl)*(l + 1)
        end do
        do l = lmin, lmax_sum
            source(1, l) = sqrt(lfacs(l))*CTT(l)
            source(2, l) = sqrt(max(0._dl, lfacs(l) - 2))*CEE(l)
            source(3, l) = -sqrt(max(0._dl, lfacs(l) - 6))*CEE(l)
            source(4:5, l) = source(2:3, l)
            source(6, l) = sqrt(max(0._dl, lfacs(l) - 2))*CTE(l)
            source(7, l) = -sqrt(max(0._dl, lfacs(l) - 6))*CTE(l)
            source(8, l) = lfacs(l)*CTT(l)
            source(9, l) = -lfacs(l)*CTT(l)
        end do
        do l = 0, lmax_out
            kappa_out(1, l) = sqrt(lfacs(l))
            kappa_out([2, 4, 6], l) = sqrt(max(0._dl, lfacs(l) - 2))
            kappa_out([3, 5, 7], l) = -sqrt(max(0._dl, lfacs(l) - 6))
            kappa_out(8, l) = lfacs(l)
            kappa_out(9, l) = -lfacs(l)
        end do

        allocate(transforms(0:lmax_out, nchannels))
        call LensedSpinCorrelationTransforms(State, nchannels, channel_u, channel_v, source, Cphil3, lmin, &
            lmax_sum, lmax_phi, lmax_out, transforms)

        do l = max(1, lmin), lmax_out
            corr = transforms(l, :)
            fac = lfacs(l)*const_twopi/OutputDenominator
            where (kappa_out(:, l) /= 0._dl)
                corr = corr*fac/kappa_out(:, l)
            else where
                corr = 0._dl
            end where
            CGrads(1, l) = corr(1) + CL%Cl_scalar(l, C_Temp)
            CGrads(7, l) = corr(8) + CL%Cl_scalar(l, C_Temp)
            CGrads(8, l) = corr(9) + CL%Cl_scalar(l, C_Temp)
            if (l == 2) corr([3, 5, 7]) = corr([2, 4, 6])
            if (l >= 2) then
                CGrads(2, l) = (corr(2) + corr(3) + corr(4) + corr(5))/4 + CL%Cl_scalar(l, C_E)
                CGrads(3, l) = (corr(4) + corr(5) - corr(2) - corr(3))/4
                CGrads(4, l) = (corr(3) - corr(2))/2
                CGrads(5, l) = (corr(6) + corr(7))/2 + CL%Cl_scalar(l, C_Cross)
                CGrads(6, l) = (corr(7) - corr(6))/2
            end if
        end do

    end associate

    end subroutine GetFullSkyCGradsWithSpectrum

    pure real(dl) function SpinDerivativeWeight(lfac, s, u) result(w)
    ! Harmonic weight of the derivative taking spin s to spin u = s +- 1, for lfac = l(l+1):
    ! nu^+_{l,s} = sqrt(l(l+1) - s(s+1)) (eth) and nu^-_{l,s} = -sqrt(l(l+1) - s(s-1)) (ethbar)
    real(dl), intent(in) :: lfac
    integer, intent(in) :: s, u

    w = (u - s)*sqrt(max(0._dl, lfac - s*u))

    end function SpinDerivativeWeight

    pure real(dl) function GradGradWeight(c, lfac) result(w)
    ! nu^(1)_l nu^(2)_l of gradient-gradient channel c
    integer, intent(in) :: c
    real(dl), intent(in) :: lfac

    w = SpinDerivativeWeight(lfac, gradgrad_s1(gradgrad_kind(c)), gradgrad_u(c)) &
        *SpinDerivativeWeight(lfac, gradgrad_s2(gradgrad_kind(c)), gradgrad_v(c))

    end function GradGradWeight

    subroutine GradGradOutput(CL, l, corr, full_sky, CGG)
    ! Add the unlensed spectra to the lensed-minus-unlensed channel spectra corr (D_l units) at l; on the full sky
    ! at l = 2 replace the channels of the spin +-3 fields, which have no modes; zero polarization at l < 2
    type(TCLdata), intent(in) :: CL
    integer, intent(in) :: l
    logical, intent(in) :: full_sky
    real(dl), intent(in) :: corr(n_gradgrad)
    real(dl), intent(out) :: CGG(n_gradgrad)
    real(dl) :: unlensed(4)
    integer :: c

    unlensed = [CL%Cl_scalar(l, C_Temp), CL%Cl_scalar(l, C_E), CL%Cl_scalar(l, C_E), CL%Cl_scalar(l, C_Cross)]
    do c = 1, n_gradgrad
        if (l == 2 .and. full_sky) then
            CGG(c) = corr(gradgrad_l2(c)) + unlensed(gradgrad_kind(c))
        else
            CGG(c) = corr(c) + unlensed(gradgrad_kind(c))
        end if
    end do
    if (l < 2) CGG(3:) = 0

    end subroutine GradGradOutput

    subroutine GetFullSkyCGradGrads(State, lmax, CGG)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    real(dl) :: CGG(n_gradgrad, 0:lmax)
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetFullSkyCGradGradsWithSpectrum(State, CPP, lmax, CGG)

    end subroutine GetFullSkyCGradGrads

    subroutine GetFullSkyCGradGradsWithSpectrum(State, CPP, lmax, CGG)
    ! Full-sky lensed gradient-gradient spectra: lensed cross-spectra <V^*_LM W_LM> of the remapped spin-raised and
    ! lowered derivatives V and W of the unlensed fields on both legs (channels in gradgrad_u, gradgrad_v), divided
    ! by the product nu^(1)_L nu^(2)_L of their harmonic derivative weights so that each is the unlensed TT, EE-BB,
    ! EE+BB or TE spectrum without lensing. They give the non-perturbative response of the lensed covariance to
    ! two lens modes; channels 1 and 2 are the last two columns of GetFullSkyCGradsWithSpectrum.
    ! Same curved-sky method and accuracy as GetFullSkyCGradsWithSpectrum.
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    real(dl) :: CGG(n_gradgrad, 0:lmax)
    integer :: lmin, l, c, lmax_sum, lmax_phi, lmax_out
    real(dl) :: fac, spec(4), corr(n_gradgrad), weight(n_gradgrad)
    real(dl), allocatable :: Cphil3(:), CTT(:), CEE(:), CTE(:), source(:, :), transforms(:, :)

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')

    associate(CP => State%CP, CL => State%CLdata)

        lmin = CP%Min_l
        CGG = 0
        lmax_sum = LensingExtrapLmax(State)
        lmax_phi = LensingPhiLmax(lmax_sum)
        lmax_out = min(CL%lmax_lensed, lmax)
        allocate(Cphil3(lmin:lmax_phi), CTT(lmin:lmax_sum), CEE(lmin:lmax_sum), CTE(lmin:lmax_sum))
        call PrepareLensedCLSpectra(State, CL, lmin, lmax_sum, lmax_phi, .not. CP%Accuracy%AccurateBB, .false., &
            CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        allocate(source(n_gradgrad, 0:lmax_sum), transforms(0:lmax_out, n_gradgrad))
        source = 0._dl
        do l = lmin, lmax_sum
            spec = [CTT(l), CEE(l), CEE(l), CTE(l)]
            do c = 1, n_gradgrad
                source(c, l) = GradGradWeight(c, real(l, dl)*(l + 1))*spec(gradgrad_kind(c))
            end do
        end do
        call LensedSpinCorrelationTransforms(State, n_gradgrad, gradgrad_u, gradgrad_v, source, Cphil3, lmin, &
            lmax_sum, lmax_phi, lmax_out, transforms)

        do l = max(1, lmin), lmax_out
            fac = real(l, dl)*(l + 1)*const_twopi/OutputDenominator
            do c = 1, n_gradgrad
                weight(c) = GradGradWeight(c, real(l, dl)*(l + 1))
                if (weight(c) /= 0._dl) then
                    corr(c) = transforms(l, c)*fac/weight(c)
                else
                    corr(c) = 0._dl
                end if
            end do
            call GradGradOutput(CL, l, corr, .true., CGG(:, l))
        end do

    end associate

    end subroutine GetFullSkyCGradGradsWithSpectrum

    subroutine GetFlatSkyCGradGrads(State, lmax, CGG)
    type(CAMBdata) :: State
    integer, intent(in) :: lmax
    real(dl) :: CGG(n_gradgrad, 0:lmax)
    real(dl) CPP(0:State%CP%Max_l)

    call SetLensingPotentialSpectrum(State, CPP)
    call GetFlatSkyCGradGradsWithSpectrum(State, CPP, lmax, CGG)

    end subroutine GetFlatSkyCGradGrads

    subroutine GetFlatSkyCGradGradsWithSpectrum(State, CPP, lmax, CGG)
    ! Flat-sky lensed gradient-gradient spectra, the flat-sky limit of GetFullSkyCGradGradsWithSpectrum (same
    ! columns). There d^l_{ab}(beta) -> J_{b-a}(l beta) and the derivative weights -> +-l, so each channel is
    ! the lensed spectrum of l^2 C_l with Bessel functions of order M = v - u, divided by L^2:
    !   xi(theta) = int l dl/2pi l^2 C_l [(e^{-l^2 sigma^2/2}(1 + A^2/4) - 1) J_M
    !               + e^{-l^2 sigma^2/2}(A/2 (J_{M-2} + J_{M+2}) + A^2/8 (J_{M-4} + J_{M+4}))](l theta),
    !   with A = l^2 C_gl,2(theta)/2, and C_L = 2pi int theta dtheta xi(theta) J_M(L theta)/L^2 + unlensed,
    ! keeping sigma^2 non-perturbatively and C_gl,2 to second order. Channels with the same M and unlensed
    ! spectrum (3 and 4, 10 and 11) are equal.
    type(CAMBdata), target :: State
    real(dl), intent(in) :: CPP(0:State%CP%Max_l)
    integer, intent(in) :: lmax
    real(dl) :: CGG(n_gradgrad, 0:lmax)
    integer :: l, i, c, n, ix, b_lo, npoints, lmax_sum, lmax_out, thread_ix, lmin
    integer :: border(n_gradgrad, -2:2)
    real(dl) :: bsign(n_gradgrad, -2:2)
    real(dl) :: theta, dtheta, sigmasq, Cgl2, fac, fac1, fac2, a0, b0, dbessfac, expsig, aniso, k0, k1, k2
    real(dl) :: LensAccuracyBoost, spec(4), corr(n_gradgrad), jb(-2:2)
    real(dl), allocatable :: Bessel(:, :), Cphil3(:), CTT(:), CEE(:), CTE(:), source(:, :), lens_contrib(:, :, :)
    type(TTimer) :: Timer

    if (lensing_includes_tensors) call MpiStop('Haven''t implemented tensor lensing')

    associate(CP => State%CP, CL => State%CLdata)

        lmin = CP%Min_l
        CGG = 0
        LensAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%LensingBoost
        lmax_sum = LensingExtrapLmax(State)
        lmax_out = min(CL%lmax_lensed, lmax)
        allocate(Cphil3(lmin:lmax_sum), CTT(lmin:lmax_sum), CEE(lmin:lmax_sum), CTE(lmin:lmax_sum))
        call PrepareLensedCLSpectra(State, CL, lmin, lmax_sum, lmax_sum, .false., .true., CPP, Cphil3, CTT, CEE, CTE)
        if (global_error_flag /= 0) return

        ! orders |M - 2n| and signs of J_{M-2n} = (-1)^(M-2n) J_{|M-2n|} for negative order
        do c = 1, n_gradgrad
            do n = -2, 2
                border(c, n) = abs(gradgrad_v(c) - gradgrad_u(c) - 2*n)
                bsign(c, n) = 1._dl
                if (gradgrad_v(c) - gradgrad_u(c) - 2*n < 0 .and. mod(border(c, n), 2) == 1) bsign(c, n) = -1._dl
            end do
        end do
        if (maxval(border) > maxbessel) call MpiStop('GetFlatSkyCGradGrads: maxbessel too small')

        allocate(source(n_gradgrad, lmin:lmax_sum))
        do l = lmin, lmax_sum
            spec = [CTT(l), CEE(l), CEE(l), CTE(l)]*real(l, dl)**2
            source(:, l) = spec(gradgrad_kind)
        end do

        npoints = nint(LensingSampleLmax(State)*4*LensAccuracyBoost)
        dtheta = const_pi/npoints
        call GetBessels(npoints*dtheta*lmax_sum)
        dbessfac = dbessel**2/6
        if (DebugMsgs) call Timer%Start()

        thread_ix = 1
        !$ thread_ix = OMP_GET_MAX_THREADS()
        allocate(lens_contrib(n_gradgrad, lmin:lmax_out, thread_ix), source=0._dl)

        !$OMP PARALLEL DEFAULT(NONE), &
        !$OMP PRIVATE(i, l, c, n, ix, theta, sigmasq, Cgl2, fac, fac1, fac2, a0, b0, b_lo, expsig, aniso), &
        !$OMP PRIVATE(k0, k1, k2, corr, jb, Bessel, thread_ix), &
        !$OMP SHARED(npoints, dtheta, lmin, lmax_sum, lmax_out, dbessfac, Bess, ddBess, Cphil3, source), &
        !$OMP SHARED(border, bsign, lens_contrib)
        thread_ix = 1
        !$ thread_ix = OMP_GET_THREAD_NUM() + 1
        allocate(Bessel(0:maxbessel, lmin:lmax_sum))
        !$OMP DO SCHEDULE(STATIC)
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
                do ix = 0, maxbessel, 2  ! v - u is even for all channels, so only even orders are needed
                    Bessel(ix, l) = a0*Bess(b_lo, ix) + b0*Bess(b_lo + 1, ix) &
                        + fac1*ddBess(b_lo, ix) + fac2*ddBess(b_lo + 1, ix)
                end do
                sigmasq = sigmasq + (1 - Bessel(0, l))*Cphil3(l)
                Cgl2 = Cgl2 + Bessel(2, l)*Cphil3(l)
            end do

            ! lensed-minus-unlensed correlation functions (times theta)
            corr = 0
            do l = lmin, lmax_sum
                expsig = exp(-sigmasq*l**2*0.5_dl)
                aniso = Cgl2*l**2*0.5_dl
                k0 = expsig*(1 + aniso**2/4) - 1
                k1 = expsig*aniso/2
                k2 = expsig*aniso**2/8
                do c = 1, n_gradgrad
                    do n = -2, 2
                        jb(n) = bsign(c, n)*Bessel(border(c, n), l)
                    end do
                    corr(c) = corr(c) + source(c, l)*(k0*jb(0) + k1*(jb(-1) + jb(1)) + k2*(jb(-2) + jb(2)))
                end do
            end do
            corr = corr*theta

            do l = lmin, lmax_out
                do c = 1, n_gradgrad
                    lens_contrib(c, l, thread_ix) = lens_contrib(c, l, thread_ix) + &
                        corr(c)*bsign(c, 0)*Bessel(border(c, 0), l)
                end do
            end do
        end do
        !$OMP END DO
        deallocate(Bessel)
        !$OMP END PARALLEL

        do l = max(1, lmin), lmax_out
            corr = sum(lens_contrib(:, l, :), dim=2)*real(l + 1, dl)/l*const_twopi/OutputDenominator*dtheta
            call GradGradOutput(CL, l, corr, .false., CGG(:, l))
        end do

        if (DebugMsgs) call Timer%WriteTime('Time for GetFlatSkyCGradGrads')
    end associate

    end subroutine GetFlatSkyCGradGradsWithSpectrum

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
    type(lSamples) :: lSamp

    ! Otherwise use second order perturbative harmonic method

    lSamp = State%CLdata%CTransScal%ls%CMBSamples()
    associate(CP => State%CP, CL => State%CLdata, lmin => State%CP%Min_l)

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
