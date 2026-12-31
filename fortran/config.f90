    module config
    use precision
    use constants, only: const_twopi
    implicit none

    character(len=*), parameter :: version = '2.1.1'

    ! Whether the library was built to need a CPU with AVX2 and FMA (checked by camb/baseconfig.py)
#ifdef CAMB_AVX2
    logical :: requires_avx2 = .true.
#else
    logical :: requires_avx2 = .false.
#endif

    integer :: FeedbackLevel = 0 ! if >0 print out useful information about the model

    logical :: print_fortran_warnings = .true. ! Whether Fortran code prints warnings (resolution, narrow window, etc.)

    logical :: enable_olver_map_integration = .true.
    logical :: enable_olver_source_integration = .false.
    ! Evolve groups of neighbouring scalar k modes together, vectorizing over modes (equations_batch.f90).
    ! Results differ from evolving each mode separately at about the level of the integration tolerance.
    logical :: batched_k_evolution = .true.
    ! If > 0, evolve all scalar photon and neutrino multipoles up to this l (odd, from 5 to 255), rather than using a few
    ! damped modes for l > 3. This is slow, and only for testing. Without damping, perturbations are reflected at the end of
    ! the hierarchy, and return after k*(change in conformal time) of about twice this, so use 255 for an accurate reference.
    ! The other approximations are not changed (e.g. neutrino fluids, and massive neutrinos with l <= 4 at late times).
    integer :: full_hierarchy_lmax = 0

    logical :: output_file_headers = .true.

    logical :: DebugMsgs = .false. ! Set to true to view progress and timing

    logical, parameter :: DebugEvolution = .false. ! Set to true to do all the evolution for all k

    real(dl) :: DebugParam = 0._dl ! not used but read in, useful for parameter-dependent tests

    integer :: ThreadNum = 0
    ! If zero assigned automatically, obviously only used if parallelised

    logical, parameter :: full_bessel_integration = .false. ! (go into the tails when calculating the sources)

    real(dl), parameter :: OutputDenominator = const_twopi
    ! When using outNone the output is l(l+1)Cl/OutputDenominator

    ! Computed output power spectra data

    integer, parameter :: C_Temp = 1, C_E = 2, C_Cross = 3, C_Phi = 4, C_PhiTemp = 5, C_PhiE = 6
    integer, parameter :: CT_Temp = 1, CT_E = 2, CT_B = 3, CT_Cross = 4
    integer, parameter :: name_tag_len = 12
    character(len=name_tag_len), dimension(C_PhiE), parameter :: C_name_tags = ['TT', 'EE', 'TE', 'PP', 'TP', 'EP']
    character(len=name_tag_len), dimension(CT_Cross), parameter :: CT_name_tags = ['TT', 'EE', 'BB', 'TE']
    character(len=name_tag_len), dimension(7), parameter :: lens_pot_name_tags = &
        ['TT', 'EE', 'BB', 'TE', 'PP', 'TP', 'EP']

    real(dl), parameter :: OmegaKFlat = 5e-7_dl ! Value at which to use flat code

    real(dl), parameter :: base_tol = 1.0d-4 ! Base tolerance for perturbation integrations

    character(len=1024) :: highL_unlensed_cl_template = 'HighLExtrapTemplate_lenspotentialCls.dat'
    ! fiducial high-accuracy high-L C_L used for making small cosmology-independent numerical corrections
    ! to lensing and C_L interpolation. Ideally close to models of interest, but dependence is weak.
    integer, parameter :: lmax_extrap_highl = 8000
    ! Above lmax_extrap_highl the template is continued up to lmax_extrap_lensing, as needed for lensed C_l at
    ! output L up to about lmax_extrap_highl (whose lensing power comes from the lensing potential at higher L):
    ! [L(L+1)]^2 C_L^phi/2pi as a power law in L, and the unlensed C_l (negligible compared to the lensing
    ! contribution at these L) decaying exponentially.
    integer, parameter :: lmax_extrap_lensing = 20000
    integer, parameter :: highl_phi_index_dl = 1000, highl_cl_slope_dl = 500
    real(dl), allocatable :: highL_CL_template(:, :)

    ! Gap between the lensed output margin (CP%lens_output_margin) and the
    ! unlensed-spectrum convolution margin: convolution_margin = output_margin - lens_convolution_gap.
    integer, parameter :: lens_convolution_gap = 50

    ! Unlensed scalar C_l are used right up to Max_l (there is no lensing output margin), where they need
    ! accurately integrated k up to k*tau0 = Max_l + unlensed_etak_margin
    real(dl), parameter :: unlensed_etak_margin = 2200._dl

    integer :: global_error_flag = 0

    character(len=1024) :: global_error_message = ''

    integer, parameter :: error_reionization = 1
    integer, parameter :: error_recombination = 2
    integer, parameter :: error_inital_power = 3
    integer, parameter :: error_evolution = 4
    integer, parameter :: error_unsupported_params = 5
    integer, parameter :: error_darkenergy = 6
    integer, parameter :: error_ini = 7
    integer, parameter :: error_nonlinear = 8
    integer, parameter :: error_allocation = 9

    contains

    subroutine GlobalError(message, id)
    use MiscUtils, only: PresentDefault
    character(len=*), intent(in), optional :: message
    integer, intent(in), optional :: id

    if (present(id)) then
        if (id == 0) error stop 'Error id must be non-zero'
    end if
    ! Can be called from several threads at once: keep the first error, with its own message
    !$OMP CRITICAL(camb_global_error)
    if (global_error_flag == 0) then
        global_error_message = PresentDefault('', message)
        global_error_flag = PresentDefault(-1, id)
    end if
    !$OMP END CRITICAL(camb_global_error)

    end subroutine GlobalError

    subroutine CheckLoadedHighLTemplate
    use FileUtils
    use MpiUtils
    integer :: L
    real(dl) :: array(7), cl_slope, phi_index
    type(TTextFile) :: F
    character(len=:), allocatable :: InLine

    if (.not. allocated(highL_CL_template)) then
        allocate(highL_CL_template(1:lmax_extrap_lensing, C_Temp:C_Phi))
        highL_CL_template(1, :) = 0

        do while (F%ReadNextContentLine(highL_unlensed_cl_template, InLine))
            read(InLine, *) L, array
            if (L > lmax_extrap_highl) exit
            highL_CL_template(L, C_Temp:C_E) = array(1:2)
            highL_CL_template(L, C_Cross) = array(4)
            highL_CL_template(L, C_Phi) = array(5)
        end do
        if (L < lmax_extrap_highl) &
            call MpiStop('CheckLoadedHighLTemplate: template file does not go up to lmax_extrap_highl')
        ! Continue above lmax_extrap_highl using the slope in L of log(C_l^TT), and the power-law index of
        ! [L(L+1)]^2 C_L^phi, over the last highl_cl_slope_dl and highl_phi_index_dl multipoles; the C_l always
        ! decay, and the lensing potential falls at least as 1/L (python correlations._lensing_template matches)
        associate(T => highL_CL_template, lt => lmax_extrap_highl)
            cl_slope = -1._dl/highl_cl_slope_dl
            if (T(lt, C_Temp) > 0 .and. T(lt - highl_cl_slope_dl, C_Temp) > 0) &
                cl_slope = min(-1e-4_dl, log(T(lt, C_Temp)/T(lt - highl_cl_slope_dl, C_Temp))/highl_cl_slope_dl)
            phi_index = -2._dl
            if (T(lt, C_Phi) > 0 .and. T(lt - highl_phi_index_dl, C_Phi) > 0) phi_index = min(-1._dl, &
                log(T(lt, C_Phi)/T(lt - highl_phi_index_dl, C_Phi))/log(real(lt, dl)/(lt - highl_phi_index_dl)))
            do L = lt + 1, lmax_extrap_lensing
                T(L, C_Temp:C_Cross) = T(lt, C_Temp:C_Cross)*exp(cl_slope*(L - lt))
                T(L, C_Phi) = T(lt, C_Phi)*(real(L, dl)/lt)**phi_index
            end do
        end associate
    end if

    end subroutine CheckLoadedHighLTemplate

    pure real(dl) function HighLTemplateAt(l, ix)
    ! High-L template at a (non-integer) multipole, using four-point cubic interpolation (linear is about 0.5% out
    ! for EE around l=15) and clamped to the (extended) tabulated range. Exact template values at integer l.
    real(dl), intent(in) :: l
    integer, intent(in) :: ix
    integer :: lo
    real(dl) :: x

    if (l >= lmax_extrap_lensing) then
        HighLTemplateAt = highL_CL_template(lmax_extrap_lensing, ix)
    else
        lo = max(1, int(l))
        x = max(0._dl, l - lo)
        if (lo < 3 .or. lo + 2 > lmax_extrap_lensing) then
            HighLTemplateAt = (1._dl - x)*highL_CL_template(lo, ix) + x*highL_CL_template(lo + 1, ix)
        else
            HighLTemplateAt = (x + 1._dl)*(1._dl - x)*(1._dl - x/2)*highL_CL_template(lo, ix) &
                + x*(x + 1._dl)*(2._dl - x)/2*highL_CL_template(lo + 1, ix) &
                - x*(1._dl - x)*((2._dl - x)*highL_CL_template(lo - 1, ix) &
                + (x + 1._dl)*highL_CL_template(lo + 2, ix))/6
        end if
    end if

    end function HighLTemplateAt

    end module config
