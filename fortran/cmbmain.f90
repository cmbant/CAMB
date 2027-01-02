    !     This this is the main CAMB program module.
    !
    !     Code for Anisotropies in the Microwave Background
    !     by Antony lewis (http://cosmologist.info) and Anthony Challinor
    !     See readme.html for documentation.

    !     Note that though the code is internally parallelised, it is not thread-safe
    !     so you cannot generate more than one model at the same time in different threads.
    !
    !     Based on CMBFAST  by  Uros Seljak and Matias Zaldarriaga, itself based
    !     on Boltzmann code written by Edmund Bertschinger, Chung-Pei Ma and Paul Bode.
    !     Original CMBFAST copyright and disclaimer:
    !
    !     Copyright 1996 by Harvard-Smithsonian Center for Astrophysics and
    !     the Massachusetts Institute of Technology.  All rights reserved.
    !
    !     THIS SOFTWARE IS PROVIDED "AS IS", AND M.I.T. OR C.f.A. MAKE NO
    !     REPRESENTATIONS OR WARRANTIES, EXPRESS OR IMPlIED.
    !     By way of example, but not limitation,
    !     M.I.T. AND C.f.A MAKE NO REPRESENTATIONS OR WARRANTIES OF
    !     MERCHANTABIlITY OR FITNESS FOR ANY PARTICUlAR PURPOSE OR THAT
    !     THE USE OF THE lICENSED SOFTWARE OR DOCUMENTATION WIll NOT INFRINGE
    !     ANY THIRD PARTY PATENTS, COPYRIGHTS, TRADEMARKS OR OTHER RIGHTS.
    !
    !     portions of this software are based on the COSMICS package of
    !     E. Bertschinger.  See the lICENSE file of the COSMICS distribution
    !     for restrictions on the modification and distribution of this software.

    module CAMBmain

    !     This code evolves the linearized perturbation equations of general relativity,
    !     the Boltzmann equations and the fluid equations for perturbations
    !     of a Friedmann-Robertson-Walker universe with a supplied system of gauge-dependent equation
    !     in a modules called GaugeInterface.  The sources for the line of sight integral are
    !     computed at sampled times during the evolution for various of wavenumbers. The sources
    !     are then interpolated to a denser wavenumber sampling for computing the line of
    !     sight integrals of the form Integral d(conformal time) source_k * bessel_k_l.
    !     The bessel functions are interpolated from a pre-computed table, for non-flat models by mapping
    !     the hyperspherical Bessel functions to the flat ones. Both phases ('Evolution' and 'Integration')
    !     can do separate wavenumbers in parallel.

    !     The time variable is conformal  time dtau=dt/a(t) and the spatial dependence is Fourier transformed
    !     with q=sqrt(k**2 + (|m|+1)K), comoving distances are x=r/a(t), with a(t)=1 today.
    !     The units of both length and time are Mpc.

    !    Many elements are part of derived types (to make thread safe or to allow non-sequential code use
    !    CP = CAMB parameters
    !    EV = Time evolution variables
    !    IV = Source integration variables
    !    CT = Cl transfer data
    !    MT = matter transfer data

    use precision
    use results
    use, intrinsic :: iso_fortran_env, only: int64
    use Interpolation, only: cubic_spline_second_derivs
    use GaugeInterface
    use GaugeInterfaceBatch
    use HypersphericalBesselOlver, only: OlverMode, olver_mode, u_olver, &
        OlverMapTable, olver_x_order, olver_w_order
    use SpherBessels
    use MassiveNu
    use InitialPower
    use SourceWindows
    use Recombination, only: TRecfast
    use RangeUtils
    use constants, only: const_fourpi, const_pi
    use DarkEnergyInterface
    use MathUtils
    use RungeKutta75Module, only: TRungeKutta75, rk75_nwork
    implicit none
    private

    logical :: WantLateTime = .false. ! if lensing or redshift windows

    ! Variables for integrating the sources with the bessel functions for each wavenumber
    type IntegrationVars
        integer q_ix
        real(dl) q ! q value we are doing
        ! Contribution to C_l integral from this k
        real(dl), dimension(:, :), allocatable :: Source_q
        ! Interpolated sources for this k
        real(dl), dimension(:), allocatable :: phi_vals, x_vals ! workspace for non-flat integrals
        integer SourceSteps ! number of steps up to where source is zero
    end type IntegrationVars

    real(dl), dimension(:, :), allocatable :: iCl_scalar, iCl_vector, iCl_tensor
    ! Cls at the l values we actually compute,  iCl_xxx(l_index, Cl_type, initial_power_index)

    real(dl), dimension(:, :, :), allocatable :: iCl_Array
    ! Full covariance at each L (alternative more general arrangement to above)

    real(dl), parameter :: qmin0 = 0.1_dl

    ! qmax - CP%Max_eta_k/State%tau0, qmin = qmin0/State%tau0 for flat case
    real(dl) qmin, qmax

    real(dl) max_etak_tensor, max_etak_vector, max_etak_scalar
    ! Will only be calculated if k*tau < max_etak_xx

    integer maximum_l ! Max value of l to compute
    real(dl) :: maximum_qeta = 3000._dl

    integer :: l_smooth_sample = 3000 ! assume transfer functions effectively small for q*DMt0>2*l_smooth_sample

    integer :: max_bessels_l_index = 1000000
    real(dl) :: max_bessels_etak = 1000000*2
    ! largest k at which each redshift-window source (by source index) is integrated without Limber
    real(dl), allocatable :: window_qmax(:)
    ! largest k used for each redshift-window source (by source index) at each sampled L, see SetWindowqmax
    real(dl), allocatable :: window_qmax_l(:, :)
    ! k the time steps over each window are set for: lensing windows use the single-point Limber approximation above it
    real(dl), allocatable :: window_q_resolved(:)
    ! whether each multipole sample is used for the CMB spectra (false for those only added for redshift windows)
    logical, allocatable :: l_sample_cmb(:)

    ! Lowest L to use the Limber approximation for the correlations of the CMB with redshift windows (also times
    ! LimberBoost). In tests this changes them by < 4e-4 of sqrt(C_TT C_WW).
    integer, parameter :: limber_cmb_window_lmin = 103
    ! Largest W''/k^2 relative to the window W for the redshift distortions of number counts to be used in the Limber
    ! approximation (0.02 or less for smooth windows, see SetDensityOnly)
    real(dl), parameter :: limber_max_sharpness = 0.1_dl

    ! Number of consecutive wavenumbers integrated together
    integer, parameter :: q_batch = 32

    type(TTimeSources), pointer :: ThisSources => null()
    type(TTimeSources), allocatable, target :: TempSources

    real(dl), dimension(:, :, :), pointer :: ScaledSrc => null() ! linear source with optional non-linear scaling
    ! Copy indexed (time, source, k), for unit stride in InterpolateSources, and its second derivatives in k. Unless
    ! large, these are kept for the next calculation, so may be larger than needed (allocating new memory each time is
    ! slow, especially with many threads on Windows).
    real(dl), dimension(:, :, :), allocatable :: ScaledSrcT, ddScaledSrcT
    integer(int64), parameter :: max_keep_source_size = 5000000
    ! Range of time steps where each source is non-zero
    integer, dimension(:), allocatable :: source_first, source_last

    ! Non-flat integration using the flat Bessel functions: expansion of the map to them, chi = (tau0 - tau_n)/
    ! curvature_radius at the time steps, and the time integration weights dtau_n*chi/S_K(chi). These are the same for
    ! all k, so made once in TimeSourcesToCl.
    type(OlverMapTable) :: OlverMap
    real(dl), dimension(:), allocatable :: curved_chi, curved_time_weight
    ! Last time step with chi > pi/2 in closed models, zero if none. For these curved_chi is pi - chi, using the symmetry
    ! of the hyperspherical Bessel functions (even or odd about chi = pi/2).
    integer :: curved_n_folded
    ! Factors of (dtau/pi)**2 and (dtau/(pi*D_M))**2 for the radial phase across a time step
    real(dl), dimension(:), allocatable :: curved_step2, curved_angular_step2
    real(dl) :: curved_max_step2
    integer :: curved_late_start
    ! For skipping late times at high k, see GetLateTimeSkip
    real(dl) :: curved_k_radial
    integer :: curved_n_skip

    ! Largest step of q*tau0 to integrate the C_l of the CMB. The integrand has period at least pi/tau0, and the
    ! integral is accurate for any smaller step (aliasing starts at the period), so this is 0.84 of it.
    ! (primordial power oscillating in k faster than cos(6000*k), for k in 1/Mpc, needs IntkAccuracyBoost > 1)
    real(dl), parameter :: max_dk_tau0 = 2.625_dl
    ! Distance in x below the turning point at which j_l(x) is negligible, for each multipole sample
    real(dl), dimension(:), allocatable :: curved_onset_width

    integer n_source_points ! number of CL source wavenumbers (for use when calculated remaining non-CL transfers)

    procedure(state_function), private :: dtauda

    public cmbmain, TimeSourcesToCl, ClTransferToCl, InitVars, GetTauStart, CAMBMain_Free ! InitVars for BAO hack

    contains

    subroutine cmbmain
    !$ use omp_lib, only: omp_set_num_threads
    integer q_ix
    type(EvolutionVars) EV
    type(TTimer) :: Timer
    real(dl) starttime
    type(ClTransferData), pointer :: ThisCT
    logical TransfersWithSources ! transfer-only wavenumbers evolved together with the sources

    TransfersWithSources = .false.

    if (CP%WantCls .and. CP%WantTensors .and. CP%WantScalars) &
        call MpiStop('CMBMAIN cannot generate tensors and scalars') ! Use CAMB_GetResults instead

    if (DebugMsgs .and. FeedbackLevel > 0) call Timer%Start(starttime)

    call InitVars(State) ! Most of single thread time spent here (in InitRECFAST)
    if (global_error_flag /= 0) return
    if (CP%Reion%Reionization .and. State%taurst < 10*State%ThermoData%tauminn) then
        ! The start of recombination is only found if the later optical depth is not too large
        call GlobalError('Reionization starts before recombination is complete', error_reionization)
        return
    end if

    if (DebugMsgs .and. FeedbackLevel > 0) then
        call Timer%WriteTime('Timing for InitVars')
        if (.not. State%flat) call WriteFormat('r = %f, scale = %f', State%curvature_radius, State%scale)
    end if

    if (.not. State%HasScalarTimeSources .and. (.not. State%OnlyTransfer .or. &
        CP%NonLinear == NonLinear_Lens .or. CP%NonLinear == NonLinear_both)) &
        call CP%InitPower%Init(CP)
    if (global_error_flag /= 0) return

    ! Calculation of the CMB and other sources.
    if (CP%WantCls) then
        if (CP%WantScalars) then
            ! Allow keeping time source for scalars, so e.g. different initial power spectra
            ! and non-linear corrections can be applied later
            if (.not. allocated(State%ScalarTimeSources)) allocate(State%ScalarTimeSources)
            ThisSources => State%ScalarTimeSources
        else
            if (.not. allocated(TempSources)) allocate(TempSources)
            ThisSources => TempSources
        end if
        call SetkValuesForSources
    end if

    if (CP%WantTransfer) call InitTransfer

    ! ***note that !$ is the prefix for conditional multi-processor compilation***
    !$ if (ThreadNum /= 0) call OMP_SET_NUM_THREADS(ThreadNum)

    if (CP%WantCls) then
        if (DebugMsgs .and. FeedbackLevel > 0) call WriteFormat('Set %d source k values', &
            ThisSources%Evolve_q%npoints)

        if (CP%WantScalars) then
            ThisCT => State%CLdata%CTransScal
        else if (CP%WantVectors) then
            ThisCT => State%CLdata%CTransVec
        else
            ThisCT => State%CLdata%CTransTens
        end if

        call GetSourceMem
        if (global_error_flag /= 0) return

        ThisCT%NumSources = ThisSources%SourceNum
        call ThisCT%ls%Init(State, CP%Min_l, maximum_l)

        if (CP%WantScalars) then
            call ScalarSources
            TransfersWithSources = CP%WantTransfer
        else
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(EV, q_ix)
            do q_ix = ThisSources%Evolve_q%npoints, 1, -1
                if (global_error_flag == 0) call CalcVectorTensorSources(EV, q_ix)
            end do
            !$OMP END PARALLEL DO
        end if

        if (DebugMsgs .and. FeedbackLevel > 0) call Timer%WriteTime('Timing for source calculation')

    end if ! WantCls

    ! If transfer functions are requested, set remaining k values and output
    if (CP%WantTransfer .and. global_error_flag == 0 .and. .not. TransfersWithSources) then
        call TransferOut
        if (DebugMsgs .and. FeedbackLevel > 0) call Timer%WriteTime('Timing for transfer k values')
    end if

    if (CP%WantTransfer .and. .not. State%OnlyTransfer .and. global_error_flag == 0) &
        call Transfer_Get_sigmas(State, State%MT)

    !     if CMB calculations are requested, calculate the Cl by
    !     integrating the sources over time and over k.

    if (CP%WantCls .and. (.not. CP%WantScalars .or. .not. State%HasScalarTimeSources)) then
        call TimeSourcesToCl(ThisCT)

        if (CP%WantScalars) then
            deallocate(State%ScalarTimeSources)
        else
            deallocate(TempSources)
        end if
        nullify(ThisSources)
    end if
    if (DebugMsgs .and. FeedbackLevel > 0) then
        call Timer%WriteTime('Timing for whole of cmbmain', starttime)
    end if

    end subroutine cmbmain

    subroutine SetModeLimits
    ! Module variables for the l and k*eta ranges of the active parameters

    WantLateTime = CP%WantLateTimeSources()

    if (CP%WantCls) then
        if (CP%WantTensors .and. .not. CP%WantScalars) then
            maximum_l = CP%Max_l_tensor
            maximum_qeta = CP%Max_eta_k_tensor
        else
            maximum_l = CP%Max_l
            maximum_qeta = CP%Max_eta_k
        end if
    else
        ! not used for the C_l, but sets the time sampling: do not depend on an earlier CMB run
        maximum_qeta = 3000._dl
    end if

    end subroutine SetModeLimits

    subroutine SetWavenumberLimits
    ! Module variables for the wavenumber ranges, from SetModeLimits and the background of the active state
    real(dl) initAccuracyBoost

    initAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeStepBoost

    ! Maximum and minimum k-values.
    if (State%flat) then
        qmax = maximum_qeta/State%tau0
        qmin = qmin0/State%tau0/initAccuracyBoost
    else
        qmax = maximum_qeta/State%DMt0
        qmin = qmin0/State%DMt0/initAccuracyBoost
    end if

    max_etak_tensor = initAccuracyBoost*maximum_qeta/10
    ! Without lensing or other late-time sources, k*tau up to about 500 is still needed after recombination
    ! to get the late-time ISW contribution to the large-scale temperature, or higher in very closed models, where
    ! l < k*curvature_radius
    max_etak_scalar = 10000
    if (State%closed) max_etak_scalar = max_etak_scalar*max(1._dl, State%tau0/State%curvature_radius)
    max_etak_scalar = initAccuracyBoost*max(max_etak_scalar, maximum_qeta)/20
    max_etak_vector = initAccuracyBoost*max(1700._dl, maximum_qeta)/20
    if (maximum_qeta < 3500 .and. CP%Accuracy%AccuracyBoost < 2) max_etak_vector = max_etak_vector*1.5

    end subroutine SetWavenumberLimits

    subroutine TimeSourcesToCl(ThisCT)
    !$ use omp_lib, only: omp_get_max_threads
    type(ClTransferData) :: ThisCT
    integer q_ix, nq
    real(dl) :: spline_bessels_etak
    type(TTimer) :: Timer

    if (CP%WantScalars) ThisSources => State%ScalarTimeSources

    ! Also called to get the C_l from saved time sources, when the module variables may be from another calculation
    call SetModeLimits
    call SetWavenumberLimits

    if (DebugMsgs .and. FeedbackLevel > 0) call Timer%Start()

    if (CP%WantScalars .and. WantLateTime &
        .and. (CP%NonLinear == NonLinear_Lens .or. CP%NonLinear == NonLinear_both) .and. global_error_flag == 0) then
        call MakeNonlinearSources
        if (DebugMsgs .and. FeedbackLevel > 0) call Timer%WriteTime('Timing for NonLinear sources')
    else
        ScaledSrc => ThisSources%LinearSrc
    end if

    if (global_error_flag == 0) then
        call InitSourceInterpolation

        max_bessels_l_index = ThisCT%ls%nl
        max_bessels_etak = maximum_qeta

        ! window_qmax is only set by GetLimberTransfers: do not leave that of an earlier scalar calculation
        if (allocated(window_qmax)) deallocate(window_qmax)
        if (allocated(window_qmax_l)) deallocate(window_qmax_l)
        if (allocated(window_q_resolved)) deallocate(window_q_resolved)
        if (CP%WantScalars) call GetLimberTransfers(ThisCT)
        ! The limits on k*tau0 for the CMB are for l < k*DMt0, and closed models with DMt0 << tau0 need larger k
        if (State%closed) max_bessels_etak = max_bessels_etak*max(1._dl, State%tau0/State%DMt0)
        ! Not beyond the largest k sampled: the limits for very narrow windows can be much larger, giving a huge table
        max_bessels_etak = min(max_bessels_etak, max(maximum_qeta, qmax*State%tau0))
        ThisCT%max_index_nonlimber = max_bessels_l_index
        if (allocated(l_sample_cmb)) deallocate(l_sample_cmb)
        allocate(l_sample_cmb(ThisCT%ls%nl), source=.not. allocated(ThisCT%ls%cmb_ix))
        if (allocated(ThisCT%ls%cmb_ix)) l_sample_cmb(ThisCT%ls%cmb_ix) = .true.

        if (.not. State%flat) call SetCurvedIntegration(ThisCT%ls%l(1:max_bessels_l_index))
        if (State%flat .or. UseOlverMap()) then
            spline_bessels_etak = max_bessels_etak
            if (CP%WantScalars) then
                if (ThisSources%SourceNum == 3) then
                    ! Above the CMB range only the lensing potential contributes, via Limber
                    spline_bessels_etak = min(spline_bessels_etak, &
                        CMBIntegralMaxq(ThisCT%ls%l(max_bessels_l_index))*State%tau0 + 1)
                else if (allocated(window_qmax)) then
                    ! Above LensingOnlyWindowsMinq and window_q_resolved, only lensing kernels are active and use Limber
                    spline_bessels_etak = min(spline_bessels_etak, &
                        max(LensingOnlyWindowsMinq(0._dl), maxval(window_q_resolved))*State%tau0 + 1)
                end if
            end if
            if (.not. State%flat) then
                if (.not. State%closed) then
                    spline_bessels_etak = OpenBesselTableMaxEtak(ThisCT%ls%l(max_bessels_l_index), spline_bessels_etak)
                else if (curved_n_folded > 0) then
                    ! In closed models the argument is less than nu*curved_chi
                    spline_bessels_etak = spline_bessels_etak*OlverMap%chi_max*State%curvature_radius/State%tau0 + 10
                end if
            end if
            call InitSpherBessels(ThisCT%ls, CP, max_bessels_l_index, spline_bessels_etak)
            ! Non-flat integration evaluates the table along x at fixed l
            if (.not. State%flat) call MakeBesselHornerByL
        end if

        call SetkValuesForInt(ThisCT)

        if (DebugMsgs .and. FeedbackLevel > 0) call WriteFormat('Set %d integration k values', ThisCT%q%npoints)

        ! Begin k-loop and integrate Sources*Bessels over time
        ! (smaller batches if needed to share the work between many threads)
        nq = q_batch
        !$ nq = max(4, min(nq, ThisCT%q%npoints/(8*omp_get_max_threads())))
        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC)
        do q_ix = 1, ThisCT%q%npoints, nq
            if (State%flat) then
                call FlatSourceTransfers(ThisCT, q_ix, min(nq, ThisCT%q%npoints - q_ix + 1))
            else
                call NonFlatSourceTransfers(ThisCT, q_ix, min(nq, ThisCT%q%npoints - q_ix + 1))
            end if
        end do
        !$OMP END PARALLEL DO

        if (DebugMsgs .and. FeedbackLevel > 0) call Timer%WriteTime('Timing for Integration')
    end if

    ! Always nullify: if ScaledSrc only points at LinearSrc it must not be left dangling, or a later call
    ! whose MakeNonlinearSources returns early on an error (before allocating ScaledSrc) deallocates it again.
    if (associated(ScaledSrc)) then
        if (.not. associated(ScaledSrc, ThisSources%LinearSrc)) deallocate(ScaledSrc)
        nullify(ScaledSrc)
    end if
    ! Do not keep very large arrays, as with many source windows
    if (allocated(ScaledSrcT)) then
        if (size(ScaledSrcT, kind=int64) > max_keep_source_size) deallocate(ScaledSrcT, ddScaledSrcT)
    end if

    ! Final calculations for CMB output unless want the Cl transfer functions only.
    if (.not. State%OnlyTransfer .and. global_error_flag == 0) &
        call ClTransferToCl(State)

    if (DebugMsgs .and. FeedbackLevel > 0) call Timer%WriteTime('Timing for final CL output')

    end subroutine TimeSourcesToCl

    subroutine ClTransferToCl(ActiveState)
    class(CAMBdata) :: ActiveState

    call SetActiveState(ActiveState)
    if (State%CP%WantScalars .and. State%CP%WantCls .and. global_error_flag == 0) then
        allocate(iCl_scalar(State%CLdata%CTransScal%ls%nl, C_Temp:State%Scalar_C_last), source=0._dl)
        if (State%CP%Want_cl_2D_Array) then
            allocate(iCl_Array(State%CLdata%CTransScal%ls%nl, &
                State%CLdata%CTransScal%NumSources, State%CLdata%CTransScal%NumSources))
            iCl_Array = 0
        end if

        call CalcLimberScalCls(State%CLdata%CTransScal)
        call CalcScalCls(State%CLdata%CTransScal)
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'CalcScalCls'
    end if

    if (State%CP%WantVectors .and. global_error_flag == 0) then
        allocate(iCl_vector(State%CLdata%CTransVec%ls%nl, C_Temp:CT_Cross), source=0._dl)
        call CalcVectorTensorCls(State%CLdata%CTransVec, .true., iCl_vector)
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'CalcVecCls'
    end if

    if (CP%WantTensors .and. global_error_flag == 0) then
        allocate(iCl_tensor(State%CLdata%CTransTens%ls%nl, CT_Temp:CT_Cross), source=0._dl)
        call CalcVectorTensorCls(State%CLdata%CTransTens, .false., iCl_tensor)
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'CalcTensCls'
    end if

    if (global_error_flag == 0) then
        call State%CLdata%InitCls(State)
        ! Calculating Cls for every l.
        call InterpolateCls()
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'InterpolateCls'
    end if

    if (CP%WantScalars .and. allocated(iCl_scalar)) deallocate(iCl_scalar)
    if (CP%WantScalars .and. allocated(iCl_Array)) deallocate(iCl_Array)
    if (CP%WantVectors .and. allocated(iCl_vector)) deallocate(iCl_vector)
    if (CP%WantTensors .and. allocated(iCl_tensor)) deallocate(iCl_tensor)

    if (global_error_flag /= 0) return

    if (CP%OutputNormalization >= 2) call State%CLdata%NormalizeClsAtL(CP, CP%OutputNormalization)
    ! Normalize to C_l=1 at l=OutputNormalization

    end subroutine ClTransferToCl

    subroutine CalcLimberScalCls(CTrans)
    type(ClTransferData), target :: CTrans
    type(LimberRec), pointer :: LimbRec, LimbRec2
    integer ell, i, j, n, n1, n2, s_ix, s_ix2
    real(dl) Cl, reall, fac
    real(dl), allocatable :: power(:)

    if (.not. any(CTrans%Limber_l_min /= 0)) return
    !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Cl, ell, reall, fac, i, j, n, n1, n2, s_ix, s_ix2, power), &
    !$OMP PRIVATE(LimbRec, LimbRec2)
    allocate(power(State%TimeSteps%npoints))
    !$OMP DO SCHEDULE(DYNAMIC)
    do ell = 1, CTrans%ls%nl
        reall = real(CTrans%ls%l(ell), dl)
        ! Primordial power at each time step where any source is used: k only depends on the multipole and time
        n1 = State%TimeSteps%npoints
        n2 = 0
        do s_ix = 1, 3 + State%num_redshiftwindows
            if (.not. UsesLimber(s_ix, ell)) cycle
            n1 = min(n1, CTrans%Limber_windows(s_ix, ell)%n1)
            n2 = max(n2, CTrans%Limber_windows(s_ix, ell)%n2)
        end do
        do n = n1, n2
            power(n) = CP%InitPower%ScalarPower((reall + 0.5_dl)/(State%tau0 - State%TimeSteps%points(n)))
        end do
        ! i and j are 0 for the lensing potential, then the windows. i = -2, -1 are T and E, only correlated with windows
        do i = -2, State%num_redshiftwindows
            s_ix = 3 + i
            if (.not. UsesLimber(s_ix, ell)) cycle
            do j = merge(1, i, i < 0), State%num_redshiftwindows
                s_ix2 = 3 + j
                if (.not. UsesLimber(s_ix2, ell)) cycle
                ! Don't use associate to avoid ifort omp bug
                LimbRec => CTrans%Limber_windows(s_ix, ell)
                LimbRec2 => CTrans%Limber_windows(s_ix2, ell)
                Cl = 0
                do n = max(LimbRec%n1, LimbRec2%n1), min(LimbRec%n2, LimbRec2%n2)
                    ! Actually integral over chi; source has sqrt( chi dchi)
                    Cl = Cl + LimbRec%Source(n)*LimbRec2%Source(n)*power(n)
                end do
                if (allocated(LimbRec%DensCorr) .and. allocated(LimbRec2%DensCorr)) then
                    ! Next-order Limber for the density terms, see GetLimberDensityCorrection
                    do n = max(LimbRec%n1, LimbRec2%n1, lbound(LimbRec%Dens, 1), lbound(LimbRec2%Dens, 1)), &
                        min(LimbRec%n2, LimbRec2%n2, ubound(LimbRec%Dens, 1), ubound(LimbRec2%Dens, 1))
                        Cl = Cl - (LimbRec%Dens(n)*LimbRec2%DensCorr(n) + &
                            LimbRec%DensCorr(n)*LimbRec2%Dens(n))*power(n)
                    end do
                end if

                fac = (2*const_pi**2)/const_fourpi/(reall + 0.5_dl)**3 ! fourpi because multiplied by fourpi later
                if (j >= 1) then
                    if (State%Redshift_W(j)%kind == window_lensing) fac = fac/2*reall*(reall + 1)
                end if
                if (i >= 1) then
                    if (State%Redshift_W(i)%kind == window_lensing) fac = fac/2*reall*(reall + 1)
                end if
                Cl = Cl*fac

                if (j == 0 .and. i == 0) iCl_scalar(ell, C_Phi) = Cl
                if (State%CP%Want_cl_2D_Array) then
                    iCl_Array(ell, s_ix, s_ix2) = Cl
                    if (i /= j) iCl_Array(ell, s_ix2, s_ix) = Cl
                end if
            end do
        end do
    end do
    !$OMP END DO
    !$OMP END PARALLEL

    contains

    logical function UsesLimber(s_ix, ell)
    integer, intent(in) :: s_ix, ell

    UsesLimber = CTrans%Limber_l_min(s_ix) /= 0 .and. ell >= CTrans%Limber_l_min(s_ix)

    end function UsesLimber

    end subroutine CalcLimberScalCls

    subroutine GetLimberTransfers(ThisCT)
    type(ClTransferData), target :: ThisCT
    integer ell, ell_needed
    integer i, s_ix, s_ix_lens
    type(TRedWin), pointer :: W
    integer n1, n2, ell_limb
    integer ell_switch(State%num_redshiftwindows)
    integer nd1, nd2, s_dens ! time steps used for next-order Limber and index of the density source, or 0
    logical next_order, low_switch, need_bessels
    real(dl), allocatable :: ddDens(:, :), LCorr(:, :), ddLCorr(:, :)
    logical, allocatable :: density_only(:) ! at each time step, see SetDensityOnly

    call Init_Limber(ThisCT, State)

    if (State%num_redshiftwindows == 0) return
    if (.not. CP%SourceTerms%limber_windows) then
        ! The time steps of narrow windows only resolve a limited range of k also if no window is Limber
        ell_switch = ThisCT%ls%l(ThisCT%ls%nl)
        call SetWindowqmax(ThisCT, ell_switch)
        return
    end if

    ! (custom sources never use Limber)
    need_bessels = CP%Want_CMB .or. CP%CustomSources%num_custom_sources > 0
    if (ThisCT%ls%l(ThisCT%ls%nl) > 5000 .and. .not. need_bessels) then
        max_bessels_l_index = ThisCT%ls%IndexOf(5000)
    else
        max_bessels_l_index = ThisCT%ls%nl
    end if

    if (need_bessels) then
        max_bessels_etak = max(min(ThisCT%ls%l(ThisCT%ls%nl), 3000)*2.5_dl*CP%Accuracy%AccuracyBoost, &
            CMBIntegralMaxq(ThisCT%ls%l(ThisCT%ls%nl))*State%tau0 + 1)
    else
        max_bessels_etak = 5000
    end if

    do i = 0, State%num_redshiftwindows
        s_ix = 3 + i

        next_order = .false.
        low_switch = .false.
        s_dens = 0
        if (i == 0) then
            ell_limb = CP%SourceTerms%limber_phi_lmin
        else
            W => State%Redshift_W(i)
            if (W%limber_dens_index > 0) s_dens = ThisSources%SourceNum + W%limber_dens_index
            next_order = s_dens > 0 .and. Win_NextOrderLimber(W, CP)
            if (next_order) next_order = DensitySmoothForLimber(W, s_ix, s_dens, nd1, nd2, low_switch)
            ell_limb = Win_Limber_ell(W, CP, ThisCT%ls%l(ThisCT%ls%nl), low_switch)
        end if

        ell_needed = ThisCT%ls%l(ThisCT%ls%nl)
        do ell = 1, ThisCT%ls%nl
            if (ThisCT%ls%l(ell) >= ell_limb) then
                ThisCT%Limber_l_min(s_ix) = ell
                ell_needed = ThisCT%ls%l(ell)
                max_bessels_l_index = max(max_bessels_l_index, ThisCT%Limber_l_min(s_ix) - 1)
                if (FeedbackLevel > 1 .or. DebugMsgs) &
                    call WriteFormat('Limber switch %d: %d', i, ell_needed)
                exit
            end if
        end do

        if (i == 0) then
            if (CP%Want_CMB_lensing) &
                max_bessels_etak = max(max_bessels_etak, min(CP%Max_eta_k, &
                ell_needed*25._dl*CP%Accuracy%AccuracyBoost))
        else
            ell_switch(i) = ell_needed
        end if

        if (ThisCT%Limber_l_min(s_ix) /= 0) then
            s_ix_lens = 0
            if (i == 0) then
                n1 = State%TimeSteps%IndexOf(State%tau_maxvis)
                n2 = State%TimeSteps%npoints - 1
            else
                n1 = State%TimeSteps%IndexOf(W%tau_start)
                n2 = State%TimeSteps%npoints - 1
                if (W%kind /= window_lensing .and. W%mag_index == 0) n2 = min(n2, State%TimeSteps%IndexOf(W%tau_end))
                if (W%mag_index > 0) s_ix_lens = 3 + W%mag_index + State%num_redshiftwindows
            end if
            if (next_order) then
                allocate(LCorr(ThisSources%Evolve_q%npoints, nd1:nd2))
                allocate(ddLCorr, ddDens, mold=LCorr)
                call GetLimberDensityCorrection(s_dens, nd1, nd2, ddDens, LCorr, ddLCorr)
            else if (s_dens > 0) then
                call SetDensityOnly(W, s_dens, n1, n2, ell_needed)
            end if

            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC)
            do ell = ThisCT%Limber_l_min(s_ix), ThisCT%ls%nl
                call SetLimberSource(ell, n1, n2, s_ix, s_ix_lens, s_dens)
            end do
            !$OMP END PARALLEL DO
            if (allocated(LCorr)) deallocate(LCorr, ddLCorr)
            if (allocated(density_only)) deallocate(density_only)
            if (allocated(ddDens)) deallocate(ddDens)
        else
            max_bessels_l_index = ThisCT%ls%nl
        end if
    end do

    if (CP%CustomSources%num_custom_sources == 0) then
        ! (not for windows overlapping recombination, where the CMB sources are not smooth)
        if (all(State%Redshift_W(1:State%num_redshiftwindows)%tau_start > State%taurend)) call SetLimberCMB
    end if
    call SetWindowqmax(ThisCT, ell_switch)

    contains

    subroutine SetDensityOnly(W, s_dens, n1, n2, l_min)
    ! The redshift distortion and velocity terms of number counts have time derivatives of the window, from integrating
    ! by parts: W''/k^2 relative to the W of the density term. In the Limber approximation they only make sense if
    ! small, as for smooth windows. Where the window is not smooth (e.g. a W(z) table that ends before W falls to zero)
    ! they are only limited by the time step, and squaring them would give large spurious power. The real contribution
    ! is small, so set density_only at time steps where they are large at the lowest multipole l_min using Limber.
    type(TRedWin), intent(in) :: W
    integer, intent(in) :: s_dens, n1, n2, l_min
    integer n, nq
    real(dl) wing2_peak

    nq = ThisSources%Evolve_q%npoints
    allocate(density_only(n1:n2))
    ! (relative to the peak, as W can be zero next to an edge)
    wing2_peak = maxval(W%wing2(n1:n2))
    density_only = abs(W%ddwing2(n1:n2)) > limber_max_sharpness*wing2_peak* &
        ((l_min + 0.5_dl)/(State%tau0 - State%TimeSteps%points(n1:n2)))**2
    if (.not. any(density_only)) return
    allocate(ddDens(nq, n1:n2))
    do n = n1, n2
        if (density_only(n)) &
            call cubic_spline_second_derivs(ThisSources%Evolve_q%points, ScaledSrc(:, s_dens, n), nq, ddDens(:, n))
    end do

    end subroutine SetDensityOnly

    subroutine SetLimberSource(ell, n1, n2, s_ix, s_ix_lens, s_ix_dens)
    ! Set the source s_ix, plus any magnification source s_ix_lens, at k = (l + 1/2)/chi for each time step n1 to n2.
    ! If s_ix_dens > 0 it is the density part of s_ix, for next-order Limber or used alone (see SetDensityOnly).
    integer, intent(in) :: ell, n1, n2, s_ix, s_ix_lens, s_ix_dens
    type(LimberRec), pointer :: rec
    integer n, klo, khi
    logical dens
    real(dl) k, chi, ho, a0, b0, a03, b03, reall, weight, density

    rec => ThisCT%Limber_windows(s_ix, ell)
    rec%n1 = n1
    rec%n2 = n2
    reall = ThisCT%ls%l(ell)
    allocate(rec%Source(n1:n2), source=0._dl)
    if (allocated(LCorr)) allocate(rec%Dens(nd1:nd2), rec%DensCorr(nd1:nd2), source=0._dl)
    do n = n1, n2
        chi = State%tau0 - State%TimeSteps%points(n)
        k = (reall + 0.5_dl)/chi
        if (k >= qmax) exit
        klo = ThisSources%Evolve_q%IndexOf(k)
        khi = klo + 1
        ho = ThisSources%Evolve_q%points(khi) - ThisSources%Evolve_q%points(klo)
        a0 = (ThisSources%Evolve_q%points(khi) - k)/ho
        b0 = (k - ThisSources%Evolve_q%points(klo))/ho
        a03 = (a0**3 - a0)*ho**2/6
        b03 = (b0**3 - b0)*ho**2/6
        weight = sqrt(chi*State%TimeSteps%dpoints(n))

        rec%Source(n) = weight*(a0*ScaledSrc(klo, s_ix, n) + b0*ScaledSrc(khi, s_ix, n) + &
            a03*ddScaledSrcT(n, s_ix, klo) + b03*ddScaledSrcT(n, s_ix, khi))
        dens = .false.
        if (allocated(LCorr)) dens = n <= nd2
        if (allocated(density_only)) dens = density_only(n)
        if (dens) then
            density = weight*(a0*ScaledSrc(klo, s_ix_dens, n) + b0*ScaledSrc(khi, s_ix_dens, n) + &
                a03*ddDens(klo, n) + b03*ddDens(khi, n))
            if (allocated(LCorr)) then
                rec%Dens(n) = density
                rec%DensCorr(n) = sqrt(State%TimeSteps%dpoints(n))*chi/(reall + 0.5_dl)**2* &
                    (a0*LCorr(klo, n) + b0*LCorr(khi, n) + a03*ddLCorr(klo, n) + b03*ddLCorr(khi, n))
            else
                rec%Source(n) = density
            end if
        end if
        if (s_ix_lens > 0) rec%Source(n) = rec%Source(n) + reall*(reall + 1)*weight* &
            (a0*ScaledSrc(klo, s_ix_lens, n) + b0*ScaledSrc(khi, s_ix_lens, n) + &
            a03*ddScaledSrcT(n, s_ix_lens, klo) + b03*ddScaledSrcT(n, s_ix_lens, khi))
    end do

    end subroutine SetLimberSource

    subroutine SetLimberCMB
    ! Late-time CMB temperature and polarization sources for the Limber approximation of their correlations with windows
    integer ell, s_ix, n1

    do ell = 1, ThisCT%ls%nl
        if (ThisCT%ls%l(ell) >= limber_cmb_window_lmin*CP%Accuracy%AccuracyBoost*CP%Accuracy%LimberBoost) exit
    end do
    if (ell > ThisCT%ls%nl) return
    ThisCT%Limber_l_min(1:2) = ell
    n1 = State%TimeSteps%IndexOf(State%ThermoData%tau_start_redshiftwindows)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(s_ix)
    do ell = ThisCT%Limber_l_min(1), ThisCT%ls%nl
        do s_ix = 1, 2
            call SetLimberSource(ell, n1, State%TimeSteps%npoints - 1, s_ix, 0, 0)
        end do
    end do
    !$OMP END PARALLEL DO

    end subroutine SetLimberCMB

    end subroutine GetLimberTransfers

    subroutine SetWindowqmax(ThisCT, ell_switch)
    ! Set the ranges of k to which the window sources are integrated, for windows with Limber switches at ell_switch
    type(ClTransferData), intent(in) :: ThisCT
    integer, intent(in) :: ell_switch(State%num_redshiftwindows)
    real(dl) q_lens, q_cmb
    integer i, ell, l, l_window, l_max_switch, nl

    ! Lensing windows and magnification all use the largest of their WindowKmaxForL, and at least the range of the
    ! other windows: a cross-spectrum needs the full range of both below the higher of the two switches.
    allocate(window_q_resolved(State%num_redshiftwindows))
    q_lens = 0
    do i = 1, State%num_redshiftwindows
        associate(W => State%Redshift_W(i))
            window_q_resolved(i) = WindowKmaxResolved(W, ell_switch(i))
            if (W%kind == window_lensing .or. W%kind == window_counts .and. CP%SourceTerms%counts_lensing) &
                q_lens = max(q_lens, WindowKmaxForL(W, CP, ell_switch(i)))
        end associate
    end do
    q_lens = max(q_lens, maxval(window_q_resolved))

    ! Each number counts or 21cm window uses the k range needed at each multipole (also above its Limber switch, for
    ! cross-spectra with windows with higher switches): using the larger range of other windows would add spurious
    ! power, as the time steps over the window only resolve the k needed up to its own switch.
    ! (the same multipoles as Delta_p_l_k, see Init_ClTransfer)
    nl = min(max_bessels_l_index, ThisCT%ls%nl)
    l_max_switch = maxval(ell_switch)
    allocate(window_qmax_l(4:ThisSources%NonCustomSourceNum, nl), source=q_lens)
    ! Windows are needed at all multipoles for correlations with the CMB or custom sources if not using Limber
    q_cmb = 0
    if ((CP%Want_CMB .or. CP%CustomSources%num_custom_sources > 0) .and. ThisCT%Limber_l_min(1) == 0) &
        q_cmb = min(ThisCT%ls%l(ThisCT%ls%nl), 3000)*2.5_dl*CP%Accuracy%AccuracyBoost/State%tau0
    do i = 1, State%num_redshiftwindows
        if (State%Redshift_W(i)%kind == window_lensing) cycle
        do ell = 1, nl
            l = ThisCT%ls%l(ell)
            l_window = min(l, l_max_switch)
            ! A window reaching the observer can get power from high k even at low l
            if (State%Redshift_W(i)%tau_end >= State%tau0) l_window = max(l_window, ell_switch(i))
            window_qmax_l(3 + i, ell) = max(WindowKmaxResolved(State%Redshift_W(i), l_window), &
                min(q_cmb, WindowKmaxResolved(State%Redshift_W(i), max(l, ell_switch(i)))))
        end do
    end do
    ! Above its own switch a window is only used in cross-spectra. No partner still below its
    ! switch needs k beyond q_lens (or q_cmb for CMB and custom sources).
    window_qmax_l = min(window_qmax_l, max(q_lens, q_cmb), CP%Max_eta_k/State%tau0)
    allocate(window_qmax(4:ThisSources%SourceNum), source=huge(1._dl))
    window_qmax(4:ThisSources%NonCustomSourceNum) = maxval(window_qmax_l, dim=2)
    max_bessels_etak = max(max_bessels_etak, maxval(window_qmax_l)*State%tau0)

    end subroutine SetWindowqmax

    real(dl) function WindowKmaxResolved(W, ell) result(qmax_window)
    ! k for which the time steps over a window (at most sigma_tau/8) are known to be fine enough with Limber from ell:
    ! what they were set for (WindowKmaxForSteps), or for counts, which can have sharper features than a Gaussian,
    ! 8/sigma_tau
    type(TRedWin), intent(in) :: W
    integer, intent(in) :: ell

    qmax_window = WindowKmaxForSteps(W, CP, ell)
    if (W%kind == window_counts) qmax_window = max(qmax_window, 8*CP%Accuracy%AccuracyBoost/W%sigma_tau)

    end function WindowKmaxResolved

    logical function DensitySmoothForLimber(W, s_ix, s_dens, n1, n2, low_switch) result(smooth)
    ! The next-order Limber correction needs third derivatives of the density source: not used if the window (or its
    ! bias) has kinks or features sharp compared to sigma_tau on the time steps. Q = sigma_tau^3 max|S'''|/max|S| is
    ! about 1.4 for a Gaussian window. n1 and n2 are the range of time steps of the window.
    ! low_switch is whether to use the lower Limber switch of next order: not if the other terms of the source s_ix,
    ! which have no next-order correction, are significant there (redshift distortions at low bias).
    type(TRedWin), intent(in) :: W
    integer, intent(in) :: s_ix, s_dens
    integer, intent(out) :: n1, n2
    logical, intent(out) :: low_switch
    real(dl), allocatable :: S(:), d2S(:)
    real(dl) Q
    integer n, iq

    n1 = State%TimeSteps%IndexOf(W%tau_start)
    n2 = min(State%TimeSteps%npoints - 1, State%TimeSteps%IndexOf(W%tau_end) + 1)
    smooth = .false.
    low_switch = .false.
    if (n2 - n1 < 4) return
    associate(tau => State%TimeSteps%points, k => ThisSources%Evolve_q)
        iq = k%IndexOf(min(limber_next_order_switch/W%sigma_tau, k%points(k%npoints)))
        allocate(S(n1:n2), d2S(n1:n2))
        S = ScaledSrc(iq, s_dens, n1:n2)
        call cubic_spline_second_derivs(tau(n1:n2), S, n2 - n1 + 1, d2S)
        Q = 0
        do n = n1 + 1, n2 - 2 ! without the end intervals, affected by the spline boundary conditions
            Q = max(Q, abs(d2S(n + 1) - d2S(n))/(tau(n + 1) - tau(n)))
        end do
    end associate
    Q = Q*W%sigma_tau**3/max(maxval(abs(S)), tiny(1._dl))
    smooth = Q < limber_next_order_max_sharpness
    low_switch = smooth .and. maxval(abs(ScaledSrc(iq, s_ix, n1:n2) - S)) < limber_next_order_max_other*maxval(abs(S))
    if (FeedbackLevel > 1 .or. DebugMsgs) call WriteFormat('Window sharpness for next-order Limber: %f', Q)

    end function DensitySmoothForLimber

    subroutine GetLimberDensityCorrection(s_dens, nd1, nd2, ddDens, LCorr, ddLCorr)
    ! Next-order Limber (LoVerde & Afshordi 2008, arXiv:0809.5112): for a source S(k, chi) and nu = l + 1/2,
    ! int dchi S j_l(k chi) = sqrt(pi/(2 nu)) chi^(1/2)/k [g - L[g]/nu^2 + O(nu^-4)] at chi = nu/k, with
    ! g = chi^(-1/2) S and L[g] = (chi^2 g'' + chi^3 g'''/3)/2 = (chi^3 g'')'/6 (derivatives in chi at fixed k).
    ! Here LCorr = L[g] for the density source s_dens at the evolved k (splined in conformal time: chi = tau0 - tau),
    ! with ddLCorr and ddDens the second derivatives in k of it and of the density source, for interpolation.
    ! For narrow windows g''' is large, and the correction to C_l is only small because the leading parts of
    ! S_A L[g_B] + S_B L[g_A] cancel when integrated over chi. So it must only be used for pairs of windows that both
    ! have it, and only for the product of the density terms (not e.g. redshift distortions times L of the density).
    ! With smooth kernels (lensing, magnification) the correction is O(1/nu^2) and neglected.
    ! This is only for flat models (chi = nu/k and j_l), as are source windows in general.
    integer, intent(in) :: s_dens, nd1, nd2
    real(dl), intent(out) :: ddDens(:, nd1:), LCorr(:, nd1:), ddLCorr(:, nd1:)
    real(dl) g(nd1:nd2), d2g(nd1:nd2), h(nd1:nd2), dh(nd1:nd2), chi(nd1:nd2)
    integer iq, n, nq

    nq = ThisSources%Evolve_q%npoints
    chi = State%tau0 - State%TimeSteps%points(nd1:nd2)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(iq, g, d2g, h, dh)
    do iq = 1, nq
        g = ScaledSrc(iq, s_dens, nd1:nd2)/sqrt(chi)
        call cubic_spline_second_derivs(State%TimeSteps%points(nd1:nd2), g, nd2 - nd1 + 1, d2g)
        h = chi**3*d2g
        call cubic_spline_derivatives(State%TimeSteps%points(nd1:nd2), h, nd2 - nd1 + 1, d2g, dh)
        ! d/dchi = -d/dtau
        LCorr(iq, :) = -dh/6
    end do
    !$OMP END PARALLEL DO
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do n = nd1, nd2
        call cubic_spline_second_derivs(ThisSources%Evolve_q%points, LCorr(:, n), nq, ddLCorr(:, n))
        call cubic_spline_second_derivs(ThisSources%Evolve_q%points, ScaledSrc(:, s_dens, n), nq, ddDens(:, n))
    end do
    !$OMP END PARALLEL DO

    end subroutine GetLimberDensityCorrection

    subroutine InitTransfer
    integer nu, lastnu, ntodo, nq, q_ix, first_i, nlow, nclosed
    integer, parameter :: nu_closed_all = 20
    real(dl) q_closed
    real(dl) dlog_min, dlog_lowk1, dlog_lowk, d_osc, dlog_osc, dlog_highk, boost
    real(dl) amin, q_switch_lowk, q_switch_lowk1, q_switch_osc, q_switch_highk
    real(dl), dimension(:), allocatable :: q_transfer
    type(MatterTransferData), pointer :: MT

    MT => State%MT
    if (CP%Transfer%kmax < 1e-4_dl) then
        call GlobalError('Transfer kmax must be at least 1e-4 /Mpc', error_unsupported_params)
        return
    end if
    if (CP%Transfer%k_per_logint == 0) then
        ! Optimized spacing
        ! Large log spacing on superhorizon scales
        ! Linear spacing for horizon scales and first few baryon oscillations
        ! Log spacing for last few oscillations
        ! large log spacing for small scales

        boost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TransferkBoost
        if (CP%Transfer%high_precision) boost = boost*1.5

        ! cap at kmax: InitVars starts the thermal history at GetTauStart(1.05*kmax) when no C_l are wanted
        q_switch_lowk1 = min(CP%Transfer%kmax, 0.7/State%taurst)
        dlog_lowk1 = 2*boost

        q_switch_lowk = min(CP%Transfer%kmax, 8/State%taurst)
        dlog_lowk = 8*boost*2.5

        q_switch_osc = min(CP%Transfer%kmax, 30/State%taurst)
        d_osc = 200*boost*1.8

        dlog_osc = 17*boost
        q_switch_highk = min(CP%Transfer%kmax, 90/State%taurst)

        ! Then up to kmax
        dlog_highk = 3*boost

        amin = 5e-5_dl

        ! Also sample the largest scales used for the CMB, below amin. The spectra are very smooth there in flat
        ! adiabatic models, where one point per log interval is enough; they are not smooth near the curvature scale,
        ! or for isocurvature modes (where the power has a minimum)
        dlog_min = dlog_lowk1
        if (State%flat .and. CP%Scalar_initial_condition == initial_adiabatic) dlog_min = max(1._dl, dlog_lowk1/3)
        nlow = 0
        nclosed = 0
        if (State%closed) then
            ! only integer nu = q*curvature_radius >= 3 exist: use all the lowest ones (repeats are removed below)
            nclosed = max(0, int(min(real(nu_closed_all, dl), CP%Transfer%kmax*State%curvature_radius)) - 2)
            nlow = nclosed
            ! in nearly flat models, also sample between the highest of these and amin
            q_closed = (nclosed + 2)/State%curvature_radius
            if (nclosed > 0 .and. q_closed < amin) nlow = nclosed + max(0, ceiling(log(amin/q_closed)*dlog_min) - 1)
        else if (qmin < amin) then
            nlow = ceiling(log(amin/qmin)*dlog_min)
        end if

        ! The segments below each add at most one point more than their share of the log range
        nq = int(log(max(CP%Transfer%kmax, amin)/amin)*d_osc) + 6 + nlow
        allocate(q_transfer(nq))

        do q_ix = 1, nlow
            if (q_ix <= nclosed) then
                q_transfer(q_ix) = (q_ix + 2)/State%curvature_radius
            else if (State%closed) then
                q_transfer(q_ix) = q_closed*(amin/q_closed)**(real(q_ix - nclosed, dl)/(nlow - nclosed + 1))
            else
                q_transfer(q_ix) = amin*(qmin/amin)**(real(nlow - q_ix + 1, dl)/nlow)
            end if
        end do

        nq = int((log(q_switch_lowk1/amin))*dlog_lowk1) + 1
        do q_ix = 1, nq
            q_transfer(nlow + q_ix) = amin*exp((q_ix - 1)/dlog_lowk1)
        end do
        MT%num_q_trans = nlow + nq

        nq = int(log(q_switch_lowk/q_transfer(MT%num_q_trans))*dlog_lowk) + 1
        do q_ix = 1, nq
            q_transfer(MT%num_q_trans + q_ix) = q_transfer(MT%num_q_trans)*exp(q_ix/dlog_lowk)
        end do
        MT%num_q_trans = MT%num_q_trans + nq

        if (q_switch_osc > q_transfer(MT%num_q_trans)) then
            nq = int((q_switch_osc - q_transfer(MT%num_q_trans))*d_osc) + 1
            do q_ix = 1, nq
                q_transfer(MT%num_q_trans + q_ix) = q_transfer(MT%num_q_trans) + q_ix/d_osc
            end do
            MT%num_q_trans = MT%num_q_trans + nq
        end if

        if (CP%Transfer%kmax > q_transfer(MT%num_q_trans)) then
            nq = int(log(q_switch_highk/q_transfer(MT%num_q_trans))*dlog_osc) + 1
            do q_ix = 1, nq
                q_transfer(MT%num_q_trans + q_ix) = q_transfer(MT%num_q_trans)*exp(q_ix/dlog_osc)
            end do
            MT%num_q_trans = MT%num_q_trans + nq
        end if

        if (CP%Transfer%kmax > q_transfer(MT%num_q_trans)) then
            nq = int(log(CP%Transfer%kmax/q_transfer(MT%num_q_trans))*dlog_highk) + 1
            dlog_highk = nq/log(CP%Transfer%kmax*1.05/q_transfer(MT%num_q_trans)) ! Don't go more than 5% past kmax
            do q_ix = 1, nq
                q_transfer(MT%num_q_trans + q_ix) = q_transfer(MT%num_q_trans)*exp(q_ix/dlog_highk)
            end do
            MT%num_q_trans = MT%num_q_trans + nq
        end if
        ! With the large steps of low accuracy boosts the last point can be well above kmax, where it would start before
        ! the thermal history (no effect on the last osc step at the default accuracy, exp(1/17) = 1.06)
        q_transfer(MT%num_q_trans) = min(q_transfer(MT%num_q_trans), CP%Transfer%kmax*1.08_dl)

    else
        ! Fixed spacing
        MT%num_q_trans = int((log(CP%Transfer%kmax) - log(qmin))*CP%Transfer%k_per_logint) + 1
        allocate(q_transfer(MT%num_q_trans))
        do q_ix = 1, MT%num_q_trans
            q_transfer(q_ix) = qmin*exp(real(q_ix, dl)/CP%Transfer%k_per_logint)
        end do
    end if

    if (State%closed) then
        lastnu = 0
        ntodo = 0
        do q_ix = 1, MT%num_q_trans
            nu = nint(State%curvature_radius*q_transfer(q_ix))
            if (.not. ((nu < 3) .or. (nu <= lastnu))) then
                ntodo = ntodo + 1
                q_transfer(ntodo) = nu/State%curvature_radius
                lastnu = nu
            end if
        end do
        MT%num_q_trans = ntodo
    end if
    if (.not. CP%WantCls .and. MT%num_q_trans < 2) then
        ! e.g. kmax below the lowest closed-universe mode, or below 0.1/tau0 with fixed k_per_logint spacing
        call GlobalError('Transfer kmax too small to sample the matter transfer functions', &
            error_unsupported_params)
        deallocate(q_transfer)
        MT%num_q_trans = 0
        return
    end if

    if (CP%WantCls) then
        ! Source wavenumbers, followed by any larger ones (with a margin for the integer nu of closed models)
        n_source_points = ThisSources%Evolve_q%npoints
        ntodo = MT%num_q_trans
        first_i = count(q_transfer(:ntodo) <= ThisSources%Evolve_q%Highest + 1d-4) + 1
        MT%num_q_trans = n_source_points + ntodo - first_i + 1
        call Transfer_Allocate(MT, State)
        MT%q_trans = [ThisSources%Evolve_q%points(:n_source_points), q_transfer(first_i:ntodo)]
    else
        n_source_points = 0
        call Transfer_Allocate(MT, State)
        MT%q_trans = q_transfer(1:MT%num_q_trans)
    end if

    deallocate(q_transfer)

    end subroutine InitTransfer

    function GetTauStart(q)
    real(dl), intent(in) :: q
    real(dl) taustart, GetTauStart

    !     Begin when wave is far outside horizon.
    !     Conformal time (in Mpc) in the radiation era, for photons plus 3 species
    !     of relativistic neutrinos.
    if (State%flat) then
        taustart = 0.001_dl/q
    else
        taustart = 0.001_dl/sqrt(q**2 - State%curv)
    end if

    ! Make sure to start early in the radiation era.
    taustart = min(taustart, 0.1_dl)

    ! Start when massive neutrinos are strongly relativistic.
    if (CP%Num_Nu_massive > 0 .and. any(State%nu_masses(1:CP%Nu_mass_eigenstates) /= 0)) then
        taustart = min(taustart, 1.d-3/maxval(State%nu_masses(1:CP%Nu_mass_eigenstates))/State%adotrad)
    end if

    ! Start before any very early transfer function output
    if (CP%WantTransfer .and. allocated(State%transfer_times)) then
        if (State%num_transfer_redshifts > 0) taustart = min(taustart, 0.9_dl*State%transfer_times(1))
    end if

    GetTauStart = taustart

    end function GetTauStart

    subroutine CalcVectorTensorSources(EV, q_ix)
    ! Vector or tensor sources of one mode (for scalars see ScalarSources)
    type(EvolutionVars) EV
    integer, intent(in) :: q_ix
    real(dl) tau, tol, tauend, max_etak
    integer j, ind, nvar
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: wt(:, :), y(:)

    call SetModeEV(EV, ThisSources%Evolve_q%points(q_ix), q_ix, .false.)
    call GetNumEqns(EV)
    if (global_error_flag /= 0) return
    tau = GetTauStart(EV%q)
    nvar = merge(EV%nvarv, EV%nvart, CP%WantVectors)
    max_etak = merge(max_etak_vector, max_etak_tensor, CP%WantVectors)
    allocate(wt(nvar, rk75_nwork), y(nvar))
    if (CP%WantVectors) then
        call initialv(EV, y, tau)
    else
        call initialt(EV, y, tau)
    end if

    ind = 1
    tol = base_tol/10/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)

    ! Begin timestep loop.
    do j = 2, State%TimeSteps%npoints
        tauend = State%TimeSteps%points(j)
        if (EV%q*tauend > max_etak) exit ! sources are initialized to zero
        associate(src => ThisSources%LinearSrc(q_ix, :, j))
            if (CP%WantVectors) then
                call GaugeInterface_EvolveVec(EV, tau, y, tauend, tol, ind, rk, wt)
                if (global_error_flag /= 0) return
                call outputv(EV, y, nvar, tau, src(CT_Temp), src(CT_E), src(CT_B))
            else
                call GaugeInterface_EvolveTens(EV, tau, y, tauend, tol, ind, rk, wt)
                if (global_error_flag /= 0) return
                call outputt(EV, y, nvar, tau, src(CT_Temp), src(CT_E), src(CT_B))
            end if
        end associate
    end do

    end subroutine CalcVectorTensorSources

    subroutine GetSourceMem
    integer :: err, nlimb, i

    nlimb = 0
    if (CP%WantScalars) then
        if (WantLateTime) then
            ThisSources%SourceNum = 3
            State%Scalar_C_last = C_PhiE
            ThisSources%NonCustomSourceNum = ThisSources%SourceNum + State%num_redshiftwindows + &
                State%num_extra_redshiftwindows
            ThisSources%SourceNum = ThisSources%NonCustomSourceNum + CP%CustomSources%num_custom_sources
            ! density-only sources for next-order Limber are stored after these (not integrated over l)
            nlimb = State%num_limber_dens_sources
        else
            ThisSources%SourceNum = 2
            ThisSources%NonCustomSourceNum = ThisSources%SourceNum
            State%Scalar_C_last = C_Cross
        end if
    else
        ThisSources%SourceNum = 3
        ThisSources%NonCustomSourceNum = ThisSources%SourceNum
    end if

    if (allocated(ThisSources%LinearSrc)) &
        deallocate(ThisSources%LinearSrc)
    allocate(ThisSources%LinearSrc(ThisSources%Evolve_q%npoints, &
        ThisSources%SourceNum + nlimb, State%TimeSteps%npoints), stat=err)
    if (err /= 0) then
        call GlobalError('Sources requires too much memory to allocate', error_unsupported_params)
        return
    end if
    ! (the first use of the memory is slow, but only faster in parallel if the array is large)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(size(ThisSources%LinearSrc) > 2000000)
    do i = 1, State%TimeSteps%npoints
        ThisSources%LinearSrc(:, :, i) = 0
    end do
    !$OMP END PARALLEL DO

    end subroutine GetSourceMem

    ! initial variables, number of steps, etc.
    subroutine InitVars(ActiveState)
    type(CAMBdata) :: ActiveState
    real(dl) taumin, maxq, initAccuracyBoost, rec_qeta
    integer itf
    logical coarse_rec

    call SetActiveState(ActiveState)

    initAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeStepBoost

    call SetModeLimits
    call SetWavenumberLimits
    !     Timesteps during recombination (tentative, the actual
    !     timestep is the minimum between this value and taurst/40,
    !     where taurst is the time when recombination starts - see Thermo_Init

    coarse_rec = CP%WantCls .and. CP%WantScalars .and. WantLateTime .and. CP%CustomSources%num_custom_sources == 0
    if (coarse_rec) then
        ! Max_eta_k is much larger than needed for the CMB temperature and polarization in order to get CMB lensing
        ! (or redshift window spectra) accurately. The lensing sources are smooth in time, and redshift
        ! windows have their own time steps, so the time sampling of recombination only depends on the range
        ! needed for the CMB (with windows, changing CMB C_l by up to 1e-4). The step is at most 4 Mpc (if flat).
        rec_qeta = min(maximum_qeta, max(16000._dl, State%tau0, 3.5_dl*maximum_l))
    else if (CP%CustomSources%num_custom_sources > 0 .and. State%num_redshiftwindows > 0) then
        ! Custom sources may vary faster, but do not need the very large range for lensing by nearby windows
        rec_qeta = min(maximum_qeta, max(100000._dl, 40._dl*maximum_l))
    else
        rec_qeta = maximum_qeta
    end if

    if (State%flat) then
        State%dtaurec = 4/(rec_qeta/State%tau0)/initAccuracyBoost
    else
        State%dtaurec = 4/(rec_qeta/State%DMt0)/initAccuracyBoost
    end if

    if (CP%WantCls) then
        maxq = qmax
    else
        maxq = CP%Transfer%kmax
    end if
    if (CP%WantTransfer .and. CP%Transfer%k_per_logint == 0) then
        maxq = max(maxq, CP%Transfer%kmax*1.05)
    else if (CP%WantTransfer .and. CP%Transfer%k_per_logint /= 0) then
        maxq = max(maxq, CP%Transfer%kmax*exp(1._dl/CP%Transfer%k_per_logint))
    end if

    ! Calculating the times for the outputs of the transfer functions (needed by GetTauStart)
    if (CP%WantTransfer .or. .not. allocated(State%transfer_times)) then
        if (allocated(State%transfer_times)) deallocate(State%transfer_times)
        ! allocate even if no transfer to prevent debugging access errors
        allocate(State%transfer_times(0:State%num_transfer_redshifts + 1), source=huge(1._dl))
        if (CP%WantTransfer) &
            call State%TimeOfzArr(State%transfer_times(1:), State%transfer_redshifts, State%num_transfer_redshifts)
    end if

    taumin = GetTauStart(maxq)

    !     Initialize baryon temperature and ionization fractions vs. time.
    !     This subroutine also fixes the timesteps where the sources are
    !     saved in order to do the integration. So TimeSteps is set here.
    ! These routines in ThermoData (modules.f90)
    call State%ThermoData%Init(State, taumin)
    if (global_error_flag /= 0) return

    if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'ThermoData.Init'

    ! Do any array initialization for propagation equations
    call GaugeInterface_Init

    if (FeedbackLevel > 0) &
        write(*, '("tau_recomb/Mpc       = ",f7.2,"  tau_now/Mpc = ",f8.1)') State%tau_maxvis, State%tau0

    do itf = 1, State%num_redshiftwindows
        associate(win => State%Redshift_W(itf))
            if (FeedbackLevel > 0) &
                write(*, '("z = ", f7.2,"  tau = ",f8.1,"  chi = ",f8.1, " tau_min =",f7.1, " tau_max =",f7.1)') &
                win%Redshift, win%tau, win%chi0, win%tau_start, win%tau_end
        end associate
    end do

    end subroutine InitVars

    subroutine SetkValuesForSources
    implicit none
    real(dl) dlnk0, dkn1, dkn2, q_switch, q_cmb, dksmooth
    real(dl) qmax_log
    real(dl) SourceAccuracyBoost, transferLogDensity
    logical highPrecisionTransferSources
    !     set k values for which the sources for the anisotropy and
    !     polarization will be calculated. For low values of k we
    !     use a logarithmic spacing. closed case dealt with by SetClosedkValuesFromArr

    SourceAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%SourcekAccuracyBoost
    highPrecisionTransferSources = CP%Want_CMB .and. CP%WantScalars .and. CP%WantTransfer .and. &
        CP%Transfer%high_precision
    if (CP%WantScalars .and. CP%Reion%Reionization .and. CP%Accuracy%AccuratePolarization) then
        dlnk0 = 2._dl/10/SourceAccuracyBoost
        ! Need this to get accurate low l polarization
    else
        dlnk0 = 5._dl/10/SourceAccuracyBoost
        if (State%closed) dlnk0 = dlnk0/2
    end if

    if (CP%Accuracy%AccurateReionization) dlnk0 = dlnk0/2
    ! Low-l reionization polarization benefits from a modest cap on the low-k logarithmic source grid.
    if (CP%Want_CMB .and. CP%WantScalars .and. CP%Reion%Reionization .and. &
        CP%Accuracy%AccuratePolarization .and. CP%Accuracy%AccurateReionization) dlnk0 = min(dlnk0, 0.075_dl)
    if (highPrecisionTransferSources) then
        ! High-precision transfer output reuses this CMB source q grid up to q_cmb.
        ! Use 20/log interval for automatic transfer sampling, or the requested denser transfer grid.
        transferLogDensity = max(20._dl, real(CP%Transfer%k_per_logint, dl))
        dlnk0 = min(dlnk0, 1._dl/transferLogDensity)
    end if

    dkn1 = 0.6_dl/State%taurst/SourceAccuracyBoost
    dkn2 = 0.9_dl/State%taurst/SourceAccuracyBoost

    if (CP%WantTensors .or. CP%WantVectors) then
        dkn1 = dkn1*0.8_dl
        dlnk0 = dlnk0/2 ! *0.3_dl
        dkn2 = dkn2*0.85_dl
    end if

    q_switch = 2*6.3/State%taurst
    ! If the low-k logarithmic grid reaches the horizon-entry switch, skip the intermediate linear interval.
    qmax_log = min(dkn1/dlnk0, q_switch, qmax)
    ! Want linear spacing for wavenumbers which come inside horizon
    ! Could use sound horizon, but for tensors that is not relevant

    q_cmb = 2*l_smooth_sample/State%DMt0*SourceAccuracyBoost ! assume everything is smooth at l > l_smooth_sample
    ! (unlensed spectra are less smooth, and calculated only up to the output lmax)
    if (CP%Want_CMB .and. maximum_l > merge(5000, 4000, CP%DoLensing) .and. CP%Accuracy%AccuratePolarization) &
        q_cmb = q_cmb*1.4
    q_cmb = max(q_switch*2, q_cmb)
    ! prevent EE going wild in tail
    dksmooth = q_cmb/2/(SourceAccuracyBoost)**2
    if (CP%Want_CMB) dksmooth = dksmooth/6

    associate(Evolve_q => ThisSources%Evolve_q)
        call Evolve_q%Init()
        call Evolve_q%Add_delta(qmin, qmax_log, dlnk0, IsLog=.true.)
        if (qmax > qmax_log .and. q_switch > qmax_log) &
            call Evolve_q%Add_delta(qmax_log, min(qmax, q_switch), dkn1)
        if (qmax > q_switch) then
            call Evolve_q%Add_delta(q_switch, min(q_cmb, qmax), dkn2)
            if (qmax > q_cmb) then
                dksmooth = log(1 + dksmooth/q_cmb)
                call Evolve_q%Add_delta(q_cmb, qmax, dksmooth, IsLog=.true.)
            end if
        end if

        call Evolve_q%GetArray(.false.)

        if (State%closed) call SetClosedkValuesFromArr(Evolve_q)
    end associate

    end subroutine SetkValuesForSources

    subroutine SetClosedkValuesFromArr(R)
    ! In closed models nu = 3, 4, 5..., so use the nearest integers
    type(TRanges), intent(inout) :: R
    integer i, nu, lastnu, nmax

    lastnu = max(3, nint(R%points(1)*State%curvature_radius))
    nmax = 1
    R%points(1) = lastnu/State%curvature_radius
    do i = 2, R%npoints
        nu = nint(R%points(i)*State%curvature_radius)
        if (nu > lastnu) then
            nmax = nmax + 1
            lastnu = nu
            R%points(nmax) = nu/State%curvature_radius
        end if
    end do
    R%Lowest = R%points(1)
    R%Highest = R%points(nmax)
    R%npoints = nmax

    end subroutine SetClosedkValuesFromArr

    subroutine TransferOut
    ! Output transfer functions for k larger than used for C_l computation
    integer, allocatable :: batch_first(:), batch_n(:)
    integer nbatch, ib
    real(dl) total_cost

    if (DebugMsgs .and. FeedbackLevel > 0) &
        call WriteFormat('Transfer k values: %d', State%MT%num_q_trans - n_source_points)

    total_cost = 0
    call GetBatches(State%MT%q_trans(n_source_points + 1:State%MT%num_q_trans), .true., total_cost, &
        batch_first, batch_n, nbatch)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(ib)
    do ib = 1, nbatch
        if (global_error_flag == 0) call GetTransfer(n_source_points + batch_first(ib), batch_n(ib))
    end do
    !$OMP END PARALLEL DO

    end subroutine TransferOut

    subroutine SetModeEV(EV, q, q_ix, TransferOnly)
    type(EvolutionVars) EV
    real(dl), intent(in) :: q
    integer, intent(in) :: q_ix
    logical, intent(in) :: TransferOnly

    EV%TransferOnly = TransferOnly
    EV%EarlyOutput = CP%CustomSources%num_custom_sources > 0
    if (CP%WantTransfer) EV%EarlyOutput = EV%EarlyOutput .or. State%transfer_times(1) < State%taurend
    EV%q = q
    EV%q2 = EV%q**2
    EV%q_ix = q_ix
    EV%ThermoData => State%ThermoData

    end subroutine SetModeEV

    subroutine GetBatches(q, TransferOnly, total_cost, batch_first, batch_n, nbatch)
    ! Divide the modes with wavenumbers q into batches for batched evolution, batch_first and batch_n giving the
    ! first index and number of modes of each batch. The estimated work is added to total_cost, that of the
    ! modes to be evolved in the same parallel loop
    real(dl), intent(in) :: q(:)
    logical, intent(in) :: TransferOnly
    real(dl), intent(inout) :: total_cost
    integer, allocatable, intent(out) :: batch_first(:), batch_n(:)
    integer, intent(out) :: nbatch
    integer keys(batch_key_size, size(q)), i
    real(dl) costs(size(q))
    type(EvolutionVars) EV

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(EV, i)
    do i = 1, size(q)
        call SetModeEV(EV, q(i), i, TransferOnly)
        call ScalarBatchKey(EV, GetTauStart(q(i)), keys(:, i), costs(i))
    end do
    !$OMP END PARALLEL DO
    total_cost = total_cost + sum(costs)
    allocate(batch_first(size(q)), batch_n(size(q)))
    call MakeScalarBatches(keys, costs, total_cost, q, batch_first, batch_n, nbatch)

    end subroutine GetBatches

    subroutine SetupBatch(B, q, q_first, nmodes, TransferOnly, taustart)
    ! Set up the modes q(q_first:q_first+nmodes-1) in B, with lanes beyond nmodes repeating the last
    type(TEvolutionBatch) B
    real(dl), intent(in) :: q(:)
    integer, intent(in) :: q_first, nmodes
    logical, intent(in) :: TransferOnly
    real(dl), intent(out) :: taustart
    integer m, q_ix

    B%nmodes = nmodes
    taustart = huge(1._dl)
    do m = 1, batch_width
        q_ix = q_first + min(m, nmodes) - 1
        call SetModeEV(B%lane(m), q(q_ix), q_ix, TransferOnly)
        call GetNumEqns(B%lane(m))
        ! start all modes at the time required by the largest k
        taustart = min(taustart, GetTauStart(B%lane(m)%q))
    end do

    end subroutine SetupBatch

    subroutine ScalarSources
    ! Evolve the scalar source wavenumbers, batching modes that can be evolved together (see equations_batch.f90).
    ! Any transfer-only wavenumbers (above the source k range) are evolved first in the same loop, so that
    ! they overlap with the sources rather than running on their own afterwards.
    integer, allocatable :: batch_first(:), batch_n(:), tbatch_first(:), tbatch_n(:)
    integer nbatch, ntbatch, ib
    real(dl) total_cost

    total_cost = 0
    call GetBatches(ThisSources%Evolve_q%points(1:ThisSources%Evolve_q%npoints), .false., total_cost, &
        batch_first, batch_n, nbatch)
    ntbatch = 0
    if (CP%WantTransfer) call GetBatches(State%MT%q_trans(n_source_points + 1:State%MT%num_q_trans), .true., &
        total_cost, tbatch_first, tbatch_n, ntbatch)
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(ib)
    do ib = 1, ntbatch + nbatch
        if (global_error_flag /= 0) cycle
        if (ib <= ntbatch) then
            call GetTransfer(n_source_points + tbatch_first(ib), tbatch_n(ib))
        else
            call CalcScalarSources(batch_first(ib - ntbatch), batch_n(ib - ntbatch))
        end if
    end do
    !$OMP END PARALLEL DO

    end subroutine ScalarSources

    subroutine CalcScalarSources(q_first, nmodes)
    ! Evolve the scalar modes with source wavenumbers q_first:q_first+nmodes-1 together, storing their sources and
    ! any transfer functions
    integer, intent(in) :: q_first, nmodes
    type(TEvolutionBatch), allocatable :: B
    real(dl) tau, tol1, tauend, taustart
    integer j, ind, itf, m
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: w(:, :), y(:)
    real(dl) sources(batch_width, size(ThisSources%LinearSrc, 2))
    logical skip(batch_width)

    allocate(B)
    call SetupBatch(B, ThisSources%Evolve_q%points, q_first, nmodes, .false., taustart)
    allocate(w(batch_width*B%lane(1)%nvar, rk75_nwork), y(batch_width*B%lane(1)%nvar))
    w = 0
    y = 0
    call InitialBatch(B, y, taustart)
    if (global_error_flag /= 0) return

    tau = taustart
    ind = 1
    B%lane(:)%tau_dense_limit = State%TimeSteps%points(State%TimeSteps%npoints)

    itf = 1
    tol1 = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)

    if (CP%WantTransfer) then
        if (CP%Transfer%high_precision) tol1 = tol1/HighPrecisionTolFactor(B%lane(1)%q)
        do while (itf <= State%num_transfer_redshifts .and. State%TimeSteps%points(2) > State%transfer_times(itf))
            ! Just in case someone wants to get the transfer outputs well before recombination
            call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(itf), tol1, ind, rk, w)
            if (global_error_flag /= 0) return
            call OutTransfBatch(B, y, tau, State%MT%TransferData, itf)
            itf = itf + 1
        end do
    end if

    do j = 2, State%TimeSteps%npoints
        tauend = State%TimeSteps%points(j)
        do m = 1, batch_width
            skip(m) = .not. DebugEvolution .and. (B%lane(m)%q*tauend > max_etak_scalar .and. tauend > State%taurend) &
                .and. .not. WantLateTime .and. (.not. CP%WantTransfer &
                .or. tau > State%transfer_times(State%num_transfer_redshifts))
        end do
        if (all(skip)) then
            do m = 1, B%nmodes
                ThisSources%LinearSrc(B%lane(m)%q_ix, :, j) = 0
            end do
        else
            ! Integrate over time, calculate end point derivs and calc output
            ! (modes with skip set are evolved with the others, but get zero sources as when evolved alone)
            call GaugeInterface_EvolveScalBatch(B, tau, y, tauend, tol1, ind, rk, w)
            if (global_error_flag /= 0) return

            call OutputBatch(B, y, j, tau, sources, CP%CustomSources%num_custom_sources)
            do m = 1, B%nmodes
                if (skip(m)) then
                    ThisSources%LinearSrc(B%lane(m)%q_ix, :, j) = 0
                else
                    ThisSources%LinearSrc(B%lane(m)%q_ix, :, j) = sources(m, :)
                end if
            end do

            ! Calculation of transfer functions.
            if (CP%WantTransfer .and. itf <= State%num_transfer_redshifts) then
                do
                    if (j < State%TimeSteps%npoints) then
                        if (tauend < State%transfer_times(itf) .and. State%TimeSteps%points(j + 1) &
                            > State%transfer_times(itf)) then
                            call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(itf), tol1, ind, &
                                rk, w)
                            if (global_error_flag /= 0) return
                        end if
                    end if
                    ! output transfer functions for these k-values.
                    if (abs(tau - State%transfer_times(itf)) < 1.e-5_dl .or. j == State%TimeSteps%npoints) then
                        call OutTransfBatch(B, y, tau, State%MT%TransferData, itf)
                        itf = itf + 1
                        if (j < State%TimeSteps%npoints) then
                            if (itf <= State%num_transfer_redshifts .and. &
                                State%TimeSteps%points(j + 1) > State%transfer_times(itf)) cycle
                        else
                            if (abs(tau - State%transfer_times(itf - 1)) > 5.e-5_dl .and. print_fortran_warnings) then
                                write(*, *) 'WARNING: mismatch in integrated times (CAMB: CalcScalarSources)'
                            end if
                        end if
                    end if
                    exit
                end do
            end if
        end if
    end do ! time step loop

    end subroutine CalcScalarSources

    pure real(dl) function HighPrecisionTolFactor(q) result(factor)
    ! Reduction of the integration tolerance for transfer functions with Transfer%high_precision. Large scales need
    ! more, as there the baryon-CDM relative velocity is a tiny difference of the velocities. (small_step_max_q
    ! also separates batches of modes, see ScalarBatchKey)
    real(dl), intent(in) :: q

    factor = merge(10._dl, 1._dl, q < small_step_max_q)

    end function HighPrecisionTolFactor

    subroutine GetTransfer(q_first, nmodes)
    ! Evolve the transfer-only modes with wavenumbers q_first:q_first+nmodes-1 together
    integer, intent(in) :: q_first, nmodes
    type(TEvolutionBatch), allocatable :: B
    type(TRungeKutta75) :: rk
    real(dl), allocatable :: w(:, :), y(:)
    real(dl) tau, atol
    integer ind, i

    allocate(B)
    call SetupBatch(B, State%MT%q_trans, q_first, nmodes, .true., tau)
    allocate(w(batch_width*B%lane(1)%nvar, rk75_nwork), y(batch_width*B%lane(1)%nvar))
    w = 0
    atol = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
    if (CP%Transfer%high_precision) atol = atol/HighPrecisionTolFactor(B%lane(1)%q)

    ind = 1
    B%lane(:)%tau_dense_limit = State%transfer_times(State%num_transfer_redshifts)
    call InitialBatch(B, y, tau)
    if (global_error_flag /= 0) return

    do i = 1, State%num_transfer_redshifts
        call GaugeInterface_EvolveScalBatch(B, tau, y, State%transfer_times(i), atol, ind, rk, w)
        if (global_error_flag /= 0) return
        call OutTransfBatch(B, y, tau, State%MT%TransferData, i)
    end do

    end subroutine GetTransfer

    subroutine MakeNonlinearSources
    ! Scale lensing and any other source terms by non-linear scaling at each redshift and wavenumber
    use NonLinear
    integer i, ik, first_step, iz_21cm
    real (dl) tau
    real(dl) scaling(State%num_transfer_redshifts), ddScaling(State%num_transfer_redshifts)
    real(dl) ho, a0, b0, ascale
    integer tf_lo, tf_hi
    logical valid

    if (.not. allocated(State%MT%TransferData)) then
        call GlobalError('Non-linear sources need the matter transfer functions', error_unsupported_params)
        return
    end if
    ! Recalculate rather than use any cached ratios, since the transfer functions have just changed
    if (allocated(State%CAMB_PK)) deallocate(State%CAMB_PK)
    call Transfer_CacheNonLinRatios(State)
    if (global_error_flag /= 0) return

    ! 21cm windows are scaled at the (single) window redshift; matter power outputs can be at other redshifts
    if (CP%Do21cm) iz_21cm = minloc(abs(State%transfer_redshifts - State%Redshift_W(1)%Redshift), dim=1)

    ! Non-linear models can give NaN outside their valid range (e.g. SPkNonLinear). This is allowed for the matter
    ! power spectrum, but would make the lensed or source window C_l NaN. Only check values that are used below.
    do ik = 1, ThisSources%Evolve_q%npoints
        if (CP%Do21cm) then
            valid = abs(State%CAMB_PK%nonlin_ratio(ik, iz_21cm)) <= huge(1._dl)
        else if (ThisSources%Evolve_q%points(ik)/(CP%H0/100) > CP%NonLinearModel%Min_kh_nonlinear) then
            valid = all(abs(State%CAMB_PK%nonlin_ratio(ik, 1:State%num_transfer_redshifts)) <= huge(1._dl))
        else
            valid = .true.
        end if
        if (.not. valid) then
            call GlobalError('Non-linear model gives NaN at k and z used for CMB lensing or source windows ' // &
                '(parameters may be outside its valid range)', error_nonlinear)
            return
        end if
    end do

    first_step = 1
    do while (State%TimeSteps%points(first_step) < State%transfer_times(1))
        first_step = first_step + 1
    end do
    if (State%HasScalarTimeSources) then
        ! The linear sources are kept, to use again
        allocate(ScaledSrc, mold=ThisSources%LinearSrc)
        !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), IF(size(ScaledSrc) > 2000000)
        do i = 1, State%TimeSteps%npoints
            ScaledSrc(:, :, i) = ThisSources%LinearSrc(:, :, i)
        end do
        !$OMP END PARALLEL DO
    else
        ScaledSrc => ThisSources%LinearSrc
    end if

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), &
    !$OMP PRIVATE(i, scaling, ddScaling, tf_lo, tf_hi, tau, ho, a0, b0, ascale)
    do ik = 1, ThisSources%Evolve_q%npoints
        if (CP%Do21cm) then
            ScaledSrc(ik, 4:, :) = ScaledSrc(ik, 4:, :)*State%CAMB_PK%nonlin_ratio(ik, iz_21cm)
        else if (ThisSources%Evolve_q%points(ik)/(CP%H0/100) > CP%NonLinearModel%Min_kh_nonlinear) then
            ! Interpolate non-linear scaling in conformal time
            ! Do not use an associate for scaling. It does not work.
            scaling = State%CAMB_PK%nonlin_ratio(ik, 1:State%num_transfer_redshifts)
            if (all(abs(scaling - 1) < 5e-4)) cycle
            call cubic_spline_second_derivs(State%transfer_times(1:State%num_transfer_redshifts), scaling, &
                State%num_transfer_redshifts, ddScaling)

            tf_lo = 1
            tf_hi = tf_lo + 1

            do i = first_step, State%TimeSteps%npoints - 1
                tau = State%TimeSteps%points(i)

                do while (tau > State%transfer_times(tf_hi))
                    tf_lo = tf_lo + 1
                    tf_hi = tf_hi + 1
                end do

                ho = State%transfer_times(tf_hi) - State%transfer_times(tf_lo)
                a0 = (State%transfer_times(tf_hi) - tau)/ho
                b0 = 1 - a0

                ascale = a0*scaling(tf_lo) + b0*scaling(tf_hi) + &
                    ((a0**3 - a0)*ddScaling(tf_lo) &
                    + (b0**3 - b0)*ddScaling(tf_hi))*ho**2/6

                ScaledSrc(ik, 3:, i) = ScaledSrc(ik, 3:, i)*ascale
            end do
        end if
    end do
    !$OMP END PARALLEL DO

    end subroutine MakeNonlinearSources

    subroutine InitSourceInterpolation
    ! Get the second derivatives of the sources needed to interpolate them to other k-values.
    ! With points separated by h, interpolating splines are on average low by S''''*h^4/720. The C_l are integrals over
    ! many points, so most of their error is removed by adding this to S (with S'''' from differences of S'').
    ! Closed models only use integer q*curvature_radius, for which the average is smaller by 1 - 1/h**4 in these units.
    use MathUtils, only: cubic_spline_second_derivs_rows
    integer, parameter :: time_block = 64
    integer i, i1, i2, j, k, nq, nsrc, ntime, new_shape(3), grown_shape(3)
    real(dl) hm, hp, fac, wm, wp

    nq = ThisSources%Evolve_q%npoints
    nsrc = ThisSources%SourceNum
    ntime = State%TimeSteps%npoints

    ! (some margin, as the sampling changes slightly with parameters)
    new_shape = [ntime + ntime/8, nsrc, nq + nq/8]
    if (allocated(ScaledSrcT)) then
        if (any(shape(ScaledSrcT) < [ntime, nsrc, nq])) then
            ! Scalars need more times and tensors more wavenumbers: if not too large, fit both to avoid reallocating
            ! for each of them in every calculation
            grown_shape = max(new_shape, shape(ScaledSrcT))
            if (product(int(grown_shape, int64)) <= max_keep_source_size) new_shape = grown_shape
            deallocate(ScaledSrcT, ddScaledSrcT)
        end if
    end if
    if (.not. allocated(ScaledSrcT)) allocate(ScaledSrcT(new_shape(1), new_shape(2), new_shape(3)), &
        ddScaledSrcT(new_shape(1), new_shape(2), new_shape(3)))

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), COLLAPSE(2), PRIVATE(i, i1, i2, j, k, hm, hp, fac, wm, wp)
    do j = 1, nsrc
        do i1 = 1, ntime, time_block
            i2 = min(i1 + time_block - 1, ntime)
            do k = 1, nq
                do i = i1, i2
                    ScaledSrcT(i, j, k) = ScaledSrc(k, j, i)
                end do
            end do
            call cubic_spline_second_derivs_rows(ThisSources%Evolve_q%points, nq, &
                size(ScaledSrcT, 1)*size(ScaledSrcT, 2), i2 - i1 + 1, &
                ScaledSrcT(i1, j, 1), ddScaledSrcT(i1, j, 1))
            do k = 2, nq - 1
                hm = ThisSources%Evolve_q%points(k) - ThisSources%Evolve_q%points(k - 1)
                hp = ThisSources%Evolve_q%points(k + 1) - ThisSources%Evolve_q%points(k)
                fac = hm**4 + hp**4
                if (State%closed) fac = fac - 2/State%curvature_radius**4
                fac = fac/(720*(hm + hp))
                wm = fac/hm
                wp = fac/hp
                do i = i1, i2
                    ScaledSrcT(i, j, k) = ScaledSrcT(i, j, k) + &
                        wm*ddScaledSrcT(i, j, k - 1) - (wm + wp)*ddScaledSrcT(i, j, k) + wp*ddScaledSrcT(i, j, k + 1)
                end do
            end do
        end do
    end do
    !$OMP END PARALLEL DO

    source_first = [(1, j=1, nsrc)]
    source_last = [(ntime, j=1, nsrc)]
    do j = 4, nsrc
        do while (source_first(j) < ntime .and. all(ScaledSrc(1:nq, j, source_first(j)) == 0))
            source_first(j) = source_first(j) + 1
        end do
        do while (source_last(j) > source_first(j) .and. all(ScaledSrc(1:nq, j, source_last(j)) == 0))
            source_last(j) = source_last(j) - 1
        end do
    end do

    end subroutine InitSourceInterpolation

    subroutine SetkValuesForInt(ThisCT)
    type(ClTransferData) :: ThisCT
    integer no
    real(dl) dk, dk0, dlnk1, dk2, max_k_dk, k_max_log, k_max_0, k_ramp
    integer lognum
    real(dl) qmax_int, IntSampleBoost, LowQIntBoost, LowQCurvBoost, q_lens_only
    real(dl) chi_max, dk_lens, q_win, min_dist
    integer w_ix

    qmax_int = min(qmax, max_bessels_etak/State%tau0)

    ! (much longer steps are aliased, see below)
    IntSampleBoost = max(0.9_dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%IntkAccuracyBoost)

    ! Fixing the # of k for the integration.

    call ThisCT%q%Init()

    ! Accurate-reionization polarization needs denser CMB integration sampling at low q (reionization bump
    ! is at low l), as do tensors at low l. Only the log block (lognum) and the first linear block step (dk0)
    ! are scaled here. In closed models every integer nu is needed at low nu (see SetClosedGrid).
    LowQIntBoost = IntSampleBoost
    if (CP%Want_CMB .and. (CP%WantScalars .or. CP%WantTensors) .and. (State%closed .or. &
        CP%Accuracy%AccuratePolarization .and. CP%Accuracy%AccurateReionization)) then
        LowQIntBoost = LowQIntBoost*1.8_dl
        if (State%closed) then
            LowQCurvBoost = min(1._dl, abs(State%curv_flat_DM_ratio - 1._dl)/0.01_dl)
            LowQIntBoost = LowQIntBoost*(1._dl + 0.4_dl*LowQCurvBoost)
        end if
    end if
    ! Split up into logarithmically spaced intervals from qmin up to k=lognum*dk0
    ! then no-lognum*dk0 linearly spaced at dk0 up to no*dk0
    ! then log spaced until the step is dk, then at dk up to max_k_dk
    ! then log spaced up to qmax_int (or dk2 and dk_lens with redshift windows)
    lognum = nint(10*LowQIntBoost)
    dlnk1 = 1._dl/lognum
    no = nint(400*IntSampleBoost)
    ! Transfer functions oscillate in k with period 2*pi/tau0 (tau0 > DMt0 if closed)
    dk0 = 1.8_dl/max(State%tau0, State%DMt0)/LowQIntBoost
    dk = max_dk_tau0/State%tau0/IntSampleBoost

    k_max_log = lognum*dk0
    k_max_0 = no*dk0

    q_win = huge(1._dl)
    if (State%num_redshiftwindows > 0) then
        ! Windows need a much finer step than 0.04 at high k. The C_l integrand of a narrow window at
        ! distance chi0 oscillates in k with period pi/chi0 (j_l(k chi0)^2), and is aliased to a constant
        ! when the step is a multiple of the period. Use the same fraction of the shortest period as
        ! for the CMB, up to twice dk. Above q_win there are only smooth lensing and damped CMB sources.
        dk_lens = 2*dk
        chi_max = 0
        if (CP%CustomSources%num_custom_sources > 0) chi_max = State%tau0
        ! The most distant peak of a multi-peaked window need not be the tallest.
        do w_ix = 1, State%num_redshiftwindows
            if (State%Redshift_W(w_ix)%kind /= window_lensing) &
                chi_max = max(chi_max, State%tau0 - State%Redshift_W(w_ix)%tau_start)
        end do
        dk2 = min(dk_lens, dk*State%tau0/max(chi_max, 1._dl))
        ! The correlation of the CMB with a window has period 2*pi/(tau0 + chi)
        if (CP%Want_CMB) dk2 = min(dk2, dk*2*State%tau0/(State%tau0 + chi_max))
        if (allocated(window_qmax) .and. CP%CustomSources%num_custom_sources == 0) then
            q_win = 0
            do w_ix = 1, State%num_redshiftwindows
                if (State%Redshift_W(w_ix)%kind /= window_lensing) &
                    q_win = max(q_win, window_qmax(3 + w_ix))
            end do
        end if
    end if

    call ThisCT%q%Add_delta(qmin, k_max_log, dlnk1, IsLog=.true.)
    call ThisCT%q%Add_delta(k_max_log, min(qmax_int, k_max_0), dk0)
    if (qmax_int > k_max_0) then
        ! Increase the step smoothly from dk0 to dk: a sudden change gives errors of ~6e-4 in C_l at l ~ k_max_0*tau0
        k_ramp = k_max_0*max(1._dl, dk/dk0)
        if (k_ramp > k_max_0) call ThisCT%q%Add_delta(k_max_0, min(qmax_int, k_ramp), dk0/k_max_0, IsLog=.true.)
        k_max_0 = k_ramp
    end if

    max_k_dk = qmax_int
    if (qmax_int > k_max_0) then
        min_dist = min(State%tau0, State%DMt0) ! multipole l is from q > l/min_dist
        max_k_dk = max(3000, 2*maximum_l)/min_dist
        ! At high l the CMB sources are damped well before k = 2*l/tau0
        if (State%num_redshiftwindows == 0 .and. CP%CustomSources%num_custom_sources == 0) &
            max_k_dk = min(max_k_dk, max(3000._dl, maximum_l + unlensed_etak_margin)/min_dist)
        if (CP%WantScalars .and. .not. CP%DoLensing) &
            max_k_dk = max(max_k_dk, (maximum_l + unlensed_etak_margin)/min_dist)
        ! Integrals for primordial bispectra are not damped by the power spectrum
        if (State%resolve_all_transfer_k) max_k_dk = max(max_k_dk, &
            max(850, maximum_l)*3*1.2_dl*CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost/State%tau0)

        call ThisCT%q%Add_delta(k_max_0, min(qmax_int, max_k_dk), dk)
        if (qmax_int > max_k_dk .and. State%num_redshiftwindows == 0) then
            ! High k are needed for the lensing potential (and accurate lensed BB), which is smooth in log(k)
            call ThisCT%q%Add_delta(max_k_dk, qmax_int, 0.015_dl/IntSampleBoost, IsLog=.true.)
        else if (qmax_int > max_k_dk) then
            ! Above q_lens_only (the k of the CMB and of number count windows) only lensing windows and
            ! magnification are integrated (to WindowKmaxForL, for L below their Limber switch). Their
            ! broad kernels give transfer functions smooth in log(k), as for the CMB lensing potential.
            q_lens_only = min(qmax_int, LensingOnlyWindowsMinq(max_k_dk))
            if (dk2 == dk_lens) q_win = q_lens_only
            q_win = max(max_k_dk, min(q_win, q_lens_only))
            if (q_win > max_k_dk) call ThisCT%q%Add_delta(max_k_dk, q_win, dk2)
            if (q_lens_only > q_win) call ThisCT%q%Add_delta(q_win, q_lens_only, dk_lens)
            if (qmax_int > q_lens_only) &
                call ThisCT%q%Add_delta(q_lens_only, qmax_int, 0.01_dl/IntSampleBoost, IsLog=.true.)
        end if
    end if

    if (State%closed) then
        call ThisCT%q%GetArray(.false.)
        call SetClosedGrid(ThisCT%q, dlnk1, dk0, no*dk0, dk, min(qmax_int, max_k_dk))
        ! half end at top for consistency with flat if tail not converged
        call ThisCT%q%Getdpoints(half_ends=.true.)
        if (nint(ThisCT%q%points(1)*State%curvature_radius) == 3) &
            ThisCT%q%dpoints(1) = 1/State%curvature_radius
    else
        call ThisCT%q%GetArray(.true.)
    end if
    call Init_ClTransfer(ThisCT)
    if (CP%WantScalars .and. State%num_redshiftwindows > 0 .and. CP%SourceTerms%limber_windows) &
        allocate(ThisCT%Delta_lens_cmb(size(ThisCT%Delta_p_l_k, 2), ThisCT%q%npoints), source=0._dl)
    call CorrectIntegrationWeights(ThisCT%q)

    end subroutine SetkValuesForInt

    subroutine SetClosedGrid(R, dlnk, dk0, k_ramp, dk, q_max)
    ! Replace the points R up to q_max for closed models, where C_l is a sum over integer nu = q*(curvature radius),
    ! nu >= 3. All of these are used where other models have smaller steps than that. The larger steps then increase
    ! smoothly as in other models, and need not be integers: transfer functions oscillate as cos(nu*chi) with
    ! chi < pi/2, so the sum is the same as the integral over nu.
    type(TRanges), intent(inout) :: R
    real(dl), intent(in) :: dlnk, dk0, k_ramp, dk, q_max
    real(dl), parameter :: max_chi = 1.35_dl ! only use integers in more closed models, with sources near chi = pi/2
    real(dl), allocatable :: q(:), tail(:)
    real(dl) :: q_last, step, radius
    integer :: n

    radius = State%curvature_radius
    tail = pack(R%points(:R%npoints), R%points(:R%npoints) > q_max + 0.5_dl/radius)
    allocate(q(int(q_max*radius) + 1))
    n = 0
    q_last = 2/radius
    do
        step = 1/radius
        if (State%tau0 < max_chi*radius) &
            step = max(step, min(dlnk*q_last, dk0*max(1._dl, q_last/k_ramp), dk))
        q_last = q_last + step
        if (q_last > q_max) exit
        n = n + 1
        q(n) = q_last
    end do
    R%points = [q(:n), nint(tail*radius)/radius]
    R%npoints = size(R%points)
    R%Lowest = R%points(1)
    R%Highest = R%points(R%npoints)

    end subroutine SetClosedGrid

    subroutine CorrectIntegrationWeights(R)
    ! Correct the trapezoidal weights R%dpoints for changes of step. The leading error of the trapezoidal rule is
    ! sum_i f'(x_i)*(h_i**2 - h_{i-1}**2)/12 for steps h_i = x_{i+1} - x_i, where f' is taken from the points either
    ! side. This is zero for constant steps, 1/(6*n**2) of the integral for n log steps per e-fold, and largest where
    ! the step changes suddenly. Steps changing by more than a factor of 2 are too different to estimate f'.
    type(TRanges), intent(inout) :: R
    real(dl) h0, h1, dw
    integer i

    do i = 2, R%npoints - 1
        h0 = R%points(i) - R%points(i - 1)
        h1 = R%points(i + 1) - R%points(i)
        if (max(h0, h1) > 2.05_dl*min(h0, h1)) cycle
        dw = (h1 - h0)/12
        R%dpoints(i - 1) = R%dpoints(i - 1) - dw
        R%dpoints(i + 1) = R%dpoints(i + 1) + dw
    end do

    end subroutine CorrectIntegrationWeights

    pure real(dl) function CMBIntegralMaxq(l) result(qmax_int)
    ! Wavenumber above which Bessel integrals are neglected at multipole l when the lensing potential is included (which
    ! can need higher k, using the Limber approximation). Also sets the size of the Bessel table.
    ! This is k = l/D_M, plus a margin set by the damping tail: that is a physical scale, so mostly does not depend on
    ! D_M. Low l need less, and these integrals are the slowest. The aim is to neglect less than about 1e-4 of TT (tested
    ! for a range of models: much less for EE and TE). It neglects up to about 5e-4 of sqrt(TT*PP) in the correlation of T
    ! with the lensing potential at high l (late-time ISW).
    integer, intent(in) :: l
    real(dl) l_flat

    l_flat = l*State%tau0/State%DMt0
    qmax_int = (l_flat + min(1600 + 5._dl*l, 2300 + 0.4_dl*l_flat)* &
        CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost)/State%tau0
    ! Primordial bispectra and custom sources can need the transfers beyond the CMB damping tail
    if (State%resolve_all_transfer_k .or. CP%CustomSources%num_custom_sources > 0) qmax_int = max(qmax_int, &
        max(850, l)*3*1.2_dl*CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost/State%tau0)

    end function CMBIntegralMaxq

    real(dl) function LensingOnlyWindowsMinq(qmin_cmb) result(q_lens_only)
    ! Wavenumber above which only lensing kernels remain: above the CMB and custom sources' range
    ! (see FlatSourceTransfers) and the window_qmax of all other windows. Huge without window_qmax.
    real(dl), intent(in) :: qmin_cmb
    integer w_ix

    q_lens_only = huge(1._dl)
    if (.not. allocated(window_qmax)) return
    q_lens_only = max(qmin_cmb, CMBIntegralMaxq(maximum_l))
    do w_ix = 1, State%num_redshiftwindows
        associate(W => State%Redshift_W(w_ix))
            if (W%kind == window_lensing) cycle
            q_lens_only = max(q_lens_only, window_qmax(3 + w_ix))
        end associate
    end do

    end function LensingOnlyWindowsMinq

    subroutine InterpolateSources(IV)
    ! Interpolate the sources at each time step to wavenumber IV%q
    type(IntegrationVars), intent(inout) :: IV
    integer :: i, j, klo
    real(dl) :: ho, a0, b0, a03, b03, max_etak

    max_etak = huge(1._dl)
    if (CP%WantScalars) then
        if (.not. (DebugEvolution .or. WantLateTime)) max_etak = max_etak_scalar
    else
        max_etak = merge(max_etak_vector, max_etak_tensor, CP%WantVectors)
    end if
    ! (the integrals do not include tau0)
    IV%SourceSteps = State%TimeSteps%npoints - 1
    do while (IV%SourceSteps > 2 .and. IV%q*State%TimeSteps%points(IV%SourceSteps) >= max_etak)
        IV%SourceSteps = IV%SourceSteps - 1
    end do

    associate(n => ThisSources%Evolve_q%npoints, k => ThisSources%Evolve_q%points)
        ! (not IndexOf, as the points are changed in closed models)
        klo = max(1, min(n - 1, count(k(:n) <= IV%q)))
        ho = k(klo + 1) - k(klo)
        a0 = (k(klo + 1) - IV%q)/ho
        b0 = (IV%q - k(klo))/ho
    end associate
    a03 = (a0**3 - a0)*ho**2/6
    b03 = (b0**3 - b0)*ho**2/6

    IV%Source_q = 0
    do j = 1, ThisSources%SourceNum
        if (allocated(window_qmax) .and. j > 3) then
            if (IV%q > window_qmax(j)) cycle
        end if
        do i = max(2, source_first(j)), min(IV%SourceSteps, source_last(j))
            IV%Source_q(i, j) = a0*ScaledSrcT(i, j, klo) + b0*ScaledSrcT(i, j, klo + 1) + &
                a03*ddScaledSrcT(i, j, klo) + b03*ddScaledSrcT(i, j, klo + 1)
        end do
    end do

    end subroutine InterpolateSources

    subroutine SetCurvedIntegration(ls)
    integer, intent(in) :: ls(:)
    integer :: n
    real(dl) :: chi, radius

    if (allocated(curved_chi)) deallocate(curved_chi, curved_time_weight, curved_onset_width, &
        curved_step2, curved_angular_step2)
    allocate(curved_chi(State%TimeSteps%npoints), curved_time_weight(State%TimeSteps%npoints))
    allocate(curved_step2, curved_angular_step2, mold=curved_chi)
    curved_step2 = (State%TimeSteps%dpoints/const_pi)**2
    curved_late_start = State%TimeSteps%IndexOf(State%taurend)
    curved_max_step2 = maxval(curved_step2(curved_late_start:))
    call GetLateTimeSkip(curved_k_radial, curved_n_skip)
    curved_n_folded = 0
    do n = 1, State%TimeSteps%npoints
        chi = (State%tau0 - State%TimeSteps%points(n))/State%curvature_radius
        if (State%closed .and. chi > const_pi/2) then
            chi = const_pi - chi
            curved_n_folded = n
        end if
        curved_chi(n) = chi
        if (abs(chi) < 1.e-8_dl) then
            curved_time_weight(n) = State%TimeSteps%dpoints(n)
            curved_angular_step2(n) = 0
        else
            radius = State%rofChi(chi)
            curved_time_weight(n) = State%TimeSteps%dpoints(n)*chi/radius
            curved_angular_step2(n) = curved_step2(n)/(State%curvature_radius*radius)**2
        end if
    end do
    ! Cut where the Bessel function before peak is <~1e-4 of its peak
    curved_onset_width = BJL_pre_peak_start_factor*(ls + 0.5_dl)**(1._dl/3)

    call OlverMap%Init(nint(State%Ksign), maxval(curved_chi(2:)))

    end subroutine SetCurvedIntegration

    pure logical function UseOlverMap()
    ! Whether to use the table of flat Bessel functions for non-flat models (not for very open ones)

    UseOlverMap = .not. enable_olver_source_integration .and. OlverMap%chi_max > 0

    end function UseOlverMap

    subroutine NonFlatSourceTransfers(ThisCT, q_first, nq)
    ! Line of sight integration for nq consecutive wavenumbers in non-flat models (see FlatSourceTransfers for flat).
    ! As there, the loop over multipoles is outside that over wavenumbers, which use nearby parts of the Bessel table
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: q_first, nq
    type(IntegrationVars) :: IV(nq)
    integer :: i, j, llmax(nq)
    real(dl) :: nu(nq), sixpibynu

    do i = 1, nq
        allocate(IV(i)%Source_q(State%TimeSteps%npoints, ThisSources%SourceNum))
        allocate(IV(i)%phi_vals(State%TimeSteps%npoints), IV(i)%x_vals(State%TimeSteps%npoints))
        IV(i)%q_ix = q_first + i - 1
        IV(i)%q = ThisCT%q%points(IV(i)%q_ix)
        call InterpolateSources(IV(i))

        nu(i) = IV(i)%q*State%curvature_radius
        if (State%closed) then
            sixpibynu = 6._dl*const_pi/nu(i)
            llmax(i) = nint(nu(i)) - 1 ! nu >= l+1
            if (nu(i) >= 20 .and. State%tau0/State%curvature_radius + sixpibynu <= const_pi/2) &
                llmax(i) = min(llmax(i), nint(nu(i)*State%rofChi(State%tau0/State%curvature_radius + sixpibynu)))
        else
            ! Bessel functions are negligible for l further than this above the turning point at tau0
            llmax(i) = nint(IV(i)%q*State%DMt0 + &
                max(6*const_pi, 4.5_dl*(IV(i)%q*State%DMt0)**(1._dl/3))*cosh(State%tau0/State%curvature_radius))
        end if
    end do

    do j = 1, ThisCT%ls%nl
        do i = 1, nq
            if (ThisCT%ls%l(j) > llmax(i)) cycle
            call IntegrateNonFlatSources(IV(i), ThisCT, j, ThisCT%ls%l(j), nu(i))
        end do
    end do

    end subroutine NonFlatSourceTransfers

    function UseLimber(l)
    ! Calculate lensing potential power using Limber rather than j_l integration
    ! even when sources calculated as part of temperature calculation
    ! (Limber better on small scales unless step sizes made much smaller)
    ! This affects speed, esp. of non-flat case
    logical :: UseLimber
    integer l

    if (CP%SourceTerms%limber_windows) then
        ! (the integral is not accurate for the correlation with narrow windows without smaller time steps)
        UseLimber = l >= CP%SourceTerms%limber_phi_lmin
    else
        UseLimber = UseLimberCMB(l)
    end if

    end function UseLimber

    logical function UseLimberCMB(l)
    ! As UseLimber, but for the lensing potential as used for its correlations with T, E and custom sources
    integer, intent(in) :: l

    ! note increasing non-limber is not necessarily more accurate unless AccuracyBoost much higher
    ! use the square root to at least give some sensitivity to Limber effects
    ! Could be lower but care with phi-T correlation at lower L
    UseLimberCMB = l > 400*sqrt(CP%Accuracy%AccuracyBoost*CP%Accuracy%LimberBoost)
    ! Never if not UseLimber, as the Limber approximation is then only calculated at high q
    if (CP%SourceTerms%limber_windows) UseLimberCMB = UseLimberCMB .and. l >= CP%SourceTerms%limber_phi_lmin

    end function UseLimberCMB

    real(dl) function LensingResolvedq()
    ! Largest wavenumber for which the late time steps (tau0/(500*AccuracyBoost*TimeStepBoost))
    ! resolve the Bessel oscillations of the lensing potential without aliasing (k*step < 2*pi;
    ! 850*3*1.2/500 = 6.12). Above this, the lensing potential uses the Limber approximation: a larger range of
    ! integration (from BessIntBoost, high l with LimberBoost / limber_phi_lmin, or DMt0 < tau0 in closed models)
    ! is only better with smaller steps.

    LensingResolvedq = 850*3*1.2_dl*CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeStepBoost/ &
        (State%tau0*LateTimeStepFactor(State))

    end function LensingResolvedq

    real(dl) function NonFlatLimberLensing(IV, l, nu)
    ! Limber approximation for the lensing potential transfer function in a non-flat universe, where the
    ! hyperspherical Bessel function is a narrow peak at S_K(chi) = (l+1/2)/nu.
    type(IntegrationVars), intent(in) :: IV
    integer, intent(in) :: l
    real(dl), intent(in) :: nu
    real(dl) :: L_half, chi, far_source, inv_cos

    L_half = l + 0.5_dl
    chi = State%invsinfunc(L_half/nu)
    NonFlatLimberLensing = LensingSource(chi)
    if (State%closed) then
        ! There is a second peak at pi - chi. Their relative sign is (-1)^(nu-l-1), so the cross-term
        ! cancels in the C_l sum over nu, and the power is the sum of the squares.
        far_source = LensingSource(const_pi - chi)
        if (far_source /= 0) NonFlatLimberLensing = &
            sign(sqrt(NonFlatLimberLensing**2 + far_source**2), NonFlatLimberLensing)
        ! 1/cos(chi) averaged over nu-1/2 to nu+1/2, since it is singular at nu = l + 1/2
        inv_cos = sqrt((nu + 0.5_dl)**2 - L_half**2) - sqrt(max(0._dl, (nu - 0.5_dl)**2 - L_half**2))
    else
        inv_cos = 1/sqrt(1 + (L_half/nu)**2)
    end if
    NonFlatLimberLensing = NonFlatLimberLensing*sqrt(const_pi/2/L_half*inv_cos)/IV%q

    contains

    real(dl) function LensingSource(chi)
    ! Lensing source interpolated to radial distance chi (in units of the curvature radius)
    real(dl), intent(in) :: chi
    real(dl) :: tau
    integer :: n

    LensingSource = 0
    tau = State%tau0 - chi*State%curvature_radius
    if (tau < State%TimeSteps%Highest .and. tau > State%TimeSteps%Lowest) then
        n = State%TimeSteps%IndexOf(tau)
        tau = (tau - State%TimeSteps%points(n))/(State%TimeSteps%points(n + 1) - State%TimeSteps%points(n))
        LensingSource = IV%Source_q(n, 3)*(1 - tau) + tau*IV%Source_q(n + 1, 3)
    end if

    end function LensingSource

    end function NonFlatLimberLensing

    subroutine IntegrateBlock3(nsteps, horner, bes_index, weight, src, sum1, sum2, sum3, J_all)
    ! Sum three sources times Bessel functions over time steps, for one block of multipoles, also returning the Bessel
    ! functions for use with any other sources. The local totals are needed for the compiler to keep them in registers.
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps), src(3, nsteps)
    real(dl), intent(out), dimension(bessel_block) :: sum1, sum2, sum3
    real(bessel_kind), intent(out) :: J_all(bessel_block, nsteps)
    real(dl), dimension(bessel_block) :: t1, t2, t3
    real(bessel_kind) :: a2, J_l(bessel_block)
    integer :: n, m, ix

    t1 = 0
    t2 = 0
    t3 = 0
    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        !$OMP SIMD
        do m = 1, bessel_block
            J_l(m) = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
        end do
        J_all(:, n) = J_l
        !$OMP SIMD
        do m = 1, bessel_block
            t1(m) = t1(m) + src(1, n)*J_l(m)
            t2(m) = t2(m) + src(2, n)*J_l(m)
            t3(m) = t3(m) + src(3, n)*J_l(m)
        end do
    end do
    sum1 = t1
    sum2 = t2
    sum3 = t3

    end subroutine IntegrateBlock3

    subroutine IntegrateBlock2(nsteps, horner, bes_index, weight, src, sum1, sum2)
    ! As IntegrateBlock3, for the first two sources only
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps), src(3, nsteps)
    real(dl), intent(out), dimension(bessel_block) :: sum1, sum2
    real(dl), dimension(bessel_block) :: t1, t2
    real(bessel_kind) :: a2, J_l(bessel_block)
    integer :: n, m, ix

    t1 = 0
    t2 = 0
    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        ! (separate loops, as gfortran uses slow gather instructions for a single loop)
        !$OMP SIMD
        do m = 1, bessel_block
            J_l(m) = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
        end do
        !$OMP SIMD
        do m = 1, bessel_block
            t1(m) = t1(m) + src(1, n)*J_l(m)
            t2(m) = t2(m) + src(2, n)*J_l(m)
        end do
    end do
    sum1 = t1
    sum2 = t2

    end subroutine IntegrateBlock2

    subroutine BesselBlock(nsteps, horner, bes_index, weight, J_all)
    ! Bessel functions for one block of multipoles at each time step
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps)
    real(bessel_kind), intent(out) :: J_all(bessel_block, nsteps)
    real(bessel_kind) :: a2
    integer :: n, m, ix

    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        ! (gfortran does not vectorize this well without the directive)
        !$OMP SIMD
        do m = 1, bessel_block
            J_all(m, n) = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
        end do
    end do

    end subroutine BesselBlock

    pure function IntegrateBlock(nsteps, J_all, src) result(total)
    ! Sum one source times Bessel functions already evaluated for each time step
    integer, intent(in) :: nsteps
    real(bessel_kind), intent(in) :: J_all(bessel_block, nsteps)
    real(dl), intent(in) :: src(nsteps)
    real(dl) :: total(bessel_block), t(bessel_block)
    integer :: n, m

    t = 0
    ! (four steps at a time, so that less time is spent waiting for the previous addition)
    do n = 1, nsteps - 3, 4
        !$OMP SIMD
        do m = 1, bessel_block
            t(m) = t(m) + ((src(n)*J_all(m, n) + src(n + 1)*J_all(m, n + 1)) + &
                (src(n + 2)*J_all(m, n + 2) + src(n + 3)*J_all(m, n + 3)))
        end do
    end do
    do n = nsteps - mod(nsteps, 4) + 1, nsteps
        !$OMP SIMD
        do m = 1, bessel_block
            t(m) = t(m) + src(n)*J_all(m, n)
        end do
    end do
    total = t

    end function IntegrateBlock

    subroutine GetLateTimeSkip(k_radial, n_skip)
    ! The late-time sources vary slowly, so where the Bessel function oscillates with a large radial wavenumber
    ! sqrt(q**2 - (l/D_M)**2) the integral cancels. At high k only integrate T and E from recombination to the end of
    ! the early ISW (time step n_skip), and then near the peak of the Bessel function at D_M ~ l/q, where the radial
    ! wavenumber is less than k_radial (for the correlation of the ISW with lensing).
    ! (scaling with TimeStepBoost for convergence with very sharp reionization, where the cancellation is less complete)
    real(dl), intent(out) :: k_radial
    integer, intent(out) :: n_skip

    k_radial = 0.1_dl*max(1._dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost)* &
        max(1._dl, CP%Accuracy%TimeStepBoost)
    n_skip = State%TimeSteps%IndexOf(max(1000._dl, 1.5_dl*State%taurend))
    if (full_bessel_integration) n_skip = State%TimeSteps%npoints

    end subroutine GetLateTimeSkip

    subroutine FlatSourceTransfers(ThisCT, q_first, nq)
    ! Flat line of sight integration for nq consecutive wavenumbers, for all types of source.
    ! Sources 1 and 2 are the scalar temperature and E polarization, or tensor/vector sources, and source 3 if present
    ! is the third tensor/vector source or the lensing potential. For scalars these can be followed by redshift window
    ! sources (with any magnification sources after the other windows) and custom sources.
    ! Integrals are done for a block of multipoles at a time, with a common range of time steps. Most of the time is
    ! spent reading the Bessel table, so the loop over blocks is outside the loop over wavenumbers: neighbouring
    ! wavenumbers use nearby parts of the table for the same block.
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: q_first, nq
    type(IntegrationVars) :: IV
    integer :: i, j, jb, j1, j2, m, n, n1, s_ix, nl_max, nsource, first_custom, nwin, j_win_need, j_win_cmb
    integer :: ls(max_bessels_l_index)
    integer :: nl(nq) ! multipoles up to index nl contribute
    integer, dimension((max_bessels_l_index - 1)/bessel_block + 1, nq) :: n_start, n_end
    ! Whether each multipole is used for the CMB, lensing potential and custom sources, and for redshift windows
    logical, dimension(max_bessels_l_index, nq) :: do_cmb, do_win
    ! Whether the lensing potential (and lens_win sources) use the Limber approximation
    logical :: limber_phi(max_bessels_l_index, nq)
    ! Whether each source has a lensing kernel, using the same approximation as the lensing potential
    logical :: lens_win(ThisSources%SourceNum, nq)
    ! Range of time steps where each source is non-zero, and as used for one block
    integer, dimension(ThisSources%SourceNum, nq) :: src_start, src_end
    integer, dimension(4:ThisSources%SourceNum) :: s_start, s_end
    ! (allocated, as can be too large for the stack of each thread)
    integer, allocatable :: bes_index(:, :)
    ! src3 has the first three sources, and src the others
    real(dl), allocatable :: left_weight(:, :), src3(:, :, :), src(:, :, :)
    real(bessel_kind), allocatable :: J_all(:, :)
    real(dl), dimension(max_bessels_l_index) :: x_start, x_end, qmax_int, qmax_lens, qmax_lens_cmb
    real(dl) :: sums(bessel_block, ThisSources%SourceNum), x(State%TimeSteps%npoints)
    real(dl) :: BessIntBoost, tau, fac
    logical :: scalar_lens, lens_cmb, used, any_cmb
    ! Late time steps from n_skip + 1 to n_resume - 1 are not needed for T and E (if n_resume > 0)
    integer :: n_skip, n_resume((max_bessels_l_index - 1)/bessel_block + 1, nq)
    real(dl) :: k_radial, sums_late(bessel_block, 2)

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost
    nsource = ThisSources%SourceNum
    scalar_lens = CP%WantScalars .and. nsource >= 3
    lens_cmb = scalar_lens .and. allocated(ThisCT%Delta_lens_cmb)
    first_custom = 4
    if (nsource > 3) first_custom = ThisSources%NonCustomSourceNum + 1
    nl_max = max_bessels_l_index
    ls = ThisCT%ls%l(1:nl_max)
    ! Windows are needed below j_win_cmb for their correlation with the CMB (also returned if not Want_CMB)
    j_win_cmb = nl_max + 1
    nwin = State%TimeSteps%npoints + 1
    if (first_custom > 4) then
        if (ThisCT%Limber_l_min(1) /= 0) j_win_cmb = ThisCT%Limber_l_min(1)
        nwin = State%TimeSteps%IndexOf(State%ThermoData%tau_start_redshiftwindows)
    end if

    ! Range of x = k*(tau0 - tau) and largest wavenumber for each multipole
    do j = 1, nl_max
        ! Cut where the Bessel function before peak is <~1e-4 of its peak
        x_start(j) = max(0._dl, ls(j) - BJL_pre_peak_start_factor*ls(j)**(1._dl/3._dl))
        ! (a range proportional to l is not enough at low l)
        x_end(j) = 80*max(ls(j), 32)*BessIntBoost
        ! Primordial bispectra integrate up to 850*3.6*BessIntBoost/tau0: avoid cutting off recombination at l <= 38
        if (State%resolve_all_transfer_k) x_end(j) = max(x_end(j), 850*3*1.2_dl*BessIntBoost)
        qmax_int(j) = huge(1._dl)
        qmax_lens(j) = huge(1._dl)
        qmax_lens_cmb(j) = 0
        if (scalar_lens) then
            ! Window sources have their own limits in k and time. Even very narrow windows need
            ! no extension of the CMB integrals (see SetRanges and LensingOnlyWindowsMinq).
            qmax_int(j) = CMBIntegralMaxq(ls(j))
            qmax_lens(j) = min(qmax_int(j), max(850, ls(j))*3*BessIntBoost/State%tau0*1.2, LensingResolvedq())
            if (.not. UseLimberCMB(ls(j))) qmax_lens_cmb(j) = qmax_lens(j)
            if (UseLimber(ls(j))) qmax_lens(j) = 0
        end if
    end do
    if (full_bessel_integration) x_end = 1e30_dl

    call GetLateTimeSkip(k_radial, n_skip)

    allocate(bes_index(State%TimeSteps%npoints, nq), left_weight(State%TimeSteps%npoints, nq))
    allocate(IV%Source_q(State%TimeSteps%npoints, nsource), src3(3, State%TimeSteps%npoints, nq))
    allocate(src(State%TimeSteps%npoints, 4:nsource, nq), J_all(bessel_block, State%TimeSteps%npoints))

    do i = 1, nq
        call SetSources(i)
        call SetRanges(i)
        if (scalar_lens) call LimberSources(i)
        do s_ix = 1, min(nsource, 3)
            src3(s_ix, :, i) = IV%Source_q(:, s_ix)*State%TimeSteps%dpoints
        end do
        do s_ix = 4, nsource
            do n = src_start(s_ix, i), src_end(s_ix, i)
                src(n, s_ix, i) = IV%Source_q(n, s_ix)*State%TimeSteps%dpoints(n)
            end do
        end do
    end do
    deallocate(IV%Source_q)

    ! Use the integral at lower l for correlations with the CMB, even if using Limber for windows
    if (lens_cmb) ThisCT%Delta_lens_cmb(:, q_first:q_first + nq - 1) = &
        ThisCT%Delta_p_l_k(3, :, q_first:q_first + nq - 1)

    do jb = 1, (maxval(nl) - 1)/bessel_block + 1
        do i = 1, nq
            j1 = (jb - 1)*bessel_block + 1
            j2 = min(jb*bessel_block, nl(i))
            if (j1 > j2) cycle
            if (.not. any(do_cmb(j1:j2, i) .or. do_win(j1:j2, i))) cycle ! (ranges not set)
            any_cmb = any(do_cmb(j1:j2, i))
            n1 = n_start(jb, i)
            n = n_end(jb, i) - n1 + 1
            if (any_cmb .and. n > 0) then
                if (nsource > 3 .or. nsource == 3 .and. .not. all(limber_phi(j1:j2, i))) then
                    call IntegrateBlock3(n, bessel_horner(1, 1, 1, jb), bes_index(n1, i), left_weight(n1, i), &
                        src3(1, n1, i), sums(1, 1), sums(1, 2), sums(1, 3), J_all(1, n1))
                else
                    if (n_resume(jb, i) > 0) n = n_skip - n1 + 1
                    call IntegrateBlock2(n, bessel_horner(1, 1, 1, jb), bes_index(n1, i), left_weight(n1, i), &
                        src3(1, n1, i), sums(1, 1), sums(1, 2))
                    if (n_resume(jb, i) > 0) then
                        n1 = n_resume(jb, i)
                        call IntegrateBlock2(n_end(jb, i) - n1 + 1, bessel_horner(1, 1, 1, jb), bes_index(n1, i), &
                            left_weight(n1, i), src3(1, n1, i), sums_late(1, 1), sums_late(1, 2))
                        sums(:, 1:2) = sums(:, 1:2) + sums_late
                    end if
                end if
            else
                sums(:, :min(nsource, 3)) = 0
            end if
            if (nsource > 3) call IntegrateOtherSources(i)

            associate(Delta => ThisCT%Delta_p_l_k(:, :, q_first + i - 1))
                do j = j1, j2
                    m = j - j1 + 1
                    if (do_cmb(j, i)) then
                        ! (samples only there for redshift windows are not used for the CMB and custom sources)
                        if (l_sample_cmb(j)) then
                            Delta(1:2, j) = Delta(1:2, j) + sums(m, 1:2)
                            if (nsource > 3) Delta(first_custom:, j) = Delta(first_custom:, j) + sums(m, first_custom:)
                        end if
                        if (nsource >= 3 .and. .not. limber_phi(j, i)) Delta(3, j) = Delta(3, j) + sums(m, 3)
                        if (lens_cmb .and. ThisCT%q%points(q_first + i - 1) < qmax_lens_cmb(j)) &
                            ThisCT%Delta_lens_cmb(j, q_first + i - 1) = sums(m, 3)
                    end if
                    if (do_win(j, i)) then
                        do s_ix = 4, first_custom - 1
                            if (lens_win(s_ix, i) .and. limber_phi(j, i)) cycle
                            Delta(s_ix, j) = Delta(s_ix, j) + sums(m, s_ix)
                        end do
                    end if
                end do
            end associate
        end do
    end do

    if (allocated(window_qmax_l)) then
        do i = 1, nq
            where (ThisCT%q%points(q_first + i - 1) > window_qmax_l) &
                ThisCT%Delta_p_l_k(4:first_custom - 1, :, q_first + i - 1) = 0
        end do
    end if

    contains

    subroutine SetSources(i)
    ! Get the sources for wavenumber i of the batch, and which of them are used
    integer, intent(in) :: i
    integer :: s_ix, w_ix

    IV%q_ix = q_first + i - 1
    IV%q = ThisCT%q%points(IV%q_ix)
    call InterpolateSources(IV)
    if (nsource <= 3) return

    src_start(4:, i) = max(2, source_first(4:nsource))
    src_end(4:, i) = min(IV%SourceSteps, source_last(4:nsource))
    if (allocated(window_qmax)) then
        do s_ix = lbound(window_qmax, 1), ubound(window_qmax, 1)
            if (IV%q > window_qmax(s_ix)) src_end(s_ix, i) = 0
        end do
    end if

    ! Lensing windows and the magnification of number counts have broad lensing kernels, not resolved by the time
    ! steps at high k: use the same approximation as for the CMB lensing potential. For lensing windows only above
    ! the k their time steps are set for, as at low k the end of the kernel is not smooth for a narrow window at the
    ! same distance (counts windows have no such steps for their magnification, where this matters less)
    lens_win(:, i) = .false.
    if (allocated(window_qmax)) then
        do w_ix = 1, State%num_redshiftwindows
            lens_win(3 + w_ix, i) = State%Redshift_W(w_ix)%kind == window_lensing .and. &
                IV%q > window_q_resolved(w_ix)*min(1._dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeStepBoost)
        end do
        lens_win(State%num_redshiftwindows + 4:first_custom - 1, i) = .true.
    end if

    end subroutine SetSources

    subroutine SetRanges(i)
    ! Multipoles used for wavenumber i of the batch, the range of time steps for each block of them, and the
    ! position in the Bessel table and weight for each time step
    integer, intent(in) :: i
    integer :: j, jb, j1, j2, n1, n2
    real(dl) :: tmin
    logical :: do_int

    nl(i) = count(x_start <= IV%q*(State%tau0 - State%TimeSteps%points(2)))

    ! Use all multipoles up to the last that a window needs here, then only those used for the CMB spectra (and
    ! their crosses with windows), skipping samples that are only there for windows (ResolveWindowBAO)
    j_win_need = 0
    if (first_custom > 4) j_win_need = WindowsNonLimberIndex(IV%q, ThisCT)
    do j = 1, nl(i)
        used = j <= j_win_need .or. l_sample_cmb(j)
        do_int = IV%q < qmax_int(j)
        limber_phi(j, i) = scalar_lens .and. used .and. IV%q >= qmax_lens(j)
        ! (above the lensing Limber switch, only the window sources use samples that are only there for windows)
        do_cmb(j, i) = used .and. do_int .and. (l_sample_cmb(j) .or. .not. limber_phi(j, i))
        do_win(j, i) = first_custom > 4 .and. used .and. (do_int .and. j < j_win_cmb .or. j <= j_win_need)
    end do

    n1 = State%TimeSteps%npoints
    n2 = 0
    do jb = 1, (nl(i) - 1)/bessel_block + 1
        j1 = (jb - 1)*bessel_block + 1
        j2 = min(jb*bessel_block, nl(i))
        if (.not. any(do_cmb(j1:j2, i) .or. do_win(j1:j2, i))) cycle
        n_start(jb, i) = 2
        tmin = State%tau0 - maxval(x_end(j1:j2))/IV%q
        if (tmin > State%TimeSteps%points(2)) n_start(jb, i) = State%TimeSteps%IndexOf(tmin)
        if (first_custom > 4 .and. first_custom > nsource .and. .not. CP%Want_CMB .and. .not. CP%Want_CMB_lensing) &
            n_start(jb, i) = max(n_start(jb, i), nwin)
        n_end(jb, i) = min(IV%SourceSteps, State%TimeSteps%IndexOf(State%tau0 - x_start(j1)/IV%q))
        n_resume(jb, i) = 0
        if (CP%WantScalars .and. nsource <= 3 .and. IV%q > k_radial .and. &
            n_start(jb, i) <= n_skip .and. n_end(jb, i) > n_skip) then
            if (nsource == 2 .or. all(limber_phi(j1:j2, i))) then
                ! (the last multipole of the block peaks at the earliest time)
                tmin = State%tau0 - (ls(j2) + 0.5_dl)/sqrt(IV%q**2 - k_radial**2)
                if (tmin > State%TimeSteps%points(n_skip + 1)) n_resume(jb, i) = State%TimeSteps%IndexOf(tmin)
                if (n_resume(jb, i) > n_end(jb, i)) then
                    ! Without lensing the sources can end before the peak
                    n_end(jb, i) = n_skip
                    n_resume(jb, i) = 0
                end if
            end if
        end if
        n1 = min(n1, n_start(jb, i), nwin)
        n2 = max(n2, n_end(jb, i))
    end do
    if (n2 < n1) return
    x(n1:n2) = IV%q*(State%tau0 - State%TimeSteps%points(n1:n2))
    call BesselIndicesDescending(x(n1:n2), n2 - n1 + 1, bes_index(n1:n2, i), left_weight(n1:n2, i))

    end subroutine SetRanges

    subroutine LimberSources(i)
    ! Limber approximation for small scale lensing (better than poor version of the integral)
    integer, intent(in) :: i
    integer :: j, n, s_ix
    real(dl) chi, w1, w2, norm

    ! Interpolate chi*S, which is smooth near the observer even when S varies as 1/chi.
    ! Extrapolate over the last interval, since the source at chi=0 is not stored.
    n = State%TimeSteps%npoints - 2
    do j = 1, nl(i)
        if (.not. limber_phi(j, i)) cycle
        chi = (ls(j) + 0.5_dl)/IV%q
        tau = State%tau0 - chi
        if (tau >= State%TimeSteps%Highest .or. tau <= State%TimeSteps%Lowest) cycle
        do while (State%TimeSteps%points(n) > tau) ! (tau decreases with j)
            n = n - 1
        end do
        fac = (tau - State%TimeSteps%points(n))/(State%TimeSteps%points(n + 1) - State%TimeSteps%points(n))
        norm = sqrt(const_pi/2/(ls(j) + 0.5_dl))/(ls(j) + 0.5_dl)
        w1 = (1 - fac)*(State%tau0 - State%TimeSteps%points(n))*norm
        w2 = fac*(State%tau0 - State%TimeSteps%points(n + 1))*norm
        do s_ix = 3, first_custom - 1
            if (s_ix > 3) then
                if (.not. (lens_win(s_ix, i) .and. do_win(j, i))) cycle
            end if
            ThisCT%Delta_p_l_k(s_ix, j, IV%q_ix) = ThisCT%Delta_p_l_k(s_ix, j, IV%q_ix) + &
                w1*IV%Source_q(n, s_ix) + w2*IV%Source_q(n + 1, s_ix)
        end do
    end do

    end subroutine LimberSources

    subroutine IntegrateOtherSources(i)
    ! Integrate each redshift window or custom source over the time steps where it is non-zero, for multipoles j1 to j2
    ! of block jb. J_all is already set for the time steps used for the CMB sources.
    integer, intent(in) :: i
    integer :: s_ix, n, n1, n2

    do s_ix = 4, nsource
        s_end(s_ix) = min(src_end(s_ix, i), n_end(jb, i))
        if (s_ix >= first_custom) then
            s_start(s_ix) = max(src_start(s_ix, i), n_start(jb, i))
            used = any_cmb
        else
            s_start(s_ix) = max(src_start(s_ix, i), nwin)
            if (lens_win(s_ix, i)) then
                used = any(do_win(j1:j2, i) .and. .not. limber_phi(j1:j2, i))
            else
                used = any(do_win(j1:j2, i))
            end if
            if (used .and. allocated(window_qmax_l)) &
                used = ThisCT%q%points(q_first + i - 1) <= maxval(window_qmax_l(s_ix, j1:j2))
        end if
        if (.not. used) s_end(s_ix) = 0
    end do
    where (s_end < s_start) s_end = 0

    ! Bessel functions for each range of time steps where any of these sources is used
    n2 = 0
    do while (any(s_end > n2))
        n1 = max(n2 + 1, minval(s_start, mask=s_end > n2))
        n2 = maxval(s_end, mask=s_start <= n1)
        if (any_cmb .and. n1 >= n_start(jb, i)) cycle
        call BesselBlock(n2 - n1 + 1, bessel_horner(1, 1, 1, jb), bes_index(n1, i), left_weight(n1, i), J_all(1, n1))
    end do

    do s_ix = 4, nsource
        n = s_end(s_ix) - s_start(s_ix) + 1
        if (s_end(s_ix) > 0) then
            sums(:, s_ix) = IntegrateBlock(n, J_all(1, s_start(s_ix)), src(s_start(s_ix), s_ix, i))
        else
            sums(:, s_ix) = 0
        end if
    end do

    end subroutine IntegrateOtherSources

    end subroutine FlatSourceTransfers

    integer function WindowsNonLimberIndex(q, ThisCT) result(j_need)
    ! Largest multipole index at which the window sources at wavenumber q can contribute to a C_l without the
    ! CMB temperature and polarization: window x window (and x lensing potential) spectra use the non-Limber
    ! transfer functions of both sources where either is below its Limber switch. Windows whose sources are
    ! all zero at this q (above window_qmax) do not count.
    real(dl), intent(in) :: q
    type(ClTransferData), intent(in) :: ThisCT
    integer w_ix, s_ix
    logical active

    j_need = 0
    if (ThisSources%NonCustomSourceNum <= 3) return
    j_need = NonLimberIndex(3)
    do w_ix = 1, State%num_redshiftwindows
        s_ix = 3 + w_ix
        active = .not. allocated(window_qmax)
        if (.not. active) then
            active = q <= window_qmax(s_ix)
            associate(W => State%Redshift_W(w_ix))
                if (W%mag_index > 0) active = active .or. q <= window_qmax(3 + State%num_redshiftwindows + W%mag_index)
            end associate
        end if
        if (active) j_need = max(j_need, NonLimberIndex(s_ix))
    end do

    contains

    integer function NonLimberIndex(s_ix)
    integer, intent(in) :: s_ix

    if (ThisCT%Limber_l_min(s_ix) == 0) then
        NonLimberIndex = max_bessels_l_index
    else
        NonLimberIndex = ThisCT%Limber_l_min(s_ix) - 1
    end if

    end function NonLimberIndex

    end function WindowsNonLimberIndex

    subroutine BesselIndicesDescending(x, n, bes_ix, weight)
    ! For non-increasing x(1:n), the same as BessRanges%IndexOfOrdered (clamped to the last interval), plus
    ! the cubic interpolation weights (x_hi - x)/(x_hi - x_lo). Each run of x within one range is done by a
    ! loop with no early exit, so it can be vectorized.
    use SpherBessels, only: BessRanges
    integer, intent(in) :: n
    real(dl), intent(in) :: x(n)
    integer, intent(out) :: bes_ix(n)
    real(dl), intent(out) :: weight(n)
    integer :: i, i_end, i_lo, i_hi, i_mid, j, reg, start_index, last_ix
    real(dl) :: low, delta, x_hi

    if (n <= 0) return
    last_ix = BessRanges%npoints - 1
    associate(R => BessRanges%R, points => BessRanges%points)
        i = 1
        do while (i <= n)
            if (x(i) < BessRanges%Highest) exit
            bes_ix(i) = last_ix
            i = i + 1
        end do
        reg = BessRanges%count
        do while (i <= n)
            do while (reg > 1 .and. x(i) < R(reg)%Low)
                reg = reg - 1
            end do
            low = R(reg)%Low
            if (x(i) < low) call MpiStop('BesselIndicesDescending: value out of range')
            ! Last i_end >= i with x(i_end) >= low
            if (x(n) >= low) then
                i_end = n
            else
                i_lo = i
                i_hi = n
                do while (i_hi - i_lo > 1)
                    i_mid = (i_lo + i_hi)/2
                    if (x(i_mid) >= low) then
                        i_lo = i_mid
                    else
                        i_hi = i_mid
                    end if
                end do
                i_end = i_lo
            end if
            start_index = R(reg)%start_index
            delta = R(reg)%delta
            if (R(reg)%IsLog) then
                do j = i, i_end
                    bes_ix(j) = min(start_index + int(log(x(j)/low)/delta), last_ix)
                end do
            else
                do j = i, i_end
                    bes_ix(j) = min(start_index + int((x(j) - low)/delta), last_ix)
                end do
            end if
            i = i_end + 1
        end do
        do j = 1, n
            x_hi = points(bes_ix(j) + 1)
            weight(j) = (x_hi - x(j))/(x_hi - points(bes_ix(j)))
        end do
    end associate

    end subroutine BesselIndicesDescending

    pure real(dl) function OlverMapX(chi, x_coeff) result(x)
    ! Argument of the flat Bessel function corresponding to chi (see OlverMapTable)
    real(dl), intent(in) :: chi, x_coeff(olver_x_order)
    real(dl) :: chi2

    chi2 = chi**2
    x = chi*(x_coeff(1) + chi2*(x_coeff(2) + chi2*(x_coeff(3) + chi2*(x_coeff(4) + &
        chi2*(x_coeff(5) + chi2*(x_coeff(6) + chi2*x_coeff(7)))))))

    end function OlverMapX

    subroutine OlverMapSums(n, chi, x_coeff, w_coeff, j, x, weight, src1, src2, src3, sums)
    ! Sums over time steps of three sources times weight*W(chi)*j_l(x), with j_l from the table for multipole index j.
    ! Here x is the argument for each chi (OlverMapX), monotonic in the time step. The loops over the steps in each
    ! range of the table vectorize.
    use SpherBessels, only: BessRanges, bessel_horner_by_l
    integer, intent(in) :: n, j
    real(dl), intent(in) :: chi(n), x_coeff(olver_x_order), w_coeff(olver_w_order)
    real(dl), intent(in) :: weight(n), src1(n), src2(n), src3(n)
    real(dl), intent(out) :: x(n), sums(3)
    integer :: i, i1, i2, i_out, i_mid, reg

    do i = 1, n
        x(i) = OlverMapX(chi(i), x_coeff)
    end do

    sums = 0
    i1 = 1
    do while (i1 <= n)
        reg = BessRanges%count
        do while (reg > 1 .and. x(i1) < BessRanges%R(reg)%Low)
            reg = reg - 1
        end do
        ! Last step in the same range of the table
        i2 = n
        if (.not. in_range(n)) then
            i2 = i1
            i_out = n
            do while (i_out - i2 > 1)
                i_mid = (i2 + i_out)/2
                if (in_range(i_mid)) then
                    i2 = i_mid
                else
                    i_out = i_mid
                end if
            end do
        end if
        associate(R => BessRanges%R(reg))
            call AddRange(i2 - i1 + 1, x(i1), R%Low, R%delta, R%steps, bessel_horner_by_l(1, R%start_index, j), &
                chi(i1), weight(i1), src1(i1), src2(i1), src3(i1))
        end associate
        i1 = i2 + 1
    end do

    contains

    logical function in_range(i)
    integer, intent(in) :: i

    in_range = x(i) >= BessRanges%R(reg)%Low
    if (reg < BessRanges%count) in_range = in_range .and. x(i) < BessRanges%R(reg)%High

    end function in_range

    subroutine AddRange(n, x, low, delta, steps, horner, chi, weight, src1, src2, src3)
    ! Add the steps in one range of the table to sums
    integer, intent(in) :: n, steps
    real(dl), intent(in) :: x(n), low, delta
    real(bessel_kind), intent(in) :: horner(4, 0:steps - 1)
    real(dl), intent(in) :: chi(n), weight(n), src1(n), src2(n), src3(n)
    integer, parameter :: chunk = 64
    real(bessel_kind) :: w(chunk), c(4, chunk)
    real(dl) :: t, inv_delta, chi2, phi, sum1, sum2, sum3
    integer :: i, i0, nc, ix(chunk)

    inv_delta = 1/delta
    sum1 = 0
    sum2 = 0
    sum3 = 0
    do i0 = 0, n - 1, chunk
        nc = min(chunk, n - i0)
        !$OMP SIMD PRIVATE(t)
        do i = 1, nc
            t = (x(i0 + i) - low)*inv_delta
            ix(i) = min(int(t), steps - 1)
            w(i) = real((ix(i) + 1) - t, bessel_kind)
        end do
        ! Copy the four coefficients of each step together first, as this is faster than separate gathers for each
        do i = 1, nc
            c(:, i) = horner(:, ix(i))
        end do
        !$OMP SIMD PRIVATE(chi2, phi), REDUCTION(+: sum1, sum2, sum3)
        do i = 1, nc
            chi2 = chi(i0 + i)**2
            phi = (c(1, i) + w(i)*(c(2, i) + w(i)*(c(3, i) + w(i)*c(4, i))))*weight(i0 + i)* &
                (w_coeff(1) + chi2*(w_coeff(2) + chi2*(w_coeff(3) + chi2*(w_coeff(4) + chi2*w_coeff(5)))))
            sum1 = sum1 + src1(i0 + i)*phi
            sum2 = sum2 + src2(i0 + i)*phi
            sum3 = sum3 + src3(i0 + i)*phi
        end do
    end do
    sums = sums + [sum1, sum2, sum3]

    end subroutine AddRange

    end subroutine OlverMapSums

    pure subroutine TaperAliasedSteps(n, step2, angular_step2, q2, ell2, weight)
    ! A late-time step spanning a full radial oscillation can alias smooth ISW sources into high-l TT.
    ! Use the radial wavenumber squared q**2 - l*(l+1)/D_M**2 from the hyperspherical Bessel equation, with
    ! step2 and angular_step2 the factors for the radial phase across each time step (ell2 = l*(l+1)).
    ! Taper smoothly from the Nyquist limit (pi per step) to zero at 1.5*pi, before the first alias at 2*pi.
    ! This preserves the turning point.
    integer, intent(in) :: n
    real(dl), intent(in) :: step2(n), angular_step2(n), q2, ell2
    real(dl), intent(inout) :: weight(n)
    real(dl) :: u
    integer :: i

    !$OMP SIMD PRIVATE(u)
    do i = 1, n
        u = min(1._dl, max(0._dl, (step2(i)*q2 - angular_step2(i)*ell2 - 1)*0.8_dl))
        weight(i) = weight(i)*(1 - u*u*(3 - 2*u))
    end do

    end subroutine TaperAliasedSteps

    subroutine IntegrateNonFlatSources(IV, ThisCT, j, l, nu)
    ! Non-flat line of sight integrals, with the hyperspherical Bessel functions from the table of flat ones (OlverMap)
    ! where that is accurate (nearly all modes), otherwise from MultiplyPhi
    type(IntegrationVars) :: IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu
    integer :: n1, n2, n_resume
    logical :: lensing, limber, only_scalar_T_E, use_map
    real(dl) :: x_coeff(olver_x_order), w_coeff(olver_w_order), chi_start, chi_max, qmax_int, sums(3), sin_chi, chi, tau

    sums = 0
    limber = .false.
    qmax_int = huge(1._dl)
    lensing = CP%WantScalars .and. ThisSources%SourceNum == 3
    if (lensing) then
        qmax_int = CMBIntegralMaxq(l)
        limber = UseLimber(l) .or. IV%q >= min(qmax_int, LensingResolvedq())
    end if

    if (IV%q < qmax_int) then
        ! Range of chi where the Bessel function is not negligible
        chi_start = OnsetChi()
        chi_max = 80._dl*max(l, 32)*CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost/nu
        ! (the Bessel functions are not small near pi - chi_start in very closed models)
        if (full_bessel_integration .or. curved_n_folded > 0) chi_max = State%tau0/State%curvature_radius
        if (State%closed) chi_max = min(chi_max, const_pi - chi_start)
        n1 = 2
        tau = State%tau0 - chi_max*State%curvature_radius
        if (tau > State%TimeSteps%points(2)) n1 = State%TimeSteps%IndexOf(tau) + 1
        n2 = 0
        tau = State%tau0 - chi_start*State%curvature_radius
        if (tau > State%TimeSteps%points(2)) n2 = min(IV%SourceSteps, State%TimeSteps%IndexOf(tau))
        use_map = UseOlverMap()
        if (use_map) use_map = OlverMap%ValidFor(l, nu)
        if (use_map) call OlverMap%Coefficients(l, nu, x_coeff, w_coeff)
        n_resume = 0
        ! Whether only integrating scalar T and E sources, as lensing uses all times unless using Limber
        only_scalar_T_E = CP%WantScalars .and. (limber .or. .not. lensing)
        if (only_scalar_T_E .and. IV%q > curved_k_radial .and. n1 <= curved_n_skip .and. n2 > curved_n_skip) then
            sin_chi = (l + 0.5_dl)/(sqrt(IV%q**2 - curved_k_radial**2)*State%curvature_radius)
            if (.not. State%closed .or. sin_chi < 1) then
                chi = State%invsinfunc(sin_chi)
                tau = State%tau0 - State%curvature_radius*chi
                ! (very closed models also have a low radial wavenumber near pi - chi)
                if (tau > State%TimeSteps%points(curved_n_skip + 1) .and. (curved_n_skip > curved_n_folded .or. &
                    curved_chi(curved_n_skip) > chi)) n_resume = State%TimeSteps%IndexOf(tau)
            end if
        end if
        if (n_resume > 0) then
            call AddSteps(n1, curved_n_skip)
            call AddSteps(n_resume, n2)
        else
            call AddSteps(n1, n2)
        end if
    end if
    if (limber) sums(3) = NonFlatLimberLensing(IV, l, nu)

    ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + sums(1:ThisSources%SourceNum)

    contains

    recursive subroutine AddSteps(n_first, n_last)
    ! Add the integral over time steps n_first to n_last to sums
    integer, intent(in) :: n_first, n_last
    real(dl) :: range_sums(3)
    integer :: n, i, i1

    n = n_last - n_first + 1
    if (n <= 0) return
    if (n_first <= curved_n_folded .and. n_last > curved_n_folded) then
        call AddSteps(n_first, curved_n_folded)
        call AddSteps(curved_n_folded + 1, n_last)
        return
    end if
    IV%phi_vals(1:n) = curved_time_weight(n_first:n_last)
    if (.not. use_map) call MultiplyPhi(n, curved_chi(n_first), IV%phi_vals)
    if (only_scalar_T_E .and. IV%q**2*curved_max_step2 > 1) then
        i1 = max(n_first, curved_late_start)
        call TaperAliasedSteps(n_last - i1 + 1, curved_step2(i1:n_last), curved_angular_step2(i1:n_last), &
            IV%q**2, real(l, dl)*(l + 1), IV%phi_vals(i1 - n_first + 1:n))
    end if
    ! Always accumulate three sums to keep the SIMD loop branch-free. For two sources, repeat the second
    ! and discard the last sum. With Limber, replace the last sum below.
    if (use_map) then
        call OlverMapSums(n, curved_chi(n_first), x_coeff, w_coeff, j, IV%x_vals, IV%phi_vals, &
            IV%Source_q(n_first, 1), IV%Source_q(n_first, 2), IV%Source_q(n_first, ThisSources%SourceNum), range_sums)
    else
        do i = 1, ThisSources%SourceNum
            range_sums(i) = dot_product(IV%phi_vals(1:n), IV%Source_q(n_first:n_last, i))
        end do
        range_sums(ThisSources%SourceNum + 1:) = 0
    end if
    if (n_last <= curved_n_folded .and. mod(nint(nu) - l, 2) == 0) range_sums = -range_sums
    sums = sums + range_sums

    end subroutine AddSteps

    subroutine MultiplyPhi(n, chi, weight)
    ! Multiply weight by phi*S_K(chi)/chi for the hyperspherical Bessel function phi at chi(1:n) (monotonic)
    integer, intent(in) :: n
    real(dl), intent(in) :: chi(n)
    real(dl), intent(inout) :: weight(n)
    type(OlverMode) :: mode
    real(dl), allocatable :: u(:), d2u(:)
    real(dl) :: step, chi_top, f, w, w_last, w_next, a, b, u_chi, S_K, series, u_start
    integer :: i, k, k_start, k_end

    step = 1/(6*CP%Accuracy%AccuracyBoost*CP%Accuracy%NonFlatIntAccuracyBoost*max(nu, real(l, dl)))
    chi_top = max(chi(1), chi(n))
    k_end = int(chi_top/step) + 1
    if (k_end > 10*n .or. State%closed .and. abs(nu - nint(nu)) > 1e-5_dl) then
        ! high k, or not a closed mode that phi_recurs can be used for
        mode = olver_mode(l, nint(State%Ksign), nu)
        if (mode%closed_endpoint) then
            weight = weight*closed_endpoint_u(l, nint(nu), chi, mode%endpoint_log_norm)/chi
        else
            do i = 1, n
                weight(i) = weight(i)*u_olver(mode, chi(i))/chi(i)
            end do
        end if
        return
    end if

    ! Where the time steps are small, interpolate from u = phi*S_K and u'' = (l*(l + 1)/S_K**2 - nu**2)*u at
    ! chi = k*step. These are from the Numerov method, starting where u is small and increasing chi so that it is stable
    k_start = max(int(chi_start/step), (l + 1)/2)
    k_end = max(k_end, k_start) ! (all chi can be smaller than k_start*step)
    allocate(u(k_start:k_end), d2u(k_start:k_end))
    w_last = 0
    w_next = 0
    do k = k_start, k_end
        S_K = State%rofChi(k*step)
        f = (l*(l + 1)/S_K**2 - nu**2)*step**2/12
        if (k <= max(k_start + 1, 3*l)) then
            u(k) = phi_recurs(l, nint(State%Ksign), nu, k*step)*S_K
        else
            u(k) = w_next/(1 - f)
        end if
        d2u(k) = 12*f*u(k)
        w = (1 - f)*u(k)
        w_next = 2*w - w_last + d2u(k)
        w_last = w
    end do
    ! u = S_K**(l + 1)*(1 - series*S_K**2) at small chi
    series = (nu**2 - State%Ksign*(l + 1)**2)/(4*l + 6)
    S_K = State%rofChi(k_start*step)
    u_start = u(k_start)/max(tiny(1._dl), S_K**(l + 1)*(1 - series*S_K**2)) ! (zero if S_K**(l + 1) underflows)
    do i = 1, n
        b = chi(i)/step
        k = int(b)
        if (k < k_start) then
            S_K = State%rofChi(chi(i))
            u_chi = u_start*S_K**(l + 1)*(1 - series*S_K**2)
        else
            b = b - k
            a = 1 - b
            u_chi = a*u(k) + b*u(k + 1) + ((a**3 - a)*d2u(k) + (b**3 - b)*d2u(k + 1))/6
        end if
        weight(i) = weight(i)*u_chi/chi(i)
    end do

    end subroutine MultiplyPhi

    real(dl) function OnsetChi()
    ! Chi below which |phi| is less than about 1e-4 of its peak. Generalizes the flat rule x = L - c*L**(1/3),
    ! L = l + 1/2, by keeping the same WKB action below the turning point, expanded about that point.
    real(dl) :: sin_turn

    sin_turn = (l + 0.5_dl)/nu
    OnsetChi = max(0._dl, State%invsinfunc(sin_turn) - &
        curved_onset_width(j)/(nu*(1 - State%Ksign*sin_turn**2)**(1._dl/6)))

    end function OnsetChi

    end subroutine IntegrateNonFlatSources

    real(dl) function OpenBesselTableMaxEtak(lmax, base_etak) result(bessel_etak)
    integer, intent(in) :: lmax
    real(dl), intent(in) :: base_etak
    real(dl), parameter :: safety_margin = 10._dl
    real(dl) :: ell, chi_max, scale_x, curve_x

    ell = real(lmax, dl)

    ! Take the larger of the model-independent conservative bound and the
    ! actual comoving chi range for this specific run.
    chi_max = max(0.5_dl, State%tau0/State%curvature_radius)

    scale_x = 1.03_dl*base_etak
    curve_x = chi_max*sqrt(ell*(ell + 1._dl)/3._dl)

    bessel_etak = hypot(scale_x, curve_x) + safety_margin

    end function OpenBesselTableMaxEtak

    subroutine CalcScalCls(CTrans)
    type(ClTransferData) :: CTrans
    integer, parameter :: l_block = 32
    integer j, j1, j2, m, n, q_ix, w_ix, w_ix2, nout
    real(dl) weight, ell, ctnorm, dbletmp
    real(dl), allocatable :: ks(:), dlnks(:), pows(:)
    real(dl) fac(3 + State%num_redshiftwindows + State%CP%CustomSources%num_custom_sources)
    ! Each block of multipoles is accumulated in thread-private arrays and written once: accumulating in the shared
    ! arrays, whose first index is the multipole, made threads share cache lines
    real(dl) delta(l_block, size(fac)), sums(l_block, size(fac), size(fac))
    real(dl) cl(C_Temp:State%Scalar_C_last), cl_arr(CTrans%NumSources, CTrans%NumSources)
    real(dl) delta_lens_cmb(l_block)
    integer limber_min(size(fac), size(fac))
    logical is_cmb(size(fac)) ! T, E and custom sources
    logical lens_cmb
    integer nscal, i

    allocate(ks(CTrans%q%npoints), dlnks(CTrans%q%npoints), pows(CTrans%q%npoints))
    do q_ix = 1, CTrans%q%npoints
        if (State%flat) then
            ks(q_ix) = CTrans%q%points(q_ix)
            dlnks(q_ix) = CTrans%q%dpoints(q_ix)/CTrans%q%points(q_ix)
        else
            ks(q_ix) = sqrt(CTrans%q%points(q_ix)**2 - State%curv)
            dlnks(q_ix) = CTrans%q%dpoints(q_ix)*CTrans%q%points(q_ix)/ks(q_ix)**2
        end if
        pows(q_ix) = CP%InitPower%ScalarPower(ks(q_ix))
        if (global_error_flag /= 0) return
    end do

    lens_cmb = allocated(CTrans%Delta_lens_cmb)
    nout = min(CTrans%NumSources, 3)
    if (State%CP%Want_cl_2D_Array) nout = CTrans%NumSources - State%num_extra_redshiftwindows
    ! Pairs of sources use the direct Limber result (from CalcLimberScalCls) from index limber_min
    limber_min = huge(1)
    do w_ix2 = 1, nout
        is_cmb(w_ix2) = w_ix2 < 3 .or. w_ix2 > 3 + State%num_redshiftwindows
        if (is_cmb(w_ix2)) cycle
        do w_ix = 1, w_ix2
            if (w_ix < 3 .and. w_ix2 == 3) cycle
            if (CTrans%Limber_l_min(w_ix) /= 0 .and. CTrans%Limber_l_min(w_ix2) /= 0) &
                limber_min(w_ix, w_ix2) = max(CTrans%Limber_l_min(w_ix), CTrans%Limber_l_min(w_ix2))
        end do
    end do

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC, 1), PRIVATE(j, j1, j2, m, n, q_ix, w_ix, w_ix2), &
    !$OMP PRIVATE(weight, ell, ctnorm, dbletmp, delta, delta_lens_cmb, sums, fac, nscal, i, cl, cl_arr)
    do j1 = 1, CTrans%ls%nl, l_block
        j2 = min(j1 + l_block - 1, CTrans%ls%nl)
        ! Integrate dk/k Delta_l_q**2 * Power(k)
        sums = 0
        delta = 0
        delta_lens_cmb = 0
        n = min(j2, CTrans%max_index_nonlimber) - j1 + 1
        if (n > 0) then
            do q_ix = 1, CTrans%q%npoints
                weight = dlnks(q_ix)*pows(q_ix)
                do w_ix = 1, nout
                    call GetSourceDelta(w_ix, j1, n, q_ix, delta(1, w_ix))
                end do
                if (lens_cmb) delta_lens_cmb(1:n) = CTrans%Delta_lens_cmb(j1:j1 + n - 1, q_ix)
                do w_ix2 = 1, nout
                    do w_ix = 1, w_ix2
                        if (j1 >= limber_min(w_ix, w_ix2)) cycle
                        if (lens_cmb .and. w_ix2 == 3 .and. is_cmb(w_ix)) then
                            sums(:, w_ix, 3) = sums(:, w_ix, 3) + weight*delta(:, w_ix)*delta_lens_cmb
                        else if (lens_cmb .and. w_ix == 3 .and. is_cmb(w_ix2)) then
                            sums(:, 3, w_ix2) = sums(:, 3, w_ix2) + weight*delta_lens_cmb*delta(:, w_ix2)
                        else
                            sums(:, w_ix, w_ix2) = sums(:, w_ix, w_ix2) + weight*delta(:, w_ix)*delta(:, w_ix2)
                        end if
                    end do
                end do
            end do
        end if

        do j = j1, j2
            m = j - j1 + 1
            ell = real(CTrans%ls%l(j), dl)
            cl = iCl_scalar(j, :)
            cl(C_Temp) = sums(m, 1, 1)
            cl(C_E) = sums(m, 2, 2)
            cl(C_Cross) = sums(m, 1, 2)
            if (CTrans%NumSources > 2) then
                if (j < limber_min(3, 3)) cl(C_Phi) = sums(m, 3, 3)
                cl(C_PhiTemp) = sums(m, 1, 3)
                cl(C_PhiE) = sums(m, 2, 3)
            end if

            ! Output l(l+1)C_l/OutputDenominator
            ctnorm = (ell*ell - 1)*(ell + 2)*ell
            dbletmp = (ell*(ell + 1))/OutputDenominator*const_fourpi
            if (State%CP%Want_cl_2D_Array) then
                fac = 1
                fac(2) = sqrt(ctnorm)
                if (CTrans%NumSources > 2) then
                    fac(3) = sqrt(ell*(ell + 1)*CP%Alens) ! Changed Dec18 for consistency
                    do w_ix = 3 + State%num_redshiftwindows + 1, 3 + State%num_redshiftwindows &
                        + CP%CustomSources%num_custom_sources
                        nscal = CP%CustomSources%custom_source_ell_scales(w_ix - State%num_redshiftwindows - 3)
                        do i = 1, nscal
                            fac(w_ix) = fac(w_ix)*(ell + i)*(ell - i + 1)
                        end do
                        fac(w_ix) = sqrt(fac(w_ix))
                    end do
                end if

                cl_arr = iCl_Array(j, :, :)
                do w_ix2 = 1, nout
                    do w_ix = 1, w_ix2
                        if (j < limber_min(w_ix, w_ix2)) cl_arr(w_ix, w_ix2) = sums(m, w_ix, w_ix2)
                        cl_arr(w_ix, w_ix2) = cl_arr(w_ix, w_ix2)*fac(w_ix)*fac(w_ix2)*dbletmp
                        cl_arr(w_ix2, w_ix) = cl_arr(w_ix, w_ix2)
                    end do
                end do
            end if

            cl(C_Temp) = cl(C_Temp)*dbletmp
            cl(C_E) = cl(C_E)*dbletmp*ctnorm
            cl(C_Cross) = cl(C_Cross)*dbletmp*sqrt(ctnorm)
            if (CTrans%NumSources > 2) then
                cl(C_Phi) = CP%Alens*cl(C_Phi)*const_fourpi*ell**4
                ! The lensing power spectrum computed is l^4 C_l^{\phi\phi}
                ! We put pix extra factors of l here to improve interpolation in l
                cl(C_PhiTemp) = sqrt(CP%Alens)*cl(C_PhiTemp)*const_fourpi*ell**3
                ! Cross-correlation is CTrans%ls%l^3 C_l^{\phi T}
                cl(C_PhiE) = sqrt(CP%Alens)*cl(C_PhiE)*const_fourpi*ell**3*sqrt(ctnorm)
                ! Cross-correlation is CTrans%ls%l^3 C_l^{\phi E}
            end if
            iCl_scalar(j, :) = cl
            if (State%CP%Want_cl_2D_Array) iCl_Array(j, :, :) = cl_arr
        end do
    end do
    !$OMP END PARALLEL DO

    contains

    subroutine GetSourceDelta(w_ix, j1, n, q_ix, delta)
    ! Total transfer function of output source w_ix for n multipoles from index j1
    integer, intent(in) :: w_ix, j1, n, q_ix
    real(dl), intent(inout) :: delta(l_block)
    integer :: s_ix, nu

    ! Custom sources are after any magnification sources
    s_ix = w_ix
    if (w_ix > 3 + State%num_redshiftwindows) s_ix = w_ix + State%num_extra_redshiftwindows
    delta(1:n) = CTrans%Delta_p_l_k(s_ix, j1:j1 + n - 1, q_ix)
    if (w_ix > 3 .and. w_ix <= 3 + State%num_redshiftwindows) then
        associate(win => State%Redshift_W(w_ix - 3), l => CTrans%ls%l(j1:j1 + n - 1))
            if (win%kind == window_lensing) delta(1:n) = delta(1:n)/2*l*(l + 1._dl)
            ! want delta f/f - 2kappa; grad^2 = -l(l+1)
            if (win%kind == window_counts .and. CP%SourceTerms%counts_lensing) &
                delta(1:n) = delta(1:n) + l*(l + 1._dl)* &
                CTrans%Delta_p_l_k(3 + win%mag_index + State%num_redshiftwindows, j1:j1 + n - 1, q_ix)
        end associate
    end if
    if (State%closed) then
        ! cut off at nu = l + 1
        nu = nint(CTrans%q%points(q_ix)*State%curvature_radius)
        if (nu <= CTrans%ls%l(j1 + n - 1)) where (nu <= CTrans%ls%l(j1:j1 + n - 1)) delta(1:n) = 0
    end if

    end subroutine GetSourceDelta

    end subroutine CalcScalCls

    subroutine CalcVectorTensorCls(CTrans, vectors, iCl)
    ! C_l of vector or tensor modes
    type(ClTransferData), intent(in) :: CTrans
    logical, intent(in) :: vectors
    real(dl), intent(out) :: iCl(CTrans%ls%nl, CT_Temp:CT_Cross)
    integer j, q_ix
    real(dl) k, ell, norm, temp_fac, pol_fac
    real(dl) cl(CT_Temp:CT_Cross) ! thread-private accumulator (see CalcScalCls)
    real(dl) weights(CTrans%q%npoints)

    do q_ix = 1, CTrans%q%npoints
        k = CTrans%q%points(q_ix)
        weights(q_ix) = CTrans%q%dpoints(q_ix)/k
        if (.not. State%flat) then
            ! For closed tensors want Integral dnu/nu (nu^2-3)/(nu^2-1) Delta_l_k^2 P(k)
            weights(q_ix) = weights(q_ix)*(k**2 - 3*State%curv)/(k**2 - State%curv)
            k = sqrt(k**2 - 3*State%curv)
        end if
        if (vectors) then
            weights(q_ix) = weights(q_ix)*CP%InitPower%ScalarPower(k)
        else
            weights(q_ix) = weights(q_ix)*CP%InitPower%TensorPower(k)
        end if
        if (global_error_flag /= 0) return
    end do

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC, 4), PRIVATE(j, q_ix, ell, norm, temp_fac, pol_fac, cl)
    do j = 1, CTrans%ls%nl
        cl = 0
        do q_ix = 1, CTrans%q%npoints
            ! cut off at nu = l+1
            if (State%closed .and. nint(CTrans%q%points(q_ix)*State%curvature_radius) <= CTrans%ls%l(j)) cycle
            associate(delta => CTrans%Delta_p_l_k(:, j, q_ix))
                cl(CT_Temp:CT_B) = cl(CT_Temp:CT_B) + weights(q_ix)*delta(CT_Temp:CT_B)**2
                cl(CT_Cross) = cl(CT_Cross) + weights(q_ix)*delta(CT_Temp)*delta(CT_E)
            end associate
        end do

        ell = CTrans%ls%l(j)
        norm = ell*(ell + 1)/OutputDenominator*const_pi/4
        if (vectors) then
            norm = norm/2
            temp_fac = ell*(ell + 1)
            pol_fac = (ell + 2)*(ell - 1)
        else
            temp_fac = (ell**2 - 1)*(ell + 2)*ell
            pol_fac = merge(0, 1, CTrans%ls%l(j) == 1)
        end if
        cl(CT_Temp) = cl(CT_Temp)*norm*temp_fac
        cl(CT_E:CT_B) = cl(CT_E:CT_B)*norm*pol_fac
        cl(CT_Cross) = cl(CT_Cross)*norm*sqrt(temp_fac*pol_fac)
        iCl(j, :) = cl
    end do
    !$OMP END PARALLEL DO

    end subroutine CalcVectorTensorCls

    subroutine InterpolateCls
    implicit none
    integer i, j, n
    integer, dimension(2, 2), parameter :: ind = reshape([1, 3, 3, 2], shape(ind))
    ! use verbose form above for gfortran consistency  [[1,3],[3,2]]
    type(lSamples) :: lCMB

    ! Note using log interpolation is worse

    if (CP%WantScalars) then
        associate(lSet => State%CLdata%CTransScal%ls)
            ! Spectra of the CMB and custom sources (and their crosses with windows) are interpolated from the
            ! multipoles they would have without redshift windows, so they do not depend on the window-only samples
            ! (ResolveWindowBAO); only window x window and lensing potential x window spectra use all samples
            lCMB = lSet%CMBSamples()
            do i = C_Temp, State%Scalar_C_last
                call lCMB%InterpolateClArrTemplated(CMBSamples(iCl_scalar(:, i)), &
                    State%CLdata%Cl_scalar(lSet%lmin, i), lCMB%nl, i)
            end do

            if (State%CP%Want_cl_2D_Array) then
                ! (only T and E if there are no late-time sources)
                n = 2
                if (State%CLdata%CTransScal%NumSources > 2) &
                    n = 3 + State%num_redshiftwindows + CP%CustomSources%num_custom_sources
                do i = 1, n
                    do j = i, n
                        if (i < 3 .and. j < 3) then
                            State%CLdata%Cl_Scalar_Array(:, i, j) = State%CLdata%Cl_scalar(:, ind(i, j))
                        else if (i < 3 .or. j == 3 .or. j > 3 + State%num_redshiftwindows) then
                            ! (multipoles only added for windows are not integrated for the CMB or custom sources)
                            call lCMB%InterpolateClArr(CMBSamples(iCl_Array(:, i, j)), &
                                State%CLdata%Cl_Scalar_Array(lSet%lmin, i, j))
                        else
                            call lSet%InterpolateClArr(iCl_Array(1, i, j), &
                                State%CLdata%Cl_Scalar_Array(lSet%lmin, i, j))
                        end if
                        if (i /= j) State%CLdata%Cl_Scalar_Array(:, j, i) = State%CLdata%Cl_Scalar_Array(:, i, j)
                    end do
                end do
            end if
        end associate
    end if

    if (CP%WantVectors) then
        associate(ls => State%CLdata%CTransVec%ls)
            do i = C_Temp, CT_Cross
                call ls%InterpolateClArr(iCl_vector(1, i), State%CLdata%Cl_vector(ls%lmin, i))
            end do
        end associate
    end if

    if (CP%WantTensors) then
        associate(ls => State%CLdata%CTransTens%ls)
            do i = CT_Temp, CT_Cross
                call ls%InterpolateClArr(iCl_tensor(1, i), State%CLdata%Cl_tensor(ls%lmin, i))
            end do
        end associate
    end if

    contains

    function CMBSamples(iCl) result(res)
    real(dl), intent(in) :: iCl(:)
    real(dl), allocatable :: res(:)

    associate(lSet => State%CLdata%CTransScal%ls)
        if (allocated(lSet%cmb_ix)) then
            res = iCl(lSet%cmb_ix)
        else
            res = iCl
        end if
    end associate

    end function CMBSamples

    end subroutine InterpolateCls

    subroutine CAMBMain_Free
    ! Not needed, only used to clean up for mem leak testing
    if (allocated(iCl_scalar)) deallocate(iCl_scalar)
    if (allocated(iCl_vector)) deallocate(iCl_vector)
    if (allocated(iCl_tensor)) deallocate(iCl_tensor)
    if (allocated(iCl_Array)) deallocate(iCl_Array)
    if (allocated(TempSources)) deallocate(TempSources)
    if (allocated(ScaledSrcT)) deallocate(ScaledSrcT, ddScaledSrcT)
    if (allocated(window_qmax)) deallocate(window_qmax)
    if (allocated(window_qmax_l)) deallocate(window_qmax_l)
    if (allocated(window_q_resolved)) deallocate(window_q_resolved)
    if (allocated(l_sample_cmb)) deallocate(l_sample_cmb)
    if (allocated(curved_chi)) deallocate(curved_chi, curved_time_weight, curved_onset_width, &
        curved_step2, curved_angular_step2)

    end subroutine CAMBMain_Free

    end module CAMBmain
