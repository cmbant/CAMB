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
    !     For flat models the bessel functions are interpolated from a pre-computed table, for
    !     non-flat models the hyperspherical Bessel functions are computed by integrating their
    !     differential equation. Both phases ('Evolution' and 'Integration') can do separate
    !     wavenumbers in parallel.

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
    use Interpolation, only: cubic_spline_second_derivs
    use GaugeInterface
    use GaugeInterfaceBatch
    use HypersphericalBesselOlver, only: u_olver, OlverMode, olver_mode, u_olver_mode, phi_olver_mode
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
        real(dl) q, dq ! q value we are doing and delta q
        ! Contribution to C_l integral from this k
        real(dl), dimension(:, :), pointer :: Source_q => null()
        ! Interpolated sources for this k
        real(dl), dimension(:), pointer, contiguous :: phi_vals => null() ! workspace for non-flat integrals
        integer SourceSteps ! number of steps up to where source is zero
    end type IntegrationVars

    real(dl), dimension(:, :), allocatable :: iCl_scalar, iCl_vector, iCl_tensor
    ! Cls at the l values we actually compute,  iCl_xxx(l_index, Cl_type, initial_power_index)

    real(dl), dimension(:, :, :), allocatable :: iCl_Array
    ! Full covariance at each L (alternative more general arrangement to above)

    real(dl), parameter :: qmin0 = 0.1_dl

    real(dl), parameter :: NEARFLAT_TOL = 1e-3_dl ! determines whether near-flat approximations used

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
    ! largest k used for each number counts or 21cm window (by window index) at each sampled L, see GetLimberTransfers
    real(dl), allocatable :: window_qmax_l(:, :)
    ! k the time steps over each window are set for: lensing windows use the single-point Limber approximation above it
    real(dl), allocatable :: window_q_resolved(:)
    ! whether each multipole sample is used for the CMB spectra (false for those only added for redshift windows)
    logical, allocatable :: l_sample_cmb(:)

    ! Evaluate u_olver directly at each source time step, instead of Numerov stepping in chi,
    ! once a single time step would need at least this many Numerov substeps (one u_olver
    ! evaluation costs about the same as 13 substeps, and avoids accumulated phase drift).
    integer, parameter :: direct_olver_min_substeps = 10

    ! Number of consecutive wavenumbers integrated together in flat models
    integer, parameter :: flat_q_batch = 32

    type(TTimeSources), pointer :: ThisSources => null()
    type(TTimeSources), allocatable, target :: TempSources

    real(dl), dimension(:, :, :), pointer :: ScaledSrc => null() ! linear source with optional non-linear scaling
    ! Copy indexed (time, source, k), for unit stride in InterpolateSources, and its second derivatives in k. Unless
    ! large, these are kept for the next calculation, so may be larger than needed (allocating new memory each time is
    ! slow, especially with many threads on Windows).
    real(dl), dimension(:, :, :), allocatable :: ScaledSrcT, ddScaledSrcT

    ! Near-flat non-flat integration: chi = (tau0 - tau_n)/curvature_radius at the time steps, and the time
    ! integration weights dtau_n*chi/S_K(chi); the same for all k, so made once in TimeSourcesToCl
    real(dl), dimension(:), allocatable :: near_flat_chi, near_flat_time_weight

    integer n_source_points ! number of CL source wavenumbers (for use when calculated remaining non-CL transfers)

    procedure(state_function), private :: dtauda

    ! Cotangents for the transpose of TimeSourcesToCl up to the transfer functions (flat scalar models without redshift
    ! windows or custom sources), used by cmb_adjoint
    type TSourceAdjoint
        ! input: cotangent of the transfer functions Delta_p_l_k (source, l sample, integration k)
        real(dl), pointer, contiguous :: Delta(:, :, :) => null()
        ! output: cotangent of the linear sources ThisSources%LinearSrc (evolved k, source, time)
        real(dl), allocatable :: Sources(:, :, :)
        ! work: cotangent of the sources interpolated in k (time, source, evolved k) and of their second derivatives
        real(dl), allocatable, private :: T(:, :, :), dd(:, :, :)
    end type TSourceAdjoint

    public cmbmain, TimeSourcesToCl, ClTransferToCl, InitVars, GetTauStart, CAMBMain_Free ! InitVars for BAO hack
    public TSourceAdjoint, ScaleScalarCl, NonlinearScalarSources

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
                if (global_error_flag == 0) call DoSourcek(EV, q_ix)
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

    subroutine TimeSourcesToCl(ThisCT, adj)
    ! With adj, apply instead the transpose of the calculation of the transfer functions (ThisCT is then only used for
    ! its l samples and is otherwise overwritten)
    use, intrinsic :: iso_fortran_env, only: int64
    !$ use omp_lib, only: omp_get_max_threads
    type(ClTransferData) :: ThisCT
    type(TSourceAdjoint), intent(inout), optional :: adj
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
        ! (the transpose does not use the interpolated sources)
        if (.not. present(adj)) call InitSourceInterpolation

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

        ! Non-flat models only use the table for near-flat scalar integration (not for tensors)
        if (State%flat .or. CP%WantScalars) then
            spline_bessels_etak = max_bessels_etak
            if (State%flat .and. CP%WantScalars) then
                if (ThisSources%SourceNum == 3) then
                    ! No Bessel integration is done above the range needed for the CMB (see FlatSourceTransfers)
                    spline_bessels_etak = min(spline_bessels_etak, &
                        CMBIntegralMaxq(ThisCT%ls%l(max_bessels_l_index))*State%tau0 + 1)
                else if (allocated(window_qmax)) then
                    ! Above LensingOnlyWindowsMinq and window_q_resolved, only lensing kernels are active and use Limber
                    spline_bessels_etak = min(spline_bessels_etak, &
                        max(LensingOnlyWindowsMinq(0._dl), maxval(window_q_resolved))*State%tau0 + 1)
                end if
            end if
            if (.not. State%flat) then
                if (ThisSources%SourceNum == 3) spline_bessels_etak = min(spline_bessels_etak, &
                    CMBIntegralMaxq(ThisCT%ls%l(max_bessels_l_index))*State%tau0 + 1)
                spline_bessels_etak = ShiftedNuBesselTableMaxEtak(ThisCT%ls%l(max_bessels_l_index), spline_bessels_etak)
            end if
            call InitSpherBessels(ThisCT%ls, CP, max_bessels_l_index, spline_bessels_etak)
            if (.not. State%flat) then
                ! Near-flat non-flat integration evaluates the table along x at fixed l
                call MakeBesselHornerByL
                call SetNearFlatTimeWeights
            end if
        end if
        ! This is only slow if not called before with same (or higher) Max_l, Max_eta_k
        ! Preferably stick to Max_l being a multiple of 50

        call SetkValuesForInt(ThisCT)

        if (DebugMsgs .and. FeedbackLevel > 0) call WriteFormat('Set %d integration k values', ThisCT%q%npoints)

        if (present(adj)) call InitSourceAdjoint(ThisCT, adj)

        ! Begin k-loop and integrate Sources*Bessels over time
        if (State%flat) then
            ! (smaller batches if needed to share the work between many threads)
            nq = flat_q_batch
            !$ nq = max(4, min(nq, ThisCT%q%npoints/(8*omp_get_max_threads())))
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC)
            do q_ix = 1, ThisCT%q%npoints, nq
                if (global_error_flag == 0) &
                    call FlatSourceTransfers(ThisCT, q_ix, min(nq, ThisCT%q%npoints - q_ix + 1), adj)
            end do
            !$OMP END PARALLEL DO
            if (present(adj) .and. global_error_flag == 0) call TransposeSourceInterpolation(adj)
        else
            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC, 4)
            do q_ix = 1, ThisCT%q%npoints
                call SourceToTransfers(ThisCT, q_ix)
            end do ! q loop
            !$OMP END PARALLEL DO
        end if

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
        if (size(ScaledSrcT, kind=int64) > 5000000) deallocate(ScaledSrcT, ddScaledSrcT)
    end if

    ! Final calculations for CMB output unless want the Cl transfer functions only.
    if (.not. State%OnlyTransfer .and. .not. present(adj) .and. global_error_flag == 0) &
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
        call CalcVecCls(State%CLdata%CTransVec, GetInitPowerArrayVec)
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'CalcVecCls'
    end if

    if (CP%WantTensors .and. global_error_flag == 0) then
        allocate(iCl_tensor(State%CLdata%CTransTens%ls%nl, CT_Temp:CT_Cross), source=0._dl)
        call CalcTensCls(State%CLdata%CTransTens, GetInitPowerArrayTens)
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'CalcTensCls'
    end if

    if (global_error_flag == 0) then
        call State%CLdata%InitCls(State)
        ! Calculating Cls for every l.
        call InterpolateCls()
        if (DebugMsgs .and. FeedbackLevel > 0) write(*, *) 'InterplolateCls'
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
    integer ell, i, s_ix
    real(dl) Cl, reall, fac
    integer s_ix2, j, n
    type(LimberRec), pointer :: LimbRec, LimbRec2

    if (CTrans%NumSources < 3) return
    do i = 0, State%num_redshiftwindows
        s_ix = 3 + i
        if (CTrans%Limber_l_min(s_ix) /= 0) then
            do j = i, State%num_redshiftwindows
                s_ix2 = 3 + j
                if (CTrans%Limber_l_min(s_ix2) /= 0) then
                    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), &
                    !$OMP PRIVATE(Cl, ell, reall, fac, n, LimbRec, LimbRec2)
                    do ell = max(CTrans%Limber_l_min(s_ix), CTrans%Limber_l_min(s_ix2)), CTrans%ls%nl
                        ! Don't use associate to avoid ifort omp bug
                        LimbRec => CTrans%Limber_windows(s_ix, ell)
                        LimbRec2 => CTrans%Limber_windows(s_ix2, ell)
                        Cl = 0

                        do n = max(LimbRec%n1, LimbRec2%n1), min(LimbRec%n2, LimbRec2%n2)
                            ! Actually integral over chi; source has sqrt( chi dchi)
                            ! Same n corresponds to same k since ell fixed here
                            Cl = Cl + LimbRec%Source(n)*LimbRec2%Source(n)*CP%InitPower%ScalarPower(LimbRec%k(n))
                        end do
                        if (allocated(LimbRec%DensCorr) .and. allocated(LimbRec2%DensCorr)) then
                            ! Next-order Limber for the density terms, see GetLimberDensityCorrection
                            do n = max(LimbRec%n1, LimbRec2%n1, lbound(LimbRec%Dens, 1), lbound(LimbRec2%Dens, 1)), &
                                min(LimbRec%n2, LimbRec2%n2, ubound(LimbRec%Dens, 1), ubound(LimbRec2%Dens, 1))
                                Cl = Cl - (LimbRec%Dens(n)*LimbRec2%DensCorr(n) + &
                                    LimbRec%DensCorr(n)*LimbRec2%Dens(n))*CP%InitPower%ScalarPower(LimbRec%k(n))
                            end do
                        end if

                        reall = real(CTrans%ls%l(ell), dl)
                        fac = (2*const_pi**2)/const_fourpi/(reall + 0.5_dl)**3 ! fourpi because
                        ! multiplied by fourpi later
                        if (j >= 1) then
                            if (State%Redshift_W(j)%kind == window_lensing) &
                                fac = fac/2*reall*(reall + 1)
                        end if
                        if (i >= 1) then
                            if (State%Redshift_W(i)%kind == window_lensing) &
                                fac = fac/2*reall*(reall + 1)
                        end if
                        Cl = Cl*fac

                        if (j == 0 .and. i == 0) iCl_scalar(ell, C_Phi) = Cl
                        if (State%CP%Want_cl_2D_Array) then
                            iCl_Array(ell, s_ix, s_ix2) = Cl
                            if (i /= j) iCl_Array(ell, s_ix2, s_ix) = Cl
                        end if
                    end do
                    !$OMP END PARALLEL DO
                end if
            end do
        end if
    end do

    end subroutine CalcLimberScalCls

    subroutine GetLimberTransfers(ThisCT)
    type(ClTransferData), target :: ThisCT
    integer ell, ell_needed
    integer i, s_ix, s_ix_lens
    type(TRedWin), pointer :: W
    integer n1, n2, n, ell_limb
    real(dl) k, chi
    integer klo, khi
    real(dl) a0, b0, ho2o6, a03, b03, ho, reall
    integer ell_switch(State%num_redshiftwindows)
    type(LimberRec), pointer :: LimbRec
    integer nd1, nd2, s_dens
    logical next_order, low_switch, need_bessels
    real(dl), allocatable :: ddDens(:, :), LCorr(:, :), ddLCorr(:, :)

    call Init_Limber(ThisCT, State)

    if (.not. CP%SourceTerms%limber_windows .or. State%num_redshiftwindows == 0 &
        .and. CP%SourceTerms%limber_phi_lmin == 0) then
        ! The time steps of narrow windows only resolve a limited range of k also if no window is Limber
        ell_switch = ThisCT%ls%l(ThisCT%ls%nl)
        call SetWindowqmax(ThisCT, ell_switch)
        return
    end if

    ! Only if there are extra source windows. Note only flat models supported for sources.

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
        if (i == 0) then
            ell_limb = CP%SourceTerms%limber_phi_lmin
        else
            W => State%Redshift_W(i)
            s_dens = ThisSources%SourceNum + W%limber_dens_index
            next_order = W%limber_dens_index > 0 .and. s_dens <= size(ScaledSrc, 2)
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
            if (AccuracyTarget <= 0) &
                max_bessels_etak = max(max_bessels_etak, WindowKmaxForL(W, CP, ell_needed)*State%tau0)
        end if

        if (ThisCT%Limber_l_min(s_ix) /= 0) then
            s_ix_lens = 0
            if (i == 0) then
                n1 = State%TimeSteps%IndexOf(State%tau_maxvis)
                n2 = State%TimeSteps%npoints - 1
            else
                n1 = State%TimeSteps%IndexOf(W%tau_start)
                if (W%kind == window_lensing .or. W%kind == window_counts &
                    .and. CP%SourceTerms%counts_lensing) then
                    n2 = State%TimeSteps%npoints - 1
                else
                    n2 = min(State%TimeSteps%npoints - 1, State%TimeSteps%IndexOf(W%tau_end))
                end if
                if (W%kind == window_counts .and. CP%SourceTerms%counts_lensing) then
                    s_ix_lens = 3 + W%mag_index + State%num_redshiftwindows
                end if
            end if
            if (next_order) then
                allocate(LCorr(ThisSources%Evolve_q%npoints, nd1:nd2))
                allocate(ddLCorr, ddDens, mold=LCorr)
                call GetLimberDensityCorrection(s_dens, nd1, nd2, ddDens, LCorr, ddLCorr)
            end if

            !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), &
            !$OMP PRIVATE(LimbRec, reall, n, chi, k, klo, khi, ho, a0, b0, ho2o6, a03, b03)
            do ell = ThisCT%Limber_l_min(s_ix), ThisCT%ls%nl
                LimbRec => ThisCT%Limber_windows(s_ix, ell)
                LimbRec%n1 = n1
                LimbRec%n2 = n2
                reall = ThisCT%ls%l(ell)

                allocate(LimbRec%k(n1:n2))
                allocate(LimbRec%Source(n1:n2))

                do n = n1, n2
                    chi = (State%tau0 - State%TimeSteps%points(n))
                    k = (reall + 0.5_dl)/chi
                    LimbRec%k(n) = k
                    if (k < qmax) then
                        klo = ThisSources%Evolve_q%IndexOf(k)
                        khi = klo + 1
                        ho = ThisSources%Evolve_q%points(khi) - ThisSources%Evolve_q%points(klo)
                        a0 = (ThisSources%Evolve_q%points(khi) - k)/ho
                        b0 = (k - ThisSources%Evolve_q%points(klo))/ho
                        ho2o6 = ho**2/6
                        a03 = (a0**3 - a0)
                        b03 = (b0**3 - b0)

                        LimbRec%Source(n) = sqrt(chi*State%TimeSteps%dpoints(n))* &
                            (a0*ScaledSrc(klo, s_ix, n) + b0*ScaledSrc(khi, s_ix, n) + &
                            (a03*ddScaledSrcT(n, s_ix, klo) + b03*ddScaledSrcT(n, s_ix, khi))*ho2o6)
                        if (s_ix_lens > 0) then
                            LimbRec%Source(n) = LimbRec%Source(n) + reall*(reall + 1)* &
                                sqrt(chi*State%TimeSteps%dpoints(n))*(a0*ScaledSrc(klo, s_ix_lens, n) + &
                                b0*ScaledSrc(khi, s_ix_lens, n) + (a03*ddScaledSrcT(n, s_ix_lens, klo) + &
                                b03*ddScaledSrcT(n, s_ix_lens, khi))*ho2o6)
                        end if
                    else
                        LimbRec%Source(n) = 0
                    end if
                end do
                if (next_order) then
                    allocate(LimbRec%Dens(nd1:nd2), LimbRec%DensCorr(nd1:nd2), source=0._dl)
                    do n = nd1, nd2
                        chi = State%tau0 - State%TimeSteps%points(n)
                        k = (reall + 0.5_dl)/chi
                        if (k >= qmax) cycle
                        klo = ThisSources%Evolve_q%IndexOf(k)
                        khi = klo + 1
                        ho = ThisSources%Evolve_q%points(khi) - ThisSources%Evolve_q%points(klo)
                        a0 = (ThisSources%Evolve_q%points(khi) - k)/ho
                        b0 = (k - ThisSources%Evolve_q%points(klo))/ho
                        a03 = (a0**3 - a0)*ho**2/6
                        b03 = (b0**3 - b0)*ho**2/6
                        LimbRec%Dens(n) = sqrt(chi*State%TimeSteps%dpoints(n))* &
                            (a0*ScaledSrc(klo, s_dens, n) + b0*ScaledSrc(khi, s_dens, n) + &
                            a03*ddDens(klo, n) + b03*ddDens(khi, n))
                        LimbRec%DensCorr(n) = sqrt(State%TimeSteps%dpoints(n))*chi/(reall + 0.5_dl)**2* &
                            (a0*LCorr(klo, n) + b0*LCorr(khi, n) + a03*ddLCorr(klo, n) + b03*ddLCorr(khi, n))
                    end do
                end if
            end do
            !$OMP END PARALLEL DO
            if (next_order) deallocate(LCorr, ddLCorr, ddDens)
        else
            max_bessels_l_index = ThisCT%ls%nl
        end if
    end do

    call SetWindowqmax(ThisCT, ell_switch)

    end subroutine GetLimberTransfers

    subroutine SetWindowqmax(ThisCT, ell_switch)
    ! Set the ranges of k to which the window sources are integrated, for windows with Limber switches at ell_switch
    type(ClTransferData), intent(in) :: ThisCT
    integer, intent(in) :: ell_switch(State%num_redshiftwindows)
    real(dl) q_counts, q_lens
    integer i, ell, nl

    if (AccuracyTarget <= 0 .or. State%num_redshiftwindows == 0) return

    ! Number counts use the k range that the time steps of any of the windows resolve, and at least that of the CMB
    ! (for T x window and E x window, which do not use Limber); window_qmax_l then limits each window.
    ! Lensing windows and magnification go further, all to the largest of their WindowKmaxNonLimber: a lensing x
    ! magnification spectrum needs the full range of both below the higher of the two switches.
    ! Sources above their limit are zeroed in FlatSourceTransfers.
    q_counts = 0
    q_lens = 0
    allocate(window_q_resolved(State%num_redshiftwindows))
    do i = 1, State%num_redshiftwindows
        window_q_resolved(i) = WindowKmaxResolved(State%Redshift_W(i), ell_switch(i))
        q_counts = max(q_counts, window_q_resolved(i))
        if (State%Redshift_W(i)%kind == window_lensing .or. &
            State%Redshift_W(i)%kind == window_counts .and. CP%SourceTerms%counts_lensing) &
            q_lens = max(q_lens, WindowKmaxNonLimber(State%Redshift_W(i), CP, ell_switch(i)))
    end do
    if (CP%Want_CMB .or. CP%CustomSources%num_custom_sources > 0) &
        q_counts = max(q_counts, min(CP%Max_eta_k, &
        min(ThisCT%ls%l(ThisCT%ls%nl), 3000)*2.5_dl*CP%Accuracy%AccuracyBoost)/State%tau0)
    q_lens = max(min(q_lens, CP%Max_eta_k/State%tau0), q_counts)
    allocate(window_qmax(4:ThisSources%SourceNum), source=huge(1._dl))
    do i = 1, State%num_redshiftwindows
        associate(W => State%Redshift_W(i))
            window_qmax(3 + i) = merge(q_lens, q_counts, W%kind == window_lensing)
            if (W%kind == window_counts .and. CP%SourceTerms%counts_lensing) &
                window_qmax(3 + State%num_redshiftwindows + W%mag_index) = q_lens
        end associate
    end do
    max_bessels_etak = max(max_bessels_etak, maxval(window_qmax(4:ThisSources%NonCustomSourceNum))*State%tau0)

    ! The time steps over a window only resolve the k needed up to its own switch, so do not use the larger k
    ! range of other windows for it (which would add spurious power) at L below that. Above it the window is
    ! only needed for cross-spectra with windows with higher switches.
    ! (the same multipoles as Delta_p_l_k, see Init_ClTransfer)
    nl = min(max_bessels_l_index, ThisCT%ls%nl)
    allocate(window_qmax_l(State%num_redshiftwindows, nl), source=huge(1._dl))
    do i = 1, State%num_redshiftwindows
        if (State%Redshift_W(i)%kind == window_lensing) cycle
        do ell = 1, nl
            window_qmax_l(i, ell) = WindowKmaxResolved(State%Redshift_W(i), max(ThisCT%ls%l(ell), ell_switch(i)))
        end do
    end do

    end subroutine SetWindowqmax

    real(dl) function WindowKmaxResolved(W, ell) result(qmax_window)
    ! k for which the time steps over a window (at most sigma_tau/8) are known to be fine enough with Limber from ell:
    ! what they were set for (WindowKmaxForL), or 8/sigma_tau, above which the window has no radial modes
    type(TRedWin), intent(in) :: W
    integer, intent(in) :: ell

    qmax_window = WindowKmaxForL(W, CP, ell)
    if (W%kind /= window_lensing) qmax_window = max(qmax_window, 8*CP%Accuracy%AccuracyBoost/W%sigma_tau)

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

    subroutine SourceToTransfers(ThisCT, q_ix)
    ! Line of sight integration for one wavenumber in non-flat models (see FlatSourceTransfers for flat)
    type(ClTransferData), target :: ThisCT
    integer q_ix
    type(IntegrationVars) :: IV

    allocate(IV%Source_q(State%TimeSteps%npoints, ThisSources%SourceNum), IV%phi_vals(State%TimeSteps%npoints))

    call IntegrationVars_Init(IV)

    IV%q_ix = q_ix
    IV%q = ThisCT%q%points(q_ix)
    IV%dq = ThisCT%q%dpoints(q_ix)

    call InterpolateSources(IV)
    call DoSourceIntegration(IV, ThisCT)

    deallocate(IV%Source_q, IV%phi_vals)

    end subroutine SourceToTransfers

    subroutine InitTransfer
    integer nu, lastnu, ntodo, nq, q_ix, first_i, nlow, nclosed
    integer, parameter :: nu_closed_all = 20
    real(dl) q_closed
    real(dl) dlog_min, dlog_lowk1, dlog_lowk, d_osc, dlog_osc, dlog_highk, boost
    real(dl) amin, q_switch_lowk, q_switch_lowk1, q_switch_osc, q_switch_highk
    real(dl), dimension(:), allocatable :: q_transfer
    type(MatterTransferData), pointer :: MT
    real(dl) k_per_logint

    MT => State%MT
    if (CP%Transfer%kmax < 1e-4_dl) then
        call GlobalError('Transfer kmax must be at least 1e-4 /Mpc', error_unsupported_params)
        return
    end if
    if (CP%Transfer%k_per_logint == 0 .or. State%needs_good_pk_sampling) then
        ! Optimized spacing
        ! Large log spacing on superhorizon scales
        ! Linear spacing for horizon scales and first few baryon oscillations
        ! Log spacing for last few oscillations
        ! large log spacing for small scales
        ! All have at least k_per_logint steps per log k

        boost = CP%Accuracy%AccuracyBoost*CP%Accuracy%TransferkBoost
        k_per_logint = CP%Transfer%k_per_logint
        if (CP%Transfer%high_precision) boost = boost*1.5

        ! cap at kmax: InitVars starts the thermal history at GetTauStart(1.05*kmax) when no C_l are wanted
        q_switch_lowk1 = min(CP%Transfer%kmax, 0.7/State%taurst)
        dlog_lowk1 = max(2*boost, k_per_logint)

        q_switch_lowk = min(CP%Transfer%kmax, 8/State%taurst)
        dlog_lowk = max(8*boost*2.5, k_per_logint)

        q_switch_osc = min(CP%Transfer%kmax, 30/State%taurst)
        d_osc = 200*boost*1.8

        if (CP%Transfer%k_per_logint > 0) then
            ! only keep linear steps where smaller than needed for k_per_logint
            q_switch_lowk = min(q_switch_osc, max(q_switch_lowk, &
                1/d_osc/(exp(1./k_per_logint) - 1)))
        end if

        dlog_osc = max(17*boost, k_per_logint)
        q_switch_highk = min(CP%Transfer%kmax, 90/State%taurst)

        ! Then up to kmax
        dlog_highk = max(3*boost, k_per_logint)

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
        nq = int(log(max(CP%Transfer%kmax, amin)/amin)*max(d_osc, k_per_logint)) + 6 + nlow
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
        ntodo = MT%num_q_trans
        first_i = ntodo + 1
        n_source_points = ThisSources%Evolve_q%npoints

        do q_ix = 1, ntodo
            if (q_transfer(q_ix) > ThisSources%Evolve_q%Highest + 1d-4) then
                ! Feb13 fix for case with closed universe where qmax is not necessarily right quantized value
                !   if (q_transfer(q_ix) > qmax) then
                first_i = q_ix
                exit
            end if
        end do

        if (first_i > ntodo) then
            MT%num_q_trans = ThisSources%Evolve_q%npoints
        else
            MT%num_q_trans = ThisSources%Evolve_q%npoints + (ntodo - first_i + 1)
        end if
        call Transfer_Allocate(MT, State)

        MT%q_trans(1:n_source_points) = ThisSources%Evolve_q%points(1:n_source_points)
        if (MT%num_q_trans > n_source_points) then
            MT%q_trans(n_source_points + 1:MT%num_q_trans) = q_transfer(first_i:ntodo)
        end if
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

    subroutine DoSourcek(EV, q_ix)
    ! Vector or tensor sources of one mode (for scalars see ScalarSources)
    integer q_ix
    real(dl) taustart
    type(EvolutionVars) EV

    call SetModeEV(EV, ThisSources%Evolve_q%points(q_ix), q_ix, .false.)

    taustart = GetTauStart(EV%q)

    call GetNumEqns(EV)

    if (CP%WantVectors .and. global_error_flag == 0) call CalcVectorSources(EV, taustart)
    if (CP%WantTensors .and. global_error_flag == 0) call CalcTensorSources(EV, taustart)

    end subroutine DoSourcek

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
    if (coarse_rec .and. State%num_redshiftwindows > 0) then
        coarse_rec = AccuracyTarget > 0
        do itf = 1, State%num_redshiftwindows
            if (State%Redshift_W(itf)%kind == window_21cm) coarse_rec = .false.
        end do
    end if
    if (coarse_rec) then
        ! Max_eta_k is much larger than needed for the CMB temperature and polarization in order to get CMB lensing
        ! (or redshift window spectra) accurately. The lensing sources are smooth in time, and number count and
        ! lensing windows have their own time steps, so the time sampling of recombination only depends on the range
        ! needed for the CMB (with windows, changing CMB C_l by up to 1e-4).
        rec_qeta = min(maximum_qeta, max(20000._dl, 5._dl*maximum_l))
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
    ! AL:Changed Dec 2003, dtaurec feeds back into the non-flat integration via the step size
    ! dtau rec may be changed by Thermo_Init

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
    !     use a logarithmic spacing. closed case dealt with by SetClosedkValues

    SourceAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%SourcekAccuracyBoost
    highPrecisionTransferSources = AccuracyTarget > 0 .and. CP%Want_CMB .and. CP%WantScalars .and. CP%WantTransfer &
        .and. CP%Transfer%high_precision
    if (CP%WantScalars .and. CP%Reion%Reionization .and. CP%Accuracy%AccuratePolarization) then
        dlnk0 = 2._dl/10/SourceAccuracyBoost
        ! Need this to get accurate low l polarization
    else
        dlnk0 = 5._dl/10/SourceAccuracyBoost
        if (State%closed) dlnk0 = dlnk0/2
    end if

    if (CP%Accuracy%AccurateReionization) dlnk0 = dlnk0/2
    ! Low-l reionization polarization benefits from a modest cap on the low-k logarithmic source grid.
    if (AccuracyTarget > 0 .and. CP%Want_CMB .and. CP%WantScalars .and. CP%Reion%Reionization .and. &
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

        if (State%closed) call SetClosedkValuesFromArr(Evolve_q, .false.)
    end associate

    end subroutine SetkValuesForSources

    subroutine SetClosedkValuesFromArr(R, forInt)
    type(TRanges), intent(inout) :: R
    integer i, nu, lastnu, nmax
    ! nu = 3,4,5... in State%closed case, so set nearest integers from arr array
    logical, intent(in) :: forInt
    integer ix
    real(dl) dnu
    integer, allocatable :: nu_array(:)

    if (forInt .and. nint(R%points(1)*State%curvature_radius) <= 3) then
        ! quantization is important
        call R%Getdpoints(half_ends=.false.)
        R%dpoints = max(1, int(R%dpoints*State%curvature_radius + 0.02))
        lastnu = 2
        ix = 1
        dnu = R%dpoints(ix)
        nmax = 0
        lastnu = 2
        allocate(nu_array(R%npoints*2))
        do
            do while (R%dpoints(ix) == dnu .and. ix < R%npoints)
                ix = ix + 1
            end do
            do nu = lastnu + 1, nint(R%points(ix)*State%curvature_radius), nint(dnu)
                nmax = nmax + 1
                nu_array(nmax) = nu
            end do
            lastnu = nu_array(nmax) + nint(dnu) - 1
            if (ix == R%npoints) exit
            dnu = R%dpoints(ix)
        end do
        if (nint(R%points(R%npoints)*State%curvature_radius) > nu_array(nmax)) then
            nmax = nmax + 1
            nu_array(nmax) = nint(R%points(R%npoints)*State%curvature_radius)
        end if
        deallocate(R%points)
        allocate(R%points(nmax))
        R%points = nu_array(1:nmax)/State%curvature_radius
        deallocate(nu_array)
    else
        lastnu = 3
        nmax = 1

        do i = 2, R%npoints
            nu = nint(R%points(i)*State%curvature_radius)
            if (nu > lastnu) then
                nmax = nmax + 1
                lastnu = nu
                R%points(nmax) = nu/State%curvature_radius
            end if
        end do
        R%points(1) = 3/State%curvature_radius
    end if

    R%Lowest = R%points(1)
    R%Highest = R%points(nmax)
    R%npoints = nmax

    end subroutine SetClosedkValuesFromArr

    subroutine CalcTensorSources(EV, taustart)
    implicit none
    type(EvolutionVars) EV
    real(dl) tau, tol, tauend, taustart
    integer j, ind
    type(TRungeKutta75) :: rk
    real(dl) wt(EV%nvart, rk75_nwork), yt(EV%nvart)

    call initialt(EV, yt, taustart)

    tau = taustart
    ind = 1
    tol = base_tol/10/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)

    ! Begin timestep loop.
    do j = 2, State%TimeSteps%npoints
        tauend = State%TimeSteps%points(j)
        if (EV%q*tauend > max_etak_tensor) exit ! sources are initialized to zero
        call GaugeInterface_EvolveTens(EV, tau, yt, tauend, tol, ind, rk, wt)
        if (global_error_flag /= 0) return

        call outputt(EV, yt, EV%nvart, tau, ThisSources%LinearSrc(EV%q_ix, CT_Temp, j), &
            ThisSources%LinearSrc(EV%q_ix, CT_E, j), ThisSources%LinearSrc(EV%q_ix, CT_B, j))
    end do

    end subroutine CalcTensorSources

    subroutine CalcVectorSources(EV, taustart)
    implicit none
    type(EvolutionVars) EV
    real(dl) tau, tol, tauend, taustart
    integer j, ind
    type(TRungeKutta75) :: rk
    real(dl) wt(EV%nvarv, rk75_nwork), yv(EV%nvarv)

    call initialv(EV, yv, taustart)

    tau = taustart
    ind = 1
    tol = base_tol/10/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)

    ! Begin timestep loop.
    do j = 2, State%TimeSteps%npoints
        tauend = State%TimeSteps%points(j)
        if (EV%q*tauend > max_etak_vector) exit ! sources are initialized to zero
        call GaugeInterface_EvolveVec(EV, tau, yv, tauend, tol, ind, rk, wt)
        if (global_error_flag /= 0) return

        call outputv(EV, yv, EV%nvarv, tau, ThisSources%LinearSrc(EV%q_ix, CT_Temp, j), &
            ThisSources%LinearSrc(EV%q_ix, CT_E, j), ThisSources%LinearSrc(EV%q_ix, CT_B, j))
    end do

    end subroutine CalcVectorSources

    subroutine TransferOut
    ! Output transfer functions for k larger than used for C_l computation
    integer, allocatable :: batch_first(:), batch_n(:)
    integer nbatch, ib

    if (DebugMsgs .and. FeedbackLevel > 0) &
        call WriteFormat('Transfer k values: %d', State%MT%num_q_trans - n_source_points)

    call GetBatches(State%MT%q_trans(n_source_points + 1:State%MT%num_q_trans), .true., batch_first, batch_n, nbatch)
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

    subroutine GetBatches(q, TransferOnly, batch_first, batch_n, nbatch)
    ! Divide the modes with wavenumbers q into batches for batched evolution, batch_first and batch_n giving the
    ! first index and number of modes of each batch
    real(dl), intent(in) :: q(:)
    logical, intent(in) :: TransferOnly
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
    allocate(batch_first(size(q)), batch_n(size(q)))
    call MakeScalarBatches(keys, costs, q, batch_first, batch_n, nbatch)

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

    call GetBatches(ThisSources%Evolve_q%points(1:ThisSources%Evolve_q%npoints), .false., &
        batch_first, batch_n, nbatch)
    ntbatch = 0
    if (CP%WantTransfer) call GetBatches(State%MT%q_trans(n_source_points + 1:State%MT%num_q_trans), .true., &
        tbatch_first, tbatch_n, ntbatch)
    if (EvolutionStore%active) then
        if (allocated(EvolutionStore%batch)) deallocate(EvolutionStore%batch)
        allocate(EvolutionStore%batch(nbatch))
    end if
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(ib)
    do ib = 1, ntbatch + nbatch
        if (global_error_flag /= 0) cycle
        if (ib <= ntbatch) then
            call GetTransfer(n_source_points + tbatch_first(ib), tbatch_n(ib))
        else
            call CalcScalarSources(ib - ntbatch, batch_first(ib - ntbatch), batch_n(ib - ntbatch))
        end if
    end do
    !$OMP END PARALLEL DO

    end subroutine ScalarSources

    subroutine CalcScalarSources(ibatch, q_first, nmodes)
    ! Evolve the scalar modes with source wavenumbers q_first:q_first+nmodes-1 together, storing their sources and
    ! any transfer functions
    integer, intent(in) :: ibatch, q_first, nmodes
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
    if (EvolutionStore%active) then
        B%record => EvolutionStore%batch(ibatch)%modes
        rk%record => EvolutionStore%batch(ibatch)%modes%steps
    end if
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

    if (EvolutionStore%active) then
        associate(rec => EvolutionStore%batch(ibatch))
            nullify(B%record)
            call move_alloc(B, rec%final)
            rec%taustart = taustart
            rec%q_first = q_first
            rec%nmodes = nmodes
        end associate
    end if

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

    subroutine MakeNonlinearSources(keep_ratios)
    ! Scale lensing and any other source terms by non-linear scaling at each redshift and wavenumber.
    ! keep_ratios: use the ratios in State%CAMB_PK as they are
    use NonLinear
    logical, intent(in), optional :: keep_ratios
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
    if (.not. DefaultFalse(keep_ratios)) then
        ! Recalculate rather than use any cached ratios, since the transfer functions have just changed
        if (allocated(State%CAMB_PK)) deallocate(State%CAMB_PK)
        call Transfer_CacheNonLinRatios(State)
        if (global_error_flag /= 0) return
    end if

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

    subroutine NonlinearScalarSources(Scaled, keep_ratios)
    ! The saved scalar time sources with the non-linear lensing ratio applied, for the active State.
    ! keep_ratios: use the ratios in State%CAMB_PK as they are
    real(dl), intent(out) :: Scaled(:, :, :)
    logical, intent(in), optional :: keep_ratios

    ThisSources => State%ScalarTimeSources
    call MakeNonlinearSources(keep_ratios)
    if (global_error_flag == 0) Scaled = ScaledSrc
    if (associated(ScaledSrc)) then
        if (.not. associated(ScaledSrc, ThisSources%LinearSrc)) deallocate(ScaledSrc)
        nullify(ScaledSrc)
    end if

    end subroutine NonlinearScalarSources

    subroutine InitSourceInterpolation
    ! Get the second derivatives of the sources needed to interpolate them to other k-values.
    ! With points separated by h, interpolating splines are on average low by S''''*h^4/720. The C_l are integrals over
    ! many points, so most of their error is removed by adding this to S (with S'''' from differences of S'').
    ! Closed models only use integer q*curvature_radius, for which the average is smaller by 1 - 1/h**4 in these units.
    use MathUtils, only: cubic_spline_second_derivs_rows
    integer, parameter :: time_block = 64
    integer i, i1, i2, j, k, nq, nsrc, ntime
    real(dl) wm, wp

    nq = ThisSources%Evolve_q%npoints
    nsrc = ThisSources%SourceNum
    ntime = State%TimeSteps%npoints

    if (allocated(ScaledSrcT)) then
        if (any(shape(ScaledSrcT) < [ntime, nsrc, nq])) deallocate(ScaledSrcT, ddScaledSrcT)
    end if
    ! (some margin, as the sampling changes slightly with parameters)
    if (.not. allocated(ScaledSrcT)) allocate(ScaledSrcT(ntime + ntime/8, nsrc, nq + nq/8), &
        ddScaledSrcT(ntime + ntime/8, nsrc, nq + nq/8))

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), COLLAPSE(2), PRIVATE(i, i1, i2, j, k, wm, wp)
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
                call SourceSplineCorrection(k, wm, wp)
                do i = i1, i2
                    ScaledSrcT(i, j, k) = ScaledSrcT(i, j, k) + &
                        wm*ddScaledSrcT(i, j, k - 1) - (wm + wp)*ddScaledSrcT(i, j, k) + wp*ddScaledSrcT(i, j, k + 1)
                end do
            end do
        end do
    end do
    !$OMP END PARALLEL DO

    end subroutine InitSourceInterpolation

    subroutine SourceSplineCorrection(k, wm, wp)
    ! Weights of S'' at k - 1 and k + 1 (and minus their sum at k) added to the source at evolved wavenumber k, see
    ! InitSourceInterpolation
    integer, intent(in) :: k
    real(dl), intent(out) :: wm, wp
    real(dl) hm, hp, fac

    hm = ThisSources%Evolve_q%points(k) - ThisSources%Evolve_q%points(k - 1)
    hp = ThisSources%Evolve_q%points(k + 1) - ThisSources%Evolve_q%points(k)
    fac = hm**4 + hp**4
    if (State%closed) fac = fac - 2/State%curvature_radius**4
    fac = fac/(720*(hm + hp))
    wm = fac/hm
    wp = fac/hp

    end subroutine SourceSplineCorrection

    subroutine InitSourceAdjoint(ThisCT, adj)
    type(ClTransferData), intent(in) :: ThisCT
    type(TSourceAdjoint), intent(inout) :: adj
    integer k, nq, nsrc, ntime

    nq = ThisSources%Evolve_q%npoints
    nsrc = ThisSources%SourceNum
    ntime = State%TimeSteps%npoints
    if (.not. State%flat .or. .not. CP%WantScalars .or. nsrc > 3) then
        call GlobalError('Adjoint of the line of sight integral: only flat scalar models without window or ' // &
            'custom sources', error_unsupported_params)
        return
    end if
    if (size(adj%Delta, 1) /= nsrc .or. size(adj%Delta, 2) /= min(ThisCT%max_index_nonlimber, ThisCT%ls%nl) .or. &
        size(adj%Delta, 3) /= ThisCT%q%npoints) then
        call GlobalError('Adjoint of the line of sight integral: cotangent has the wrong shape', &
            error_unsupported_params)
        return
    end if
    if (allocated(adj%T)) deallocate(adj%T, adj%dd, adj%Sources)
    allocate(adj%T(ntime, nsrc, nq), adj%dd(ntime, nsrc, nq), adj%Sources(nq, nsrc, ntime))
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC)
    do k = 1, nq
        adj%T(:, :, k) = 0
        adj%dd(:, :, k) = 0
    end do
    !$OMP END PARALLEL DO

    end subroutine InitSourceAdjoint

    subroutine TransposeSourceInterpolation(adj)
    ! Transpose of InitSourceInterpolation, and of the non-linear lensing ratio (which is not differentiated)
    use MathUtils, only: cubic_spline_second_derivs_rows_adjoint
    type(TSourceAdjoint), intent(inout) :: adj
    integer, parameter :: time_block = 64
    integer i, i1, i2, j, k, nq, nsrc, ntime
    real(dl) wm, wp

    nq = ThisSources%Evolve_q%npoints
    nsrc = ThisSources%SourceNum
    ntime = State%TimeSteps%npoints

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), COLLAPSE(2), PRIVATE(i, i1, i2, j, k, wm, wp)
    do j = 1, nsrc
        do i1 = 1, ntime, time_block
            i2 = min(i1 + time_block - 1, ntime)
            do k = 2, nq - 1
                call SourceSplineCorrection(k, wm, wp)
                do i = i1, i2
                    adj%dd(i, j, k - 1) = adj%dd(i, j, k - 1) + wm*adj%T(i, j, k)
                    adj%dd(i, j, k) = adj%dd(i, j, k) - (wm + wp)*adj%T(i, j, k)
                    adj%dd(i, j, k + 1) = adj%dd(i, j, k + 1) + wp*adj%T(i, j, k)
                end do
            end do
            call cubic_spline_second_derivs_rows_adjoint(ThisSources%Evolve_q%points, nq, &
                size(adj%T, 1)*size(adj%T, 2), i2 - i1 + 1, adj%dd(i1, j, 1), adj%T(i1, j, 1))
        end do
    end do
    !$OMP END PARALLEL DO

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC), PRIVATE(i, j, k)
    do i = 1, ntime
        do j = 1, nsrc
            do k = 1, nq
                adj%Sources(k, j, i) = adj%T(i, j, k)
            end do
        end do
    end do
    !$OMP END PARALLEL DO
    if (.not. associated(ScaledSrc, ThisSources%LinearSrc)) then
        ! ScaledSrc = ratio*LinearSrc
        where (ThisSources%LinearSrc /= 0) adj%Sources = adj%Sources*ScaledSrc/ThisSources%LinearSrc
    end if

    end subroutine TransposeSourceInterpolation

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
    ! are scaled here.
    LowQIntBoost = IntSampleBoost
    if (AccuracyTarget > 0 .and. CP%Want_CMB .and. (CP%WantScalars .or. CP%WantTensors) .and. &
        CP%Accuracy%AccuratePolarization .and. CP%Accuracy%AccurateReionization) then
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
    ! Transfer functions oscillate in k with period 2*pi/tau0 (tau0 > DMt0 if closed). In closed models nu = q*R are
    ! integers, for curvature radius R: SetClosedkValuesFromArr rounds steps down, so uses every nu if dk*R < 2.
    dk0 = 1.8_dl/max(State%tau0, State%DMt0)/LowQIntBoost
    if (State%closed .or. State%num_redshiftwindows > 0) then
        dk = 1.875_dl/max(State%tau0, State%DMt0)/IntSampleBoost
    else
        ! The C_l integrand has period at least pi/tau0. The integral is accurate for any smaller step (aliasing starts
        ! at the period), so use 0.84 of it. Changes of integer step in closed models need shorter steps.
        ! (primordial power oscillating in k faster than cos(6000*k), for k in 1/Mpc, needs IntkAccuracyBoost > 1)
        dk = 2.625_dl/State%tau0/IntSampleBoost
    end if

    k_max_log = lognum*dk0
    k_max_0 = no*dk0

    q_win = huge(1._dl)
    if (State%num_redshiftwindows > 0) then
        ! Windows need a much finer step than 0.04 at high k. The C_l integrand of a narrow window at
        ! distance chi0 oscillates in k with period pi/chi0 (j_l(k chi0)^2), and is aliased to a constant
        ! when the step is a multiple of the period. dk is at most 0.6 of the period for any chi0 < tau0.
        ! Number count and 21cm windows (integrated up to q_win) allow a step of up to twice dk at the
        ! same fraction of their period (twice dk changes window C_l in tests at z <= 1.5 by < 3e-4 of
        ! sqrt(C_ii C_jj), and CMB C_l by < 1e-5). Above q_win, lensing windows and magnification are
        ! smooth in k, as are the CMB sources there, and use twice dk.
        dk2 = dk
        dk_lens = dk
        if (AccuracyTarget > 0) then
            dk_lens = 2*dk
            chi_max = 0
            if (CP%CustomSources%num_custom_sources > 0) chi_max = State%tau0
            do w_ix = 1, State%num_redshiftwindows
                if (State%Redshift_W(w_ix)%kind /= window_lensing) &
                    chi_max = max(chi_max, State%Redshift_W(w_ix)%chi0)
            end do
            dk2 = min(dk_lens, max(dk, 0.6_dl*const_pi/max(chi_max, 1._dl)/IntSampleBoost))
            if (allocated(window_qmax) .and. CP%CustomSources%num_custom_sources == 0) then
                q_win = 0
                do w_ix = 1, State%num_redshiftwindows
                    if (State%Redshift_W(w_ix)%kind /= window_lensing) &
                        q_win = max(q_win, window_qmax(3 + w_ix))
                end do
            end if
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
            ! magnification are integrated (to WindowKmaxNonLimber, for L below their Limber switch). Their
            ! broad kernels give transfer functions smooth in k: 4 times larger steps change C_l in tests by
            ! < 1e-6 of sqrt(C_ii C_jj) (40 times larger by 1e-4)
            q_lens_only = min(qmax_int, LensingOnlyWindowsMinq(max_k_dk))
            if (dk2 == dk_lens) q_win = q_lens_only
            q_win = max(max_k_dk, min(q_win, q_lens_only))
            if (q_win > max_k_dk) call ThisCT%q%Add_delta(max_k_dk, q_win, dk2)
            if (q_lens_only > q_win) call ThisCT%q%Add_delta(q_win, q_lens_only, dk_lens)
            if (qmax_int > q_lens_only) call ThisCT%q%Add_delta(q_lens_only, qmax_int, 4*dk_lens)
        end if
    end if

    call Init_ClTransfer(ThisCT)

    if (State%closed) then
        call SetClosedkValuesFromArr(ThisCT%q, .true.)
        ! half end at top for consistency with flat if tail not converged
        call ThisCT%q%Getdpoints(half_ends=.true.)
        ThisCT%q%dpoints(1) = 1/State%curvature_radius
        deallocate(ThisCT%Delta_p_l_k) ! Re-do this from Init_ClTransfer because number of points changed
        allocate(ThisCT%Delta_p_l_k(ThisCT%NumSources, &
            min(ThisCT%max_index_nonlimber, ThisCT%ls%nl), ThisCT%q%npoints))
        ThisCT%Delta_p_l_k = 0
    end if
    if (CP%WantScalars .and. State%num_redshiftwindows > 0 .and. CP%SourceTerms%limber_windows) &
        allocate(ThisCT%Delta_lens_cmb(size(ThisCT%Delta_p_l_k, 2), ThisCT%q%npoints), source=0._dl)
    call CorrectIntegrationWeights(ThisCT%q)

    end subroutine SetkValuesForInt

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
    ! Primordial bispectra use the transfer functions over the full range, not just where they contribute to C_l
    if (State%resolve_all_transfer_k) qmax_int = max(qmax_int, &
        max(850, l)*3*1.2_dl*CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost/State%tau0)

    end function CMBIntegralMaxq

    real(dl) function LensingOnlyWindowsMinq(qmin_cmb) result(q_lens_only)
    ! Wavenumber above which only lensing window and magnification sources are integrated: above the CMB sources'
    ! range (see FlatSourceTransfers, including the extended range at low L with narrow windows) and the window_qmax
    ! of all other windows. Huge without window_qmax (AccuracyTarget = 0).
    real(dl), intent(in) :: qmin_cmb
    real(dl) BessIntBoost
    integer w_ix

    q_lens_only = huge(1._dl)
    if (.not. allocated(window_qmax)) return
    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost
    q_lens_only = max(qmin_cmb, CMBIntegralMaxq(maximum_l), max(850, maximum_l)*3*BessIntBoost*1.2_dl/State%tau0)
    do w_ix = 1, State%num_redshiftwindows
        associate(W => State%Redshift_W(w_ix))
            if (W%kind == window_lensing) cycle
            q_lens_only = max(q_lens_only, window_qmax(3 + w_ix))
            if (W%kind == window_21cm .or. W%sigma_tau < 0.02_dl*W%chi0) &
                q_lens_only = max(q_lens_only, 850*3*max(BessIntBoost, 20._dl/max(1, CP%Min_l))*1.2_dl/State%tau0)
        end associate
    end do

    end function LensingOnlyWindowsMinq

    subroutine InterpolateSources(IV, steps_only)
    ! Interpolate the sources to wavenumber IV%q, or with steps_only just set the number of time steps used
    implicit none

    type(IntegrationVars), intent(inout) :: IV
    logical, intent(in), optional :: steps_only

    integer :: i, j
    integer :: klo, khi
    integer :: ntime, nsrc
    integer :: step, last

    real(dl) :: q, tau
    real(dl) :: ho2o6
    real(dl) :: a0, b0, a03, b03
    real(dl) :: max_etak
    real(dl), parameter :: eps_xf = 1.e-8_dl

    logical :: ignore_etak

    q = IV%q
    ntime = State%TimeSteps%npoints
    nsrc = size(IV%Source_q, 2)

    step = 2
    last = 1
    IV%SourceSteps = step

    if (ntime >= 2) then
        IV%Source_q(2:ntime, :) = 0._dl
    else
        return
    end if

    ! Determine active source type.
    ! This preserves the original overwrite order:
    ! tensors first, then vectors, then scalars.
    ignore_etak = .false.
    max_etak = 0._dl

    if (CP%WantScalars) then
        if (DebugEvolution .or. WantLateTime) then
            ignore_etak = .true.
        else
            max_etak = max_etak_scalar
        end if
    else if (CP%WantTensors) then
        max_etak = max_etak_tensor
    else if (CP%WantVectors) then
        max_etak = max_etak_vector
    end if

    call SourceInterpolationWeights(q, klo, khi, a0, b0, a03, b03, ho2o6)

    ! ------------------------------------------------------------------
    ! Interpolate source as a function of time for current q.
    !
    ! Because IV%Source_q(2:ntime,:) was already zeroed, only valid
    ! source rows need to be filled.
    !
    ! State%TimeSteps%points is monotonically increasing, so search back
    ! for the last time that satisfies the condition.
    ! ------------------------------------------------------------------
    do i = ntime, 2, -1
        tau = State%TimeSteps%points(i)
        if ((ignore_etak .or. q*tau < max_etak) .and. q*(State%tau0 - tau) > eps_xf) then
            step = i
            last = i
            exit
        end if
    end do

    IV%SourceSteps = step
    if (present(steps_only)) then
        if (steps_only) return
    end if

    do j = 1, nsrc
        do i = 2, last
            IV%Source_q(i, j) = a0*ScaledSrcT(i, j, klo) + b0*ScaledSrcT(i, j, khi) + &
                (a03*ddScaledSrcT(i, j, klo) + b03*ddScaledSrcT(i, j, khi))*ho2o6
        end do
    end do

    end subroutine InterpolateSources

    subroutine SourceInterpolationWeights(q, klo, khi, a0, b0, a03, b03, ho2o6)
    ! Evolved wavenumbers either side of q, and the cubic spline weights of the sources and their second derivatives
    real(dl), intent(in) :: q
    integer, intent(out) :: klo, khi
    real(dl), intent(out) :: a0, b0, a03, b03, ho2o6
    integer :: lo, hi, mid, npoints
    real(dl) :: ho

    associate(Evolve_q => ThisSources%Evolve_q)
        npoints = Evolve_q%npoints
        ! ------------------------------------------------------------------
        ! Thread-safe binary search for interpolation interval.
        ! Assumes Evolve_q%points is monotonically increasing.
        ! Clamp outside range to the nearest interval, matching typical
        ! interpolation-table behaviour.
        ! ------------------------------------------------------------------
        if (q <= Evolve_q%points(1)) then
            klo = 1
        else if (q >= Evolve_q%points(npoints)) then
            klo = npoints - 1
        else
            lo = 1
            hi = npoints

            do while (hi - lo > 1)
                mid = (lo + hi)/2

                if (q >= Evolve_q%points(mid)) then
                    lo = mid
                else
                    hi = mid
                end if
            end do

            klo = lo
        end if

        khi = klo + 1

        ho = Evolve_q%points(khi) - Evolve_q%points(klo)

        if (ho == 0._dl) then
            error stop 'InterpolateSources: duplicate Evolve_q points give zero interval'
        end if

        a0 = (Evolve_q%points(khi) - q)/ho
        b0 = (q - Evolve_q%points(klo))/ho
    end associate

    ho2o6 = ho*ho/6._dl

    a03 = a0*a0*a0 - a0
    b03 = b0*b0*b0 - b0

    end subroutine SourceInterpolationWeights

    subroutine IntegrationVars_Init(IV)
    type(IntegrationVars), intent(inout) :: IV

    IV%Source_q(1, :) = 0
    IV%Source_q(State%TimeSteps%npoints, :) = 0
    IV%Source_q(State%TimeSteps%npoints - 1, :) = 0

    end subroutine IntegrationVars_Init

    subroutine SetNearFlatTimeWeights
    integer :: n
    real(dl) :: chi

    if (allocated(near_flat_chi)) deallocate(near_flat_chi, near_flat_time_weight)
    allocate(near_flat_chi(State%TimeSteps%npoints), near_flat_time_weight(State%TimeSteps%npoints))
    do n = 1, State%TimeSteps%npoints
        chi = (State%tau0 - State%TimeSteps%points(n))/State%curvature_radius
        near_flat_chi(n) = chi
        if (abs(chi) < 1.e-8_dl) then
            near_flat_time_weight(n) = State%TimeSteps%dpoints(n)
        else
            near_flat_time_weight(n) = State%TimeSteps%dpoints(n)*chi/State%rofChi(chi)
        end if
    end do

    end subroutine SetNearFlatTimeWeights

    subroutine DoSourceIntegration(IV, ThisCT) ! for particular wave number q
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer j, ll, llmax
    real(dl) nu, chi_full_max
    real(dl) :: near_flat_boost
    real(dl) :: sixpibynu
    logical :: use_near_flat_gate, use_shifted_nu_near_flat

    nu = IV%q*State%curvature_radius
    sixpibynu = 6._dl*const_pi/nu
    chi_full_max = (State%tau0 - State%TimeSteps%points(2))/State%curvature_radius
    near_flat_boost = NearFlatIntegrationBoost()

    if (State%closed) then
        if (nu < 20 .or. State%tau0/State%curvature_radius + sixpibynu > const_pi/2) then
            llmax = nint(nu) - 1
        else
            llmax = nint(nu*State%rofChi(State%tau0/State%curvature_radius + sixpibynu))
            llmax = min(llmax, nint(nu) - 1) ! nu >= l+1
        end if
    else
        llmax = nint(IV%q*State%DMt0)
        if (llmax < 15) then
            llmax = 17 ! AL Sept2010 changed from 15 to get l=16 smooth
        else
            llmax = nint(nu*State%rofChi(State%tau0/State%curvature_radius + sixpibynu))
        end if
    end if

    do j = 1, ThisCT%ls%nl
        ll = ThisCT%ls%l(j)
        if (ll > llmax) exit
        if (enable_olver_source_integration .and. CP%WantScalars .and. ThisSources%SourceNum <= 3) then
            call DoCurvedOlverIntegration(IV, ThisCT, j, ll, nu)
            cycle
        end if
        use_shifted_nu_near_flat = .false.
        use_near_flat_gate = CP%WantScalars .and. ThisSources%SourceNum <= 3 .and. &
            enable_do_near_flat_integration .and. &
            UseNearFlatSmallChiApprox(ll, nu, chi_full_max, near_flat_boost)
        if (use_near_flat_gate) then
            use_shifted_nu_near_flat = enable_shifted_nu_scalar_approx .and. &
                UseShiftedNuNearFlatIntegration(ll, nu, chi_full_max, near_flat_boost)
            use_near_flat_gate = use_shifted_nu_near_flat .or. enable_near_flat_smallchi_integration
        end if

        if (use_near_flat_gate) then
            if (use_shifted_nu_near_flat) then
                call DoNearFlatIntegration(IV, ThisCT, j, ll, nu, near_flat_time_weight(1:IV%SourceSteps))
            else
                call DoNearFlatSmallChiIntegration(IV, ThisCT, j, ll, nu, near_flat_time_weight(1:IV%SourceSteps), &
                    near_flat_chi(1:IV%SourceSteps))
            end if
        else if (CP%WantScalars) then
            call IntegrateScalarSourcesBessels(IV, ThisCT, j, ll, nu)
        else
            call IntegrateTensorSourcesBessels(IV, ThisCT, j, ll, nu)
        end if
    end do ! j loop

    end subroutine DoSourceIntegration

    real(dl) function NearFlatIntegrationBoost() result(boost_scale)

    boost_scale = max(CP%Accuracy%NonFlatIntAccuracyBoost*CP%Accuracy%AccuracyBoost, 1._dl)

    end function NearFlatIntegrationBoost

    logical function UseShiftedNuNearFlatIntegration(l, nu, chi_max, boost_scale) result(use_shifted_nu)
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, chi_max
    real(dl), intent(in) :: boost_scale
    integer ell2
    real(dl) :: ell, alpha, tmax
    real(dl) :: arg_err, amp_err, err_shift

    ell2 = l*(l + 1)
    ell = sqrt(real(ell2, dl))
    alpha = nu/ell

    tmax = alpha*chi_max

    ! Residual after absorbing the constant Olver-map correction into F0.
    arg_err = ell*tmax**3/(90._dl*alpha**4)
    amp_err = tmax**2/(180._dl*alpha**4)
    err_shift = 0.5_dl*arg_err + amp_err

    use_shifted_nu = (err_shift < NEARFLAT_TOL/boost_scale)

    end function UseShiftedNuNearFlatIntegration

    logical function UseNearFlatSmallChiApprox(l, nu, chi_max, boost_scale) result(use_smallchi)
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, chi_max
    real(dl), intent(in) :: boost_scale

    real(dl) :: alpha_gate, smallchi_metric

    alpha_gate = nu/real(l, dl)
    smallchi_metric = real(l, dl)**2*chi_max**7/nu
    use_smallchi = (alpha_gate > 2.5_dl .or. (l >= 50 .and. alpha_gate > 1._dl)) .and. &
        smallchi_metric < 0.1_dl/boost_scale

    end function UseNearFlatSmallChiApprox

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
    ! use **0.5 to at least give some sensitivity to Limber effects
    ! Could be lower but care with phi-T correlation at lower L
    UseLimberCMB = l > 400*(CP%Accuracy%AccuracyBoost*CP%Accuracy%LimberBoost)**0.5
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
    real(dl) :: J_l
    real(bessel_kind) :: a2
    integer :: n, m, ix

    t1 = 0
    t2 = 0
    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        !$OMP SIMD PRIVATE(J_l)
        do m = 1, bessel_block
            J_l = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
            t1(m) = t1(m) + src(1, n)*J_l
            t2(m) = t2(m) + src(2, n)*J_l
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
    do n = 1, nsteps
        do m = 1, bessel_block
            t(m) = t(m) + src(n)*J_all(m, n)
        end do
    end do
    total = t

    end function IntegrateBlock

    pure subroutine IntegrateBlock3Transpose(nsteps, horner, bes_index, weight, sum_bar, src_bar)
    ! Transpose of IntegrateBlock3: add to the cotangent of the sources at each time step that of the block of sums
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps), sum_bar(bessel_block, 3)
    real(dl), intent(inout) :: src_bar(3, nsteps)
    real(dl) :: x1, x2, x3
    real(bessel_kind) :: a2, J_l(bessel_block)
    integer :: n, m, ix

    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        !$OMP SIMD
        do m = 1, bessel_block
            J_l(m) = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
        end do
        x1 = 0
        x2 = 0
        x3 = 0
        !$OMP SIMD REDUCTION(+:x1, x2, x3)
        do m = 1, bessel_block
            x1 = x1 + sum_bar(m, 1)*J_l(m)
            x2 = x2 + sum_bar(m, 2)*J_l(m)
            x3 = x3 + sum_bar(m, 3)*J_l(m)
        end do
        src_bar(1, n) = src_bar(1, n) + x1
        src_bar(2, n) = src_bar(2, n) + x2
        src_bar(3, n) = src_bar(3, n) + x3
    end do

    end subroutine IntegrateBlock3Transpose

    pure subroutine IntegrateBlock2Transpose(nsteps, horner, bes_index, weight, sum_bar, src_bar)
    ! As IntegrateBlock3Transpose, for two sources (the transpose of IntegrateBlock2)
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps), sum_bar(bessel_block, 2)
    real(dl), intent(inout) :: src_bar(3, nsteps)
    real(dl) :: x1, x2
    real(bessel_kind) :: a2, J_l(bessel_block)
    integer :: n, m, ix

    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        !$OMP SIMD
        do m = 1, bessel_block
            J_l(m) = horner(m, 1, ix) + a2*(horner(m, 2, ix) + a2*(horner(m, 3, ix) + a2*horner(m, 4, ix)))
        end do
        x1 = 0
        x2 = 0
        !$OMP SIMD REDUCTION(+:x1, x2)
        do m = 1, bessel_block
            x1 = x1 + sum_bar(m, 1)*J_l(m)
            x2 = x2 + sum_bar(m, 2)*J_l(m)
        end do
        src_bar(1, n) = src_bar(1, n) + x1
        src_bar(2, n) = src_bar(2, n) + x2
    end do

    end subroutine IntegrateBlock2Transpose

    pure subroutine IntegrateRangeTranspose(three, first, last, horner, bes_index, weight, sum_bar, src_bar)
    ! Transpose of the integration of one block of multipoles over time steps first to last
    logical, intent(in) :: three
    integer, intent(in) :: first, last, bes_index(*)
    real(bessel_kind), intent(in) :: horner(bessel_block, 4, *)
    real(dl), intent(in) :: weight(*), sum_bar(bessel_block, 3)
    real(dl), intent(inout) :: src_bar(3, *)

    if (last < first) return
    if (three) then
        call IntegrateBlock3Transpose(last - first + 1, horner, bes_index(first), weight(first), sum_bar, &
            src_bar(1, first))
    else
        call IntegrateBlock2Transpose(last - first + 1, horner, bes_index(first), weight(first), sum_bar, &
            src_bar(1, first))
    end if

    end subroutine IntegrateRangeTranspose

    pure subroutine IntegrateBlockPairTranspose(nsteps, horner1, horner2, bes_index, weight, sum_bar, src_bar, three)
    ! As IntegrateBlock3Transpose, or IntegrateBlock2Transpose if not three, for two blocks of multipoles at the same
    ! time steps: their products are added before summing over the multipoles
    integer, intent(in) :: nsteps, bes_index(nsteps)
    real(bessel_kind), intent(in) :: horner1(bessel_block, 4, *), horner2(bessel_block, 4, *)
    real(dl), intent(in) :: weight(nsteps), sum_bar(bessel_block, 3, 2)
    real(dl), intent(inout) :: src_bar(3, nsteps)
    logical, intent(in) :: three
    real(dl) :: x1, x2, x3
    real(dl), dimension(bessel_block) :: t1, t2, t3
    real(bessel_kind) :: a2, J1(bessel_block), J2(bessel_block)
    integer :: n, m, ix

    do n = 1, nsteps
        ix = bes_index(n)
        a2 = real(weight(n), bessel_kind)
        !$OMP SIMD
        do m = 1, bessel_block
            J1(m) = horner1(m, 1, ix) + a2*(horner1(m, 2, ix) + a2*(horner1(m, 3, ix) + a2*horner1(m, 4, ix)))
            J2(m) = horner2(m, 1, ix) + a2*(horner2(m, 2, ix) + a2*(horner2(m, 3, ix) + a2*horner2(m, 4, ix)))
        end do
        !$OMP SIMD
        do m = 1, bessel_block
            t1(m) = sum_bar(m, 1, 1)*J1(m) + sum_bar(m, 1, 2)*J2(m)
            t2(m) = sum_bar(m, 2, 1)*J1(m) + sum_bar(m, 2, 2)*J2(m)
        end do
        x1 = 0
        x2 = 0
        !$OMP SIMD REDUCTION(+:x1, x2)
        do m = 1, bessel_block
            x1 = x1 + t1(m)
            x2 = x2 + t2(m)
        end do
        src_bar(1, n) = src_bar(1, n) + x1
        src_bar(2, n) = src_bar(2, n) + x2
        if (three) then
            !$OMP SIMD
            do m = 1, bessel_block
                t3(m) = sum_bar(m, 3, 1)*J1(m) + sum_bar(m, 3, 2)*J2(m)
            end do
            x3 = 0
            !$OMP SIMD REDUCTION(+:x3)
            do m = 1, bessel_block
                x3 = x3 + t3(m)
            end do
            src_bar(3, n) = src_bar(3, n) + x3
        end if
    end do

    end subroutine IntegrateBlockPairTranspose

    subroutine FlatSourceTransfers(ThisCT, q_first, nq, adj)
    ! Flat line of sight integration for nq consecutive wavenumbers, for all types of source.
    ! Sources 1 and 2 are the scalar temperature and E polarization, or tensor/vector sources, and source 3 if present
    ! is the third tensor/vector source or the lensing potential. For scalars these can be followed by redshift window
    ! sources (with any magnification sources after the other windows) and custom sources.
    ! Integrals are done for a block of multipoles at a time, with a common range of time steps. Most of the time is
    ! spent reading the Bessel table, so the loop over blocks is outside the loop over wavenumbers: neighbouring
    ! wavenumbers use nearby parts of the table for the same block.
    ! With adj, apply instead the transpose of the integration (TransposeBatch), using the same ranges.
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: q_first, nq
    type(TSourceAdjoint), intent(inout), optional :: adj
    integer :: source_steps(nq)
    type(IntegrationVars) :: IV
    integer :: i, j, jb, j1, j2, m, n, n1, s_ix, llmax, nl_max, nsource, first_custom, nwin, j_win_need
    integer :: ls(max_bessels_l_index)
    integer :: nl(nq) ! multipoles up to index nl contribute
    integer, dimension((max_bessels_l_index - 1)/bessel_block + 1, nq) :: n_start, n_start_win, n_end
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
    real(dl) :: BessIntBoost, BessIntBoostL, tail_lmax, tau, fac
    logical :: scalar_lens, lens_cmb, narrow_window, used, any_cmb

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost
    nsource = ThisSources%SourceNum
    scalar_lens = CP%WantScalars .and. nsource >= 3
    lens_cmb = scalar_lens .and. allocated(ThisCT%Delta_lens_cmb)
    first_custom = 4
    if (nsource > 3) first_custom = ThisSources%NonCustomSourceNum + 1
    nl_max = max_bessels_l_index
    ls = ThisCT%ls%l(1:nl_max)

    nwin = State%TimeSteps%npoints + 1
    tail_lmax = 0
    narrow_window = .false.
    if (first_custom > 4) then
        nwin = State%TimeSteps%IndexOf(State%ThermoData%tau_start_redshiftwindows)
        tail_lmax = 20
        do i = 1, State%num_redshiftwindows
            associate(win => State%Redshift_W(i))
                if (win%kind == window_21cm) then
                    narrow_window = .true.
                    tail_lmax = 160
                else if (win%kind /= window_lensing .and. win%chi0 > 0._dl .and. win%sigma_tau > 0._dl) then
                    tail_lmax = max(tail_lmax, min(160._dl, 4._dl*win%chi0/win%sigma_tau))
                    if (win%sigma_tau < 0.02_dl*win%chi0) narrow_window = .true.
                end if
            end associate
        end do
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
            BessIntBoostL = BessIntBoost
            ! Very narrow redshift windows need a minimum tail at low l
            if (narrow_window) BessIntBoostL = max(BessIntBoost, 20._dl/ls(j))
            if (tail_lmax > 0) x_end(j) = max(x_end(j), &
                80*ls(j)*BessIntBoostL*max(1._dl, min(8._dl, tail_lmax/ls(j))))
            ! Only do the integral if any useful contribution to the CMB, or large scale effects
            ! (the Bessel table is capped at this range in TimeSourcesToCl: change both together)
            if (nsource == 3) then
                qmax_int(j) = CMBIntegralMaxq(ls(j))
            else
                qmax_int(j) = max(CMBIntegralMaxq(ls(j)), max(850, ls(j))*3*BessIntBoostL/State%tau0*1.2)
            end if
            qmax_lens(j) = min(qmax_int(j), max(850, ls(j))*3*BessIntBoost/State%tau0*1.2, LensingResolvedq())
            if (.not. UseLimberCMB(ls(j))) qmax_lens_cmb(j) = qmax_lens(j)
            if (UseLimber(ls(j))) qmax_lens(j) = 0
        end if
    end do
    if (full_bessel_integration) x_end = 1e30_dl

    allocate(bes_index(State%TimeSteps%npoints, nq), left_weight(State%TimeSteps%npoints, nq))
    allocate(IV%Source_q(State%TimeSteps%npoints, nsource), src3(3, State%TimeSteps%npoints, nq))
    allocate(src(State%TimeSteps%npoints, 4:nsource, nq), J_all(bessel_block, State%TimeSteps%npoints))

    do i = 1, nq
        call SetSources(i)
        call SetRanges(i)
        source_steps(i) = IV%SourceSteps
        if (present(adj)) cycle
        if (scalar_lens) call LimberSources(i)
        do s_ix = 1, min(nsource, 3)
            src3(s_ix, :, i) = IV%Source_q(:, s_ix)*State%TimeSteps%dpoints
        end do
        do s_ix = 4, nsource
            src(:, s_ix, i) = IV%Source_q(:, s_ix)*State%TimeSteps%dpoints
        end do
    end do
    deallocate(IV%Source_q)
    if (present(adj)) then
        call TransposeBatch
        return
    end if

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
                    call IntegrateBlock2(n, bessel_horner(1, 1, 1, jb), bes_index(n1, i), left_weight(n1, i), &
                        src3(1, n1, i), sums(1, 1), sums(1, 2))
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
                ThisCT%Delta_p_l_k(4:3 + State%num_redshiftwindows, :, q_first + i - 1) = 0
        end do
    end if

    contains

    subroutine TransposeBatch
    ! Transpose of the integration, of LimberSources and of InterpolateSources for this batch of wavenumbers
    real(dl), allocatable :: Sbar(:, :, :), T(:, :, :), dd(:, :, :)
    real(dl) :: cbar(bessel_block, 3, 2), x, a0, b0, a03, b03, ho2o6, x1, x2
    integer :: i, jb, j, j1, j2, k, m, n, tn, s_ix, q_ix, klo, khi, k1, k2, nt, n1(2), n2(2), lo, hi
    logical :: three

    nt = State%TimeSteps%npoints
    call SourceInterpolationWeights(ThisCT%q%points(q_first), k1, khi, a0, b0, a03, b03, ho2o6)
    call SourceInterpolationWeights(ThisCT%q%points(q_first + nq - 1), klo, k2, a0, b0, a03, b03, ho2o6)
    allocate(Sbar(3, nt, nq), T(nt, nsource, k1:k2), dd(nt, nsource, k1:k2))
    T = 0
    dd = 0
    Sbar = 0
    ! (the loop over blocks, here pairs of blocks, outside that over wavenumbers as in the forward integration)
    do jb = 1, (maxval(nl) - 1)/bessel_block + 1, 2
        do i = 1, nq
            q_ix = q_first + i - 1
            ! cotangents of the sums of each block, and its range of time steps (empty if not used)
            cbar = 0
            three = .false.
            do k = 1, 2
                n1(k) = 1
                n2(k) = 0
                j1 = (jb + k - 2)*bessel_block + 1
                j2 = min((jb + k - 1)*bessel_block, nl(i))
                if (j1 > j2) cycle
                if (.not. any(do_cmb(j1:j2, i))) cycle
                n1(k) = n_start(jb + k - 1, i)
                n2(k) = n_end(jb + k - 1, i)
                if (nsource == 3) three = three .or. .not. all(limber_phi(j1:j2, i))
                do j = j1, j2
                    m = j - j1 + 1
                    if (.not. do_cmb(j, i)) cycle
                    if (l_sample_cmb(j)) cbar(m, 1:2, k) = adj%Delta(1:2, j, q_ix)
                    if (nsource >= 3) then
                        if (.not. limber_phi(j, i)) cbar(m, 3, k) = adj%Delta(3, j, q_ix)
                    end if
                end do
            end do
            ! time steps used by both blocks together, and then by one only
            lo = max(n1(1), n1(2))
            hi = min(n2(1), n2(2))
            if (hi >= lo) call IntegrateBlockPairTranspose(hi - lo + 1, bessel_horner(1, 1, 1, jb), &
                bessel_horner(1, 1, 1, jb + 1), bes_index(lo, i), left_weight(lo, i), cbar, Sbar(1, lo, i), three)
            do k = 1, 2
                if (n2(k) < n1(k)) cycle
                call IntegrateRangeTranspose(three, n1(k), merge(min(n2(k), lo - 1), n2(k), hi >= lo), &
                    bessel_horner(1, 1, 1, jb + k - 1), bes_index(1, i), left_weight(1, i), cbar(1, 1, k), &
                    Sbar(1, 1, i))
                if (hi >= lo) call IntegrateRangeTranspose(three, max(n1(k), hi + 1), n2(k), &
                    bessel_horner(1, 1, 1, jb + k - 1), bes_index(1, i), left_weight(1, i), cbar(1, 1, k), &
                    Sbar(1, 1, i))
            end do
        end do
    end do
    do i = 1, nq
        q_ix = q_first + i - 1
        do tn = 1, nt
            Sbar(:, tn, i) = Sbar(:, tn, i)*State%TimeSteps%dpoints(tn)
        end do
        ! Limber approximation, as LimberSources
        if (scalar_lens) then
            n = nt - 1
            do j = 1, nl(i)
                if (.not. limber_phi(j, i)) cycle
                tau = State%tau0 - (ls(j) + 0.5_dl)/ThisCT%q%points(q_ix)
                if (tau >= State%TimeSteps%Highest .or. tau <= State%TimeSteps%Lowest) cycle
                do while (State%TimeSteps%points(n) > tau)
                    n = n - 1
                end do
                fac = (tau - State%TimeSteps%points(n))/(State%TimeSteps%points(n + 1) - State%TimeSteps%points(n))
                x = adj%Delta(3, j, q_ix)*sqrt(const_pi/2/(ls(j) + 0.5_dl))/ThisCT%q%points(q_ix)
                Sbar(3, n, i) = Sbar(3, n, i) + (1 - fac)*x
                Sbar(3, n + 1, i) = Sbar(3, n + 1, i) + fac*x
            end do
        end if
        ! interpolation in k, as InterpolateSources
        call SourceInterpolationWeights(ThisCT%q%points(q_ix), klo, khi, a0, b0, a03, b03, ho2o6)
        do s_ix = 1, nsource
            do tn = 2, source_steps(i)
                x1 = Sbar(s_ix, tn, i)
                x2 = ho2o6*x1
                T(tn, s_ix, klo) = T(tn, s_ix, klo) + a0*x1
                T(tn, s_ix, khi) = T(tn, s_ix, khi) + b0*x1
                dd(tn, s_ix, klo) = dd(tn, s_ix, klo) + a03*x2
                dd(tn, s_ix, khi) = dd(tn, s_ix, khi) + b03*x2
            end do
        end do
    end do
    !$OMP CRITICAL (source_adjoint)
    adj%T(:, :, k1:k2) = adj%T(:, :, k1:k2) + T
    adj%dd(:, :, k1:k2) = adj%dd(:, :, k1:k2) + dd
    !$OMP END CRITICAL (source_adjoint)

    end subroutine TransposeBatch

    subroutine SetSources(i)
    ! Get the sources for wavenumber i of the batch, and which of them are used
    integer, intent(in) :: i
    integer :: s_ix, w_ix

    call IntegrationVars_Init(IV)
    IV%q_ix = q_first + i - 1
    IV%q = ThisCT%q%points(IV%q_ix)
    call InterpolateSources(IV, steps_only=present(adj))
    if (nsource <= 3) return

    if (allocated(window_qmax)) then
        do s_ix = lbound(window_qmax, 1), ubound(window_qmax, 1)
            if (IV%q > window_qmax(s_ix)) IV%Source_q(:, s_ix) = 0
        end do
    end if
    do s_ix = 4, nsource
        src_start(s_ix, i) = findloc(IV%Source_q(:IV%SourceSteps, s_ix) /= 0._dl, .true., dim=1)
        src_end(s_ix, i) = findloc(IV%Source_q(:IV%SourceSteps, s_ix) /= 0._dl, .true., dim=1, back=.true.)
        if (src_end(s_ix, i) == 0) src_start(s_ix, i) = State%TimeSteps%npoints
    end do

    ! Lensing windows and the magnification of number counts have broad lensing kernels, not resolved by the time
    ! steps at high k: use the same approximation as for the CMB lensing potential. For lensing windows only above
    ! the k their time steps are set for, as at low k the end of the kernel is not smooth for a narrow window at the
    ! same distance (counts windows have no such steps for their magnification, where this matters less)
    lens_win(:, i) = .false.
    if (AccuracyTarget > 0) then
        if (allocated(window_qmax)) then
            do w_ix = 1, State%num_redshiftwindows
                lens_win(3 + w_ix, i) = State%Redshift_W(w_ix)%kind == window_lensing .and. &
                    IV%q > window_q_resolved(w_ix)*min(1._dl, CP%Accuracy%AccuracyBoost*CP%Accuracy%TimeStepBoost)
            end do
        end if
        lens_win(State%num_redshiftwindows + 4:first_custom - 1, i) = .true.
    end if

    end subroutine SetSources

    subroutine SetRanges(i)
    ! Multipoles used for wavenumber i of the batch, the range of time steps for each block of them, and the
    ! position in the Bessel table and weight for each time step
    integer, intent(in) :: i
    integer :: j, jb, j1, j2, n1, n2
    real(dl) :: tmin
    logical :: do_int(max_bessels_l_index)

    llmax = nint(IV%q*State%tau0 + 6*const_pi)
    if (nint(IV%q*State%tau0) < 15) llmax = 17 ! get l=16 smooth
    nl(i) = count(ls <= llmax .and. x_start <= IV%q*(State%tau0 - State%TimeSteps%points(2)))

    ! Use all multipoles up to the last that a window needs here, then only those used for the CMB spectra (and
    ! their crosses with windows), skipping samples that are only there for windows (ResolveWindowBAO)
    j_win_need = 0
    if (first_custom > 4) j_win_need = WindowsNonLimberIndex(IV%q, ThisCT)
    do j = 1, nl(i)
        used = j <= j_win_need .or. l_sample_cmb(j)
        do_int(j) = IV%q < qmax_int(j)
        limber_phi(j, i) = scalar_lens .and. used .and. IV%q >= qmax_lens(j)
        ! (above the lensing Limber switch, only the window sources use samples that are only there for windows)
        do_cmb(j, i) = used .and. do_int(j) .and. (l_sample_cmb(j) .or. .not. limber_phi(j, i))
        do_win(j, i) = first_custom > 4 .and. used .and. (do_int(j) .or. j <= j_win_need)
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
        n_start_win(jb, i) = max(n_start(jb, i), nwin)
        if (any(do_win(j1:j2, i) .and. .not. do_int(j1:j2))) n_start_win(jb, i) = nwin
        n_end(jb, i) = min(IV%SourceSteps, State%TimeSteps%IndexOf(State%tau0 - x_start(j1)/IV%q))
        n1 = min(n1, n_start(jb, i), n_start_win(jb, i))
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

    n = State%TimeSteps%npoints - 1
    do j = 1, nl(i)
        if (.not. limber_phi(j, i)) cycle
        tau = State%tau0 - (ls(j) + 0.5_dl)/IV%q
        if (tau >= State%TimeSteps%Highest .or. tau <= State%TimeSteps%Lowest) cycle
        do while (State%TimeSteps%points(n) > tau) ! (tau decreases with j)
            n = n - 1
        end do
        fac = (tau - State%TimeSteps%points(n))/(State%TimeSteps%points(n + 1) - State%TimeSteps%points(n))
        do s_ix = 3, first_custom - 1
            if (s_ix > 3) then
                if (.not. lens_win(s_ix, i)) cycle
            end if
            ThisCT%Delta_p_l_k(s_ix, j, IV%q_ix) = ThisCT%Delta_p_l_k(s_ix, j, IV%q_ix) + &
                ((1 - fac)*IV%Source_q(n, s_ix) + fac*IV%Source_q(n + 1, s_ix))*sqrt(const_pi/2/(ls(j) + 0.5_dl))/IV%q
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
            s_start(s_ix) = max(src_start(s_ix, i), n_start_win(jb, i))
            if (lens_win(s_ix, i)) then
                used = any(do_win(j1:j2, i) .and. .not. limber_phi(j1:j2, i))
            else
                used = any(do_win(j1:j2, i))
            end if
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
                if (W%kind == window_counts .and. CP%SourceTerms%counts_lensing) &
                    active = active .or. q <= window_qmax(3 + State%num_redshiftwindows + W%mag_index)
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

    subroutine DoNearFlatIntegration(IV, ThisCT, j, l, nu, near_flat_time_weight)
    use SpherBessels, only: bessel_horner_by_l
    implicit none
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu
    real(dl), intent(in) :: near_flat_time_weight(IV%SourceSteps)

    integer :: n, n_lo, n_hi, bes_ix, bes_index(IV%SourceSteps)
    logical :: DoInt
    real(dl) :: xlim, xlmax1, tmin, tmax
    real(dl) :: a2, base, coeff1, coeff2, coeff3, J_l, weight, x_vals(IV%SourceSteps)
    real(dl) :: nu_eff, nu_eff_tau, nu_amp
    real(dl) :: qmax_int, sums(ThisSources%SourceNum), left_weight(IV%SourceSteps)
    real(dl) :: BessIntBoost
    real(dl) :: h, h2, F0

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost

    ! nu_eff2 = nu**2 - State%Ksign * real(l * (l + 1), dl) / 3._dl
    ! if (nu_eff2 <= 0._dl) return
    ! nu_eff = sqrt(nu_eff2)
    ! nu_amp = sqrt(nu_eff / nu)

    h = State%Ksign/(nu**2/(l*(l + 1)))
    h2 = h*h
    F0 = 1._dl - h/6._dl - h2*(13._dl/360._dl + 737._dl/45360._dl*h)
    nu_eff = nu*F0
    nu_amp = sqrt(F0)

    nu_eff_tau = nu_eff/State%curvature_radius
    ! Cut where the near-flat hyperspherical Bessel before peak, approximated by
    ! j_l(x_eff) with x_eff=nu_eff*chi, is <~1e-4 of its peak.
    xlim = real(l, dl) - BJL_pre_peak_start_factor*real(l, dl)**(1._dl/3._dl)
    xlim = max(0._dl, xlim)
    tmax = State%tau0 - xlim/nu_eff_tau
    if (tmax < State%TimeSteps%points(2)) return

    if (full_bessel_integration) then
        tmin = State%TimeSteps%points(2)
    else
        xlmax1 = 80._dl*max(l, 32)*BessIntBoost
        tmin = State%tau0 - xlmax1/nu_eff_tau
        tmin = max(State%TimeSteps%points(2), tmin)
    end if
    tmin = max(State%TimeSteps%points(2), tmin)

    sums = 0._dl
    DoInt = .true.
    if (ThisSources%SourceNum /= 2) then
        qmax_int = CMBIntegralMaxq(l)
        DoInt = nu_eff_tau < qmax_int
    end if

    ! Source time steps integrated over
    n_lo = State%TimeSteps%IndexOf(tmin)
    n_hi = min(IV%SourceSteps, State%TimeSteps%IndexOf(tmax))

    if (DoInt .and. n_hi >= n_lo) then
        ! Avoid the per-l spline lookup setup entirely when this mode only contributes via Limber,
        ! and only set it up for the integrated time steps.
        associate(TimePoints => State%TimeSteps%points)
            do n = n_lo, n_hi
                x_vals(n) = abs(nu_eff_tau*(State%tau0 - TimePoints(n)))
            end do
        end associate
        call BesselIndicesDescending(x_vals(n_lo:n_hi), n_hi - n_lo + 1, bes_index(n_lo:n_hi), left_weight(n_lo:n_hi))
    end if

    if (ThisSources%SourceNum == 2) then
        do n = n_lo, n_hi
            a2 = left_weight(n)
            bes_ix = bes_index(n)
            base = bessel_horner_by_l(1, bes_ix, j)
            coeff1 = bessel_horner_by_l(2, bes_ix, j)
            coeff2 = bessel_horner_by_l(3, bes_ix, j)
            coeff3 = bessel_horner_by_l(4, bes_ix, j)
            J_l = base + a2*(coeff1 + a2*(coeff2 + a2*coeff3))

            weight = near_flat_time_weight(n)*nu_amp*J_l
            sums(1) = sums(1) + IV%Source_q(n, 1)*weight
            sums(2) = sums(2) + IV%Source_q(n, 2)*weight
        end do
    else
        if (DoInt) then
            do n = n_lo, n_hi
                a2 = left_weight(n)
                bes_ix = bes_index(n)
                base = bessel_horner_by_l(1, bes_ix, j)
                coeff1 = bessel_horner_by_l(2, bes_ix, j)
                coeff2 = bessel_horner_by_l(3, bes_ix, j)
                coeff3 = bessel_horner_by_l(4, bes_ix, j)
                J_l = base + a2*(coeff1 + a2*(coeff2 + a2*coeff3))

                weight = near_flat_time_weight(n)*nu_amp*J_l
                sums(1) = sums(1) + IV%Source_q(n, 1)*weight
                sums(2) = sums(2) + IV%Source_q(n, 2)*weight
                sums(3) = sums(3) + IV%Source_q(n, 3)*weight
            end do
        end if
        if (nu_eff_tau >= min(qmax_int, LensingResolvedq()) .or. UseLimber(l)) then
            sums(3) = NonFlatLimberLensing(IV, l, nu)
        end if
    end if

    ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + sums

    end subroutine DoNearFlatIntegration

    subroutine DoNearFlatSmallChiIntegration(IV, ThisCT, j, l, nu, near_flat_time_weight, near_flat_chi)
    use SpherBessels, only: bessel_horner_by_l
    implicit none
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu
    ! near_flat_chi(n) = (tau0 - tau_n)/curvature_radius (see SetNearFlatTimeWeights)
    real(dl), intent(in) :: near_flat_time_weight(IV%SourceSteps), near_flat_chi(IV%SourceSteps)

    integer :: n, n_first, n_last, n_lo, n_hi, n_mid, n_steps, bes_ix, bes_index(IV%SourceSteps)
    logical :: DoInt
    real(dl) :: xlim, xlmax1, qmax_int, BessIntBoost
    real(dl) :: a2, base, coeff1, coeff2, coeff3, J_l
    real(dl) :: alpha2, chi, chi2, chi4, D, D0, D2, D4, ell2, F, F0, F2, F4, h, h2, h3
    real(dl) :: x_vals(IV%SourceSteps), weights(IV%SourceSteps), left_weight(IV%SourceSteps)
    real(dl) :: sums(ThisSources%SourceNum), weight

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost

    ! phi small where chi <~  chi_t- \frac{5\eta^{1/3}}{\nu\left(1-K\eta^2/\nu^2\right)^{1/6}}
    ! but here x is the j_l argument, so looks like flat formula.
    xlim = max(0._dl, real(l, dl) - BJL_pre_peak_start_factor*real(l, dl)**(1._dl/3._dl))
    if (full_bessel_integration) then
        xlmax1 = huge(1._dl)
    else
        xlmax1 = 80._dl*max(l, 32)*BessIntBoost
    end if

    ! The small-chi map has z = chi*F and Jacobian amplitude D^(-1/2),
    ! where F and D are even quartic polynomials in chi for fixed l and nu.
    ! Precompute the curvature-dependent coefficients once per source integral.
    ell2 = real(l*(l + 1), dl)
    alpha2 = nu**2/ell2
    h = State%Ksign/alpha2
    h2 = h*h
    h3 = h2*h

    F0 = 1._dl - h/6._dl - 13._dl*h2/360._dl - 737._dl*h3/45360._dl
    F2 = -4._dl*h2*alpha2/360._dl - 148._dl*h3*alpha2/45360._dl
    F4 = -48._dl*h3*alpha2*alpha2/45360._dl

    D0 = F0
    D2 = -12._dl*h2*alpha2/360._dl - 444._dl*h3*alpha2/45360._dl
    D4 = -240._dl*h3*alpha2*alpha2/45360._dl

    ! The integrated range n_first:n_last has xlim <= x <= xlmax1. x = nu*chi*F decreases with n (time) in the
    ! small-chi regime, so find the ends by bisection, then evaluate x only in the range.
    n_steps = IV%SourceSteps
    if (small_chi_x(n_steps) > xlmax1) return
    if (small_chi_x(1) <= xlmax1) then
        n_first = 1
    else
        n_lo = 1
        n_hi = n_steps
        do while (n_hi - n_lo > 1)
            n_mid = (n_lo + n_hi)/2
            if (small_chi_x(n_mid) <= xlmax1) then
                n_hi = n_mid
            else
                n_lo = n_mid
            end if
        end do
        n_first = n_hi
    end if
    if (small_chi_x(n_first) < xlim) return
    if (small_chi_x(n_steps) >= xlim) then
        n_last = n_steps
    else
        n_lo = n_first
        n_hi = n_steps
        do while (n_hi - n_lo > 1)
            n_mid = (n_lo + n_hi)/2
            if (small_chi_x(n_mid) >= xlim) then
                n_lo = n_mid
            else
                n_hi = n_mid
            end if
        end do
        n_last = n_lo
    end if

    sums = 0._dl
    DoInt = .true.
    if (ThisSources%SourceNum /= 2) then
        qmax_int = CMBIntegralMaxq(l)
        DoInt = nu/State%curvature_radius < qmax_int
    end if

    if (DoInt) then
        do n = n_first, n_last
            chi = near_flat_chi(n)
            chi2 = chi*chi
            chi4 = chi2*chi2
            F = F0 + F2*chi2 + F4*chi4
            D = D0 + D2*chi2 + D4*chi4
            x_vals(n) = nu*chi*F
            weights(n) = near_flat_time_weight(n)*F/sqrt(max(D, 1.e-30_dl))
        end do
        call BesselIndicesDescending(x_vals(n_first:n_last), n_last - n_first + 1, bes_index(n_first:n_last), &
            left_weight(n_first:n_last))
    end if

    if (ThisSources%SourceNum == 2) then
        do n = n_first, n_last
            a2 = left_weight(n)
            bes_ix = bes_index(n)
            base = bessel_horner_by_l(1, bes_ix, j)
            coeff1 = bessel_horner_by_l(2, bes_ix, j)
            coeff2 = bessel_horner_by_l(3, bes_ix, j)
            coeff3 = bessel_horner_by_l(4, bes_ix, j)
            J_l = base + a2*(coeff1 + a2*(coeff2 + a2*coeff3))
            weight = weights(n)*J_l

            sums(1) = sums(1) + IV%Source_q(n, 1)*weight
            sums(2) = sums(2) + IV%Source_q(n, 2)*weight
        end do
    else
        if (DoInt) then
            do n = n_first, n_last
                a2 = left_weight(n)
                bes_ix = bes_index(n)
                base = bessel_horner_by_l(1, bes_ix, j)
                coeff1 = bessel_horner_by_l(2, bes_ix, j)
                coeff2 = bessel_horner_by_l(3, bes_ix, j)
                coeff3 = bessel_horner_by_l(4, bes_ix, j)
                J_l = base + a2*(coeff1 + a2*(coeff2 + a2*coeff3))
                weight = weights(n)*J_l

                sums(1) = sums(1) + IV%Source_q(n, 1)*weight
                sums(2) = sums(2) + IV%Source_q(n, 2)*weight
                sums(3) = sums(3) + IV%Source_q(n, 3)*weight
            end do
        end if
        if (nu/State%curvature_radius >= min(qmax_int, LensingResolvedq()) .or. UseLimber(l)) then
            sums(3) = NonFlatLimberLensing(IV, l, nu)
        end if
    end if

    ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + sums

    contains

    real(dl) function small_chi_x(n_x)
    ! j_l argument nu*chi*F at time step n_x
    integer, intent(in) :: n_x
    ! (the same expression as in the integration loop, so the range ends are consistent)
    real(dl) :: chi_x, chi2_x, chi4_x, F_x

    chi_x = near_flat_chi(n_x)
    chi2_x = chi_x*chi_x
    chi4_x = chi2_x*chi2_x
    F_x = F0 + F2*chi2_x + F4*chi4_x
    small_chi_x = nu*chi_x*F_x

    end function small_chi_x

    end subroutine DoNearFlatSmallChiIntegration

    subroutine DoCurvedOlverIntegration(IV, ThisCT, j, l, nu)
    ! Not used, just for accuracy checking
    implicit none
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu

    integer :: K, n, n_first, n_last
    logical :: DoInt
    real(dl) :: BessIntBoost, chi, chi_start, sh, phi, xlmax1, tmin, tmax
    real(dl) :: qmax_int, sums(ThisSources%SourceNum), phi_vals(IV%SourceSteps)

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost

    chi_start = HypersphericalPhiOnsetChi(l, nu, merge(1, -1, State%closed))
    tmax = State%tau0 - chi_start*State%curvature_radius
    if (tmax < State%TimeSteps%points(2)) return

    if (full_bessel_integration) then
        tmin = State%TimeSteps%points(2)
    else
        xlmax1 = 80._dl*max(l, 32)*BessIntBoost
        tmin = State%tau0 - xlmax1/IV%q
        tmin = max(State%TimeSteps%points(2), tmin)
    end if

    sums = 0._dl
    qmax_int = CMBIntegralMaxq(l)
    DoInt = ThisSources%SourceNum /= 3 .or. IV%q < qmax_int

    if (DoInt) then
        n_first = State%TimeSteps%IndexOf(tmin)
        n_last = min(IV%SourceSteps, State%TimeSteps%IndexOf(tmax))

        if (n_first <= n_last) then
            K = merge(1, -1, State%closed)
            do n = n_first, n_last
                chi = (State%tau0 - State%TimeSteps%points(n))/State%curvature_radius
                sh = State%rofChi(chi)
                if (abs(sh) > 1.e-30_dl) then
                    phi = u_olver(l, K, nu, chi)/sh
                else
                    phi = 0._dl
                end if
                phi_vals(n) = phi*State%TimeSteps%dpoints(n)
            end do

            if (ThisSources%SourceNum == 2) then
                do n = n_first, n_last
                    sums(1) = sums(1) + IV%Source_q(n, 1)*phi_vals(n)
                    sums(2) = sums(2) + IV%Source_q(n, 2)*phi_vals(n)
                end do
            else
                do n = n_first, n_last
                    sums(1) = sums(1) + IV%Source_q(n, 1)*phi_vals(n)
                    sums(2) = sums(2) + IV%Source_q(n, 2)*phi_vals(n)
                    sums(3) = sums(3) + IV%Source_q(n, 3)*phi_vals(n)
                end do
            end if
        end if
    end if

    if (ThisSources%SourceNum == 3 .and. (IV%q >= min(qmax_int, LensingResolvedq()) .or. UseLimber(l))) then
        sums(3) = NonFlatLimberLensing(IV, l, nu)
    end if

    ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + sums

    end subroutine DoCurvedOlverIntegration

    real(dl) function HypersphericalPhiOnsetChi(l, nu, K) result(chi_start)
    ! Chi below which |phi| is less than about 1e-4 of its peak. Generalizes the flat rule x = lambda - c*lambda**(1/3),
    ! lambda = l + 1/2, by keeping the same WKB action below the turning point, expanded about that point.
    ! c_start was fitted numerically for l <= 4000 (c = 5 gives about 1e-5 of the peak except for open nu/lambda << 1).
    implicit none
    integer, intent(in) :: l, K
    real(dl), intent(in) :: nu

    real(dl) :: c_start, denom, lambda, ratio, turn_chi

    lambda = real(l, dl) + 0.5_dl
    if (nu <= 0._dl) then
        chi_start = 0._dl
        return
    end if

    ratio = nu/lambda
    c_start = 4.2_dl
    if (K == -1) then
        if (ratio >= 0.2_dl) then
            c_start = 4.21_dl
        else if (ratio >= 0.05_dl) then
            c_start = 4.30_dl
        else
            c_start = min(5.15_dl, 4.21_dl + 0.60_dl*log10(0.05_dl/max(ratio, tiny(1._dl))))
        end if
    end if

    if (1._dl - c_start*lambda**(-2._dl/3._dl) <= 0._dl) then
        chi_start = 0._dl
        return
    end if

    turn_chi = State%invsinfunc(lambda/nu)
    denom = (1._dl - real(K, dl)*(lambda/nu)**2)**(1._dl/6._dl)
    chi_start = max(0._dl, turn_chi - c_start*lambda**(1._dl/3._dl)/(nu*denom))

    end function HypersphericalPhiOnsetChi

    ! non-flat source integration

    subroutine BesselIntegrationStart(l, nu, ChiDissipative, ChiStart, nstart)
    ! Chi of the turning point (ChiDissipative; phi is dissipative at smaller chi) and the start of the
    ! Numerov integrations, at the source time step nstart near (and below) it
    integer, intent(in) :: l
    real(dl), intent(in) :: nu
    real(dl), intent(out) :: ChiDissipative, ChiStart
    integer, intent(out) :: nstart
    real(dl) :: x, tDissipative

    ! Calculate chi where for smaller chi it is dissipative
    x = sqrt(real(l*(l + 1), dl))/nu

    ChiDissipative = State%invsinfunc(x)

    ChiStart = ChiDissipative
    ! Move down a bit to get smaller value (better accuracy integrating up from small values)
    if (nu < 300) ChiStart = max(ChiDissipative - 1._dl/nu, 1d-6) ! max(ChiDissipative-1._dl/nu,1d-6)

    ! Then get nearest source point with lower Chi...
    tDissipative = State%tau0 - State%curvature_radius*ChiStart
    if (tDissipative < State%TimeSteps%points(1)) then
        nstart = 2
    else
        nstart = State%TimeSteps%IndexOf(tDissipative) + 1
    end if
    nstart = min(nstart, State%TimeSteps%npoints - 1)

    tDissipative = State%TimeSteps%points(nstart)

    ChiStart = max(1d-8, (State%tau0 - tDissipative)/State%curvature_radius)

    end subroutine BesselIntegrationStart

    subroutine IntegrateScalarSourcesBessels(IV, ThisCT, j, l, nu)
    ! Non-flat scalar source integrals for l = ThisCT%ls%l(j) at this k: Numerov integration of the
    ! hyperspherical Bessel equation (DoRangeInt) from near the turning point down into the dissipative
    ! region and up into the oscillatory region, plus Limber for lensing at high l.
    ! Integrating 4 values of l together as SIMD lanes in the upward Numerov integration was tried: it
    ! reached 3.6-4x lane occupancy but saved only about 10-15% of the non-flat line-of-sight time for
    ! omk = +/-0.05 (Numerov stepping is about a third of the time) and nothing measurable for omk = +/-0.01,
    ! for about 300 extra lines, so it was removed as not worth the complexity.
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu
    logical :: DoInt
    integer :: K, nstart, ntop, nbot, nrange, nnow, nmin_osc, nbot_eff
    real(dl) :: ChiDissipative, ChiStart, y1, y1dis, chi, miny1, xlmax1, tmin, qmax_int, BessIntBoost
    real(dl) :: sums(ThisSources%SourceNum), out_arr(ThisSources%SourceNum)
    type(OlverMode) :: mode

    if (ThisSources%SourceNum > 3) call MpiStop('Non-flat not implemented for extra sources')
    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost
    ! Scalar lensing at high q only uses the Limber approximation below
    qmax_int = CMBIntegralMaxq(l)
    DoInt = ThisSources%SourceNum /= 3 .or. IV%q < qmax_int
    sums = 0

    if (DoInt) then
        call BesselIntegrationStart(l, nu, ChiDissipative, ChiStart, nstart)
        K = merge(1, -1, State%closed)
        mode = olver_mode(l, K, nu)
        y1dis = u_olver_mode(mode, ChiStart)

        ! Integrate chi down in dissipative region
        ! cuts off when phi gets small
        ! Fix for phi discontinuity in near-flat models - adaptive formula provides superior performance
        ! Adaptive formula for Omega_k discontinuity fix, see https://github.com/cmbant/CAMB/pull/185
        miny1 = 0.5d-4/(l + max(0, 30 - l))/BessIntBoost
        if ((nstart < min(State%TimeSteps%npoints - 1, IV%SourceSteps)) .and. (y1dis > miny1)) then
            chi = ChiStart
            y1 = y1dis
            nnow = nstart
            do nrange = 1, State%TimeSteps%count
                if (nrange == State%TimeSteps%count) then
                    ntop = State%TimeSteps%npoints - 1
                else
                    ntop = State%TimeSteps%R(nrange + 1)%start_index
                end if
                if (nnow < ntop) then
                    call DoRangeInt(IV, chi, ChiDissipative, nnow, ntop, State%TimeSteps%R(nrange)%delta, &
                        nu, j, l, mode, y1, out_arr, nnow == nstart)
                    sums = sums + out_arr
                    nnow = ntop
                    if (chi == 0) exit ! small enough to cut off
                end if
            end do
        end if ! integrate down chi

        ! Integrate chi up in oscillatory region, but optionally cut off very high-x tail
        if (nstart > 2) then
            y1 = y1dis
            chi = ChiStart
            nnow = nstart

            if (full_bessel_integration) then
                nmin_osc = 2
            else
                xlmax1 = 80._dl*max(l, 32)*BessIntBoost
                if (State%num_redshiftwindows > 0) xlmax1 = xlmax1*8._dl

                tmin = State%tau0 - xlmax1/IV%q
                tmin = max(State%TimeSteps%points(2), tmin)

                if (tmin >= State%TimeSteps%points(nstart)) then
                    nmin_osc = nstart
                else
                    nmin_osc = max(2, State%TimeSteps%IndexOf(tmin))
                end if
            end if

            if (nstart > nmin_osc) then
                do nrange = State%TimeSteps%count, 1, -1
                    if (nnow <= nmin_osc) exit

                    nbot = State%TimeSteps%R(nrange)%start_index
                    nbot_eff = max(nbot, nmin_osc)
                    if (nnow > nbot_eff) then
                        call DoRangeInt(IV, chi, ChiDissipative, nnow, nbot_eff, &
                            State%TimeSteps%R(nrange)%delta, nu, j, l, mode, y1, out_arr, nnow == nstart)
                        sums = sums + out_arr
                        if (chi == 0) exit ! small for remaining region
                        nnow = nbot_eff
                    end if

                    if (nnow == nmin_osc) exit
                end do
            end if
        end if
    end if ! DoInt

    if (ThisSources%SourceNum == 3 .and. (IV%q >= min(qmax_int, LensingResolvedq()) .or. UseLimber(l))) then
        ! Limber approximation for small scale lensing (better than poor version of above integral)
        sums(3) = NonFlatLimberLensing(IV, l, nu)
    end if

    ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + sums

    end subroutine IntegrateScalarSourcesBessels

    subroutine IntegrateTensorSourcesBessels(IV, ThisCT, j, l, nu)
    ! Non-flat tensor source integrals for l = ThisCT%ls%l(j) at this k, as for scalars
    type(IntegrationVars) IV
    type(ClTransferData) :: ThisCT
    integer, intent(in) :: j, l
    real(dl), intent(in) :: nu
    integer :: nstart, ntop, nbot, nrange, nnow
    real(dl) :: ChiDissipative, ChiStart, y1, y1dis, chi, miny1, BessIntBoost
    real(dl) :: out_arr(ThisSources%SourceNum)

    BessIntBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%BessIntBoost
    call BesselIntegrationStart(l, nu, ChiDissipative, ChiStart, nstart)
    y1dis = u_olver(l, merge(1, -1, State%closed), nu, ChiStart)
    chi = ChiStart

    ! Integrate chi down in dissipative region
    ! DoRangeInt cuts off when phi gets small
    miny1 = 1.d-6/l/BessIntBoost
    if ((nstart < State%TimeSteps%npoints - 1) .and. (y1dis > miny1)) then
        y1 = y1dis
        nnow = nstart
        do nrange = 1, State%TimeSteps%count
            if (nrange == State%TimeSteps%count) then
                ntop = State%TimeSteps%npoints - 1
            else
                ntop = State%TimeSteps%R(nrange + 1)%start_index
            end if
            if (nnow < ntop) then
                call DoRangeIntTensor(IV, chi, ChiDissipative, nnow, ntop, State%TimeSteps%R(nrange)%delta, &
                    nu, l, y1, out_arr, nnow == nstart)

                ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + out_arr

                nnow = ntop
                if (chi == 0) exit
            end if
        end do
    end if

    ! Integrate chi up in oscillatory region
    if (nstart > 2) then
        y1 = y1dis
        chi = ChiStart

        nnow = nstart
        do nrange = State%TimeSteps%count, 1, -1
            nbot = State%TimeSteps%R(nrange)%start_index
            if (nnow > nbot) then
                call DoRangeIntTensor(IV, chi, ChiDissipative, nnow, nbot, State%TimeSteps%R(nrange)%delta, &
                    nu, l, y1, out_arr, nnow == nstart)
                ThisCT%Delta_p_l_k(:, j, IV%q_ix) = ThisCT%Delta_p_l_k(:, j, IV%q_ix) + out_arr

                nnow = nbot
                if (chi == 0) exit ! small for remaining region
            end if
        end do
    end if

    end subroutine IntegrateTensorSourcesBessels

    real(dl) function ShiftedNuBesselTableMaxEtak(lmax, base_etak) result(bessel_etak)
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

    end function ShiftedNuBesselTableMaxEtak

    subroutine SinKStepInit(chi_start, chi_step, sh, dsh, alpha_sh)
    ! Set up the second-difference recurrence for S = S_K(chi) (sin closed, sinh open) on the equally
    ! spaced chi_start + m*chi_step: dsh = dsh + alpha_sh*sh; sh = sh + dsh steps sh = S(chi) to S(chi + chi_step)
    ! and dsh = S(chi) - S(chi - chi_step) to S(chi + chi_step) - S(chi). alpha_sh = 2(C(d) - 1) = -4 K S(d/2)**2
    ! is evaluated without cancellation, so unlike S(chi + d) = 2 C(d) S(chi) - S(chi - d) the rounding error
    ! does not grow as 1/d**2 for small steps d.
    real(dl), intent(in) :: chi_start, chi_step
    real(dl), intent(out) :: sh, dsh, alpha_sh

    sh = State%rofChi(chi_start)
    alpha_sh = -4._dl*State%Ksign*State%rofChi(0.5_dl*chi_step)**2
    dsh = -0.5_dl*alpha_sh*sh + State%cosfunc(chi_start)*State%rofChi(chi_step)

    end subroutine SinKStepInit

    subroutine FillShiftedNuPhiVals(j, l, nu, chi_start, dchisource, sgn, nIntSteps, phi_vals, y1, chi)
    use SpherBessels, only: BessRanges, bessel_horner_by_l

    integer, intent(in) :: j, l, nIntSteps
    real(dl), intent(in) :: nu, chi_start, dchisource, sgn
    real(dl), intent(out) :: phi_vals(nIntSteps + 1)
    real(dl), intent(inout) :: y1, chi

    integer :: step_ix, ix, nVals, max_ix
    integer :: bes_ix(nIntSteps + 1)

    real(dl) :: nu_eff, nu_amp
    real(dl) :: chi_here, chi_step
    real(dl) :: chi_over_sh, sh, dsh, alpha_sh
    real(dl) :: x, x_step, x_hi, inv_dx, w
    real(dl) :: jl
    real(dl) :: h, h2, F0, ell
    real(dl) :: x_vals(nIntSteps + 1)

    nVals = nIntSteps + 1
    chi_step = dchisource*sgn

    ell = real(l, dl)*real(l + 1, dl)

    h = real(State%Ksign, dl)*ell/(nu*nu)
    h2 = h*h

    F0 = 1._dl - h/6._dl - h2*(13._dl/360._dl + 737._dl*h/45360._dl)

    nu_eff = nu*F0
    nu_amp = sqrt(F0)

    x = nu_eff*chi_start
    x_step = nu_eff*chi_step

    do step_ix = 1, nVals
        x_vals(step_ix) = x
        x = x + x_step
    end do

    call BessRanges%IndexOfOrdered(x_vals, nVals, bes_ix)

    max_ix = BessRanges%npoints - 1
    chi_here = chi_start
    call SinKStepInit(chi_start, chi_step, sh, dsh, alpha_sh)

    do step_ix = 1, nVals
        ix = min(bes_ix(step_ix), max_ix)

        x_hi = BessRanges%points(ix + 1)
        inv_dx = 1._dl/(x_hi - BessRanges%points(ix))

        w = (x_hi - x_vals(step_ix))*inv_dx

        jl = bessel_horner_by_l(1, ix, j) + w*( &
            bessel_horner_by_l(2, ix, j) + w*( &
            bessel_horner_by_l(3, ix, j) + w* &
            bessel_horner_by_l(4, ix, j)))

        if (abs(chi_here) < 1.e-8_dl) then
            chi_over_sh = 1._dl
        else
            chi_over_sh = chi_here/sh
        end if

        phi_vals(step_ix) = nu_amp*chi_over_sh*jl

        chi_here = chi_here + chi_step
        dsh = dsh + alpha_sh*sh
        sh = sh + dsh
    end do

    chi = chi_start + real(nIntSteps, dl)*chi_step
    y1 = 0._dl

    end subroutine FillShiftedNuPhiVals

    subroutine FillSmallChiPhiVals(j, l, nu, chi_start, dchisource, sgn, nIntSteps, phi_vals, y1, chi)
    use SpherBessels, only: BessRanges, bessel_horner_by_l

    integer, intent(in) :: j, l, nIntSteps
    real(dl), intent(in) :: nu, chi_start, dchisource, sgn
    real(dl), intent(out) :: phi_vals(nIntSteps + 1)
    real(dl), intent(inout) :: y1, chi

    integer :: step_ix, ix, npts_m1
    integer :: bes_ix(nIntSteps + 1)

    real(dl) :: alpha2, base, chi2, chi_here, chi_over_sh
    real(dl) :: coeff1, coeff2, coeff3, D, D0, D2, D4
    real(dl) :: dx, ell2, F, F0, F2, F4
    real(dl) :: h, h2, h3, jl, sh, w, x_hi
    real(dl) :: dchi, dsh, alpha_sh
    real(dl) :: x_vals(nIntSteps + 1)

    real(dl), parameter :: small_chi = 1.e-8_dl
    real(dl), parameter :: min_D = 1.e-30_dl

    ell2 = real(l, dl)*real(l + 1, dl)
    alpha2 = (nu*nu)/ell2

    h = State%Ksign/alpha2
    h2 = h*h
    h3 = h2*h

    F0 = 1._dl - h/6._dl - 13._dl*h2/360._dl - 737._dl*h3/45360._dl
    F2 = -4._dl*h2*alpha2/360._dl - 148._dl*h3*alpha2/45360._dl
    F4 = -48._dl*h3*alpha2*alpha2/45360._dl

    D0 = F0
    D2 = -12._dl*h2*alpha2/360._dl - 444._dl*h3*alpha2/45360._dl
    D4 = -240._dl*h3*alpha2*alpha2/45360._dl

    dchi = dchisource*sgn
    npts_m1 = BessRanges%npoints - 1

    ! Build spline x positions first so IndexOfOrdered can process the ordered batch.
    do step_ix = 1, nIntSteps + 1
        chi_here = chi_start + real(step_ix - 1, dl)*dchi
        chi2 = chi_here*chi_here
        F = F0 + chi2*(F2 + F4*chi2)
        x_vals(step_ix) = nu*chi_here*F
    end do

    call BessRanges%IndexOfOrdered(x_vals, nIntSteps + 1, bes_ix)

    call SinKStepInit(chi_start, dchi, sh, dsh, alpha_sh)

    do step_ix = 1, nIntSteps + 1
        chi_here = chi_start + real(step_ix - 1, dl)*dchi
        chi2 = chi_here*chi_here
        F = F0 + chi2*(F2 + F4*chi2)
        D = D0 + chi2*(D2 + D4*chi2)
        if (abs(chi_here) < small_chi) then
            chi_over_sh = 1._dl
        else
            chi_over_sh = chi_here/sh
        end if

        ix = min(bes_ix(step_ix), npts_m1)

        x_hi = BessRanges%points(ix + 1)
        dx = x_hi - BessRanges%points(ix)
        w = (x_hi - x_vals(step_ix))/dx

        base = bessel_horner_by_l(1, ix, j)
        coeff1 = bessel_horner_by_l(2, ix, j)
        coeff2 = bessel_horner_by_l(3, ix, j)
        coeff3 = bessel_horner_by_l(4, ix, j)

        jl = base + w*(coeff1 + w*(coeff2 + w*coeff3))

        phi_vals(step_ix) = chi_over_sh*F*jl/sqrt(max(D, min_D))

        dsh = dsh + alpha_sh*sh
        sh = sh + dsh
    end do

    chi = chi_start + real(nIntSteps, dl)*dchi
    y1 = 0._dl

    end subroutine FillSmallChiPhiVals

    subroutine DoRangeInt(IV, chi, chiDisp, nstart, nend, dtau, nu, j, l, mode, y1, out, y1_is_olver)
    ! Non-flat version.
    !
    ! Returns chi at the end of the integral, where the integral stops, not
    ! necessarily at nend.
    !
    ! Integrates source*phi from nstart to nend. phi is obtained from Numerov
    ! stepping of the hyperspherical Bessel ODE, bootstrapped by Olver
    ! evaluations, or by direct Olver evaluation when too many Numerov substeps
    ! would be needed, or going down into the dissipative region. dtau is the spacing of the equally spaced time steps.
    ! y1_is_olver: the incoming y1 is already u_olver(l, K, nu, chi) at the incoming chi
    ! (the first range from ChiStart), so the Numerov seed need not be re-evaluated.
    ! mode = olver_mode(l, K, nu) for the Olver evaluations.

    use precision
    implicit none

    type(IntegrationVars), intent(in) :: IV

    integer, intent(in) :: nstart, nend, j, l
    type(OlverMode), intent(in) :: mode
    real(dl), intent(in) :: chiDisp, dtau, nu
    real(dl), intent(inout) :: chi, y1
    real(dl), intent(out) :: out(ThisSources%SourceNum)
    logical, intent(in) :: y1_is_olver

    integer :: i, isgn, step_ix
    integer :: start_n, nIntSteps, nSubSteps, last_ix
    integer :: rebootstrap_interval, substeps_done, plain_left, sub_left, n_run

    real(dl) :: IntAccuracyBoost, near_flat_boost
    real(dl) :: dchisource, delchi, sgndelchi, sgn
    real(dl) :: nu2, ap1, minphi
    real(dl) :: chi_end, chi_max_range, chiDispTop

    real(dl) :: sh, dsh, alpha_sh
    real(dl) :: h2_12
    real(dl) :: phi
    real(dl) :: num_a, num_b, num_e, num_b12, num_e12, s2, d_num, c_now
    real(dl) :: w1, w_prev, w_next
    real(dl) :: y_prev, y_now, chi_now, chi0

    real(dl), parameter :: MINPHI1 = 0.5e-4_dl

    real(dl), pointer, contiguous :: phi_vals(:)

    logical :: use_shifted_nu_near_flat
    logical :: check_cutoff, y_now_is_olver

    phi_vals => IV%phi_vals
    out = 0._dl
    last_ix = 0

    IntAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%NonFlatIntAccuracyBoost
    near_flat_boost = max(IntAccuracyBoost, 1._dl)

    if (nend == nstart) return

    if (nstart > IV%SourceSteps .and. nend > IV%SourceSteps) then
        y1 = 0._dl
        chi = (State%tau0 - State%TimeSteps%points(nend))/State%curvature_radius
        return
    end if

    dchisource = dtau/State%curvature_radius

    if (RangeIntSkipped(l, nu, dchisource, IntAccuracyBoost)) then
        y1 = 0._dl
        chi = (State%tau0 - State%TimeSteps%points(nend))/State%curvature_radius
        return
    end if

    start_n = nstart
    if (nstart > IV%SourceSteps .and. nend < IV%SourceSteps) then
        chi = (State%tau0 - State%TimeSteps%points(IV%SourceSteps))/State%curvature_radius
        start_n = IV%SourceSteps
    end if

    chiDispTop = 1.0e20_dl
    if (State%closed) chiDispTop = const_pi - chiDisp

    isgn = sign(1, start_n - nend) ! Direction of chi integration.
    sgn = real(isgn, dl)

    nIntSteps = isgn*(start_n - nend)
    if (nIntSteps <= 0) return

    minphi = MINPHI1/real(l, dl)/IntAccuracyBoost

    nu2 = nu*nu
    ap1 = real(l, dl)*real(l + 1, dl)

    chi_end = chi + real(nIntSteps, dl)*dchisource*sgn
    chi_max_range = max(abs(chi), abs(chi_end))

    if (RangeUsesNearFlat(l, nu, chi_max_range, near_flat_boost, use_shifted_nu_near_flat)) then
        ! In the local chi << 1 regime, fill source-grid values directly from
        ! the near-flat approximation instead of stepping the full ODE.
        if (use_shifted_nu_near_flat) then
            call FillShiftedNuPhiVals(j, l, nu, chi, dchisource, sgn, nIntSteps, &
                phi_vals(1:nIntSteps + 1), y1, chi)
        else
            call FillSmallChiPhiVals(j, l, nu, chi, dchisource, sgn, nIntSteps, &
                phi_vals(1:nIntSteps + 1), y1, chi)
        end if

        last_ix = nIntSteps + 1

    else
        sh = State%rofChi(chi)

        ! Evaluate both Numerov seeds directly (the second one below). Reusing the
        ! propagated y1 would pair a value carrying Numerov drift with a freshly mapped
        ! one, and the resulting slope error grows when integrating into the evanescent region.
        if (.not. (y1_is_olver .and. start_n == nstart)) y1 = u_olver_mode(mode, chi, abs(sh))

        phi = y1/sh
        phi_vals(1) = phi

        ! Numerov phase error per substep is about (nu*dchi)**5/480. With both seeds of each
        ! range evaluated directly and periodic re-seeding, nu*dchi = 0.525 changes the
        ! curved CMB spectra by < 3e-5 relative to the former 0.3-0.525 l-dependent steps
        ! (with an extra 1/1.25 below l~700-1200), while needing fewer direct evaluations.
        nSubSteps = max(1, ceiling(dchisource/(0.525_dl*(1._dl/nu)/IntAccuracyBoost)))

        ! Numerov is not stable going down into the dissipative region, where the drift could end the integral early:
        ! this matters for lensing, where the source is still smooth there (PP was up to 1e-3 low), and low-L EE
        if (nSubSteps >= direct_olver_min_substeps .or. isgn < 0 .and. nSubSteps > 1 .and. .not. UseLimber(l)) then
            call FillDirectOlverPhiVals(mode, dchisource, sgn, isgn, nIntSteps, &
                chiDispTop, minphi, chi, y1, phi_vals, last_ix)

        else
            delchi = dchisource/real(nSubSteps, dl)
            sgndelchi = sgn*delchi
            h2_12 = sgndelchi*sgndelchi/12._dl

            ! Step sh = S(chi) by the second-difference recurrence dsh = dsh + alpha_sh*sh; sh = sh + dsh, with
            ! S = sin (closed) or sinh (open), to avoid sin/sinh calls in the hot loop
            call SinKStepInit(chi, sgndelchi, sh, dsh, alpha_sh)

            ! Numerov for u'' = q u, q = ap1/sh**2 - nu2, is stepped in w = (1 - h2_12*q) u, for which
            ! w_{m+1} = c_m w_m - w_{m-1}, with c_m = 2 + 12*h2_12*q_m*r_m, u_m = r_m w_m and
            ! r_m = 1/(1 - h2_12*q_m). Writing e = h2_12*nu2, a = 1 + e, b = h2_12*ap1 and
            ! d = 1/(a*sh**2 - b) gives r = sh**2*d, c = 2 + 12*(b - e*sh**2)*d and phi = u/sh = w*sh*d.
            ! c and r do not depend on u, so the serial dependency is one multiply-subtract per substep and the
            ! single division per substep is off the critical path (same scheme, different rounding).
            num_e = h2_12*nu2
            num_a = 1._dl + num_e
            num_b = h2_12*ap1
            num_b12 = 12._dl*num_b
            num_e12 = 12._dl*num_e
            s2 = sh*sh

            rebootstrap_interval = NumerovRebootstrapInterval(l, nu, IntAccuracyBoost)
            ! Not stable going down into the dissipative region (see above)
            if (isgn < 0) rebootstrap_interval = min(rebootstrap_interval, 10)

            ! The cut-off tests can only trigger going down in chi, or past chiDispTop when closed
            ! (with a margin for rounding in chi_end)
            check_cutoff = isgn < 0 .or. chi_end > chiDispTop - 1.e-10_dl

            ! Substep m (counted from 1 over the whole range) re-seeds both Numerov values from Olver at m = 1
            ! and at multiples of rebootstrap_interval; between them are runs of plain substeps.
            ! Local copies of the intent(inout) chi and y1, so the hot loop keeps them in registers.
            substeps_done = 0
            plain_left = 0
            chi0 = chi
            chi_now = chi
            y_now = y1
            y_now_is_olver = .true.
            int_steps: do i = 1, nIntSteps
                sub_left = nSubSteps
                do while (sub_left > 0)
                    if (plain_left == 0) then
                        ! Re-seed: u from Olver at chi_now (unless y_now already is) and at the next chi
                        if (.not. y_now_is_olver) y_now = u_olver_mode(mode, chi_now, abs(sh))
                        w_prev = y_now*(num_a*s2 - num_b)/s2
                        y_prev = y_now
                        substeps_done = substeps_done + 1
                        chi_now = chi0 + substeps_done*sgndelchi
                        dsh = dsh + alpha_sh*sh
                        sh = sh + dsh
                        s2 = sh*sh
                        d_num = 1._dl/(num_a*s2 - num_b)
                        y_now = u_olver_mode(mode, chi_now, abs(sh))
                        y_now_is_olver = .true.
                        w1 = y_now*(num_a*s2 - num_b)/s2
                        c_now = 2._dl + (num_b12 - num_e12*s2)*d_num
                        sub_left = sub_left - 1
                        ! Plain substeps before the next re-seed at the next multiple of rebootstrap_interval
                        ! (interval - 2 after substep 1, then interval - 1; none if the interval is 1)
                        plain_left = (substeps_done/rebootstrap_interval + 1)*rebootstrap_interval &
                            - substeps_done - 1
                        if (check_cutoff) then
                            if (NumerovCutOff(isgn, chi_now, chiDispTop, sgndelchi, y_now, y_prev, &
                                w1*sh*d_num, minphi)) then
                                chi_now = 0._dl
                                exit int_steps
                            end if
                        end if
                    else if (check_cutoff) then
                        ! Plain substep with the cut-off tests
                        y_prev = y_now
                        substeps_done = substeps_done + 1
                        chi_now = chi0 + substeps_done*sgndelchi
                        dsh = dsh + alpha_sh*sh
                        sh = sh + dsh
                        s2 = sh*sh
                        d_num = 1._dl/(num_a*s2 - num_b)
                        w_next = c_now*w1 - w_prev
                        w_prev = w1
                        w1 = w_next
                        c_now = 2._dl + (num_b12 - num_e12*s2)*d_num
                        y_now = w1*s2*d_num
                        y_now_is_olver = .false.
                        sub_left = sub_left - 1
                        plain_left = plain_left - 1
                        if (NumerovCutOff(isgn, chi_now, chiDispTop, sgndelchi, y_now, y_prev, &
                            w1*sh*d_num, minphi)) then
                            chi_now = 0._dl
                            exit int_steps
                        end if
                    else
                        ! Run of plain substeps with no tests or branches
                        n_run = min(sub_left, plain_left)
                        do step_ix = 1, n_run
                            dsh = dsh + alpha_sh*sh
                            sh = sh + dsh
                            s2 = sh*sh
                            d_num = 1._dl/(num_a*s2 - num_b)
                            w_next = c_now*w1 - w_prev
                            w_prev = w1
                            w1 = w_next
                            c_now = 2._dl + (num_b12 - num_e12*s2)*d_num
                        end do
                        y_now_is_olver = .false.
                        substeps_done = substeps_done + n_run
                        chi_now = chi0 + substeps_done*sgndelchi
                        sub_left = sub_left - n_run
                        plain_left = plain_left - n_run
                    end if
                end do
                phi_vals(i + 1) = w1*sh*d_num
            end do int_steps

            chi = chi_now
            if (y_now_is_olver .or. chi_now == 0._dl) then
                y1 = y_now
            else
                y1 = w1*s2*d_num
            end if
            last_ix = i
        end if
    end if

    call AddRangeSources(IV, phi_vals, last_ix, start_n, isgn, dchisource, out)

    end subroutine DoRangeInt

    logical function RangeIntSkipped(l, nu, dchisource, IntAccuracyBoost)
    ! Whether DoRangeInt skips a range: source time steps too coarse for the mode, and it only
    ! contributes via Limber (or no late-time sources). (Boosts below 1 must not reduce the limit, or recombination is
    ! skipped at high k)
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, dchisource, IntAccuracyBoost
    real(dl) :: num1, num2, scalel

    num1 = 1._dl/nu
    scalel = real(l, dl)/State%scale

    if (scalel >= 2400._dl) then
        num2 = 2.5_dl*num1
    else if (scalel < 50._dl) then
        num2 = 0.8_dl*num1
    else
        num2 = 1.5_dl*num1

        if (AccuracyTarget > 0) then
            num2 = 1.2_dl*num2
            if (scalel >= 700._dl .and. scalel < 1200._dl) num2 = 1.3_dl*num2
        end if
    end if

    RangeIntSkipped = num2*max(1._dl, IntAccuracyBoost) < dchisource .and. (.not. WantLateTime .or. UseLimber(l))

    end function RangeIntSkipped

    logical function RangeUsesNearFlat(l, nu, chi_max_range, near_flat_boost, use_shifted_nu_near_flat)
    ! Whether DoRangeInt fills phi from the near-flat approximations for a range with max |chi| chi_max_range,
    ! and if so whether by the shifted-nu (rather than small-chi) map
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, chi_max_range, near_flat_boost
    logical, intent(out) :: use_shifted_nu_near_flat

    use_shifted_nu_near_flat = .false.
    RangeUsesNearFlat = UseNearFlatSmallChiApprox(l, nu, chi_max_range, near_flat_boost)
    if (RangeUsesNearFlat) then
        use_shifted_nu_near_flat = enable_shifted_nu_scalar_approx .and. &
            UseShiftedNuNearFlatIntegration(l, nu, chi_max_range, near_flat_boost)
        RangeUsesNearFlat = use_shifted_nu_near_flat .or. enable_near_flat_smallchi_integration
    end if

    end function RangeUsesNearFlat

    integer function NumerovRebootstrapInterval(l, nu, IntAccuracyBoost) result(rebootstrap_interval)
    ! Numerov substeps between re-seeds from Olver in DoRangeInt
    integer, intent(in) :: l
    real(dl), intent(in) :: nu, IntAccuracyBoost
    integer, parameter :: numerov_rebootstrap_steps = 200
    integer, parameter :: numerov_low_l_rebootstrap_steps = 50
    integer, parameter :: numerov_very_low_l_rebootstrap_steps = 25
    real(dl) :: scalel, alpha_rebootstrap

    scalel = real(l, dl)/State%scale
    rebootstrap_interval = numerov_rebootstrap_steps

    ! Low-L EE is sensitive to small Numerov phase drift when nu/l is
    ! moderately large. There are too few source-weighted oscillations
    ! for the integration to average it down, so re-sync more often.
    alpha_rebootstrap = nu/max(1._dl, real(l, dl))

    if (scalel < 25._dl .or. &
        (nu < 1000._dl .and. alpha_rebootstrap > 2._dl)) then

        rebootstrap_interval = numerov_low_l_rebootstrap_steps

        if (AccuracyTarget > 0 .and. scalel < 25._dl) then
            rebootstrap_interval = numerov_very_low_l_rebootstrap_steps
        end if
    end if

    rebootstrap_interval = max(1, nint(rebootstrap_interval/IntAccuracyBoost))

    end function NumerovRebootstrapInterval

    subroutine AddRangeSources(IV, phi_vals, last_ix, start_n, isgn, dchisource, out)
    ! Trapezoid rule for the integral of source*phi over the last_ix source time steps from start_n
    ! (going down in time step index for isgn > 0), with phi_vals at those steps; out is overwritten.
    type(IntegrationVars), intent(in) :: IV
    integer, intent(in) :: last_ix, start_n, isgn
    real(dl), intent(inout) :: phi_vals(:)
    real(dl), intent(in) :: dchisource
    real(dl), intent(out) :: out(ThisSources%SourceNum)
    integer :: step_ix, src_ix
    real(dl) :: phi

    out = 0._dl
    if (last_ix > 0) then
        phi_vals(1) = 0.5_dl*phi_vals(1)
        if (last_ix > 1) phi_vals(last_ix) = 0.5_dl*phi_vals(last_ix)

        src_ix = start_n

        if (ThisSources%SourceNum == 3) then
            do step_ix = 1, last_ix
                phi = phi_vals(step_ix)

                out(1) = out(1) + phi*IV%Source_q(src_ix, 1)
                out(2) = out(2) + phi*IV%Source_q(src_ix, 2)
                out(3) = out(3) + phi*IV%Source_q(src_ix, 3)

                src_ix = src_ix - isgn
            end do
        else
            do step_ix = 1, last_ix
                out = out + phi_vals(step_ix)*IV%Source_q(src_ix, :)
                src_ix = src_ix - isgn
            end do
        end if
    end if

    out = out*dchisource*State%curvature_radius

    end subroutine AddRangeSources

    logical function NumerovCutOff(isgn, chi_now, chiDispTop, sgndelchi, y_now, y_prev, phi, minphi) result(cut)
    ! Cut-off tests for the Numerov integration in DoRangeInt: going down in chi (isgn < 0), or past chiDispTop
    ! when closed, stop when u is decaying towards the dissipative region or phi is negligible
    integer, intent(in) :: isgn
    real(dl), intent(in) :: chi_now, chiDispTop, sgndelchi, y_now, y_prev, phi, minphi
    real(dl) :: y2_est

    cut = .false.
    if (isgn < 0 .or. chi_now > chiDispTop) then
        ! Two-point backward-difference proxy for dy/dchi. Only the sign matters for the cut-off.
        y2_est = (y_now - y_prev)/sgndelchi
        cut = (isgn < 0 .and. y_now*y2_est < 0._dl) .or. &
            (chi_now > chiDispTop .and. (chi_now > 3.14_dl .or. y_now*y2_est > 0._dl)) .or. &
            abs(phi) < minphi
    end if

    end function NumerovCutOff

    subroutine FillDirectOlverPhiVals(mode, dchisource, sgn, isgn, nIntSteps, &
        chiDispTop, minphi, chi, y1, phi_vals, last_ix)
    ! Fill phi at each source time step by direct Olver evaluation, rather than Numerov
    ! stepping the hyperspherical Bessel ODE on a finer chi grid. The caller has already
    ! set phi_vals(1) from y1 at the incoming chi; chi=0 on exit signals the cut-off.
    ! The Numerov loop's derivative-sign test is not needed here (it guarded against
    ! Numerov instability in the dissipative tail); the smallness cut alone suffices.
    ! Evaluating blocks of source steps in vectorizable loops (including the j_l) was tried: it saved only about
    ! 3% of the line-of-sight time for omk = +0.05 and 8% for omk = -0.05 (20% for omk = -0.85), for about 270
    ! extra lines, so it was removed as not worth the complexity.
    type(OlverMode), intent(in) :: mode
    integer, intent(in) :: isgn, nIntSteps
    real(dl), intent(in) :: dchisource, sgn, chiDispTop, minphi
    real(dl), intent(inout) :: chi
    real(dl), intent(out) :: y1
    real(dl), intent(inout) :: phi_vals(:)
    integer, intent(out) :: last_ix
    integer i
    real(dl) phi, sh, dsh, alpha_sh

    ! S_K(chi) at the source steps for the Olver map (see SinKStepInit)
    call SinKStepInit(chi, dchisource*sgn, sh, dsh, alpha_sh)
    do i = 1, nIntSteps
        chi = chi + dchisource*sgn
        dsh = dsh + alpha_sh*sh
        sh = sh + dsh
        phi = phi_olver_mode(mode, chi, abs(sh))
        if (((isgn < 0) .or. (chi > chiDispTop)) .and. (abs(phi) < minphi)) then
            chi = 0._dl
            exit ! break when getting exponentially small in dissipative region
        end if
        phi_vals(i + 1) = phi
    end do
    last_ix = i

    if (chi /= 0._dl) then
        ! u value at the final chi for Numerov continuation into the next range
        y1 = phi*sh
    else
        y1 = 0._dl
    end if

    end subroutine FillDirectOlverPhiVals

    subroutine DoRangeIntTensor(IV, chi, chiDisp, nstart, nend, dtau, nu, l, y1, out, y1_is_olver)
    ! Tensor analogue of DoRangeInt: integrates source*phi for steps nstart to nend.
    ! phi is obtained from Numerov stepping of the hyperspherical Bessel ODE,
    ! bootstrapped by two Olver evaluations (at chi and chi+delchi).
    ! dtau is the spacing of the timesteps (they must be equally spaced).
    ! (The direct-Olver high-substep path in DoRangeInt is not needed here: the denser
    ! tensor time sampling and lower tensor k range keep nSubSteps well below the gate.)
    ! y1_is_olver: the incoming y1 is already u_olver(l, K, nu, chi) at the incoming chi.

    type(IntegrationVars) :: IV
    integer l, nIntSteps, nstart, nend, isgn, i, step_ix, nSubSteps, src_ix, last_ix, K
    real(dl) nu, dtau, num1, num2, delchi, scalel
    real(dl) nu2, chi, chiDisp, chiDispTop

    real(dl) q_now, y1, ap1, sh, phi
    real(dl) dchimax, dchisource, sgn, sgndelchi, minphi
    real(dl) y_prev, y_next, y2_est, q_prev, q_next
    real(dl), parameter :: MINPHI1 = 1.d-6 ! cut-off point for small phi l=1
    real(dl) out(ThisSources%SourceNum)
    real(dl), pointer, contiguous :: phi_vals(:)
    real(dl) IntAccuracyBoost
    real(dl) h2_12, ch, step_c, step_s, step_s_for_ch, sh_new, ch_new
    logical need_y2
    logical, intent(in) :: y1_is_olver
    real(dl) chi_now, y_now

    phi_vals => IV%phi_vals
    if (nend == nstart) then
        out = 0
        return
    end if

    IntAccuracyBoost = CP%Accuracy%AccuracyBoost*CP%Accuracy%NonFlatIntAccuracyBoost
    minphi = MINPHI1/l/IntAccuracyBoost
    isgn = sign(1, nstart - nend) ! direction of chi integration
    ! higher n, later time, smaller chi

    if (State%closed) then
        ! Need to cut off when phi gets exponentially small as it approaches Pi
        chiDispTop = const_pi - chiDisp
    else
        chiDispTop = 1d20
    end if

    num1 = 1._dl/nu
    dchisource = dtau/State%curvature_radius

    scalel = l/State%scale
    if (scalel >= 2000) then
        num2 = num1*4
    else if (scalel >= 1000) then
        num2 = num1*2.5
    else if (scalel < 75) then
        num2 = num1*0.1_dl
    else if (scalel < 180) then
        num2 = num1*0.3_dl
    else if (scalel < 600) then
        num2 = num1*0.8_dl
    else
        num2 = num1
    end if

    if ((isgn == 1) .and. (num2*IntAccuracyBoost < dchisource)) then ! Oscillating fast
        out = 0
        y1 = 0._dl ! So we know to calculate starting y1 if there is next range
        chi = (State%tau0 - State%TimeSteps%points(nend))/State%curvature_radius
        return
    end if

    sgn = isgn
    need_y2 = isgn < 0 .or. State%closed ! y2_est is only consulted by the dissipative-region cut-off

    nu2 = nu*nu
    ap1 = l*(l + 1)
    K = merge(1, -1, State%closed)

    if (State%closed) then
        sh = sin(chi); ch = cos(chi)
    else
        sh = sinh(chi); ch = cosh(chi)
    end if

    if (scalel < 120) then
        dchimax = 0.6_dl*num1
    else if (scalel < 1400) then
        dchimax = 0.25_dl*num1
    else
        dchimax = 0.35_dl*num1
    end if

    dchimax = dchimax/IntAccuracyBoost

    ! As in the scalar integrator, evaluate both seeds directly.
    if (.not. y1_is_olver) y1 = u_olver(l, K, nu, chi)
    phi = y1/sh
    out = 0
    phi_vals(1) = phi

    nIntSteps = isgn*(nstart - nend)
    if (nIntSteps <= 0) return

    nSubSteps = max(1, int(dchisource/dchimax + 0.99_dl))
    delchi = dchisource/nSubSteps

    sgndelchi = delchi*sgn
    h2_12 = sgndelchi*sgndelchi/12._dl
    ! Angle-addition step factors: advance sh,ch by sgndelchi per substep
    ! without calling sin/sinh in the hot loop.
    if (State%closed) then
        step_c = cos(sgndelchi)
        step_s = sin(sgndelchi)
        step_s_for_ch = -step_s
    else
        step_c = cosh(sgndelchi)
        step_s = sinh(sgndelchi)
        step_s_for_ch = step_s
    end if
    q_now = (ap1/sh**2 - nu2)

    ! Local copies of the intent(inout) chi and y1, so the hot loop keeps them in registers
    chi_now = chi
    y_now = y1
    do i = 1, nIntSteps
        do step_ix = 1, nSubSteps
            if (i == 1 .and. step_ix == 1) then
                ! Bootstrap Numerov with a second Olver evaluation at chi+sgndelchi
                y_prev = y_now
                q_prev = q_now
                chi_now = chi_now + sgndelchi
                sh_new = sh*step_c + ch*step_s
                ch_new = ch*step_c + sh*step_s_for_ch
                sh = sh_new; ch = ch_new
                q_now = ap1/sh**2 - nu2
                y_now = u_olver(l, K, nu, chi_now)
            else
                chi_now = chi_now + sgndelchi
                sh_new = sh*step_c + ch*step_s
                ch_new = ch*step_c + sh*step_s_for_ch
                sh = sh_new; ch = ch_new
                q_next = ap1/sh**2 - nu2
                y_next = (2._dl*(1._dl + 5._dl*h2_12*q_now)*y_now - &
                    (1._dl - h2_12*q_prev)*y_prev)/ &
                    (1._dl - h2_12*q_next)
                y_prev = y_now
                q_prev = q_now
                y_now = y_next
                q_now = q_next
            end if

            phi = y_now/sh
            if (need_y2) then
                ! 2-point backward-difference proxy for dy/dchi; only the sign matters for the cut-off
                y2_est = (y_now - y_prev)/sgndelchi
                if ((isgn < 0 .and. y_now*y2_est < 0._dl) .or. &
                    (chi_now > chiDispTop .and. (chi_now > 3.14 .or. y_now*y2_est > 0))) then
                    chi_now = 0._dl
                    exit ! exit because phi now small
                end if
            end if

            if (((isgn < 0) .or. (chi_now > chiDispTop)) .and. (abs(phi) < minphi)) then
                chi_now = 0._dl
                exit ! break when getting exponentially small in dissipative region
            end if
        end do

        if (chi_now == 0._dl) exit
        phi_vals(i + 1) = phi
    end do

    chi = chi_now
    y1 = y_now

    last_ix = i
    if (last_ix > 0) then
        phi_vals(1) = 0.5_dl*phi_vals(1)
        if (last_ix > 1) phi_vals(last_ix) = 0.5_dl*phi_vals(last_ix)
        src_ix = nstart
        do step_ix = 1, last_ix
            phi = phi_vals(step_ix)
            out(1) = out(1) + phi*IV%Source_q(src_ix, 1)
            out(2) = out(2) + phi*IV%Source_q(src_ix, 2)
            out(3) = out(3) + phi*IV%Source_q(src_ix, 3)
            src_ix = src_ix - isgn
        end do
    end if

    out = out*dchisource*State%curvature_radius

    end subroutine DoRangeIntTensor

    subroutine GetInitPowerArrayVec(pows, ks, numks)
    integer, intent(in) :: numks
    real(dl) pows(numks), ks(numks)
    integer i

    do i = 1, numks
        !!change to vec...
        pows(i) = CP%InitPower%ScalarPower(ks(i))
        if (global_error_flag /= 0) exit
    end do

    end subroutine GetInitPowerArrayVec

    subroutine GetInitPowerArrayTens(pows, ks, numks)
    integer, intent(in) :: numks
    real(dl) pows(numks), ks(numks)
    integer i

    do i = 1, numks
        pows(i) = CP%InitPower%TensorPower(ks(i))
        if (global_error_flag /= 0) exit
    end do

    end subroutine GetInitPowerArrayTens

    subroutine ScaleScalarCl(cl, ell, has_phi, ctnorm, dbletmp)
    ! Normalization of the integrals sum_k dk/k P(k) Delta_l^X Delta_l^Y of the scalar spectra to the stored C_l,
    ! l(l+1)C_l/OutputDenominator for the CMB. A diagonal linear operation, so it is its own transpose.
    real(dl), intent(inout) :: cl(C_Temp:State%Scalar_C_last)
    real(dl), intent(in) :: ell
    logical, intent(in) :: has_phi
    real(dl), intent(out) :: ctnorm, dbletmp

    ctnorm = (ell*ell - 1)*(ell + 2)*ell
    dbletmp = (ell*(ell + 1))/OutputDenominator*const_fourpi
    cl(C_Temp) = cl(C_Temp)*dbletmp
    cl(C_E) = cl(C_E)*dbletmp*ctnorm
    cl(C_Cross) = cl(C_Cross)*dbletmp*sqrt(ctnorm)
    if (has_phi) then
        cl(C_Phi) = CP%Alens*cl(C_Phi)*const_fourpi*ell**4
        ! The lensing power spectrum computed is l^4 C_l^{\phi\phi}
        ! We put pix extra factors of l here to improve interpolation in l
        cl(C_PhiTemp) = sqrt(CP%Alens)*cl(C_PhiTemp)*const_fourpi*ell**3
        ! Cross-correlation is CTrans%ls%l^3 C_l^{\phi T}
        cl(C_PhiE) = sqrt(CP%Alens)*cl(C_PhiE)*const_fourpi*ell**3*sqrt(ctnorm)
        ! Cross-correlation is CTrans%ls%l^3 C_l^{\phi E}
    end if

    end subroutine ScaleScalarCl

    subroutine CalcScalCls(CTrans)
    type(ClTransferData) :: CTrans
    integer, parameter :: l_block = 8
    integer j, j1, j2, m, n, q_ix, w_ix, w_ix2, nout
    real(dl) weight, ell, ctnorm, dbletmp
    real(dl), allocatable :: ks(:), dlnks(:), pows(:)
    real(dl) fac(3 + State%num_redshiftwindows + State%CP%CustomSources%num_custom_sources)
    ! Each block of multipoles is accumulated in thread-private arrays and written once: accumulating in the shared
    ! arrays, whose first index is the multipole, made threads share cache lines
    real(dl) delta(l_block, size(fac)), sums(l_block, size(fac), size(fac))
    real(dl) cl(C_Temp:State%Scalar_C_last), cl_arr(CTrans%NumSources, CTrans%NumSources)
    real(dl) delta_lens_cmb(l_block)
    integer limber_min(size(fac))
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
    ! Pairs of sources use the direct Limber result (from CalcLimberScalCls) from the larger limber_min
    do w_ix = 1, nout
        is_cmb(w_ix) = w_ix < 3 .or. w_ix > 3 + State%num_redshiftwindows
        limber_min(w_ix) = huge(1)
        if (is_cmb(w_ix)) cycle
        if (CTrans%Limber_l_min(w_ix) /= 0) limber_min(w_ix) = CTrans%Limber_l_min(w_ix)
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
                        if (j1 >= max(limber_min(w_ix), limber_min(w_ix2))) cycle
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
                if (j < limber_min(3)) cl(C_Phi) = sums(m, 3, 3)
                cl(C_PhiTemp) = sums(m, 1, 3)
                cl(C_PhiE) = sums(m, 2, 3)
            end if

            call ScaleScalarCl(cl, ell, CTrans%NumSources > 2, ctnorm, dbletmp)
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
                        if (j < max(limber_min(w_ix), limber_min(w_ix2))) cl_arr(w_ix, w_ix2) = sums(m, w_ix, w_ix2)
                        cl_arr(w_ix, w_ix2) = cl_arr(w_ix, w_ix2)*fac(w_ix)*fac(w_ix2)*dbletmp
                        cl_arr(w_ix2, w_ix) = cl_arr(w_ix, w_ix2)
                    end do
                end do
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
    integer :: s_ix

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
        where (nint(CTrans%q%points(q_ix)*State%curvature_radius) <= CTrans%ls%l(j1:j1 + n - 1)) delta(1:n) = 0
    end if

    end subroutine GetSourceDelta

    end subroutine CalcScalCls

    subroutine CalcTensCls(CTrans, GetInitPowers)
    implicit none
    type(ClTransferData) :: CTrans
    external GetInitPowers
    integer j, q_ix
    real(dl) nu
    real(dl) apowert, measure
    real(dl) cl(CT_Temp:CT_Cross) ! thread-private accumulator (see CalcScalCls)
    real(dl) ctnorm, dbletmp
    real(dl) pows(CTrans%q%npoints)
    real(dl) ks(CTrans%q%npoints), measures(CTrans%q%npoints)

    ! For tensors we want Integral dnu/nu (nu^2-3)/(nu^2-1) Delta_l_k^2 P(k) for State%closed

    do q_ix = 1, CTrans%q%npoints
        if (State%flat) then
            ks(q_ix) = CTrans%q%points(q_ix)
            measures(q_ix) = CTrans%q%dpoints(q_ix)/CTrans%q%points(q_ix)
        else
            nu = CTrans%q%points(q_ix)*State%curvature_radius
            ks(q_ix) = sqrt(CTrans%q%points(q_ix)**2 - 3*State%curv)
            measures(q_ix) = CTrans%q%dpoints(q_ix)/CTrans%q%points(q_ix)*(nu**2 - 3*State%Ksign)/(nu**2 - State%Ksign)
        end if
    end do

    call GetInitPowers(pows, ks, CTrans%q%npoints)

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC, 4) &
    !$OMP PRIVATE(q_ix, measure, apowert, ctnorm, dbletmp, cl)
    do j = 1, CTrans%ls%nl
        cl = 0
        do q_ix = 1, CTrans%q%npoints
            if (.not. (State%closed .and. nint(CTrans%q%points(q_ix)*State%curvature_radius) <= CTrans%ls%l(j))) then
                ! cut off at nu = l+1
                apowert = pows(q_ix)
                measure = measures(q_ix)

                cl(CT_Temp:CT_B) = cl(CT_Temp:CT_B) + &
                    apowert*CTrans%Delta_p_l_k(CT_Temp:CT_B, j, q_ix)**2*measure

                cl(CT_Cross) = cl(CT_Cross) &
                    + apowert*CTrans%Delta_p_l_k(CT_Temp, j, q_ix)*CTrans%Delta_p_l_k(CT_E, j, q_ix)*measure
            end if
        end do

        ctnorm = (CTrans%ls%l(j)*CTrans%ls%l(j) - 1)*real((CTrans%ls%l(j) + 2)*CTrans%ls%l(j), dl)
        dbletmp = (CTrans%ls%l(j)*(CTrans%ls%l(j) + 1))/OutputDenominator*const_pi/4
        cl(CT_Temp) = cl(CT_Temp)*dbletmp*ctnorm
        if (CTrans%ls%l(j) == 1) dbletmp = 0
        cl(CT_E:CT_B) = cl(CT_E:CT_B)*dbletmp
        cl(CT_Cross) = cl(CT_Cross)*dbletmp*sqrt(ctnorm)
        iCl_tensor(j, :) = cl
    end do
    !$OMP END PARALLEL DO

    end subroutine CalcTensCls

    subroutine CalcVecCls(CTrans, GetInitPowers)
    implicit none
    type(ClTransferData) :: CTrans
    external GetInitPowers
    integer j, q_ix
    real(dl) power, measure
    real(dl) cl(CT_Temp:CT_Cross) ! thread-private accumulator (see CalcScalCls)
    real(dl) ctnorm, lfac, dbletmp
    real(dl) pows(CTrans%q%npoints)
    real(dl) ks(CTrans%q%npoints), measures(CTrans%q%npoints)

    do q_ix = 1, CTrans%q%npoints
        ks(q_ix) = CTrans%q%points(q_ix)
        measures(q_ix) = CTrans%q%dpoints(q_ix)/CTrans%q%points(q_ix)
    end do

    call GetInitPowers(pows, ks, CTrans%q%npoints)

    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(STATIC, 4), &
    !$OMP PRIVATE(j, q_ix, measure, power, ctnorm, dbletmp, lfac, cl)
    do j = 1, CTrans%ls%nl
        cl = 0
        do q_ix = 1, CTrans%q%npoints
            if (.not. (State%closed .and. nint(CTrans%q%points(q_ix)*State%curvature_radius) <= CTrans%ls%l(j))) then
                ! cut off at nu = l+1
                power = pows(q_ix)
                measure = measures(q_ix)

                cl(CT_Temp:CT_B) = cl(CT_Temp:CT_B) + &
                    power*CTrans%Delta_p_l_k(CT_Temp:CT_B, j, q_ix)**2*measure

                cl(CT_Cross) = cl(CT_Cross) &
                    + power*CTrans%Delta_p_l_k(CT_Temp, j, q_ix)*CTrans%Delta_p_l_k(CT_E, j, q_ix)*measure
            end if
        end do

        ctnorm = CTrans%ls%l(j)*(CTrans%ls%l(j) + 1)
        dbletmp = (CTrans%ls%l(j)*(CTrans%ls%l(j) + 1))/OutputDenominator*const_pi/8
        cl(CT_Temp) = cl(CT_Temp)*dbletmp*ctnorm
        lfac = (CTrans%ls%l(j) + 2)*(CTrans%ls%l(j) - 1)
        cl(CT_E:CT_B) = cl(CT_E:CT_B)*dbletmp*lfac
        cl(CT_Cross) = cl(CT_Cross)*dbletmp*sqrt(lfac*ctnorm)
        iCl_vector(j, :) = cl
    end do
    !$OMP END PARALLEL DO

    end subroutine CalcVecCls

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
    if (allocated(near_flat_chi)) deallocate(near_flat_chi, near_flat_time_weight)

    end subroutine CAMBMain_Free

    end module CAMBmain
