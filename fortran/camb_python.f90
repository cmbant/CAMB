
    module handles
    use CAMB
    use precision
    use results
    use iso_c_binding
    use DarkEnergyFluid
    use DarkEnergyPPF
    use HypersphericalBesselOlver, only: phi_olver
    use ObjectLists
    use SpherBessels, only: phi_recurs, phi_derivative, phi_first_peak_chi, phi_first_peak_amplitude
    use classes
    use Interpolation
    use RungeKutta75Module, only: TRungeKutta75, rk75_nwork
    use Bispectrum, only: TBispectrumParams, TBispectrumResult
    implicit none

    type c_MatterTransferData
        integer :: num_q_trans ! number of steps in k for transfer calculation
        type(c_ptr) :: q_trans, sigma_8, sigma2_vdelta_8, TransferData
        integer :: sigma_8_size
        integer :: sigma2_vdelta_8_size
        integer :: TransferData_size(3)
    end type c_MatterTransferData

    type c_ClTransferData
        integer :: NumSources
        integer :: q_size
        type(c_ptr) :: q
        integer delta_size(3)
        type(c_ptr) Delta_p_l_k
        integer l_size
        type(c_ptr) ls
        integer cmb_ix_size
        type(c_ptr) cmb_ix
        integer num_window_sources
        ! skip limber for now...
    end type c_ClTransferData

    type RealAllocatableArray
        double precision, allocatable :: R(:)
    end type

    type IntAllocatableArray
        integer, allocatable :: R(:)
    end type

    type PythonClassAllocatableArray
        type(PythonClassAllocatable), allocatable :: R(:)
    end type PythonClassAllocatableArray

    abstract interface
    subroutine TSelfPointer(cptr, P)
    use iso_c_binding
    import TPythonInterfacedClass
    type(c_ptr) :: cptr
    class(TPythonInterfacedClass), pointer :: P
    end subroutine TSelfPointer
    end interface

    integer, private, save, target :: dummy
    integer, parameter :: OMP_VECTOR_THRESHOLD = 256

    contains

    subroutine GetAllocatableSize(sz, sz_array, sz_object_array)
    type(PythonClassAllocatable) :: T
    type(RealAllocatableArray) :: T2
    type(PythonClassAllocatableArray) :: T3
    integer, intent(out) :: sz, sz_array, sz_object_array

    sz = storage_size(T)/8
    sz_array = storage_size(T2)/8
    sz_object_array = storage_size(T3)/8

    end subroutine GetAllocatableSize

    function better_c_loc(R)
    ! Longwinded way to get pointer to R (needed in gfortran, can do directly in ifort)
    class(TPythonInterfacedClass), target :: R
    type(c_ptr) better_c_loc
    type(PythonClassPtr), target :: P
    type Dum
        integer :: Self
    end type Dum
    type DummyClassPtr
        class(Dum), pointer :: Ref
    end type
    type(DummyClassPtr), pointer :: mock

    P%Ref => R
    call c_f_pointer(c_loc(P), mock)
    better_c_loc = c_loc(mock%Ref%Self)

    end function better_c_loc

    function get_allocatable_1D_array(array, ptr) result(sz)
    type(RealAllocatableArray), target :: array
    type(c_Ptr), intent(out) :: ptr
    integer sz

    if (allocated(array%R)) then
        ptr = c_loc(array%R)
        sz = size(array%R)
    else
        sz = 0
    end if

    end function get_allocatable_1D_array

    subroutine set_allocatable_1D_array(array, vals, sz)
    type(RealAllocatableArray), target :: array
    integer, intent(in) :: sz
    real(dl) :: vals(sz)

    if (allocated(array%R)) deallocate(array%R)
    if (sz > 0) then
        allocate(array%R, source=vals)
    end if

    end subroutine set_allocatable_1D_array

    function get_allocatable_1D_array_int(array, ptr) result(sz)
    type(IntAllocatableArray), target :: array
    type(c_Ptr), intent(out) :: ptr
    integer sz

    if (allocated(array%R)) then
        ptr = c_loc(array%R)
        sz = size(array%R)
    else
        sz = 0
    end if

    end function get_allocatable_1D_array_int

    subroutine set_allocatable_1D_array_int(array, vals, sz)
    type(IntAllocatableArray), target :: array
    integer, intent(in) :: sz
    integer :: vals(sz)

    if (allocated(array%R)) deallocate(array%R)
    if (sz > 0) then
        allocate(array%R, source=vals)
    end if

    end subroutine set_allocatable_1D_array_int

    function get_allocatable_object_1D_array(array, ptr) result(sz)
    type(PythonClassAllocatableArray), target :: array
    type(c_Ptr), intent(out) :: ptr
    integer sz

    if (allocated(array%R)) then
        ptr = c_loc(array%R)
        sz = size(array%R)
    else
        sz = 0
    end if

    end function get_allocatable_object_1D_array

    subroutine set_allocatable_object_1D_array(array, vals, sz)
    type(PythonClassAllocatableArray), target :: array
    integer, intent(in) :: sz
    type(PythonClassAllocatable) :: vals(sz)

    if (allocated(array%R)) deallocate(array%R)
    if (sz > 0) then
        allocate(array%R(sz))
        array%R = vals
    end if

    end subroutine set_allocatable_object_1D_array

    function get_effective_null()
    type(c_ptr) get_effective_null

    ! Can use actual null pointer in gfortran. ifort requires non-null (but doesn't have to be valid memory)
    get_effective_null = c_loc(dummy)

    end function get_effective_null

    function CAMB_GetPhiOlver(l, K, nu, chi) result(phi) bind(c, name="camb_getphiolver")
    integer(c_int), value :: l, K
    real(c_double), value :: nu, chi
    real(c_double) :: phi

    phi = phi_olver(int(l), int(K), real(nu, dl), real(chi, dl))

    end function CAMB_GetPhiOlver

    subroutine CAMB_GetPhiOlverArray(phi, l, K, nu, chi, n) bind(c, name="camb_getphiolverarray")
    integer(c_int), value :: l, K, n
    real(c_double), value :: nu
    real(c_double), intent(out) :: phi(*)
    real(c_double), intent(in) :: chi(*)
    integer :: i

    if (n >= OMP_VECTOR_THRESHOLD) then
        !$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(i), SCHEDULE(STATIC)
        do i = 1, n
            phi(i) = phi_olver(int(l), int(K), real(nu, dl), real(chi(i), dl))
        end do
        !$OMP END PARALLEL DO
    else
        do i = 1, n
            phi(i) = phi_olver(int(l), int(K), real(nu, dl), real(chi(i), dl))
        end do
    end if

    end subroutine CAMB_GetPhiOlverArray

    function CAMB_GetPhiRecurs(l, K, nu, chi) result(phi) bind(c, name="camb_getphirecurs")
    integer(c_int), value :: l, K
    real(c_double), value :: nu, chi
    real(c_double) :: phi

    phi = phi_recurs(int(l), int(K), real(nu, dl), real(chi, dl))

    end function CAMB_GetPhiRecurs

    subroutine CAMB_GetPhiRecursArray(phi, l, K, nu, chi, n) bind(c, name="camb_getphirecursarray")
    integer(c_int), value :: l, K, n
    real(c_double), value :: nu
    real(c_double), intent(out) :: phi(*)
    real(c_double), intent(in) :: chi(*)
    integer :: i

    if (n >= OMP_VECTOR_THRESHOLD) then
        !$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(i), SCHEDULE(STATIC)
        do i = 1, n
            phi(i) = phi_recurs(int(l), int(K), real(nu, dl), real(chi(i), dl))
        end do
        !$OMP END PARALLEL DO
    else
        do i = 1, n
            phi(i) = phi_recurs(int(l), int(K), real(nu, dl), real(chi(i), dl))
        end do
    end if

    end subroutine CAMB_GetPhiRecursArray

    function CAMB_GetPhiDerivative(l, K, nu, chi) result(dphi) bind(c, name="camb_getphiderivative")
    integer(c_int), value :: l, K
    real(c_double), value :: nu, chi
    real(c_double) :: dphi

    dphi = phi_derivative(int(l), int(K), real(nu, dl), real(chi, dl))

    end function CAMB_GetPhiDerivative

    function CAMB_GetPhiFirstPeakChi(l, K, nu) result(chi) bind(c, name="camb_getphifirstpeakchi")
    integer(c_int), value :: l, K
    real(c_double), value :: nu
    real(c_double) :: chi

    chi = phi_first_peak_chi(int(l), int(K), real(nu, dl))

    end function CAMB_GetPhiFirstPeakChi

    function CAMB_GetPhiFirstPeakNoPeakFound(l, K, nu) result(no_peak) &
        bind(c, name="camb_getphifirstpeaknopeakfound")
    integer(c_int), value :: l, K
    real(c_double), value :: nu
    integer(c_int) :: no_peak
    logical :: no_peak_found
    real(dl) :: chi

    chi = phi_first_peak_chi(int(l), int(K), real(nu, dl), no_peak_found)
    no_peak = merge(1_c_int, 0_c_int, no_peak_found)

    end function CAMB_GetPhiFirstPeakNoPeakFound

    function CAMB_GetPhiFirstPeakAmplitude(l, K, nu) result(peak) bind(c, name="camb_getphifirstpeakamplitude")
    integer(c_int), value :: l, K
    real(c_double), value :: nu
    real(c_double) :: peak

    peak = phi_first_peak_amplitude(int(l), int(K), real(nu, dl))

    end function CAMB_GetPhiFirstPeakAmplitude

    subroutine F2003Class_get_id(SelfPtr, pSource)
    type(C_FUNPTR), intent(in) :: SelfPtr
    procedure(TSelfPointer), pointer :: SelfFunc
    class(TPythonInterfacedClass), pointer :: pSource

    call C_F_PROCPOINTER (SelfPtr, SelfFunc)
    call SelfFunc(get_effective_null(), pSource)

    end subroutine F2003Class_get_id

    subroutine F2003Class_GetAllocatable(classobject, id, handle)
    type(PythonClassAllocatable), target :: classobject
    type(c_ptr), intent(out) :: handle
    class(TPythonInterfacedClass), pointer :: id

    if (allocated(classobject%P)) then
        call classobject%P%SelfPointer(get_effective_null(), id)
        ! handle = c_loc(classobject%P) ! only works in ifort
        handle = better_c_loc(classobject%P)
    else
        handle = c_null_ptr
    end if

    end subroutine F2003Class_GetAllocatable

    subroutine F2003Class_SetAllocatable(f_allocatable, source)
    type(PythonClassAllocatable), target :: f_allocatable
    class(TPythonInterfacedClass), optional :: source

    if (allocated(f_allocatable%P)) deallocate(f_allocatable%P)
    if (present(source)) then
        allocate(f_allocatable%P, source=source)
    end if

    end subroutine F2003Class_SetAllocatable

    subroutine F2003Class_new(handle, SelfPtr)
    type(c_ptr), intent(inout) :: handle
    type(C_FUNPTR), intent(in) :: SelfPtr
    procedure(TSelfPointer), pointer :: SelfFunc
    class(TPythonInterfacedClass), pointer :: pSource
    class(TPythonInterfacedClass), pointer :: p

    call C_F_PROCPOINTER (SelfPtr, SelfFunc)
    if (C_ASSOCIATED(handle)) then
        call SelfFunc(handle, pSource)
        allocate(p, source=pSource)
    else
        call SelfFunc(get_effective_null(), pSource)
        allocate(p, mold=pSource)
    end if
    handle = better_c_loc(p)

    end subroutine F2003Class_new

    subroutine F2003Class_free(cptr, SelfPtr)
    type(c_ptr) :: cptr
    type(C_FUNPTR), intent(in) :: SelfPtr
    procedure(TSelfPointer), pointer :: SelfFunc
    class(TPythonInterfacedClass), pointer :: pSource

    call C_F_PROCPOINTER (SelfPtr, SelfFunc)
    call SelfFunc(cptr, pSource)
    if (.not. associated(pSource)) error stop 'Null in F2003Class_free'
    deallocate(pSource)

    end subroutine F2003Class_free

    function CAMBdata_GetTransfers(Data, Params, onlytransfer, onlytimesources) result(error)
    type(CAMBdata) :: Data
    type(CAMBParams) :: Params
    logical :: onlytransfer, onlytimesources
    integer :: error

    error = 0
    call CAMB_GetResults(Data, Params, error, onlytransfer, onlytimesources)

    end function CAMBdata_GetTransfers

    function CAMBdata_GetBispectrum(Data, Params, BParams, BResult, output_root, slices, &
        slice_fields, slice_lmax, num_slices, num_types) result(error)
    type(CAMBdata) :: Data
    type(CAMBParams) :: Params
    type(TBispectrumParams) :: BParams
    type(TBispectrumResult) :: BResult
    character(len=*), intent(in) :: output_root
    integer, intent(in) :: slice_fields, slice_lmax, num_slices, num_types
    real(dl), intent(inout) :: slices(slice_fields, slice_fields, slice_fields, 0:slice_lmax, num_slices, num_types)
    integer :: error

    error = 0
    call CAMB_GetResults(Data, Params, error, .false., .false., BParams, BResult, output_root, slices)

    end function CAMBdata_GetBispectrum

    function CAMBdata_CalcBackgroundTheory(Data, P) result(error)
    use CAMBmain, only: InitVars
    type(CAMBdata), target :: Data
    type(CAMBParams), target :: P
    integer error

    global_error_flag = 0
    ! Transfer functions and power spectra from previous parameters are not valid for new ones
    if (.not. c_associated(c_loc(P), c_loc(Data%CP))) call Data%Free()
    call Data%SetParams(P)
    if (global_error_flag == 0) call InitVars(Data) ! calculate thermal history, e.g. z_drag etc.
    error = global_error_flag

    end function CAMBdata_CalcBackgroundTheory

    function CAMBdata_TestBatchedDerivs(Data, q, taus, ntau, err_derivs, err_sources, regimes, batchable) result(error)
    ! Testing: compare the batched scalar derivative kernel with derivs for batch_width modes q evolved together
    ! (requires calc_background to have been called for Data).
    ! batchable = 0 (nothing compared, not an error) if the modes would not be evolved as one batch
    use GaugeInterface, only: SetActiveState
    use GaugeInterfaceBatch, only: TestBatchedDerivs, batch_width, test_num_regimes
    type(CAMBdata), target :: Data
    integer, intent(in) :: ntau
    real(dl), intent(in) :: q(batch_width), taus(ntau)
    real(dl), intent(out) :: err_derivs(ntau), err_sources(ntau)
    integer, intent(out) :: regimes(test_num_regimes, ntau)
    integer, intent(out) :: batchable
    integer error
    logical can_batch

    global_error_flag = 0
    call SetActiveState(Data)
    call TestBatchedDerivs(q, taus, ntau, err_derivs, err_sources, regimes, can_batch)
    batchable = merge(1, 0, can_batch)
    error = global_error_flag

    end function CAMBdata_TestBatchedDerivs

    function CAMB_BatchWidth() result(width)
    use GaugeInterfaceBatch, only: batch_width
    integer width

    width = batch_width

    end function CAMB_BatchWidth

    subroutine CAMBdata_GetSigma8(Data, s8, i)
    type(CAMBdata) :: Data
    integer i
    real(dl) s8(Data%CP%Transfer%PK_num_redshifts)

    if (i == 0) then
        s8 = Data%MT%sigma_8
    else if (i == 1 .and. allocated(Data%MT%sigma2_vdelta_8)) then
        s8 = Data%MT%sigma2_vdelta_8/Data%MT%sigma_8
    else
        s8 = 0
    end if

    end subroutine CAMBdata_GetSigma8

    subroutine CAMBdata_GetSigmaRArray(Data, sigma, R, nR, z_ix, nz, var1, var2)
    type(CAMBdata) :: Data
    integer, intent(in) :: nR, nz
    real(dl) :: sigma(nR, nz)
    real(dl) :: R(nR)
    integer var1, var2, z_ix(nz)
    integer i, ix

    !$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(ix)
    do i = 1, nz
        ix = z_ix(i)
        if (ix == -1) ix = Data%PK_redshifts_index(Data%CP%Transfer%PK_num_redshifts)
        call Transfer_GetSigmaRArray(Data, Data%MT, R, sigma(:, i), ix, var1, var2)
    end do

    end subroutine CAMBdata_GetSigmaRArray

    subroutine CAMBdata_GetMatterTransferks(Data, nk, ks)
    type(CAMBdata) :: Data
    integer nk
    real(dl) ks(nk)

    if (nk /= 0) then
        if (.not. allocated(Data%MT%TransferData)) then
            global_error_flag = error_allocation
            global_error_message = 'TransferData not allocated: make sure transfer functions computed'
            return
        end if
        ks = Data%MT%TransferData(Transfer_kh, :, 1)*(Data%CP%H0/100)
    end if
    nk = Data%MT%num_q_trans

    end subroutine CAMBdata_GetMatterTransferks

    subroutine CAMBdata_MatterTransferData(Data, cData)
    type(CAMBdata), target :: Data
    type(c_MatterTransferData) :: cData

    if (allocated(Data%MT%sigma2_vdelta_8)) then
        cData%sigma2_vdelta_8_size = size(Data%MT%sigma2_vdelta_8)
        cData%sigma2_vdelta_8 = c_loc(Data%MT%sigma2_vdelta_8)
    else
        cData%sigma2_vdelta_8_size = 0
    end if
    cData%sigma_8_size = size(Data%MT%sigma_8)
    cData%sigma_8 = c_loc(Data%MT%sigma_8)
    cData%TransferData_size = shape(Data%MT%TransferData)
    cData%num_q_trans = Data%MT%num_q_trans
    cData%q_trans = c_loc(Data%MT%q_trans)
    cData%TransferData = c_loc(Data%MT%TransferData)

    end subroutine CAMBdata_MatterTransferData

    subroutine CAMBdata_ClTransferData(Data, cData, i)
    type(CAMBdata), target :: Data
    type(c_ClTransferData) :: cData
    integer, intent(in) :: i

    if (i == 0) then
        call Convert_ClTransferData(Data%CLdata%CTransScal, cData)
        cData%num_window_sources = Data%num_redshiftwindows + Data%num_extra_redshiftwindows
    else if (i == 1) then
        call Convert_ClTransferData(Data%CLdata%CTransVec, cData)
    else if (i == 2) then
        call Convert_ClTransferData(Data%CLdata%CTransTens, cData)
    else
        error stop 'Unknown ClTransferData index'
    end if

    end subroutine CAMBdata_ClTransferData

    subroutine Convert_ClTransferData(CTrans, cData)
    type(ClTransferData), target :: CTrans
    type(c_ClTransferData) :: cData

    cData%NumSources = CTrans%NumSources
    if (allocated(CTrans%q%points)) then
        cData%q_size = CTrans%q%npoints
        cData%q = c_loc(CTrans%q%points)
    else
        cData%q_size = 0
    end if
    if (allocated(CTrans%Delta_p_l_k)) then
        cData%delta_size = shape(CTrans%Delta_p_l_k)
        cData%Delta_p_l_k = c_loc(CTrans%Delta_p_l_k)
    else
        cData%delta_size = 0
    end if
    if (allocated(CTrans%ls%l)) then
        cData%l_size = CTrans%ls%nl
        cData%ls = c_loc(CTrans%ls%l)
    else
        cData%l_size = 0
    end if
    if (allocated(CTrans%ls%cmb_ix)) then
        cData%cmb_ix_size = size(CTrans%ls%cmb_ix)
        cData%cmb_ix = c_loc(CTrans%ls%cmb_ix)
    else
        cData%cmb_ix_size = 0
    end if
    cData%num_window_sources = 0

    end subroutine Convert_ClTransferData

    subroutine CAMBdata_GetLinearMatterPower(Data, PK, var1, var2, hubble_units)
    type(CAMBdata) :: Data
    real(dl) :: PK(Data%MT%num_q_trans, Data%CP%Transfer%PK_num_redshifts)
    integer, intent(in) :: var1, var2
    logical :: hubble_units

    call Transfer_GetUnsplinedPower(Data, Data%MT, PK, var1, var2, hubble_units)

    end subroutine CAMBdata_GetLinearMatterPower

    subroutine CAMBdata_ResetNonLinear(Data)
    ! Initialize a changed non-linear model, and drop the ratios cached using the previous one
    type(CAMBdata) :: Data

    global_error_flag = 0
    if (allocated(Data%CAMB_PK)) deallocate(Data%CAMB_PK)
    if (allocated(Data%CP%NonLinearModel)) call Data%CP%NonLinearModel%Init(Data)

    end subroutine CAMBdata_ResetNonLinear

    subroutine CAMBdata_GetNonLinearMatterPower(Data, PK, var1, var2, hubble_units)
    type(CAMBdata) :: Data
    real(dl) :: PK(Data%MT%num_q_trans, Data%CP%Transfer%PK_num_redshifts)
    integer, intent(in) :: var1, var2
    logical :: hubble_units

    call Transfer_GetUnsplinedNonlinearPower(Data, Data%MT, PK, var1, var2, hubble_units)

    end subroutine CAMBdata_GetNonLinearMatterPower

    subroutine CAMBdata_GetMatterPower(Data, outpower, minkh, dlnkh, npoints, var1, var2)
    type(CAMBdata) :: Data
    integer, intent(in) :: npoints, var1, var2
    real(dl), intent(out) :: outpower(npoints, Data%CP%Transfer%PK_num_redshifts)
    real(dl), intent(in) :: minkh, dlnkh
    integer i

    do i = 1, Data%CP%Transfer%PK_num_redshifts
        call Transfer_GetMatterPowerD(Data, Data%MT, outpower(:, i), &
            Data%CP%Transfer%PK_num_redshifts - i + 1, minkh, dlnkh, npoints, var1, var2)
    end do

    end subroutine CAMBdata_GetMatterPower

    logical function ClsAvailable(Data, scalar, lensed, tensor, scalar_array) result(OK)
    ! Whether the requested CMB power spectra have been calculated (else a global error)
    type(CAMBdata) :: Data
    logical, intent(in) :: scalar, lensed, tensor, scalar_array

    OK = .not. ((scalar .and. .not. allocated(Data%CLdata%Cl_scalar)) .or. &
        (lensed .and. .not. allocated(Data%CLdata%Cl_lensed)) .or. &
        (tensor .and. .not. allocated(Data%CLdata%Cl_tensor)) .or. &
        (scalar_array .and. .not. allocated(Data%CLdata%Cl_Scalar_Array)))
    if (.not. OK) call GlobalError('CMB power spectra have not been calculated', error_unsupported_params)

    end function ClsAvailable

    subroutine CAMB_SetTotCls(Data, lmax, tot_scalar_cls)
    type(CAMBdata) Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: tot_scalar_cls(4, 0:lmax)
    integer l

    tot_scalar_cls = 0
    if (.not. ClsAvailable(Data, Data%CP%WantScalars .and. .not. Data%CP%DoLensing, &
        Data%CP%WantScalars .and. Data%CP%DoLensing, Data%CP%WantTensors, .false.)) return
    do l = Data%CP%Min_l, lmax
        if (Data%CP%WantScalars .and. l <= Data%CP%Max_l) then
            if (Data%CP%DoLensing) then
                if (l <= Data%CLdata%lmax_lensed) &
                    tot_scalar_cls(1:4, l) = Data%CLdata%Cl_lensed(l, CT_Temp:CT_Cross)
            else
                tot_scalar_cls(1:2, l) = Data%CLdata%Cl_scalar(l, C_Temp:C_E)
                tot_scalar_cls(4, l) = Data%CLdata%Cl_scalar(l, C_Cross)
            end if
        end if
        if (Data%CP%WantTensors .and. l <= Data%CP%Max_l_tensor) then
            tot_scalar_cls(1:4, l) = tot_scalar_cls(1:4, l) &
                + Data%CLdata%Cl_tensor(l, CT_Temp:CT_Cross)
        end if
    end do

    end subroutine CAMB_SetTotCls

    subroutine CAMB_SetUnlensedCls(Data, lmax, unlensed_cls)
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: unlensed_cls(4, 0:lmax)
    integer l

    unlensed_cls = 0
    if (.not. ClsAvailable(Data, Data%CP%WantScalars, .false., Data%CP%WantTensors, .false.)) return
    do l = Data%CP%Min_l, lmax
        if (Data%CP%WantScalars .and. l <= Data%CP%Max_l) then
            unlensed_cls(1:2, l) = Data%CLdata%Cl_scalar(l, C_Temp:C_E)
            unlensed_cls(4, l) = Data%CLdata%Cl_scalar(l, C_Cross)
        end if
        if (Data%CP%WantTensors &
            .and. l <= Data%CP%Max_l_tensor) then
            unlensed_cls(1:4, l) = unlensed_cls(1:4, l) &
                + Data%CLdata%Cl_tensor(l, CT_Temp:CT_Cross)
        end if
    end do

    end subroutine CAMB_SetUnlensedCls

    subroutine CAMB_SetLensPotentialCls(Data, lmax, cls)
    use constants
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: cls(3, 0:lmax) ! phi-phi, phi-T, phi-E
    integer l
    logical has_phi

    cls = 0
    has_phi = Data%CP%WantScalars .and. Data%CP%WantLateTimeSources()
    if (.not. ClsAvailable(Data, has_phi, .false., .false., .false.)) return
    if (has_phi) then
        do l = Data%CP%Min_l, min(lmax, Data%CP%Max_l)
            cls(1, l) = Data%CLdata%Cl_scalar(l, C_Phi)*(real(l + 1, dl)/l)**2/const_twopi
            cls(2:3, l) = Data%CLdata%Cl_scalar(l, C_PhiTemp:C_PhiE) &
                *((real(l + 1, dl)/l)**1.5_dl/const_twopi)
        end do
    end if

    end subroutine CAMB_SetLensPotentialCls

    subroutine CAMB_SetUnlensedScalCls(Data, lmax, scalar_Cls)
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: scalar_Cls(4, 0:lmax)
    integer lmx

    scalar_Cls = 0
    if (.not. ClsAvailable(Data, Data%CP%WantScalars, .false., .false., .false.)) return
    if (Data%CP%WantScalars) then
        lmx = min(Data%CP%Max_l, lmax)
        scalar_Cls(1:2, Data%CP%Min_l:lmx) = &
            transpose(Data%CLdata%Cl_scalar(Data%CP%Min_l:lmx, C_Temp:C_E))
        scalar_Cls(4, Data%CP%Min_l:lmx) = Data%CLdata%Cl_scalar(Data%CP%Min_l:lmx, C_Cross)
    end if

    end subroutine CAMB_SetUnlensedScalCls

    function CAMB_GetRayleighNodes(Data) result(n)
    ! Number of Rayleigh node frequencies in the calculated spectra, zero if there are none
    type(CAMBdata) :: Data
    integer n

    n = 0
    if (allocated(Data%CLdata%Cl_rayleigh)) n = ubound(Data%CLdata%Cl_rayleigh, 3)

    end function CAMB_GetRayleighNodes

    subroutine CAMB_SetRayleighCls(Data, lmax, n, cls)
    ! Spectra of the Rayleigh scattering signal at each node, cls(TT:TE, l, p, q), see TCLdata (n from CAMB_GetRayleighNodes)
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax, n
    real(dl), intent(out) :: cls(4, 0:lmax, 0:n, 0:n)
    integer l, p, q, lmx

    cls = 0
    lmx = min(Data%CP%Max_l, lmax)
    do q = 0, n
        do p = 0, n
            do l = Data%CP%Min_l, lmx
                cls(:, l, p, q) = Data%CLdata%Cl_rayleigh(l, :, p, q)
            end do
        end do
    end do

    end subroutine CAMB_SetRayleighCls

    subroutine CAMB_SetRayleighLensedCls(Data, lmax, n, cls)
    ! As CAMB_SetRayleighCls for the lensed spectra, calculating them if that has not been done already
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax, n
    real(dl), intent(out) :: cls(4, 0:lmax, 0:n, 0:n)
    integer l, p, q, lmx

    cls = 0
    if (.not. allocated(Data%CLdata%Cl_rayleigh_lensed)) call LensRayleighCls(Data)
    if (.not. allocated(Data%CLdata%Cl_rayleigh_lensed)) return
    lmx = min(Data%CLdata%lmax_lensed, lmax)
    do q = 0, n
        do p = 0, n
            do l = Data%CP%Min_l, lmx
                cls(:, l, p, q) = Data%CLdata%Cl_rayleigh_lensed(l, :, p, q)
            end do
        end do
    end do

    end subroutine CAMB_SetRayleighLensedCls

    function CAMB_GetRayleighTensorNodes(Data) result(n)
    type(CAMBdata) :: Data
    integer n

    n = 0
    if (allocated(Data%CLdata%Cl_rayleigh_tensor)) n = ubound(Data%CLdata%Cl_rayleigh_tensor, 3)

    end function CAMB_GetRayleighTensorNodes

    subroutine CAMB_SetRayleighTensorCls(Data, lmax, n, cls)
    ! As CAMB_SetRayleighCls for tensors
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax, n
    real(dl), intent(out) :: cls(4, 0:lmax, 0:n, 0:n)
    integer l, p, q, lmx

    cls = 0
    lmx = min(Data%CP%Max_l_tensor, lmax)
    do q = 0, n
        do p = 0, n
            do l = Data%CP%Min_l, lmx
                cls(:, l, p, q) = Data%CLdata%Cl_rayleigh_tensor(l, :, p, q)
            end do
        end do
    end do

    end subroutine CAMB_SetRayleighTensorCls

    subroutine CAMB_GetRayleighTransfers(Data, n, delta)
    ! Testing: transfer functions of the signal at each node, on the q and l of the scalar CMB transfer functions
    type(CAMBdata) :: Data
    integer, intent(in) :: n
    real(dl), intent(out) :: delta(2*n, size(Data%CLdata%CTransScal%Delta_rayleigh, 2), &
        size(Data%CLdata%CTransScal%Delta_rayleigh, 3))

    delta = Data%CLdata%CTransScal%Delta_rayleigh

    end subroutine CAMB_GetRayleighTransfers

    subroutine CAMB_RayleighWeights(n, num, nu, nodes, weights)
    ! Interpolation weights of the n node frequencies for the change due to Rayleigh scattering at each nu (GHz)
    use RayleighScattering
    integer, intent(in) :: n, num
    real(dl), intent(in) :: nu(num)
    real(dl), intent(out) :: nodes(n), weights(n, num)
    integer i

    nodes = RayleighNodes(n)
    do i = 1, num
        weights(:, i) = RayleighWeights(n, nu(i))
    end do

    end subroutine CAMB_RayleighWeights

    subroutine CAMB_GetRayleighThermo(Data, n, ntau, taus, kappa, dkappa, depth, weights)
    ! Testing: interpolated Rayleigh opacity, its derivative and optical depth to today for the n node frequencies at times
    ! taus, and the weights of each for averages over the CMB spectrum
    type(CAMBdata) :: Data
    integer, intent(in) :: n, ntau
    real(dl), intent(in) :: taus(ntau)
    real(dl), intent(out), dimension(n, ntau) :: kappa, dkappa, depth
    real(dl), intent(out) :: weights(n)
    real(dl), dimension(max_rayleigh_nodes) :: rates, drates
    real(dl), dimension(0:max_rayleigh_nodes) :: e, g, dg, ddg
    integer it

    do it = 1, ntau
        call Data%ThermoData%RayleighVisibility(taus(it), 0._dl, 0._dl, 0._dl, 1._dl, rates, drates, e, g, dg, ddg)
        kappa(:, it) = rates(1:n)
        dkappa(:, it) = drates(1:n)
        depth(:, it) = -log(e(1:n))
    end do
    weights = Data%ThermoData%Rayleigh%weights(1:n)

    end subroutine CAMB_GetRayleighThermo

    function CAMBdata_TestRayleighMomentum(Data, q, tau, residual) result(error)
    ! Testing: momentum conservation of the photon-baryon collision terms of the scalar equations with Rayleigh
    ! scattering, for arbitrary perturbations of one mode q at time tau (flat, after tight coupling)
    use GaugeInterface
    use CAMBmain, only: GetTauStart
    type(CAMBdata), target :: Data
    real(dl), intent(in) :: q, tau
    real(dl), intent(out) :: residual
    integer error
    type(EvolutionVars) EV
    real(dl), allocatable :: y(:), yprime(:)
    real(dl) a, cs2, opacity, adotoa, baryon, photon, weight
    integer i, ix
    procedure(state_function) :: dtauda

    global_error_flag = 0
    residual = 0
    call SetActiveState(Data)
    call GaugeInterface_Init
    EV%q = q
    EV%q2 = q**2
    EV%q_ix = 1
    EV%TransferOnly = .false.
    EV%ThermoData => Data%ThermoData
    call GetNumEqns(EV)
    allocate(y(EV%nvar))
    call initial(EV, y, GetTauStart(q))
    EV%TightCoupling = .false.
    call SetupScalarArrayIndices(EV, EV%nvar)
    deallocate(y)
    allocate(y(EV%nvar), yprime(EV%nvar))
    do i = 1, EV%nvar
        y(i) = sin(1.7_dl*i + 0.3_dl)
    end do
    yprime = 0
    EV%OutputStep = 0
    call derivs(EV, EV%ScalEqsToPropagate, tau, y, yprime)

    call Data%ThermoData%Values(tau, a, cs2, opacity)
    adotoa = 1/(a*dtauda(Data, a))
    ! Collision terms of the baryon and total photon momentum (streaming terms subtracted)
    baryon = yprime(ix_vb) + adotoa*y(ix_vb) - q*cs2*y(ix_clxb)
    photon = yprime(EV%g_ix + 1) - q/3*(y(EV%g_ix) - 2*y(EV%g_ix + 2))
    do i = 1, EV%n_ray
        ix = EV%ray_ix + (i - 1)*(EV%lmaxg + EV%lmaxgpol)
        weight = Data%ThermoData%Rayleigh%weights(i)
        photon = photon + weight*(yprime(ix + 1) - q/3*(y(ix) - 2*y(ix + 2)))
    end do
    residual = abs(Data%grhob*baryon + Data%grhog/a*photon)/abs(Data%grhob*baryon)
    error = global_error_flag

    end function CAMBdata_TestRayleighMomentum

    subroutine CAMB_SetlensedScalCls(Data, lmax, lensed_Cls)
    type(CAMBdata) Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: lensed_Cls(4, 0:lmax)
    integer lmx

    lensed_Cls = 0
    if (.not. ClsAvailable(Data, .false., Data%CP%WantScalars .and. Data%CP%DoLensing, .false., .false.)) return
    if (Data%CP%WantScalars .and. Data%CP%DoLensing) then
        lmx = min(lmax, Data%CLdata%lmax_lensed)
        lensed_Cls(1:4, Data%CP%Min_l:lmx) = &
            transpose(Data%CLdata%Cl_lensed(Data%CP%Min_l:lmx, CT_Temp:CT_Cross))
    end if

    end subroutine CAMB_SetlensedScalCls

    subroutine CAMB_SetTensorCls(Data, lmax, tensor_Cls)
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax
    real(dl), intent(out) :: tensor_Cls(4, 0:lmax)
    integer lmx

    tensor_Cls = 0
    if (.not. ClsAvailable(Data, .false., .false., Data%CP%WantTensors, .false.)) return
    if (Data%CP%WantTensors) then
        lmx = min(lmax, Data%CP%Max_l_tensor)
        tensor_Cls(1:4, Data%CP%Min_l:lmx) = &
            transpose(Data%CLdata%Cl_tensor(Data%CP%Min_l:lmx, CT_Temp:CT_Cross))
    end if

    end subroutine CAMB_SetTensorCls

    subroutine CAMB_SetUnlensedScalarArray(Data, lmax, ScalarArray, n)
    type(CAMBdata) :: Data
    integer, intent(in) :: lmax, n
    real(dl), intent(out) :: ScalarArray(n, n, 0:lmax)
    integer l

    ScalarArray = 0
    if (.not. ClsAvailable(Data, .false., .false., .false., Data%CP%WantScalars)) return
    if (Data%CP%WantScalars) then
        do l = Data%CP%Min_l, min(lmax, Data%CP%Max_l)
            ScalarArray(1:n, 1:n, l) = Data%CLdata%Cl_Scalar_Array(l, 1:n, 1:n)
        end do
    end if

    end subroutine CAMB_SetUnlensedScalarArray

    subroutine CAMB_GetBackgroundOutputs(Data, outputs, n)
    use constants
    type(CAMBdata) :: Data
    integer, intent(in) :: n
    real(dl), intent(out) :: outputs(4, n)
    integer i, n_calculated

    outputs = 0
    n_calculated = 0
    if (allocated(Data%BackgroundOutputs%H)) n_calculated = size(Data%BackgroundOutputs%H)
    if (n_calculated /= n) then
        call GlobalError('Outputs have not been calculated for these z_outputs (needs WantDerivedParameters)', &
            error_unsupported_params)
        return
    end if
    do i = 1, n
        outputs(1, i) = Data%BackgroundOutputs%rs_by_D_v(i)
        outputs(2, i) = Data%BackgroundOutputs%H(i)*c/1e3_dl
        outputs(3, i) = Data%BackgroundOutputs%DA(i)
        outputs(4, i) = (1 + Data%CP%z_outputs(i))* &
            Data%BackgroundOutputs%DA(i)*Data%BackgroundOutputs%H(i) ! F_AP parameter
    end do

    end subroutine CAMB_GetBackgroundOutputs

    subroutine set_cls_template(cls_template)
    character(len=*), intent(in) :: cls_template

    if (allocated(highL_CL_template)) deallocate(highL_CL_template)
    highL_unlensed_cl_template = trim(cls_template)
    call CheckLoadedHighLTemplate

    end subroutine set_cls_template

    subroutine GetOutputEvolutionFork(Data, EV, times, outputs, nsources, ncustomsources)
    use CAMBmain
    type(CAMBdata) :: Data
    type(EvolutionVars) EV
    real(dl), intent(in) :: times(:)
    real(dl), intent(out) :: outputs(:, :, :)
    integer, intent(in) :: nsources, ncustomsources
    real(dl) tau, tol1, tauend, taustart
    integer j, ind
    type(TRungeKutta75) :: rk
    real(dl) w(EV%nvar, rk75_nwork), y(EV%nvar), cs2, opacity
    real(dl) yprime(EV%nvar), ddelta, delta, adotoa, growth, a
    real(dl), target :: sources(nsources), custom_sources(ncustomsources)
    real, target :: Arr(Transfer_max)
    procedure(state_function) :: dtauda

    w = 0
    y = 0
    taustart = min(times(1), GetTauStart(min(500._dl, EV%q)))
    ! No dense output; set explicitly since EV is an OpenMP private copy (not reliably default-initialized)
    EV%tau_dense_limit = 0
    call initial(EV, y, taustart)

    tau = taustart
    ind = 1
    tol1 = base_tol/exp(CP%Accuracy%AccuracyBoost*CP%Accuracy%IntTolBoost - 1)
    ! Smaller tolerance as for high precision transfer functions, as steps are long at late times and at high k: they are not
    ! limited by stability, and the late-time photon multipoles, which can be output, are tiny
    tol1 = min(tol1, max(tol1/100, 1.e-8_dl))
    do j = 1, size(times)
        tauend = times(j)
        call GaugeInterface_EvolveScal(EV, tau, y, tauend, tol1, ind, rk, w)
        yprime = 0
        EV%OutputTransfer => Arr
        EV%OutputSources => sources
        EV%OutputStep = 0
        if (ncustomsources > 0) EV%CustomSources => custom_sources
        call derivs(EV, EV%ScalEqsToPropagate, tau, y, yprime)
        nullify(EV%OutputTransfer, EV%OutputSources, EV%CustomSources)
        call Data%ThermoData%Values(tau, a, cs2, opacity)
        outputs(1:Transfer_max, j, EV%q_ix) = Arr
        outputs(Transfer_max + 1, j, EV%q_ix) = a
        outputs(Transfer_max + 2, j, EV%q_ix) = y(ix_etak) ! etak
        adotoa = 1/(a*dtauda(Data, a))
        ddelta = (yprime(ix_clxc)*Data%grhoc + yprime(ix_clxb)*Data%grhob)/(Data%grhob + Data%grhoc)
        delta = (Data%grhoc*y(ix_clxc) + Data%grhob*y(ix_clxb))/(Data%grhob + Data%grhoc)
        growth = ddelta/delta/adotoa
        outputs(Transfer_max + 3, j, EV%q_ix) = adotoa ! hubble
        outputs(Transfer_max + 4, j, EV%q_ix) = growth
        if (.not. EV%no_phot_multpoles) then
            outputs(Transfer_max + 5, j, EV%q_ix) = y(EV%g_ix + 1) ! v_g
            if (EV%TightCoupling) then
                outputs(Transfer_max + 6, j, EV%q_ix) = EV%pig
                outputs(Transfer_max + 7, j, EV%q_ix) = EV%pig/4 - 5._dl/8*EV%pigdot/opacity
            else
                outputs(Transfer_max + 6, j, EV%q_ix) = y(EV%g_ix + 2) ! pi_g
                outputs(Transfer_max + 7, j, EV%q_ix) = y(EV%polind + 2) ! E_2
            end if
        else
            ! late-time approximation, as in equations_scalar.f90 (the others are zero), using clxcdot = -k*z
            outputs(Transfer_max + 5, j, EV%q_ix) = 4*yprime(ix_clxc)/(3*EV%k_buf)
        end if
        if (.not. EV%no_nu_multpoles) then
            outputs(Transfer_max + 8, j, EV%q_ix) = y(EV%r_ix + 1) ! v_r
        else
            outputs(Transfer_max + 8, j, EV%q_ix) = 4*yprime(ix_clxc)/(3*EV%k_buf)
        end if
        outputs(Transfer_max + 9:Transfer_max + 9 + nsources - 1, j, EV%q_ix) = sources
        if (ncustomsources > 0) then
            outputs(Transfer_max + 9 + nsources: &
                Transfer_max + 9 + nsources + ncustomsources - 1, j, EV%q_ix) = custom_sources
        end if

        if (global_error_flag /= 0) return
    end do

    end subroutine GetOutputEvolutionFork

    function RequireThermoData(this, caller) result(ok)
    ! Thermo_Init needs the recombination time steps set by InitVars, so background-only
    ! CAMBdata (from calc_background_no_thermo) cannot be used here.
    type(CAMBdata), intent(in) :: this
    character(len=*), intent(in) :: caller
    logical :: ok

    ok = this%ThermoData%HasThermoData
    if (.not. ok) call GlobalError(trim(caller) // ': thermal history not calculated ' // &
        '(use calc_background rather than calc_background_no_thermo)', error_unsupported_params)

    end function RequireThermoData

    function CAMB_TimeEvolution(this, nq, q, ntimes, times, noutputs, outputs, &
        ncustomsources, c_source_func) result(err)
    use GaugeInterface
    use CAMBmain
    type(CAMBdata), target :: this
    integer, intent(in) :: nq, ntimes, noutputs, ncustomsources
    real(dl), intent(in) :: q(nq), times(ntimes)
    real(dl), intent(out) :: outputs(noutputs, ntimes, nq)
    type(C_FUNPTR), intent(in) :: c_source_func
    integer err, q_ix, n_rayleigh
    real(dl) taustart
    logical have_tables
    type(EvolutionVars) :: EV
    type(TCustomSourceParams) :: Old
    logical :: want_tensors, want_vectors
    type(TThermoState), allocatable :: Saved

    global_error_flag = 0
    outputs = 0
    if (this%closed .and. nint(minval(q)*this%curvature_radius) < 3) &
        call GlobalError('Wavenumber below the lowest mode of the closed model, q = 3/curvature radius', &
        error_unsupported_params)
    if (global_error_flag /= 0 .or. .not. RequireThermoData(this, 'CAMB_TimeEvolution')) then
        err = global_error_flag
        return
    end if
    n_rayleigh = this%CP%Rayleigh%num_nodes
    if (n_rayleigh > 0) then
        ! The equations use the Rayleigh tables of the thermal history, so num_nodes cannot be changed afterwards
        have_tables = allocated(this%ThermoData%Rayleigh)
        if (have_tables) have_tables = this%ThermoData%Rayleigh%n == n_rayleigh
        if (.not. have_tables) then
            call GlobalError('CAMB_TimeEvolution: Rayleigh num_nodes changed after the thermal history was ' // &
                'calculated', error_unsupported_params)
            err = global_error_flag
            return
        end if
    end if
    call SetActiveState(this)
    if (ncustomsources > 0) then
        ! Convert C to Fortran procedure pointer.
        Old = State%CP%CustomSources
        State%CP%CustomSources%c_source_func = c_source_func
        State%CP%CustomSources%num_custom_sources = ncustomsources
    end if

    taustart = min(times(1), GetTauStart(maxval(q)))
    if (taustart < this%ThermoData%tauminn) then
        ! Starting earlier changes the time steps and (slightly) everything else set from the thermal history, so
        ! restore them afterwards: other results, and any saved time sources, are for the original ones
        allocate(Saved)
        call Saved%Save(this)
        call this%ThermoData%Init(this, taustart)
    end if
    ! Scalar modes only: with WantTensors, GetNumEqns would set up the tensor indices in the same EV,
    ! overwriting the scalar g_ix and r_ix (as in CAMB_TransfersToPowers)
    want_tensors = this%CP%WantTensors
    want_vectors = this%CP%WantVectors
    this%CP%WantTensors = .false.
    this%CP%WantVectors = .false.
    ! Neutrino switch times etc. are module variables, so may be from a different calculation done since
    call GaugeInterface_Init
    max_sound_k_aH = unlimited_sound_k_aH ! as can output the dark energy perturbations
    !$OMP PARALLEL DO DEFAULT(SHARED), SCHEDULE(DYNAMIC), PRIVATE(EV, q_ix)
    do q_ix = 1, nq
        if (global_error_flag == 0) then
            EV%q_ix = q_ix
            EV%q = q(q_ix)
            EV%TransferOnly = .false.
            EV%EarlyOutput = any(times < this%taurend)
            EV%q2 = EV%q**2
            EV%ThermoData => this%ThermoData
            call GetNumEqns(EV)
            call GetOutputEvolutionFork(State, EV, times, outputs, 3, ncustomsources)
        end if
    end do
    !$OMP END PARALLEL DO
    this%CP%WantTensors = want_tensors
    this%CP%WantVectors = want_vectors
    if (ncustomsources > 0) State%CP%CustomSources = Old
    if (allocated(Saved)) call Saved%Restore(this)
    err = global_error_flag

    end function CAMB_TimeEvolution

    subroutine GetBackgroundThermalEvolution(this, ntimes, times, outputs)
    use Interpolation, only: TLogRegularCubicSpline
    type(CAMBdata) :: this
    integer, intent(in) :: ntimes
    real(dl), intent(in) :: times(ntimes)
    real(dl) :: outputs(9, ntimes)
    type(TLogRegularCubicSpline) :: xe_spline, Tb_spline
    real(dl) :: a, tau, tau_max, tau_spline, cs2b, opacity, Tbaryon, dopacity, ddopacity, &
        visibility, dvisibility, ddvisibility, exptau, lenswindow
    integer ix

    global_error_flag = 0
    if (.not. RequireThermoData(this, 'GetBackgroundThermalEvolution')) return

    associate(T => this%ThermoData)
        tau_max = T%tauminn*exp((T%nthermo - 1)*T%dlntau)
        call xe_spline%Init(T%tauminn, tau_max, T%nthermo, T%xe)
        call Tb_spline%Init(T%tauminn, tau_max, T%nthermo, T%tb)

        outputs = 0
        do ix = 1, ntimes
            tau = times(ix)
            if (tau < T%tauminn*1.01) cycle
            tau_spline = min(tau, tau_max)
            call T%Values(tau, a, cs2b, opacity)
            call T%IonizationFunctionsAtTime(tau, a, opacity, dopacity, ddopacity, &
                visibility, dvisibility, ddvisibility, exptau, lenswindow)

            outputs(1, ix) = xe_spline%Value(tau_spline)
            Tbaryon = Tb_spline%Value(tau_spline)

            outputs(2, ix) = opacity
            outputs(3, ix) = visibility
            outputs(4, ix) = cs2b
            outputs(5, ix) = Tbaryon
            outputs(6, ix) = dopacity
            outputs(7, ix) = ddopacity
            outputs(8, ix) = dvisibility
            outputs(9, ix) = ddvisibility
        end do
    end associate

    end subroutine GetBackgroundThermalEvolution

    end module handles
