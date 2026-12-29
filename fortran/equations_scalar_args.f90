    ! Declarations of the arguments of the routines with the equations in equations_scalar.f90, see there.
    ! This file is not compiled on its own: it is included (Fortran include) in those routines.
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: n
    real(dl), intent(in) :: tau
    real(dl), intent(in) :: ay(W, n/W)
    real(dl), intent(inout) :: ayprime(W, n/W)
    ! Data of each mode: wavenumber and hierarchy coefficients (EV%k_buf, EV%denlk etc.)
    real(dl), intent(in) :: k(W), k2(W)
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, polfack, Kf
    ! Modes using the tight coupling equations
    logical, intent(in) :: tight(W)
    ! Set if any mode is tightly coupled: tight coupling photon anisotropic stress and derivative (EV%pig, EV%pigdot)
    real(dl), intent(inout) :: pig_tc(W), pigdot_tc(W)
    real(dl), pointer, intent(in) :: OutputSources(:, :), CustomSources(:, :)
    real, pointer, intent(in) :: OutputTransfer(:, :)
    procedure(TSource_func), pointer :: custom_sources_func
