    ! Helper routines of the scalar perturbation equations of W modes (equations_scalar.f90, generated from
    ! equations/scalar.eqs). This file is not compiled on its own: it is included (Fortran include) as internal
    ! procedures of routines that define the integer parameter W, the number of modes; y(m, i) is variable i of mode m.

    subroutine HierarchyTail(nmode, all_modes, kv, scatter, coupling, y, yprime)
    ! Effect of the multipoles l > 3 on l = 3, from nmode damped modes u_j. y(:, 0) is l = 3 and is followed by the real and
    ! imaginary parts of each u_j. all_modes is tail_modes_T or tail_modes_E (see equations.f90).
    integer, intent(in) :: nmode
    real(dl), intent(in) :: all_modes(4, *), kv(W), scatter, coupling(W)
    real(dl), intent(in) :: y(W, 0:2*nmode)
    real(dl), intent(inout) :: yprime(W, 0:2*nmode)
    real(dl) :: sum_u(W), kv_y0(W), damp(W), freq(W), u_re(W), u_im(W)
    integer j

    sum_u = 0
    kv_y0 = kv*y(:, 0)
    associate(modes => all_modes(:, nmode*(nmode - 1)/2:(nmode + 2)*(nmode - 1)/2))
        do j = 1, nmode
            u_re = y(:, 2*j - 1)
            u_im = y(:, 2*j)
            sum_u = sum_u + u_re
            damp = kv*modes(1, j) - scatter
            freq = kv*modes(2, j)
            yprime(:, 2*j - 1) = damp*u_re - freq*u_im + modes(3, j)*kv_y0
            yprime(:, 2*j) = damp*u_im + freq*u_re + modes(4, j)*kv_y0
        end do
    end associate
    yprime(:, 0) = yprime(:, 0) - coupling*sum_u

    end subroutine HierarchyTail

    subroutine DarkEnergyStressEnergy(a, dgq, dgrho, grho, grhov_t, w_de, gpres_noDE, etak, adotoa, k, Kf1, y, yprime, &
        nvar, w_ix, dgrho_de, dgq_de)
    ! Dark energy density and heat flux perturbations. A single mode uses the single-mode procedure of the class
    ! (given all the variables), W > 1 modes the mode-array version (by default looping over the modes).
    integer, intent(in) :: nvar, w_ix
    real(dl), intent(in) :: a, grho, grhov_t, w_de, gpres_noDE, adotoa
    real(dl), intent(in), dimension(W) :: dgq, dgrho, etak, k, Kf1
    real(dl), intent(in) :: y(W, nvar)
    real(dl), intent(inout) :: yprime(W, nvar)
    real(dl), intent(out), dimension(W) :: dgrho_de, dgq_de
    real(dl) dgrho_de_m, dgq_de_m
    integer m

    if (W == 1) then
        do m = 1, W
            call State%CP%DarkEnergy%PerturbedStressEnergy(dgrho_de_m, dgq_de_m, a, dgq(m), dgrho(m), grho, grhov_t, &
                w_de, gpres_noDE, etak(m), adotoa, k(m), Kf1(m), y(m, :), yprime(m, :), w_ix)
            dgrho_de(m) = dgrho_de_m
            dgq_de(m) = dgq_de_m
        end do
    else
        call State%CP%DarkEnergy%PerturbedStressEnergyModes(dgrho_de, dgq_de, a, dgq, dgrho, grho, grhov_t, w_de, &
            gpres_noDE, etak, adotoa, k, Kf1, y, yprime, w_ix)
    end if

    end subroutine DarkEnergyStressEnergy

    subroutine DarkEnergyEvolve(w_de, w_ix, a, adotoa, k, z, y, yprime, nvar)
    ! Time derivatives of the dark energy perturbation variables, as for DarkEnergyStressEnergy
    integer, intent(in) :: w_ix, nvar
    real(dl), intent(in) :: w_de, a, adotoa
    real(dl), intent(in), dimension(W) :: k, z
    real(dl), intent(in) :: y(W, nvar)
    real(dl), intent(inout) :: yprime(W, nvar)
    integer m

    if (W == 1) then
        do m = 1, W
            call State%CP%DarkEnergy%PerturbationEvolve(yprime(m, :), w_de, w_ix, a, adotoa, k(m), z(m), y(m, :))
        end do
    else
        call State%CP%DarkEnergy%PerturbationEvolveModes(yprime, w_de, w_ix, a, adotoa, k, z, y)
    end if

    end subroutine DarkEnergyEvolve

    subroutine DarkEnergyAnisoStress(a, dgrho_de, dgq_de, grho, gpres, w_de, grhok, adotoa, Kf1, k, grhov_t, z, k2, &
        yprime, y, nvar, w_ix, diff_rhopi_de)
    ! Dark energy term of the derivative of the anisotropic stress (a: the scale factor, only used by the transpose)
    integer, intent(in) :: nvar, w_ix
    real(dl), intent(in) :: a, grho, gpres, w_de, grhok, adotoa, grhov_t
    real(dl), intent(in), dimension(W) :: dgrho_de, dgq_de, Kf1, k, z, k2
    real(dl), intent(in), dimension(W, nvar) :: yprime, y
    real(dl), intent(out) :: diff_rhopi_de(W)
    integer m

    do m = 1, W
        diff_rhopi_de(m) = State%CP%DarkEnergy%diff_rhopi_Add_Term(dgrho_de(m), dgq_de(m), grho, gpres, w_de, grhok, &
            adotoa, Kf1(m), k(m), grhov_t, z(m), k2(m), yprime(m, :), y(m, :), w_ix)
    end do

    end subroutine DarkEnergyAnisoStress

    subroutine DarkEnergySoundSpeed(cs2_de)
    ! Rest frame sound speed squared, as given to custom sources
    real(dl), intent(out) :: cs2_de

    select type (DE => State%CP%DarkEnergy)
    class is (TDarkEnergyEqnOfState)
        cs2_de = DE%cs2_lam
    class default
        cs2_de = 1
    end select

    end subroutine DarkEnergySoundSpeed
