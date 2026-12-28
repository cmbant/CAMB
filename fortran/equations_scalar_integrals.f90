    ! Generated from fortran/equations/scalar.eqs by fortran/equations/generate.py: do not edit. Change the equations
    ! file and run "python fortran/equations/generate.py"; the format is described in fortran/equations/README.md.
    !
    ! Integrals of the scalar equations needed outside them, as internal procedures of a routine that
    ! defines the integer parameter W.

    subroutine Nu_Integrate_L012(EV, y, a, nu, drhonu, fnu, dpnu, pinu)
    type(TEvolutionLayout), intent(in) :: EV
    real(dl), intent(in) :: y(W, *), a
    integer, intent(in) :: nu
    real(dl), intent(out), dimension(W) :: drhonu, fnu, dpnu, pinu
    integer iq
    real(dl) :: am, aq, v
    real(dl), dimension(W) :: dp_int

    am = a*State%nu_masses(nu)
    drhonu = 0
    fnu = 0
    dp_int = 0
    pinu = 0
    !DIR$ LOOP COUNT MIN(3), AVG(3)
    do iq = 1, EV%nq(nu)
        aq = am/State%NuPerturbations%nu_q(iq)
        v = 1._dl/sqrt(1._dl + aq*aq)
        drhonu = drhonu + State%NuPerturbations%nu_int_kernel(iq)*y(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + &
            1))*sqrt(1._dl + aq*aq)
        fnu = fnu + State%NuPerturbations%nu_int_kernel(iq)*y(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) + 1)
        dp_int = dp_int + State%NuPerturbations%nu_int_kernel(iq)*y(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + &
            1))*v
        pinu = pinu + State%NuPerturbations%nu_int_kernel(iq)*y(:, EV%nu_ix(nu) + (iq - 1)*(EV%lmaxnu_tau(nu) + 1) &
            + 2)*v
    end do
    do iq = EV%nq(nu) + 1, State%NuPerturbations%nqmax
        aq = am/State%NuPerturbations%nu_q(iq)
        v = 1._dl/sqrt(1._dl + aq*aq)
        drhonu = drhonu + State%NuPerturbations%nu_int_kernel(iq)*(y(:, EV%r_ix) + &
            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*y(:, EV%nu_pert_ix))*sqrt(1._dl + aq*aq)
        fnu = fnu + State%NuPerturbations%nu_int_kernel(iq)*(y(:, EV%r_ix + 1) + &
            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*y(:, EV%nu_pert_ix + 1))
        dp_int = dp_int + State%NuPerturbations%nu_int_kernel(iq)*(y(:, EV%r_ix) + &
            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*y(:, EV%nu_pert_ix))*v
        pinu = pinu + State%NuPerturbations%nu_int_kernel(iq)*(y(:, EV%r_ix + 2) + &
            (State%nu_masses(nu)/State%NuPerturbations%nu_q(iq))**2/2._dl*y(:, EV%nu_pert_ix + 2))*v
    end do
    dpnu = dp_int/3._dl

    end subroutine Nu_Integrate_L012
