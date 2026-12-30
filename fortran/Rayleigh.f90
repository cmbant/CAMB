    module RayleighScattering
    ! Rayleigh scattering of the CMB from neutral hydrogen and helium, arXiv:1307.8148: cross-section and
    ! dependence on the observed frequency.
    !
    ! The perturbations of photons with observed frequency nu differ from those of the low-frequency limit (where there is
    ! only Thomson scattering) by some D(nu). The equations are solved for D at a few node frequencies nu_i, using the exact
    ! opacity at each. D is a smooth function of frequency, so all other frequencies can be obtained by interpolation,
    !   D(nu) = sum_i w_i(nu) D(nu_i).
    ! At low optical depth D is proportional to the cross-section, so what is interpolated is D divided by the
    ! cross-section at a redshift near recombination, using a polynomial in nu^2. This also gives the average over
    ! the CMB spectrum needed for the effect on the baryons and metric.
    use precision
    use constants, only: k_B, h_P
    implicit none
    private

    integer, parameter, public :: max_rayleigh_nodes = 4
    ! Observed node frequencies (GHz) for each number of nodes. The error in D is at most about 2e-2 (2 nodes) or 2e-4 (3)
    ! up to 800 GHz, or 5e-4 up to 1000 GHz (4)
    real(dl), parameter :: node_frequencies(max_rayleigh_nodes, 2:max_rayleigh_nodes) = reshape( &
        [400._dl, 800._dl, 0._dl, 0._dl, 300._dl, 650._dl, 800._dl, 0._dl, 300._dl, 600._dl, 800._dl, 1000._dl], &
        [max_rayleigh_nodes, max_rayleigh_nodes - 1])

    real(dl), parameter :: rayleigh_nu_eff = 3.1017e6_dl ! GHz, sqrt(8/9) c R_A
    ! The cross-section is sigma_T*(nu/nu_eff)^4 times the square of the polarizability of hydrogen relative to the static
    ! value. In y = (nu/nu_eff)^2 this has a pole at Lyman-alpha, with residue from the oscillator strength, and the
    ! rest is a slowly varying series, from the exact expansion of the polarizability of the ground state.
    real(dl), parameter :: lyman_alpha_y = 81._dl/128, lyman_alpha_residue = 1048576._dl/1594323
    real(dl), parameter :: polarizability_series(0:4) = [545747._dl/1594323, 35311951._dl/129140163, &
        20686533109._dl/83682825624._dl, 0.238571474647626_dl, 0.239574138747935_dl]
    ! Constant above this nu/nu_eff, which is only reached when there are negligibly few neutral atoms
    real(dl), parameter :: max_x = 0.7_dl
    real(dl), parameter :: interpolation_z = 1090._dl ! redshift of the cross-section used for interpolation

    ! FOR TESTS ONLY (frequency in GHz if non-zero, used when the thermal history is calculated). Treat all photons as
    ! having this frequency in the effect on the baryons and metric. If also num_nodes = 0, instead add the Rayleigh
    ! opacity at this frequency to the Thomson one everywhere, so that the standard calculation gives the spectra at this
    ! frequency (not with Evolve_baryon_cs, which gets x_e from the opacity)
    real(dl), public :: rayleigh_test_frequency = 0

    public RayleighCrossSection, RayleighNodes, RayleighWeights, RayleighSpectrumWeights

    contains

    elemental real(dl) function RayleighCrossSection(nu) result(sigma)
    ! Cross-section of hydrogen in units of the Thomson cross-section, at frequency nu (GHz, at the scattering)
    real(dl), intent(in) :: nu
    real(dl) y

    y = min(nu/rayleigh_nu_eff, max_x)**2
    associate(b => polarizability_series)
        sigma = (y*(lyman_alpha_residue/(1 - y/lyman_alpha_y) &
            + b(0) + y*(b(1) + y*(b(2) + y*(b(3) + y*b(4))))))**2
    end associate

    end function RayleighCrossSection

    pure function RayleighNodes(n) result(nodes)
    integer, intent(in) :: n
    real(dl) nodes(n)

    nodes = node_frequencies(:n, n)

    end function RayleighNodes

    pure function RayleighWeights(n, nu) result(weights)
    ! Interpolation weights w_i(nu) of the n nodes for observed frequency nu
    integer, intent(in) :: n
    real(dl), intent(in) :: nu
    real(dl) weights(n), nodes(n)
    integer i, j

    nodes = RayleighNodes(n)
    do i = 1, n
        weights(i) = RayleighCrossSection(nu*(1 + interpolation_z))/RayleighCrossSection(nodes(i)*(1 + interpolation_z))
        do j = 1, n
            if (j /= i) weights(i) = weights(i)*(nu**2 - nodes(j)**2)/(nodes(i)**2 - nodes(j)**2)
        end do
    end do

    end function RayleighWeights

    pure function RayleighSpectrumWeights(n, TCMB) result(weights)
    ! Interpolation weights averaged over the CMB photons, weighted as for the energy density of temperature
    ! perturbations: x^4 e^x/(e^x - 1)^2 with x = h nu/(k_B T)
    integer, intent(in) :: n
    real(dl), intent(in) :: TCMB
    real(dl) weights(n), x, f, norm
    real(dl), parameter :: dx = 0.25_dl
    integer i

    ! (the trapezoidal rule converges exponentially)
    weights = 0
    norm = 0
    do i = 1, 240
        x = i*dx
        f = x**4*exp(-x)/(1 - exp(-x))**2
        norm = norm + f
        weights = weights + f*RayleighWeights(n, x*k_B*TCMB/h_P/1e9_dl)
    end do
    weights = weights/norm

    end function RayleighSpectrumWeights

    end module RayleighScattering
