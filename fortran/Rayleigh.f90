    module RayleighScattering
    ! Rayleigh scattering of the CMB from neutral hydrogen and helium, arXiv:1307.8148.
    !
    ! The cross section is sigma_T*[(nu/nu_eff)^4 + ...], with nu = nu_0/a the frequency at the scattering, so the photon
    ! perturbations depend on the observed frequency nu_0. The perturbation equations (equations_scalar.f90, derivst)
    ! evolve one photon distribution as without Rayleigh scattering, the base distribution, and the difference from it
    ! of the distribution in each of a number of channels. Each channel is one observed frequency.
    !
    ! Without the effect on the baryons, the base distribution has Thomson scattering only. With it, the base opacity
    ! includes the average of the Rayleigh opacity over the photon momentum density perturbation, so that the base
    ! distribution is the average photon perturbation: it is what the baryons and the metric see, and total momentum is
    ! conserved exactly. The equations and tight coupling expansion are then unchanged, apart from using that opacity.
    ! (This neglects the covariance over the spectrum of the opacity and the frequency-dependent perturbations, which is
    ! second order in the Rayleigh opacity. It changes the effect on the baryon perturbations by less than 1%, comparing
    ! with a calculation that evolves perturbations at many frequencies together.) The first channel is then the
    ! zero-frequency limit, with Thomson scattering only, which gives the standard frequency-independent C_l.
    use precision
    use constants, only: const_pi, k_B, h_P
    implicit none
    private

    ! Effective resonance frequency in GHz, sqrt(8/9)*c*R_H: the hydrogen cross section is sigma_T*(nu/nu_eff)^4 for
    ! nu << nu_eff
    real(dl), parameter, public :: rayleigh_nu_eff = 3101692._dl
    ! The cross section is sigma_T*(nu/nu_eff)^4 times the square of the polarizability of hydrogen relative to its static
    ! value. As a function of y = (nu/nu_eff)^2 this has a pole at the Lyman-alpha resonance y = 81/128. The residue
    ! (from the oscillator strength) and the power series of the remainder are exact results for the 1s state. The
    ! total agrees with the usual series 1 + 638/243*y + 1299667/236196*y^2 + ..., but is accurate much closer to the
    ! resonance: to 0.01% for nu/nu_eff < 0.45 and 0.1% for nu/nu_eff < 0.55
    real(dl), parameter :: lyman_alpha_y = 81._dl/128, lyman_alpha_residue = 1048576._dl/1594323
    real(dl), parameter :: polarizability_series(0:4) = [545747._dl/1594323, 35311951._dl/129140163, &
        20686533109._dl/83682825624._dl, 0.238571474647626_dl, 0.239574138747935_dl]
    ! The cross section is constant above this nu/nu_eff, which is only reached when the neutral fraction is negligible
    real(dl), parameter :: rayleigh_max_x = 0.7_dl
    ! Largest observed frequency in GHz (0.8 of the Lyman-alpha frequency at z = 1300)
    real(dl), parameter, public :: rayleigh_max_frequency = 1500._dl
    ! Cross section of helium relative to that of hydrogen
    real(dl), parameter :: rayleigh_helium_ratio = 0.1_dl

    type, public :: TRayleighParams
        ! Whether to include the momentum exchanged with the baryons (and effect on the average photon perturbations)
        logical :: baryon_effect = .false.
        ! Observed frequencies in GHz
        real(dl), allocatable :: frequencies(:)
    contains
    procedure :: NumFrequencies => TRayleighParams_NumFrequencies
    procedure :: NumChannels => TRayleighParams_NumChannels
    procedure :: ChannelFrequency => TRayleighParams_ChannelFrequency
    end type TRayleighParams

    public :: RayleighCrossSection, RayleighMeanCrossSection, RayleighScatterers

    contains

    pure integer function TRayleighParams_NumFrequencies(this) result(n)
    class(TRayleighParams), intent(in) :: this

    n = 0
    if (allocated(this%frequencies)) n = size(this%frequencies)

    end function TRayleighParams_NumFrequencies

    pure integer function TRayleighParams_NumChannels(this) result(n)
    ! Number of distributions evolved in addition to the base one
    class(TRayleighParams), intent(in) :: this

    n = this%NumFrequencies()
    if (this%baryon_effect) n = n + 1

    end function TRayleighParams_NumChannels

    pure real(dl) function TRayleighParams_ChannelFrequency(this, channel) result(frequency)
    class(TRayleighParams), intent(in) :: this
    integer, intent(in) :: channel

    if (.not. this%baryon_effect) then
        frequency = this%frequencies(channel)
    else if (channel == 1) then
        frequency = 0
    else
        frequency = this%frequencies(channel - 1)
    end if

    end function TRayleighParams_ChannelFrequency

    elemental real(dl) function RayleighCrossSection(x) result(sigma)
    ! Cross section for hydrogen in units of the Thomson cross section, x = nu/nu_eff
    real(dl), intent(in) :: x
    real(dl) y

    y = min(x, rayleigh_max_x)**2
    associate(b => polarizability_series)
        sigma = (y*(lyman_alpha_residue/(1 - y/lyman_alpha_y) &
            + b(0) + y*(b(1) + y*(b(2) + y*(b(3) + y*b(4))))))**2
    end associate

    end function RayleighCrossSection

    pure real(dl) function RayleighMeanCrossSection(a, TCMB) result(sigma)
    ! Cross section averaged over the momentum density of the photon perturbations, i.e. weighted by
    ! -q^4 df/dq = q^4 e^q/(e^q - 1)^2 with q = h nu/(k_B T)
    real(dl), intent(in) :: a, TCMB
    integer i
    integer, parameter :: nq = 80
    real(dl), parameter :: dq = 0.5_dl
    real(dl) q, x_fac

    ! The trapezoidal rule converges exponentially here for smooth functions
    x_fac = k_B/h_P/1e9_dl*TCMB/a/rayleigh_nu_eff
    sigma = 0
    do i = 1, nq
        q = i*dq
        sigma = sigma + q**4*exp(-q)/(1 - exp(-q))**2*RayleighCrossSection(q*x_fac)
    end do
    sigma = sigma*dq/(4*const_pi**4/15)

    end function RayleighMeanCrossSection

    pure real(dl) function RayleighScatterers(xe, fHe) result(n)
    ! Number of neutral scatterers per hydrogen nucleus, scaled to the cross section of hydrogen, from the ionization
    ! fraction due to recombination (neglecting ionized helium once hydrogen starts to recombine)
    real(dl), intent(in) :: xe, fHe
    real(dl) x_He

    x_He = 0
    if (fHe > 0) x_He = min(1._dl, max(0._dl, xe - 1)/fHe)
    n = max(0._dl, 1 - xe) + rayleigh_helium_ratio*fHe*(1 - x_He)

    end function RayleighScatterers

    end module RayleighScattering
