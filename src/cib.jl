# The cosmic infrared background: dusty galaxies in dark-matter halos and subhalos, with a luminosity that depends on mass,
# frequency and redshift. Model of Shang et al. (2012, arXiv:1109.1522) as fitted by Planck 2013 results XXX
# (arXiv:1309.0382), eqs. 34 and 42-55. Halos have 200 times the mean density, the mass function and bias are those of Tinker
# et al. (2010), the subhalos those of Tinker & Wetzel (2010), the NFW concentration that of Duffy et al. (2008).

"""
    CIBModel(; α = 0.36, T0 = 24.4, β = 1.75, γ = 1.7, δ = 3.6, log10Meff = 12.6, σ²_LM = 0.5, L0 = 6.4e-8, subhalos = 0.13)

Infrared luminosity of a galaxy in a halo or subhalo of mass M (M⊙) at the rest-frame frequency ν,

    L_ν(M, z) = L0 (1+z)^δ · M (2πσ²_LM)^{-1/2} exp[-log₁₀²(M/M_eff)/2σ²_LM] · Θ(ν, T_d),   T_d = T0 (1+z)^α,

with Θ ∝ ν^β B_ν(T_d) up to the frequency where its logarithmic slope is -γ, and ν^-γ above; Θ = 1 there. The defaults are
the means of table 9 of Planck 2013 results XXX. `L0` (Jy Mpc²/M⊙) is not printed there.

`subhalos` is the amplitude A of the number of subhalos of mass m = xM per ln m, A x^-0.7 exp(-9.9x^2.5). The simulations in
fig. 8 of Tinker & Wetzel (2010, arXiv:0909.1325) have A = 0.13. The value 0.30 found in other codes is the same function
per log₁₀m.
"""
struct CIBModel{T<:Real}
    α::T
    T0::T
    β::T
    γ::T
    δ::T
    log10Meff::T
    σ²_LM::T
    L0::T
    subhalos::T
    function CIBModel(; α=0.36, T0=24.4, β=1.75, γ=1.7, δ=3.6, log10Meff=12.6, σ²_LM=0.5, L0=6.4e-8, subhalos=0.13)
        for (name, x) in (("T0", T0), ("σ²_LM", σ²_LM), ("L0", L0))
            _check_range(name, x, 0, Inf; open=true)
        end
        _check_range("γ", γ, 0, Inf)
        _check_range("subhalos", subhalos, 0, Inf)
        _check_range("β", β, 0, 5)
        v = promote(float(α), T0, β, γ, δ, log10Meff, σ²_LM, L0, subhalos)
        new{typeof(v[1])}(v...)
    end
end

"Θ(ν, T_d) for a rest-frame frequency in GHz."
function _cib_sed(m::CIBModel, ν, Td)
    x = 2π * Constants.ħ_SI * ν * 1e9 / (Constants.k_B_SI * Td)
    # the slope of x^{3+β}/(eˣ-1) is -γ where x = q(1 - e^{-x})
    q = 3 + m.β + m.γ
    x0 = q
    for _ in 1:30
        x0 = q * -expm1(-x0)
    end
    x < x0 ? (x / x0)^(3 + m.β) * expm1(x0) / expm1(x) : (x0 / x)^m.γ
end

"Luminosity per L0 (1+z)^δ Θ of a galaxy in a halo of mass `M`."
_cib_luminosity(m::CIBModel, M) =
    M / sqrt(2π * m.σ²_LM) * exp(-(log10(M) - m.log10Meff)^2 / (2m.σ²_LM))

"Number of subhalos per ln m in a halo of mass M, x = m/M, with the mass at accretion (Tinker & Wetzel 2010, eq. 10)."
_subhalos(m::CIBModel, x) = m.subhalos * x^-0.7 * exp(-9.9 * x^2.5)

"""
    CIBHalos(c, rec; zmax = 10, Mmin = 1e10, Mmax = 1e16, nz = 32, nM = 48)

The halos that host the infrared galaxies: their number, bias and profile at `nz` redshifts and `nM` masses, and the linear
spectrum. This is the slow part of [`cib_spectra`](@ref) and does not depend on the [`CIBModel`](@ref), so one
`CIBHalos` serves any number of models.
"""
struct CIBHalos{C<:Cosmology,P,T<:Real}
    cosmo::C
    z::Vector{Float64}
    χ::Vector{T}            # Mpc
    dχ::Vector{T}           # quadrature weights
    χs::T                   # distance to last scattering
    P::Vector{P}
    Mmin::Float64
    M::Vector{Float64}
    n::Matrix{T}            # weight × dn/dlnM [mass, redshift]
    b::Matrix{T}
end

function CIBHalos(c::Cosmology, rec::RecombinationSolution; zmax=10.0, Mmin=1e10, Mmax=1e16, nz=32, nM=48)
    _check_range("zmax", zmax, 0, 50; open=true)
    0 < Mmin < Mmax || throw(ArgumentError("need 0 < Mmin < Mmax"))
    x, wx = _gauss_rule(nz)
    y, wy = _gauss_rule(nM)
    L, S = log1p(zmax), log(Mmax / Mmin)
    # ln(1+z) = L u²: nearby halos dominate the one-halo term at low ℓ
    u = @. (1 + x) / 2
    z = @. expm1(L * u^2)
    M = @. Mmin * exp(S * (1 + y) / 2)
    P = matter_power_spectrum(c, rec; z, kmax=40 / _value(_R_of_M(c, Mmin)))
    χ = [comoving_distance(c, t) for t in z]
    # dχ = dln(1+z) (1+z)/H
    dχ = [L * u[i] * wx[i] * (1 + z[i]) / H_Mpc(c, 1 / (1 + z[i])) for i in 1:nz]
    R = _R_of_M.(Ref(c), M)
    T = typeof(_σ_and_slope(P[1], R[end])[1] * χ[1])
    n, b = zeros(T, nM, nz), zeros(T, nM, nz)
    for i in 1:nz
        f, bias = _tinker(z[i], 200), _tinker_bias(200)
        Threads.@threads for j in 1:nM
            σ, slope = _σ_and_slope(P[i], R[j])
            ν = 1.686 / σ
            n[j, i] = S / 2 * wy[j] * _ρ_halo(c) / M[j] * f(ν) * abs(slope) / 3
            b[j, i] = bias(ν)
        end
    end
    CIBHalos(c, z, T.(χ), T.(dχ), T(comoving_distance(c, z_star(rec))), P, Mmin, M, n, b)
end

"""
    CIBSpectra

Power spectra of the infrared background at the frequencies `ν` (GHz) without shot noise: `one_halo` and `two_halo`, as arrays
`[ℓ, ν, ν′]` in Jy²/sr; `φ[ℓ, ν]`, the cross-spectrum with the lensing potential of the CMB in Jy/sr; and `mean`, the
intensity in Jy/sr. `sum(s)` adds the first two.
"""
struct CIBSpectra{T<:Real}
    ℓ::Vector{Int}
    ν::Vector{Float64}
    one_halo::Array{T,3}
    two_halo::Array{T,3}
    φ::Matrix{T}
    mean::Vector{T}
end
Base.sum(s::CIBSpectra) = s.one_halo .+ s.two_halo

"""
    cib_spectra(halos, model = CIBModel(); ν = [217, 353, 545, 857], ℓs, colour = ones(length(ν)))
    cib_spectra(c, rec, model = CIBModel(); ν, ℓs, colour, kwargs...)

Spectra of the cosmic infrared background and its correlation with CMB lensing, as [`CIBSpectra`](@ref), for observed
frequencies `ν` in GHz and multipoles `ℓs`. `sum(s)[i, a, b]` is the clustering part of C_ℓ at `ℓs[i]`; the shot noise of the
galaxies is a constant to add. Without `colour` the result is the sky at exactly the frequencies `ν`. A measured map has a wide
band and the convention νI_ν = const: give its colour corrections in `colour`, one for each frequency, to compare with it.

    C_ℓ = ∫ dχ/χ² a² j̄_ν j̄_ν′ P(k = (ℓ+½)/χ, z)

The one-halo term pairs the central galaxy with satellites that follow the NFW profile, and the satellites with each other.
"""
function cib_spectra(h::CIBHalos, m::CIBModel=CIBModel(); ν=[217.0, 353.0, 545.0, 857.0],
    ℓs=unique(round.(Int, exp.(range(log(50), log(3000); length=30)))), colour=ones(length(ν)))
    c = h.cosmo
    length(colour) == length(ν) && all(>(0), colour) || throw(ArgumentError("colour needs one positive number for each frequency"))
    all(>(0), ν) || throw(ArgumentError("the frequencies must be positive, in GHz"))
    all(>=(2), ℓs) || throw(ArgumentError("the multipoles must be at least 2"))
    nz, nM, nℓ, nν = length(h.z), length(h.M), length(ℓs), length(ν)
    K = spatial_curvature_K(c)

    # central and satellite luminosity of each halo; frequency and redshift factor out
    y, wy = _gauss_rule(32)
    central = [_cib_luminosity(m, M) / 4π for M in h.M]
    satellite = map(h.M) do M
        half = log(M / h.Mmin) / 2
        sum(eachindex(y)) do i
            x = exp(half * (y[i] - 1))
            half * wy[i] * _subhalos(m, x) * _cib_luminosity(m, M * x) / 4π
        end
    end
    T = typeof(central[1] * h.n[1] * m.L0 * m.T0 * first(colour))
    one, two, φ, avg = zeros(T, nℓ, nν, nν), zeros(T, nℓ, nν, nν), zeros(T, nℓ, nν), zeros(T, nν)
    poisson = 3 / 2 * Ω_m(c) * Constants.H0_in_invMpc(c.h)^2
    ρ̄ = _ρ_halo(c)
    for i in 1:nz
        a = 1 / (1 + h.z[i])
        r = _sinK(K, h.χ[i])
        θ = [m.L0 * a^-m.δ * _cib_sed(m, f / a, m.T0 * a^-m.α) * q for (f, q) in zip(ν, colour)]
        n, b = view(h.n, :, i), view(h.b, :, i)
        avg .+= h.dχ[i] * a * sum(n .* (central .+ satellite)) .* θ
        lens = poisson / a * r * _sinK(K, h.χs - h.χ[i]) / _sinK(K, h.χs)
        # radius of 200 times the mean density, comoving, and its concentration
        size_ = [_R_of_M(c, M) / cbrt(200) for M in h.M]
        conc = [10.14 * (M * c.h / 2e12)^-0.081 * a^1.01 for M in h.M]
        unresolved = 1 - sum(n .* b .* h.M) / ρ̄
        for (q, ℓ) in enumerate(ℓs)
            k = (ℓ + 1 / 2) / r
            u = _nfw_window.(k, size_, conc)
            light = central .+ satellite .* u
            P = power(h.P[i], k)
            I1 = sum(@. n * satellite * u * (2central + satellite * u))
            D = sum(n .* b .* light)
            w = h.dχ[i] / r^2
            # matter: halos below the lowest mass have no profile on these scales
            matter = sum(@. n * h.M / ρ̄ * u * light) + D * P * (unresolved + sum(@. n * b * h.M / ρ̄ * u))
            for α in 1:nν
                φ[q, α] += w * a * θ[α] * lens * matter * 2 / (ℓ * (ℓ + 1))
                for β in 1:nν
                    one[q, α, β] += w * a^2 * θ[α] * θ[β] * I1
                    two[q, α, β] += w * a^2 * θ[α] * θ[β] * D^2 * P
                end
            end
        end
    end
    CIBSpectra(collect(Int, ℓs), collect(Float64, ν), one, two, φ, avg)
end

cib_spectra(c::Cosmology, rec::RecombinationSolution, m::CIBModel=CIBModel(); ν=[217.0, 353.0, 545.0, 857.0],
    ℓs=unique(round.(Int, exp.(range(log(50), log(3000); length=30)))), colour=ones(length(ν)), kwargs...) =
    cib_spectra(CIBHalos(c, rec; kwargs...), m; ν, ℓs, colour)
