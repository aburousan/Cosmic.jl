"""
Observables built from the perturbation hierarchy: transfer functions, the
matter power spectrum, σ₈, and the growth factor.

The Boltzmann solver is run with the primordial curvature perturbation set to
ℛ = 1 for every mode, so what it returns *is* the transfer function. The system
is linear, so the primordial spectrum

    P_ℛ(k) = A_s (k/k_pivot)^(n_s - 1) · 2π²/k³

is applied afterwards rather than being carried through the integration. That is
worth doing deliberately: it means changing A_s or n_s costs nothing, and only a
change to the *background* forces a re-solve.
"""

using QuadGK: quadgk

"""
    primordial_power(c, k)

Dimensionless primordial curvature power spectrum Δ²_ℛ(k). By default the power
law Δ²_ℛ(k) = A_s (k/k_pivot)^(n_s − 1), but if the cosmology carries a
`primordial` override (any callable `k ↦ Δ²_ℛ(k)`, e.g. an inflaton solution or a
tabulated broken-scale-invariance spectrum) that is used instead. The override
lets features, steps, running, or a computed inflationary spectrum enter without
touching the transfer-function machinery, since the spectrum is applied linearly
on top of the ℛ = 1 transfer functions.
"""
primordial_power(c::Cosmology, k) = _primordial_power(c.primordial, c, k)
_primordial_power(::Nothing, c::Cosmology, k) = c.A_s * (k / c.k_pivot)^(c.n_s - 1)
_primordial_power(p, c::Cosmology, k) = p(k)

"""
    MatterPowerSpectrum

Tabulated transfer function δ_m(k) at one redshift, ready to be turned into P(k).
Built by [`matter_power_spectrum`](@ref).
"""
struct MatterPowerSpectrum{C,Z<:Real,T<:Real,I}
    cosmo::C
    z::Z
    logk::Vector{Float64}
    δm::Vector{T}      # transfer function, ℛ = 1 normalisation
    interp::I
end

"""
    bao_k_grid(rec, kmin, kmax; per_decade = 10, per_decade_bao = 70,
               bao_center = 3.0, bao_width = 6.0)

Wavenumber grid with the sampling density boosted across the BAO region.

A uniform grid in ln k is the obvious choice and it is wrong, quietly. The baryon
acoustic oscillations in P(k) are periodic in *linear* k with period
Δk = 2π/r_s ≈ 0.04 /Mpc, so a log grid that comfortably resolves the turnover at
k_eq gives only two or three points per wiggle by k ~ 0.2, and the interpolated
spectrum comes out visibly kinked -- the wiggles get aliased, not smoothed.

CLASS solves this by varying the density (`perturbations.c`, and the defaults in
`precisions.h`): 10 points per decade in general, rising to 70 per decade inside a
window centred on 3·k_rec with logarithmic width 4, where k_rec = 2π/r_s(z_*). That
window is where the oscillations live. It is wider here, 6: with 4 the last wiggles near k = 0.4 are sampled too thinly and
P(k) is off by up to 1.4e-4 between the nodes, with 6 by 3e-5.

    dln k = ln10 / [ n_pk + (n_bao - n_pk)·(1 - tanh( ((ln k - ln(3 k_rec))/ln 6)^4 )) ]
"""
function bao_k_grid(rec::RecombinationSolution, kmin, kmax;
    per_decade=10.0, per_decade_bao=70.0, bao_center=3.0, bao_width=6.0)

    _check_k_range(kmin, kmax)
    _check_range("per_decade", per_decade, 0.1, 1e5)
    _check_range("per_decade_bao", per_decade_bao, 0.1, 1e5)
    k_rec = _value(2π / sound_horizon(rec.cosmo, z_star(rec)))
    lnc = log(bao_center * k_rec)
    lnw = log(bao_width)

    ks = [float(kmin)]
    k = float(kmin)
    while k < kmax
        u = (log(k) - lnc) / lnw
        dens = per_decade + (per_decade_bao - per_decade) * (1 - tanh(u^4))
        k *= 10^(1 / dens)
        push!(ks, k)
    end
    ks
end

"""
    matter_power_spectrum(c, rec; z = 0, kmin = 1e-4, kmax = 10, nk = nothing, total = false)

Solve the hierarchy on a grid of wavenumbers and tabulate the matter transfer
function at redshift `z`. `k` is in 1/Mpc. A vector of redshifts returns a vector of spectra and costs
about as much as one.

By default this returns the *cold* spectrum of everything but the neutrinos (cdm +
baryons, plus decaying or warm dark matter if present): `pk_cb` in CLASS, `delta_nonu`
in CAMB, and the input the halo mass function and σ(R) want. Pass `total = true` for
the total-matter spectrum including massive-neutrino density perturbations, which is
what CLASS and CAMB call the matter power spectrum (`pk`, `delta_tot`) and what
HMcode's two-halo term uses. The two coincide for massless ν.

With `nk = nothing` (the default) the grid comes from [`bao_k_grid`](@ref), which
refines itself across the acoustic oscillations. Passing an integer `nk` forces a
plain log-spaced grid of that size instead -- simpler, faster, and liable to alias
the BAO wiggles, so it is for quick looks rather than for results.

One Boltzmann solve per mode: this is the expensive step, and it is embarrassingly
parallel, so the modes are threaded.
"""
function matter_power_spectrum(c::Cosmology, rec::RecombinationSolution;
    z=0.0, kmin=nothing, kmax=10.0, nk=nothing, lmax_γ=25, lmax_ν=50,
    total::Bool=false,
    mg::Union{Nothing,HorndeskiFunctions}=nothing)

    kmin = something(kmin, max(1e-4, sqrt(8 * max(_value(spatial_curvature_K(c)), 0.0))))
    # `total=true` sums cdm+baryon+massive-ν (total matter); the default cold
    # (cdm+baryon) spectrum is what the halo mass function and σ(R) want, while
    # HMcode's two-halo term wants the total. For massless ν the two coincide.
    P = _matter_spectra(c, rec, z isa Real ? [z] : z, (total ? δ_matter_total_comoving : δ_matter_comoving,);
        kmin, kmax, nk, lmax_γ, lmax_ν, mg)
    z isa Real ? P[1] : P[:, 1]
end

_check_k_range(kmin, kmax) = 0 < kmin < kmax < Inf ||
    throw(ArgumentError("need 0 < kmin < kmax, not kmin = $kmin and kmax = $kmax"))

"Spectra `[z, kind]` at the redshifts `zs` of the density contrasts `kinds`, from one set of modes."
function _matter_spectra(c, rec, zs, kinds; kmin, kmax, nk=nothing, lmax_γ=25, lmax_ν=50, mg=nothing)
    _check_k_range(kmin, kmax)
    nk === nothing || nk >= 2 || throw(ArgumentError("nk must be at least 2"))
    bg = BackgroundCache(c, rec)
    # the cutoff of a light axion swings in k, and lies where the usual grid is thin
    per_decade = get_species(c, LightAxion) === nothing ? 10.0 : 70.0
    logk = nk === nothing ? log.(bao_k_grid(rec, kmin, kmax; per_decade)) :
           collect(range(log(kmin), log(kmax); length=nk))
    δm = zeros(promote_type(typeof(bg.κ̇(0.0) * bg.ℋ(0.0)), eltype(zs), typeof(_mg_one(mg))),
        length(logk), length(zs), length(kinds))
    as = scale_factor.(zs)
    saveat = sort!(unique!(vcat(log.(as) .- 0.01, log.(as))))
    _with_serial_blas() do
        Threads.@threads :greedy for i in reverse(eachindex(logk))
            p = solve_perturbations(c, bg, exp(logk[i]); lmax_γ, lmax_ν, mg, a_end=maximum(as), saveat)
            for (n, δ) in enumerate(kinds), (j, a) in enumerate(as)
                δm[i, j, n] = δ(p, a)
            end
        end
    end
    [(δ = δm[:, j, n]; MatterPowerSpectrum(c, float(zs[j]), logk, δ, TransferTable(logk, δ)))
     for j in eachindex(zs), n in eachindex(kinds)]
end

"""
Interpolant of δ_m against ln k on a non-uniform grid: the polynomial through the eight
nearest nodes, taken of ln|δ| (δ runs from k² to ln k, and is close to straight in these
variables). Outside the grid it continues the two physical asymptotes, a power law at
low k and δ ∝ ln k + const at high k. If δ changes sign, as it does past the cutoff of
warm dark matter, the polynomial is taken of δ itself.
"""
struct TransferTable{T<:Real}
    logk::Vector{Float64}
    y::Vector{T}       # ln|δ|, or δ when `sgn == 0`
    δ::Vector{T}
    sgn::Float64
end

function TransferTable(logk, δ)
    sgn = all(>(0), δ) ? 1.0 : all(<(0), δ) ? -1.0 : 0.0
    TransferTable(logk, sgn == 0 ? copy(δ) : log.(abs.(δ)), δ, sgn)
end

function (T::TransferTable)(x)
    xs, y, n = T.logk, T.y, length(T.logk)
    x > xs[n] && return T.δ[n] + (x - xs[n]) * (T.δ[n] - T.δ[n-1]) / (xs[n] - xs[n-1])
    v = if x < xs[1] || n < 4
        i = clamp(searchsortedlast(xs, x), 1, n - 1)
        y[i] + (x - xs[i]) * (y[i+1] - y[i]) / (xs[i+1] - xs[i])
    else
        idx, w = _lagrange(xs, x, Val(min(8, n)))
        sum(w[m] * y[idx[m]] for m in eachindex(idx))
    end
    T.sgn == 0 ? v : T.sgn * exp(v)
end

"""
    transfer(P, k)

Matter transfer function δ_m(k) at the spectrum's redshift, ℛ = 1 normalised.
"""
transfer(P::MatterPowerSpectrum, k) = P.interp(log(k))

"""
    power(P, k)

Matter power spectrum P(k) in Mpc³:

    P(k) = δ_m(k)² · A_s (k/k_pivot)^(n_s-1) · 2π²/k³
"""
function power(P::MatterPowerSpectrum, k)
    δ = transfer(P, k)
    δ^2 * primordial_power(P.cosmo, k) * 2π^2 / k^3
end

"""
    dimensionless_power(P, k)

Δ²(k) = k³P(k)/(2π²) = δ_m(k)² Δ²_ℛ(k). The variance of the matter field per
logarithmic interval in k, which is the form σ₈ is an integral of.
"""
function dimensionless_power(P::MatterPowerSpectrum, k)
    transfer(P, k)^2 * primordial_power(P.cosmo, k)
end

"""
    top_hat_window(x)

Fourier transform of a real-space spherical top hat,
W(x) = 3(sin x - x cos x)/x³, with W(0) = 1.
"""
function top_hat_window(x)
    abs(x) < 1e-4 && return 1 - x^2 / 10          # the naive form loses all precision here
    3 * (sin(x) - x * cos(x)) / x^3
end

"""
    σ_R(P, R)

RMS linear matter fluctuation in spheres of comoving radius `R` (Mpc):

    σ_R² = ∫ dln k  Δ²(k)  W(kR)²
"""
function σ_R(P::MatterPowerSpectrum, R; rtol=1e-6)
    integrand(logk) = begin
        k = exp(logk)
        dimensionless_power(P, k) * top_hat_window(k * R)^2
    end
    # `transfer` is a different polynomial between any two nodes in ln(k). Give every node to the adaptive
    # integrator, so that it never fits one polynomial across a break in the derivatives.
    σ² = quadgk(integrand, _filter_nodes(P, R)...; rtol)[1]
    # below the grid δ ∝ k², so that Δ² ∝ k^(3+n_s) and the missing piece is about Δ²/4
    missing_part = integrand(first(P.logk)) / 4
    missing_part < 1e-3 * σ² || throw(ArgumentError(
        "the spectrum starts at k = $(exp(first(P.logk))) per Mpc, too late for a radius of $(_value(R)) Mpc: lower kmin"))
    sqrt(σ²)
end

"""
The nodes of `P` in ln k, continued to kR = 30 where the grid ends below that. The spectrum continues
as δ ∝ ln k + const, unless it is cut off as that of warm dark matter, where δ falls at the end of the grid.
Before k ≈ 1/Mpc it is not yet of that form, so a grid that ends there must itself reach kR = 3: σ₈ is then good to 1e-4,
and off by up to 6% below.
"""
function _filter_nodes(P::MatterPowerSpectrum, R)
    _check_range("R", R, 0, Inf; open=true, hint="in Mpc")
    exp(last(P.logk)) * 1.0001 >= min(3 / _value(R), 1.0) || throw(ArgumentError(
        "the spectrum ends at k = $(exp(last(P.logk))) per Mpc, too early for a radius of $(_value(R)) Mpc: raise kmax to $(3 / _value(R))"))
    top, reach = last(P.logk), log(30 / _value(R))
    reach > top && abs(P.δm[end]) > abs(P.δm[end-1]) ? vcat(P.logk, range(top, reach; step=0.5)[2:end], reach) : P.logk
end

"""
    σ8(P)

σ₈: the RMS matter fluctuation in spheres of radius 8 h⁻¹ Mpc. Note the radius is
in h⁻¹ Mpc while the code works in Mpc, so R = 8/h.
"""
σ8(P::MatterPowerSpectrum) = σ_R(P, 8.0 / P.cosmo.h)

# --- Growth -----------------------------------------------------------------

"""
    growth_factor(c, rec, z; k = 1e-3)

Linear growth factor D(z), normalised to D(0) = 1.

Measured from an actual mode rather than from the usual scale-independent growth
ODE. That matters: with massive neutrinos (or any component that free-streams)
growth *is* scale dependent, and the textbook ODE quietly assumes it is not. The
default k = 1e-3 /Mpc is large-scale enough to recover the scale-independent
answer in plain ΛCDM.

The *comoving-gauge* density is used. The Newtonian-gauge one carries an extra
3ℋθ/k² that is not small at this k: it biased D(z) by +2.4% at z = 1 and +19% at
z = 5 relative to the growth equation.
"""
function growth_factor(c::Cosmology, rec::RecombinationSolution, z; k=1e-3)
    bg = BackgroundCache(c, rec)
    p = solve_perturbations(c, bg, k)
    δ_matter_comoving(p, scale_factor(z)) / δ_matter_comoving(p, 1.0)
end

"""
    growth_rate(c, rec, z; k = 1e-3)

f = dln D / dln a, the quantity redshift-space distortions measure. In ΛCDM it is
close to Ω_m(a)^0.55.
"""
function growth_rate(c::Cosmology, rec::RecombinationSolution, z; k=1e-3, h=1e-2)
    bg = BackgroundCache(c, rec)
    p = solve_perturbations(c, bg, k)
    a = scale_factor(z)
    x = log(a)
    # fourth order, one-sided near today, where the solution of the mode ends
    d(xx) = log(abs(δ_matter_comoving(p, exp(xx))))
    x + 2h <= 0 ? (d(x - 2h) - 8d(x - h) + 8d(x + h) - d(x + 2h)) / 12h :
    (25d(x) - 48d(x - h) + 36d(x - 2h) - 16d(x - 3h) + 3d(x - 4h)) / 12h
end
