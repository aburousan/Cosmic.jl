# Planck 2018 data. High ℓ: the binned, foreground-marginalised "plik_lite" TT/TE/EE
# band powers and their covariance.
#
# The data are not shipped with the package. The archive `plik_lite_2018_AL.zip` of
# https://github.com/CobayaSampler/planck_native_data/releases holds the six files read
# here, extracted from the Planck Legacy Archive likelihood.

using LinearAlgebra: Symmetric, cholesky
using Interpolations: gradient

"""
    PlanckLite

Band powers of the Planck 2018 `plik_lite` likelihood. Load with [`load_planck_lite`](@ref).
"""
struct PlanckLite
    ℓmin::Vector{Int}          # first multipole of each bin, TT then TE then EE
    ℓmax::Vector{Int}
    spectrum::Vector{Symbol}   # :TT, :TE or :EE
    weight::Vector{Float64}    # weight[ℓ + 1] multiplies C_ℓ in its bin
    X::Vector{Float64}         # measured binned C_ℓ [μK²]
    σ::Vector{Float64}
    cov::Matrix{Float64}
    invL::Matrix{Float64}      # L⁻¹ with cov = L Lᵀ
end

"""
    load_planck_lite(dir; spectra = (:TT, :TE, :EE)) -> PlanckLite

Read the plik_lite files (`cl_cmb_plik_v22.dat`, `c_matrix_plik_v22.dat`, `blmin.dat`,
`blmax.dat`, `bweight.dat`) from `dir`. `spectra` selects a subset; the covariance is then
the corresponding block, i.e. the left-out spectra are marginalised over.
"""
function load_planck_lite(dir; spectra=(:TT, :TE, :EE))
    nbins = (TT=215, TE=199, EE=199)
    n = sum(nbins)
    offset = 30                                   # ℓ of the first entry of the bin tables
    data = readdlm(joinpath(dir, "cl_cmb_plik_v22.dat"))
    lo = Int.(vec(readdlm(joinpath(dir, "blmin.dat")))) .+ offset
    hi = Int.(vec(readdlm(joinpath(dir, "blmax.dat")))) .+ offset
    weight = vcat(zeros(offset), vec(readdlm(joinpath(dir, "bweight.dat"))))
    size(data, 1) == n || error("load_planck_lite: expected $n band powers, found $(size(data, 1))")

    # One Fortran record: 4-byte length, n² doubles (upper triangle not filled), 4-byte length.
    cov = open(joinpath(dir, "c_matrix_plik_v22.dat")) do io
        bytes = read(io, Int32)
        bytes == 8n^2 || error("load_planck_lite: covariance record has $bytes bytes, not $(8n^2)")
        read!(io, Matrix{Float64}(undef, n, n))
    end
    # Row-major on disk, so the filled lower triangle is the upper one here.
    cov = Matrix(Symmetric(cov, :U))

    bins = vcat((collect(1:nbins[s]) for s in keys(nbins))...)
    names = vcat((fill(s, nbins[s]) for s in keys(nbins))...)
    keep = findall(in(spectra), names)
    isempty(keep) && throw(ArgumentError("spectra must contain :TT, :TE or :EE"))
    C = cov[keep, keep]
    invL = inv(cholesky(Symmetric(C)).L)
    PlanckLite(lo[bins[keep]], hi[bins[keep]], names[keep], weight, data[keep, 2],
        data[keep, 3], C, Matrix(invL))
end

"""
    planck_lite_bandpowers(d::PlanckLite, s) -> Vector

Bin a theory spectrum the way the data are binned. `s` is a [`LensedCMBSpectra`](@ref)
reaching ℓ = 2508. The sky is lensed, so an unlensed [`CMBSpectra`](@ref) is rejected.
"""
function planck_lite_bandpowers(d::PlanckLite, s::LensedCMBSpectra)
    first(s.ℓ) <= minimum(d.ℓmin) && last(s.ℓ) >= maximum(d.ℓmax) && s.ℓ == first(s.ℓ):last(s.ℓ) ||
        throw(ArgumentError("need contiguous lensed spectra over ℓ = $(minimum(d.ℓmin))..$(maximum(d.ℓmax)); call lensed_cmb_spectra with lmax = 2508"))
    ℓ0 = first(s.ℓ)
    map(eachindex(d.X)) do i
        C = getfield(s, d.spectrum[i])
        sum(d.weight[ℓ+1] * C[ℓ-ℓ0+1] for ℓ in d.ℓmin[i]:d.ℓmax[i])
    end
end
planck_lite_bandpowers(::PlanckLite, ::CMBSpectra) =
    throw(ArgumentError("Planck measures the lensed sky: pass lensed_cmb_spectra(...).lensed"))

"""
    planck_lite_χ²(d::PlanckLite, s; A_planck = 1)

χ² of a lensed theory spectrum. `A_planck` is the map calibration (Planck's prior is
1 ± 0.0025); the theory is divided by its square.
"""
planck_lite_χ²(d::PlanckLite, s; A_planck=1.0) =
    sum(abs2, d.invL * (d.X .- planck_lite_bandpowers(d, s) ./ A_planck^2))

"""
    PlanckLowℓ

The Planck 2018 low-ℓ likelihoods, ℓ = 2..29: the Gibbs-sampled TT likelihood of the
Commander map and the simulation-based EE likelihood. Load with [`load_planck_lowℓ`](@ref).
"""
struct PlanckLowℓ{S}
    gaussianize::Vector{S}     # ln D_ℓ^TT ↦ Gaussian variable x, one per ℓ (D in μK²)
    bounds::Vector{NTuple{2,Float64}}
    μ::Vector{Float64}
    invcov::Matrix{Float64}
    offset::Float64            # makes the TT part read like a χ²
    logpEE::Matrix{Float64}    # log-probability, rows D_ℓ^EE = 0, 1e-4, ... μK²
end

"""
    load_planck_lowℓ(dirT, dirE) -> PlanckLowℓ

Read the unpacked archives `planck_2018_lowT.zip` (`cov.txt`, `mu.txt`, `mu_sigma.txt`,
`cl2x_1.txt`, `cl2x_2.txt`) and `planck_2018_lowE.zip` (`prob_table.txt`) of
https://github.com/CobayaSampler/planck_native_data/releases.
"""
function load_planck_lowℓ(dirT, dirE)
    n = 28
    read_T(name) = readdlm(joinpath(dirT, name))
    invcov = inv(read_T("cov.txt")[1:n, 1:n])
    D, x = read_T("cl2x_1.txt")[:, 1:n], read_T("cl2x_2.txt")[:, 1:n]
    # The tabulated map saturates at x = ±5; keep the part strictly inside.
    inside(i) = (findfirst(>(-5 + 1e-4), x[:, i]) + 2, findlast(<(5 - 1e-4), x[:, i]) - 2)
    bounds = [(D[inside(i)[1], i], D[inside(i)[2], i]) for i in 1:n]
    maps = map(1:n) do i
        lnD = range(log(D[1, i]), log(D[end, i]); length=size(D, 1))
        maximum(abs, log.(D[:, i]) .- lnD) < 1e-9 || error("load_planck_lowℓ: uneven grid at ℓ = $(i + 1)")
        _smooth_table(lnD, x[:, i])
    end
    logpEE = readdlm(joinpath(dirE, "prob_table.txt"))
    d = PlanckLowℓ(maps, bounds, vec(read_T("mu.txt"))[1:n], invcov, 0.0, logpEE)
    offset = _lowℓ_TT_χ²(d, vec(read_T("mu_sigma.txt"))[1:n])
    PlanckLowℓ(maps, bounds, d.μ, invcov, offset, logpEE)
end

function _lowℓ_TT_χ²(d::PlanckLowℓ, D)
    δ = zeros(eltype(D), length(d.μ))
    lnjac = zero(eltype(D))
    for i in eachindex(δ)
        lo, hi = d.bounds[i]
        lo <= D[i] <= hi || return Inf
        slope = gradient(d.gaussianize[i], log(D[i]))[1] / D[i]
        slope > 0 || return Inf
        lnjac += log(slope)
        δ[i] = d.gaussianize[i](log(D[i])) - d.μ[i]
    end
    δ' * d.invcov * δ - 2lnjac - d.offset
end

"""
The likelihood is defined by the table row that D falls in, so its value is constant across a row.
The derivatives are those of the smooth function that the table samples, from the neighbouring rows.
"""
function _lowℓ_EE_χ²(d::PlanckLowℓ, D)
    step, n = 1e-4, size(d.logpEE, 1)
    rows = [floor(Int, _value(x) / step) + 1 for x in D]
    all(r -> 1 <= r <= n, rows) || return Inf
    -2sum(zip(rows, D, eachcol(d.logpEE))) do (r, x, p)
        m = clamp(r, 2, n - 1)
        slope, bend = (p[m+1] - p[m-1]) / 2, p[m+1] - 2p[m] + p[m-1]
        smooth(t) = t * (slope + t * bend / 2)
        t = x / step - (m - 1)
        p[r] + smooth(t) - smooth(_value(t))
    end
end

"""
    planck_lowℓ_χ²(d::PlanckLowℓ, s::LensedCMBSpectra; A_planck = 1) -> (; TT, EE)

-2 ln L of a lensed theory spectrum at ℓ = 2..29. Neither part is a sum of squares: only
differences between models mean something.
"""
function planck_lowℓ_χ²(d::PlanckLowℓ, s::LensedCMBSpectra; A_planck=1.0)
    first(s.ℓ) <= 2 && last(s.ℓ) >= 29 && s.ℓ == first(s.ℓ):last(s.ℓ) ||
        throw(ArgumentError("need contiguous lensed spectra covering ℓ = 2..29, got $(first(s.ℓ))..$(last(s.ℓ))"))
    D(C) = [ℓ * (ℓ + 1) / 2π * C[ℓ-first(s.ℓ)+1] for ℓ in 2:29] ./ A_planck^2
    (TT=_lowℓ_TT_χ²(d, D(s.TT)), EE=_lowℓ_EE_χ²(d, D(s.EE)))
end
