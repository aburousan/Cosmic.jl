# Distance measurements: baryon acoustic oscillations and type Ia supernovae. The data are not shipped. The
# readers take the plain text files of https://github.com/CobayaSampler/bao_data and .../sn_data.

"""
    BAOData

Baryon acoustic oscillation distances in units of the sound horizon r_d. Load with [`load_bao`](@ref).
"""
struct BAOData
    z::Vector{Float64}
    value::Vector{Float64}
    quantity::Vector{Symbol}
    invL::Matrix{Float64}
end

const _BAO_QUANTITIES = (:DM_over_rs, :DH_over_rs, :DV_over_rs)

"""
    load_bao(mean, cov) -> BAOData

Read a file of `z value quantity` rows, with quantity `DM_over_rs`, `DH_over_rs` or `DV_over_rs`, and the
covariance of the values, as published for DESI (`desi_gaussian_bao_ALL_GCcomb_mean.txt`, `..._cov.txt`).
"""
function load_bao(mean, cov)
    d, C = readdlm(mean; comments=true), Float64.(readdlm(cov))
    quantity = Symbol.(d[:, 3])
    issubset(quantity, _BAO_QUANTITIES) || throw(ArgumentError("quantities must be among $(_BAO_QUANTITIES)"))
    size(C) == (size(d, 1), size(d, 1)) || throw(ArgumentError("the covariance does not match the $(size(d, 1)) rows"))
    BAOData(d[:, 1], d[:, 2], quantity, inv(cholesky(Symmetric(C)).L))
end

"""
    bao_prediction(d::BAOData, c, rec)

D_M/r_d, D_H/r_d or D_V/r_d, D_V = (z D_M² D_H)^{1/3}, for each row of `d`, with the sound horizon at the drag epoch of `rec`.
"""
function bao_prediction(d::BAOData, c::Cosmology, rec::RecombinationSolution)
    rd = r_drag(rec)
    map(d.z, d.quantity) do z, quantity
        DH = 1 / H_Mpc(c, 1 / (1 + z))
        quantity === :DH_over_rs && return DH / rd
        DM = transverse_comoving_distance(c, z)
        quantity === :DM_over_rs ? DM / rd : cbrt(z * DM^2 * DH) / rd
    end
end

"χ² of a cosmology against BAO distances."
bao_χ²(d::BAOData, c::Cosmology, rec::RecombinationSolution) =
    sum(abs2, d.invL * (d.value .- bao_prediction(d, c, rec)))

"""
    SupernovaData

Standardized peak magnitudes of type Ia supernovae. Load with [`load_supernovae`](@ref).
"""
struct SupernovaData
    z::Vector{Float64}         # corrected for the motion of the Sun and of the galaxy
    z_hel::Vector{Float64}     # as observed from the Sun
    m::Vector{Float64}
    invL::Matrix{Float64}
    one::Vector{Float64}       # L⁻¹ (1, 1, …)
end

"""
    load_supernovae(table, cov; zmin = 0.01) -> SupernovaData

Read a table with the columns `zHD`, `zHEL` and `m_b_corr`, and a covariance file that starts with the number of
rows, as published for Pantheon+. Supernovae at or below `zmin`, where velocities matter, are left out.
"""
function load_supernovae(table, cov; zmin=0.01)
    d, header = readdlm(table; header=true)
    function column(name)
        i = findfirst(==(name), vec(header))
        i === nothing && throw(ArgumentError("$table has no column $name"))
        Float64.(d[:, i])
    end
    v = vec(readdlm(cov, Float64))
    n = size(d, 1)
    v[1] == n && length(v) == n^2 + 1 || throw(ArgumentError("the covariance does not match the $n rows"))
    z = column("zHD")
    keep = findall(>(zmin), z)
    C = reshape(v[2:end], n, n)[keep, keep]
    invL = inv(cholesky(Symmetric(C)).L)
    SupernovaData(z[keep], column("zHEL")[keep], column("m_b_corr")[keep], invL, vec(sum(invL; dims=2)))
end

"""
    supernova_χ²(d::SupernovaData, c) -> (; χ², M)

χ² at the best absolute magnitude `M`, which is degenerate with the Hubble constant. The magnitudes are
5 log₁₀[(1+z_hel) D_M(z)/Mpc] + 25 + M.
"""
function supernova_χ²(d::SupernovaData, c::Cosmology)
    μ = map((z, zh) -> 5 * log10((1 + zh) * transverse_comoving_distance(c, z)) + 25, d.z, d.z_hel)
    r = d.invL * (d.m .- μ)
    M = sum(r .* d.one) / sum(abs2, d.one)
    (χ²=sum(abs2, r .- M .* d.one), M=M)
end
