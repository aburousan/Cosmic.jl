# Response of the light elements to an arbitrary extra energy density during BBN.
#
# Any component that does not exchange energy with the plasma reaches the abundances only
# through H(T). The first-order effect of a density history ρ_X(T) is therefore a set of
# kernels, one per abundance. The kernels say when BBN is sensitive to the expansion rate,
# and their principal components are the few combinations of ρ_X(T) that data constrain.
# The setup (a small radiation-like fiducial, logarithmic temperature bins, a Fisher
# matrix from the observational errors) follows Cook & Meyers, Phys. Rev. D 113, 043519
# (2026), Sec. III.

using LinearAlgebra: svd

"""
Observed abundances and 1σ errors: the PDG recommended values as listed in Table I of
Cook & Meyers, Phys. Rev. D 113, 043519 (2026).
"""
const BBN_OBSERVED = (DH=(2.547e-5, 0.029e-5), Y_p=(0.245, 0.003), Li7H=(1.6e-10, 0.3e-10))

"Standard-Model energy density γ + e± + ν at photon temperature `T_γ` (MeV), in MeV⁴."
function _ρ_standard(T_γ)
    Tνe, Tνμ = nu_temperatures(T_γ)
    _ρ_plasma(T_γ) + (7 / 8) * (π^2 / 15) * (Tνe^4 + 2 * Tνμ^4)
end

"Hat function `i` on the sorted nodes `x`; the end hats continue as constants."
function _hat(x, i, y)
    y <= x[1] && return i == 1 ? 1.0 : 0.0
    y >= x[end] && return i == length(x) ? 1.0 : 0.0
    j = searchsortedlast(x, y)
    t = (y - x[j]) / (x[j+1] - x[j])
    i == j ? 1 - t : i == j + 1 ? t : 0.0
end

"""
    bbn_density_response(; T = 150 log-spaced points from 1e-3 to 10 MeV,
                         fraction = 1/50, step = 0.5, kwargs...)

Derivatives of the abundances with respect to an extra energy density ρ_X(T_γ).

The fiducial is `fraction` times the Standard-Model density. Its logarithm is perturbed by
a hat function centred on each node of `T` (photon temperature, MeV) and the network is
solved at ρ_X(1 ± step·hat). Returns `(; T, names, fiducial, J)` with

    J[a, i] = ∂Y_a/∂log₁₀ρ_X(T_i),    a ∈ (D/H, Y_p, ⁷Li/H).

The hats sum to one, so `sum(J; dims=2)` is the response to rescaling ρ_X at all times.
That is the response to a change of N_eff, up to the small difference between the two
density histories during e± annihilation. Remaining keywords go to [`bbn`](@ref).
"""
function bbn_density_response(; T=exp.(range(log(1e-3), log(10.0); length=150)),
    fraction=1 / 50, step=0.5, T9_weak=120.0, kwargs...)

    issorted(T) || throw(ArgumentError("T must be increasing"))
    names = (:DH, :Y_p, :Li7H)
    lnT = log.(T)
    abundances(f) = (b = bbn(; T9_weak, ρ_extra=f, kwargs...); [getfield(b, n) for n in names])
    fiducial = abundances(Tγ -> fraction * _ρ_standard(Tγ))
    J = zeros(length(names), length(T))
    Threads.@threads :greedy for i in eachindex(T)
        shifted(s) = abundances(
            Tγ -> fraction * _ρ_standard(Tγ) * (1 + s * step * _hat(lnT, i, log(Tγ))))
        J[:, i] .= log(10) .* (shifted(1) .- shifted(-1)) ./ (2 * step)
    end
    (; T=collect(T), names, fiducial, J)
end

"""
    bbn_expansion_modes(response; observed = BBN_OBSERVED, use = response.names)

Principal components of the Fisher matrix F_ij = Σ_a (∂Y_a/∂q_i)(∂Y_a/∂q_j)/σ_a², with
q_i = log₁₀ρ_X(T_i) and the 1σ errors of `observed`. Returns `(; T, modes, σ, F)`:
`modes[:, n]` are orthonormal, best constrained first, and `σ[n]` is the 1σ error on
the amplitude α_n in

    log₁₀ρ_X(T) = log₁₀ρ_fid(T) + Σ_n α_n e_n(T).

With N abundances only N modes are constrained at all; the others are exact null
directions of the data and are not returned.
"""
function bbn_expansion_modes(response; observed=BBN_OBSERVED, use=response.names)
    rows = [findfirst(==(n), response.names) for n in use]
    any(isnothing, rows) && throw(ArgumentError("use must be drawn from $(response.names)"))
    A = reduce(vcat, [response.J[r:r, :] ./ observed[n][2] for (r, n) in zip(rows, use)])
    S = svd(A)
    (; T=response.T, modes=Matrix(S.V), σ=1 ./ S.S, F=A' * A)
end

"""
    bbn_χ²(b::BBNSolution; observed = BBN_OBSERVED, use = (:DH, :Y_p))

Gaussian χ² of predicted against observed abundances. Lithium is left out by default: no
standard history fits it.
"""
bbn_χ²(b::BBNSolution; observed=BBN_OBSERVED, use=(:DH, :Y_p)) =
    sum(((getfield(b, n) - observed[n][1]) / observed[n][2])^2 for n in use)
