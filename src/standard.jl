# Results for the default cosmology, computed in advance. Nothing here is a fit: the tables hold the output of the functions
# named in them, and the tests compute some of it again.

const _STANDARD_DIR = joinpath(@__DIR__, "..", "data", "standard")

"The functions of the package behind [`standard_results`](@ref), for the default cosmology."
function _standard_spectra()
    c = cosmology()
    rec = recombination(c)
    (; lensed_cmb_spectra(c, rec; lmax=2500)..., tensor=tensor_cmb_spectra(c, rec; r=0.01),
        matter_power=matter_power_spectrum(c, rec), distortion=thermalization_distortions(c, rec))
end

"How far the intrinsic bispectrum biases f_NL, for every ℓmax up to `ℓmax`. Needs a server, see [`intrinsic_bispectrum`](@ref)."
function _standard_bias(; ℓmax=2000)
    c = cosmology()
    rec = recombination(c)
    b = intrinsic_bispectrum(c, rec; ℓmax, polarization=true)
    s = lensed_cmb_spectra(c, rec; lmax=ℓmax)
    columns = map((:T, :E, :TE)) do name
        F = fisher_fNL(b, c, s; fields=name).cumulative
        F[2, :] ./ F[3, :], 1 ./ sqrt.(F[3, :])
    end
    (; ℓmax=collect(2:ℓmax), T=columns[1][1], σ_T=columns[1][2], E=columns[2][1], σ_E=columns[2][2],
        TE=columns[3][1], σ_TE=columns[3][2])
end

function _write_table(name, about, columns)
    mkpath(_STANDARD_DIR)
    open(joinpath(_STANDARD_DIR, name), "w") do io
        println(io, "# ", about, ". Default cosmology() of Cosmic.jl ", pkgversion(@__MODULE__))
        println(io, "# ", join(keys(columns), " "))
        foreach(row -> println(io, join(row, " ")), zip(columns...))
    end
end

function _read_table(name)
    lines = readlines(joinpath(_STANDARD_DIR, name))
    names = Tuple(Symbol.(split(lines[2])[2:end]))
    data = reduce(hcat, (parse.(Float64, split(line)) for line in @view lines[3:end]))
    NamedTuple{names}(Tuple(data[i, :] for i in axes(data, 1)))
end

"Write the tables of [`standard_results`](@ref) again, to be run after any change of the physics."
function generate_standard_results(; bias=false)
    s = _standard_spectra()
    table(x, names) = NamedTuple{names}(Tuple(getfield(x, n) for n in names))
    _write_table("unlensed.dat", "cmb_spectra, C_l in muK^2, phi phi without units, T phi and E phi in muK",
        table(s.unlensed, (:ℓ, :TT, :EE, :TE, :φφ, :Tφ, :Eφ)))
    _write_table("lensed.dat", "lensed_cmb_spectra, C_l in muK^2", table(s.lensed, (:ℓ, :TT, :EE, :TE, :BB)))
    _write_table("tensor.dat", "tensor_cmb_spectra for r = 0.01, C_l in muK^2", table(s.tensor, (:ℓ, :TT, :EE, :BB, :TE)))
    _write_table("matter.dat", "matter_power_spectrum at z = 0: ln(k Mpc) and the transfer function of delta",
        table(s.matter_power, (:logk, :δm)))
    _write_table("distortion.dat", "thermalization_distortions: x = h nu / k T and the change of the photon occupation",
        table(s.distortion, (:x, :Δn)))
    bias && _write_table("bias.dat", "fisher_fNL of intrinsic_bispectrum: bias on the local f_NL and its error, by l_max",
        _standard_bias())
    nothing
end

"""
    standard_results() -> (; cosmology, lensed, unlensed, tensor, matter_power, distortion, fNL_bias)

What the package gives for the default [`cosmology`](@ref), read from tables in a moment instead of computed in minutes or,
for `fNL_bias`, in six hours on a server. The objects are those that the functions return:

- `lensed`, `unlensed`: `lensed_cmb_spectra(c, rec; lmax=2500)`
- `tensor`: `tensor_cmb_spectra(c, rec; r=0.01)`; the spectra are proportional to r while the tilt is held
- `matter_power`: `matter_power_spectrum(c, rec)`, for [`power`](@ref), [`σ8`](@ref), …
- `distortion`: `x` and `Δn` of `thermalization_distortions(c, rec)`, the CMB spectrum minus a blackbody
- `fNL_bias`: the bias of the intrinsic bispectrum on the local ``f_{\\rm NL}`` and the error `σ` of a noiseless sky with lensing variance, in T,
  E and both, for every `ℓmax` from 2 to 2000; see [`fisher_fNL`](@ref). It was calculated once for ℓmax = 2000, and separate calculations for 100 and 200
  differ from it by up to 0.012, because they place the multipoles differently

For other parameters call the functions themselves: no table is scaled or interpolated to them.

```julia
s = standard_results()
D_ℓ(s.lensed, :TT)
power(s.matter_power, 0.1)
s.fNL_bias.T[end]
```
"""
function standard_results()
    c = cosmology()
    u, l, t, m = _read_table.(("unlensed.dat", "lensed.dat", "tensor.dat", "matter.dat"))
    (; cosmology=c, lensed=LensedCMBSpectra(Int.(l.ℓ), l.TT, l.EE, l.TE, l.BB),
        unlensed=CMBSpectra(Int.(u.ℓ), u.TT, u.EE, u.TE, u.φφ, u.Tφ, u.Eφ),
        tensor=TensorCMBSpectra(Int.(t.ℓ), t.TT, t.EE, t.BB, t.TE),
        matter_power=MatterPowerSpectrum(c, 0.0, m.logk, m.δm, TransferTable(m.logk, m.δm)),
        distortion=_read_table("distortion.dat"),
        fNL_bias=(b = _read_table("bias.dat"); merge(b, (; ℓmax=Int.(b.ℓmax)))))
end
