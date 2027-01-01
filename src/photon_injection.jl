"""
Photons that enter the CMB spectrum from outside: a line at one moment, a particle that decays into two photons, or any spectrum.

Heat goes to the electrons, which pass it on. Photons bring energy *and* number, so their distortion is not that of heat: the chemical
potential of a survived line is 1.4007 (ΔE/E - 4/3 ΔN/N), negative for frequencies below x = hν/kT = 3.60.

Each photon is shared between the two neighbouring frequencies of the grid such that number and energy are both kept.
"""

abstract type PhotonSource end

const _N_PLANCK = 2 * 1.2020569031595942             # ∫x²dx/(eˣ-1) = 2ζ(3)
const _E_PLANCK = π^4 / 15                           # ∫x³dx/(eˣ-1)
const _E_LYMAN_ALPHA = Constants.k_B_SI * Constants.T_of_wavenumber(Constants.L_H_alpha) / 1.602176634e-19     # eV

"""
    PhotonLine(; x, z, ΔN)
    PhotonLine(; x, z, Δρ)

Photons of one frequency x = hν/kT that appear at redshift `z`. `ΔN` is their number relative to the photons of the CMB, `Δρ` their energy
relative to that of the CMB; give one of them. Negative values take photons away, as long as there are any.
"""
struct PhotonLine{T<:Real} <: PhotonSource
    x::T
    z::T
    ΔN::T
end
function PhotonLine(; x, z, ΔN=nothing, Δρ=nothing)
    _check_range("x", x, 0, Inf; open=true, hint="x = hν/kT")
    _check_range("z", z, 0, Inf; open=true, hint="a redshift")
    (ΔN === nothing) == (Δρ === nothing) && throw(ArgumentError("give either ΔN or Δρ"))
    isfinite(_value(something(ΔN, Δρ))) || throw(ArgumentError("the strength of a line must be finite"))
    PhotonLine(float.(promote(x, z, ΔN === nothing ? Δρ * _E_PLANCK / (_N_PLANCK * x) : ΔN))...)
end

"""
    PhotonDecay(; E, Γ, f, stimulated = true)

A cold particle that decays into two photons of energy `E` (eV), half of its mass, with the rate `Γ` (1/s). Without decays its density would be
the share `f` of the cold dark matter.

The photons of the CMB stimulate the decay and the reverse process slows it, which together multiply the rate by ``1 + 2/(e^{x}-1)``. This is large for
``E \\ll kT``. `stimulated = false` leaves it out. New particles made by the CMB itself are not counted: there must be many more than in equilibrium.

Do not give the same particle to `recombination(c; injection = ...)`, which would count its energy twice.
"""
struct PhotonDecay{T<:Real} <: PhotonSource
    E::T
    Γ::T
    f::T
    stimulated::Bool
end
function PhotonDecay(; E, Γ, f, stimulated=true)
    _check_range("E", E, 0, Inf; open=true, hint="energy of one photon in eV")
    _check_range("Γ", Γ, 0, Inf; open=true, hint="in 1/s")
    _check_range("f", f, 0, Inf; hint="share of the cold dark matter")
    PhotonDecay(float.(promote(E, Γ, f))..., stimulated)
end

"""
    PhotonSpectrum(rate)

Any steady source: `rate(x, z)` is the number of photons, relative to the photons of the CMB, per unit of ln x and per unit of redshift, positive for photons
that are added as z falls. It is read at the frequencies and the time steps of the solver, so it has to be smooth on both; use a [`PhotonLine`](@ref)
for anything narrower.
"""
struct PhotonSpectrum{F} <: PhotonSource
    rate::F
end

_sources(s::PhotonSource) = (s,)
_sources(s) = Tuple(s)

"Photons of the CMB on the grid."
_planck_number(x, vol) = sum(vol ./ expm1.(x))

"""
Photons of x = hν/kT at redshift `z` that are not scattered to lower frequencies would excite or ionize atoms, which begin to form at z ≈ 2000. Above z = 5×10⁴ the recoil
of the electrons brings every photon of the grid below this limit in time.
"""
_meets_atoms(c, x, z, z_end) = z_end <= 2000 && z < 5e4 &&
    x * Constants.k_B_SI * c.Tcmb * (1 + min(z, 2000)) / 1.602176634e-19 >= _E_LYMAN_ALPHA
const _ATOMS_MESSAGE = "photons above 10.2 eV excite and ionize the atoms from z ≈ 2000 on, which is not followed here; stop at z_end > 2000 or treat them with Injection"

"Add `ΔN` photons of frequency `xi`, relative to the `N` of the CMB, to the occupation `n`, keeping number and energy."
function _add_line!(n, x, vol, N, xi, ΔN)
    first(x) * (1 - 1e-12) <= xi <= last(x) * (1 + 1e-12) || throw(ArgumentError("photons at x = $(_value(xi)) lie outside the frequency grid, " *
        "$(first(x)) to $(last(x)); change xmin and xmax"))
    j = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
    f = (xi - x[j]) / (x[j+1] - x[j])
    n[j] += (1 - f) * ΔN * N / vol[j]
    n[j+1] += f * ΔN * N / vol[j+1]
    n
end

# `_steady(source, c, x, z_start, z_end)` gives a function (S, lz, factor) that adds factor × d n/d ln(1+z) to S, or nothing
_steady(::PhotonLine, args...) = nothing

function _steady(s::PhotonSpectrum, c, x, vol, z_start, z_end)
    dlnx = log(x[2] / x[1])
    N = _planck_number(x, vol)
    (S, lz, factor) -> begin
        z = expm1(lz)
        energy = hard = 0.0
        for j in eachindex(x)
            share = j == 1 || j == length(x) ? dlnx / 2 : dlnx
            r = s.rate(x[j], z) * share
            isfinite(_value(r)) || throw(ArgumentError("the rate of photons at x = $(x[j]), z = $z is not finite"))
            energy += abs(_value(r)) * x[j]
            _meets_atoms(c, x[j], z, z_end) && (hard += abs(_value(r)) * x[j])
            S[j] += factor * (1 + z) * r * N / vol[j]
        end
        hard > 1e-6 * energy && throw(ArgumentError(_ATOMS_MESSAGE))
    end
end

function _steady(s::PhotonDecay, c, x, vol, z_start, z_end)
    iszero(s.f) && return nothing
    N = _planck_number(x, vol)
    eV = 1.602176634e-19
    frequency(lz) = s.E * eV / (Constants.k_B_SI * c.Tcmb) * exp(-lz)
    enhanced(lz) = s.Γ * (s.stimulated ? 1 + 2 / expm1(frequency(lz)) : one(s.E)) / H_SI(c, expm1(lz))
    # ln of the share that is left. Before z_start the integrand falls like 1/(1+z), or faster
    lo, hi = log1p(z_end), log1p(z_start)
    lzs = range(lo, hi; length=300)
    y, w = gauss(6, 0.0, 1.0)
    h = step(lzs)
    lost = zeros(typeof(enhanced(lo)), length(lzs))
    lost[end] = quadgk(enhanced, hi, hi + 30; rtol=1e-8, norm=abs ∘ _value)[1]
    for i in length(lzs)-1:-1:1
        lost[i] = lost[i+1] + h * sum(w .* enhanced.(lzs[i] .+ h .* y))
    end
    left = _smooth_table(lzs, lost)
    edge = log(s.E * eV / (Constants.k_B_SI * c.Tcmb * last(x)))         # ln(1+z) at which the photons reach the end of the grid
    atoms = z_end <= 2000 && s.E >= _E_LYMAN_ALPHA ? log(min(2001 * s.E / _E_LYMAN_ALPHA, 5e4)) : -Inf
    stop = clamp(max(edge, atoms), lo, hi)
    # the decays after this moment, as a share of the energy of all between z_start and z_end
    late = exp(left(hi) - left(stop)) * -expm1(left(stop) - left(lo)) * exp(hi - lo)
    late > 1e-6 * -expm1(left(hi) - left(lo)) && throw(ArgumentError(
        "photons of $(_value(s.E)) eV leave the frequency grid, or meet atoms, before the particle has decayed; " *
        "end at a larger z_end, raise xmax (up to 80), or treat them as heat and ionization with Injection"))
    # n_X/n_γ at today's volume, without decays
    n_X = s.f * Ω_c(c) * Constants.ρ_crit_SI(c.h) * Constants.c_SI^2 / (2 * s.E * eV)
    ratio = n_X * π^2 / _N_PLANCK * (Constants.ħ_SI * Constants.c_SI / (Constants.k_B_SI * c.Tcmb))^3
    (S, lz, factor) -> begin
        lz >= max(edge, atoms) && _add_line!(S, x, vol, N, frequency(lz), factor * 2ratio * enhanced(lz) * exp(-left(lz)))
    end
end
