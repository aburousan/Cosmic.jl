# Computes everything that figures.jl draws for the README and the manual: julia -t auto --project=ENV compute.jl
using Cosmic, Random, Serialization, LinearAlgebra
BLAS.set_num_threads(1)
out = Dict{Symbol,Any}()
keep(; kw...) = (for (k, v) in kw; out[k] = v; end; serialize("figures.jls", out); println(join(keys(kw), ", ")); flush(stdout))

c = cosmology(); r = recombination(c); bg = BackgroundCache(c, r)
s = lensed_cmb_spectra(c, r; lmax=2500); t = tensor_cmb_spectra(c, r; r=0.01)
ℓs = s.lensed.ℓ
keep(cmb=(; ℓ=ℓs, TT=D_ℓ(s.lensed, :TT), EE=D_ℓ(s.lensed, :EE), BB=D_ℓ(s.lensed, :BB), ℓt=t.ℓ, BBt=t.ℓ .* (t.ℓ .+ 1) .* t.BB ./ 2π))

# one random sky with the lensed temperature spectrum, in μK, on rings of constant latitude
function sky(C, L, nθ, nφ; rng=Xoshiro(2027))
    a = [m == 0 ? complex(randn(rng)) : complex(randn(rng), randn(rng)) for ℓ in 0:L, m in 0:L]
    T = zeros(nθ, nφ); cs = [cis(2π * i / nφ) for i in 0:nφ-1]
    Threads.@threads for i in 1:nθ
        θ = π * (i - 0.5) / nθ; x, st = cos(θ), sin(θ); ring = zeros(ComplexF64, L + 1)
        logtop = log(1 / 4π) / 2                                            # ln of the normalised P_mm
        for m in 0:L
            m > 0 && (logtop += log((2m + 1) / 2m) / 2 + log(st))
            p0, p1, f = 0.0, 1.0, logtop; acc = 0.0im
            for ℓ in m:L
                ℓ > m && ((p0, p1) = (p1, sqrt((4ℓ^2 - 1) / (ℓ^2 - m^2)) * (x * p1 - sqrt(((ℓ - 1)^2 - m^2) / (4(ℓ - 1)^2 - 1)) * p0)))
                abs(p1) > 1e100 && (p0 *= 1e-100; p1 *= 1e-100; f += 100log(10))
                ℓ >= 2 && f + log(abs(p1) + 1e-300) > -40 && (acc += a[ℓ+1, m+1] * sqrt(C[ℓ-1]) * p1 * exp(f))
            end
            ring[m+1] = acc
        end
        for j in 1:nφ
            T[i, j] = real(ring[1]) + sqrt(2) * sum(real(ring[m+1] * cs[mod(m * (j - 1), nφ)+1]) for m in 1:L)
        end
    end
    T
end
Cs = [s.lensed.TT[findfirst(==(ℓ), ℓs)] for ℓ in 2:900]
m = sky(Cs, 900, 1200, 2400)
println("variance of the map ", sum(m .^ 2 .* sin.(π .* ((1:1200) .- 0.5) ./ 1200)) / sum(sin.(π .* ((1:1200) .- 0.5) ./ 1200)) / 2400,
    "  of the spectrum ", sum((2ℓ + 1) / 4π * Cs[ℓ-1] for ℓ in 2:900))
keep(sky=Float32.(m))

# shares of the density
a = exp.(range(log(3e-9), 0.0; length=700))
share(types) = [sum(ρ_over_ρc0(q, x) for q in c.species if any(T -> q isa T, types); init=0.0) / E(c, x)^2 for x in a]
keep(shares=(; a, photons=share((Photons,)), neutrinos=share((MasslessNeutrinos, MassiveNeutrinos)), baryons=share((Baryons,)),
        cdm=share((ColdDarkMatter,)), Λ=share((CosmologicalConstant,)), age=[age(c, 1 / x - 1) for x in a],
        z_eq=z_equality(c), z_star=z_star(r), z_reio=7.67))

# temperature of the plasma Θ₀ + ψ for unit curvature, against wavenumber and conformal time
ks = range(0.002, 0.2; length=420); ηs = range(3.0, 420.0; length=420)
xs = [(lo = log(1e-8); hi = 0.0; for _ in 1:60; mid = (lo + hi) / 2; bg.η(mid) < η ? (lo = mid) : (hi = mid); end; lo) for η in ηs]
W = zeros(length(ks), length(ηs))
Threads.@threads :dynamic for i in reverse(eachindex(ks))
    p = solve_perturbations(c, bg, ks[i]); L = Cosmic._layout(p)
    for (j, x) in enumerate(xs); W[i, j] = p.sol(x)[L.iγ] / 4 + Ψ(p, exp(x)); end
end
x_star = log(1 / (1 + z_star(r)))
keep(waves=(; k=collect(ks), η=collect(ηs), W, η_star=bg.η(x_star), r_star=r_star(r)))

# the spectrum in other universes
run(u) = (x = cmb_spectra(u, recombination(u); lmax=1600); (x.ℓ, D_ℓ(x)))
keep(sweeps=(; Ω_k=[(v, run(cosmology(; Ω_k=v))...) for v in range(-0.06, 0.06; length=9)],
    Ω_b=[(v, run(cosmology(; Ω_b=v, Ω_c=0.3097 - v))...) for v in range(0.02, 0.08; length=9)],
    N_eff=[(v, run(cosmology(; N_eff=v))...) for v in range(1.0, 6.0; length=9)]))

k = exp.(range(log(1e-4), log(10); length=400))
Ps = [(z, matter_power_spectrum(c, r; z, kmax=20.0)) for z in (0.0, 1.0, 3.0)]
keep(pk=(; k, z=[x[1] for x in Ps], lin=[power.(Ref(x[2]), k) for x in Ps], nl=[power.(Ref(hmcode_power(x[2])), k) for x in Ps]))
ω = exp.(range(log(0.008), log(0.05); length=28)); bs = [bbn(ω_b=v) for v in ω]
keep(bbn=(; ω, Y=[b.Y_p for b in bs], D=[b.DH for b in bs], He3=[b.He3H for b in bs], Li=[b.Li7H for b in bs]))
z = exp.(range(log(1.0), log(8000.0); length=600)); dm = recombination(c; injection=Injection(p_ann=1e-6))
keep(xe=(; z, x=x_e.(Ref(r), z), dm=x_e.(Ref(dm), z)))
peak(k) = 0.01 / (sqrt(2π) * 0.5) * exp(-log(k / 1e12)^2 / (2 * 0.5^2)); g = sigw_spectrum(peak, c; kmin=1e10, kmax=1e14, nk=110)
keep(gw=(; g.f, Ω=g.Ωh²))
ν = collect(range(70.0, 635.0; length=300)); y = late_y_distortion(c, r).halos
keep(dist=(; ν, early=distortion_spectrum(c, r, ν), all=distortion_spectrum(c, r, ν; y_late=y)))
k = exp.(range(log(1e-3), log(5); length=400)); cold = matter_power_spectrum(c, r; nk=400)
keep(axion=(; k, curves=[(u = cosmology(m_axion=m, Ω_axion=0.03, Ω_c=Ω_c(c) - 0.03); P = matter_power_spectrum(u, recombination(u); nk=400); power.(Ref(P), k) ./ power.(Ref(cold), k)) for m in (1e-27, 1e-26, 1e-25, 1e-24)]))

# results against data and against other calculations. ARGS: folder of the Planck 2018 plik_lite files, folder of the DESI DR2 files
if length(ARGS) == 2
    d = load_planck_lite(ARGS[1]); long = lensed_cmb_spectra(c, r; lmax=2508).lensed; best = planck_lite_bandpowers(d, long)
    bins = [(; ℓ=(d.ℓmin[i] + d.ℓmax[i]) / 2, d=d.X[i], σ=d.σ[i], t=best[i], X=d.spectrum[i]) for i in eachindex(d.X)]
    keep(planck=(; bins, ℓ=long.ℓ, TT=D_ℓ(long, :TT), EE=D_ℓ(long, :EE), TE=D_ℓ(long, :TE), χ²=planck_lite_χ²(d, long)))
    bao = load_bao(joinpath.(ARGS[2], ("desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt"))...)
    C = inv(bao.invL) * inv(bao.invL)'; zs = collect(range(0.1, 2.5; length=120)); line(q) = Cosmic.BAOData(zs, zero(zs), fill(q, length(zs)), [1.0;;])
    fit = cosmology(; h=0.6690, Ω_b=0.0222 / 0.6690^2, Ω_c=0.3048 - (0.0222 + 0.06 / 93.14) / 0.6690^2, w0=-0.89, wa=-0.21); rf = recombination(fit)
    curves(u, ru) = Dict(q => bao_prediction(line(q), u, ru) for q in (:DM_over_rs, :DH_over_rs, :DV_over_rs))
    keep(bao=(; bao.z, bao.quantity, bao.value, σ=sqrt.([C[i, i] for i in eachindex(bao.z)]), at_fit=bao_prediction(bao, fit, rf), zs,
        fit=curves(fit, rf), standard=curves(c, r), χ²=(bao_χ²(bao, fit, rf), bao_χ²(bao, c, r))))
end
keep(bias=standard_results().fNL_bias)
# sterile neutrinos of 7 keV, without and with a lepton asymmetry: q² f(q) of the two signs together
keep(sterile=[(o = sterile_neutrinos(c; m=7.1, kws...); (; o.q, f=(o.f .+ o.fbar) ./ 2, o.Ωh2)) for kws in ((; sin2_2θ=1e-10), (; sin2_2θ=8e-12, asymmetry=9e-5))])
# the same heat released at different times, as a change of the brightness x³Δn
pulse(z0) = z -> 1e-5 * exp(-log(z / z0)^2 / 0.02) / (z * sqrt(0.02π)); quiet(x) = x^4 * exp(x) / expm1(x)^2
keep(pulses=[(o = large_distortion(c, r; heat=pulse(z0), z_start=3z0, z_end=1e3, standard=false); (; z0, o.x, ΔI=o.x .^ 3 .* (o.n .- 1 ./ expm1.(o.x)))) for z0 in (1e4, 5e4, 1e5, 1e6)])
# a lepton asymmetry that begins in one flavour: 600∫(ϱ - ϱ̄)y²dy/2π² against the temperature 1/a, and the helium it leaves
h = asymmetric_neutrino_decoupling((0.1, 0.0, 0.01); n=20, points=8)
g = Cosmic._DecouplingGrid(20); w = Cosmic._moment_weights(g, 2) ./ g.f0
keep(asymmetry=(; T=Cosmic._ME_MEV ./ h.x, N=[[600sum(w[i] * real(h.rho[j, i, f, f] - h.antineutrinos[j, i, f, f]) for i in 1:20) / 2π^2 for j in eachindex(h.x)] for f in 1:3]))
ξs = range(-0.1, 0.1; length=21); keep(helium=(; ξ=collect(ξs), Y=[bbn(ω_b=0.02242, ξ_ν=x).Y_p for x in ξs]))
# dark matter that is partly a light axion and partly decays, against cold dark matter with the same start
k = exp.(range(log(1e-3), log(3); length=250)); all_cold = matter_power_spectrum(c, r; nk=300)
part(; kw...) = (u = cosmology(; kw...); power.(Ref(matter_power_spectrum(u, recombination(u); nk=300)), k) ./ power.(Ref(all_cold), k))
keep(mixed=(; k, curves=[("5 % light axions", part(Ω_c=Ω_c(c) - 0.05, Ω_axion=0.05, m_axion=1e-26)),
    ("5 % decaying", part(Ω_c=Ω_c(c) - 0.05, Ω_dcdm_ini=0.05, Γ_dcdm=100.0)),
    ("both", part(Ω_c=Ω_c(c) - 0.1, Ω_axion=0.05, m_axion=1e-26, Ω_dcdm_ini=0.05, Γ_dcdm=100.0))]))
