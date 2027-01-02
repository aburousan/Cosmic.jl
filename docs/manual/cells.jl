# The code cells of the manual, in order: id => code. They share one session, like a notebook.
# run_cells.jl runs them and stores what they print, the value of the last line and the figures.
CELLS = [

"load" => raw"""
using Cosmic, CairoMakie
""",

"tour" => raw"""
c = cosmology()                    # Planck 2018
r = recombination(c)               # the ionization history
s = lensed_cmb_spectra(c, r)       # CMB with lensing
P = matter_power_spectrum(c, r)    # matter today
(age = age(c), r_drag = r_drag(r), σ8 = σ8(P), ℓ_peak = s.lensed.ℓ[argmax(D_ℓ(s.lensed, :TT))])
""",

# ---------------------------------------------------------------- background
"bg" => raw"""
println("age                      ", round(age(c); digits=3), " Gyr")
println("equality                 z = ", round(z_equality(c); digits=1))
println("expansion rate at z = 1  ", round(H(c, 1.0); digits=2), " km/s/Mpc")
println("luminosity distance z=1  ", round(luminosity_distance(c, 1.0); digits=1), " Mpc")
println("angular distance z=1     ", round(angular_diameter_distance(c, 1.0); digits=1), " Mpc")
println("dark energy today        ", round(Ω_de(c); digits=4))
""",

"distances" => raw"""
zs = exp.(range(log(0.01), log(1100); length=200))
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="redshift z", ylabel="distance  [Mpc]")
lines!(ax, zs, luminosity_distance.(Ref(c), zs); label="luminosity")
lines!(ax, zs, comoving_distance.(Ref(c), zs); label="comoving")
lines!(ax, zs, angular_diameter_distance.(Ref(c), zs); label="angular diameter")
axislegend(ax; position=:lt)
fig
""",

"species" => raw"""
a = exp.(range(log(1e-6), log(1); length=300))
parts = (("photons", Photons), ("massive neutrino", MassiveNeutrinos), ("baryons", Baryons),
         ("cold dark matter", ColdDarkMatter), ("cosmological constant", CosmologicalConstant))
fig = Figure(size=(620, 330))
ax = Axis(fig[1, 1], xscale=log10, xlabel="scale factor a", ylabel="share of the total density")
for (name, type) in parts
    part = get_species(c, type)
    lines!(ax, a, [ρ_over_ρc0(part, x) / E(c, x)^2 for x in a]; label=name)
end
Legend(fig[1, 2], ax)
fig
""",

"universes" => raw"""
universes = (
    "three neutrinos of 0.1 eV"   => cosmology(m_ν = [0.1, 0.1, 0.1]),
    "open, Ω_k = 0.01"            => cosmology(Ω_k = 0.01),
    "dark energy w0 = -0.9, wa = -0.3" => cosmology(w0 = -0.9, wa = -0.3),
    "your own w(a)"               => cosmology(w_func = a -> -1 + 0.1 * (1 - a)^2),
    "warm dark matter, 3 keV"     => cosmology(m_wdm = 3.0, Ω_wdm = 0.2607, Ω_c = 0.0),
    "extra radiation ΔN_eff = 0.3" => cosmology(ΔN_eff = 0.3),
)
for (name, u) in universes
    println(rpad(name, 34), " age ", round(age(u); digits=3), " Gyr   D_L(1) = ", round(luminosity_distance(u, 1.0); digits=1), " Mpc")
end
""",

"field" => raw"""
# a scalar field that rolls down an exponential potential; the units of V are today's critical density
λ = 0.8
q = cosmology(m_ν = Float64[], V_scf = φ -> exp(-λ * φ), dV_scf = φ -> -λ * exp(-λ * φ))
field = only(x for x in q.species if x isa QuintessenceDE)
[(z = z, w = w(field, scale_factor(z))) for z in (0.0, 0.5, 1.0, 3.0)]
""",

# ---------------------------------------------------------------- BBN
"bbn" => raw"""
b = bbn(ω_b = 0.02242)
println("helium mass fraction  Y_p  = ", round(b.Y_p; digits=5))
println("deuterium             D/H  = ", round(b.DH; sigdigits=4))
println("helium-3              ³He/H = ", round(b.He3H; sigdigits=4))
println("lithium-7             ⁷Li/H = ", round(b.Li7H; sigdigits=4))
""",

"bbnmc" => raw"""
m = bbn_mc(n = 200)
(Y_p = (m.Y_p.mean, m.Y_p.std), DH = (m.DH.mean, m.DH.std))
""",

"bbnfig" => raw"""
ωs = exp.(range(log(0.005), log(0.05); length=30))
bs = [bbn(ω_b = ω) for ω in ωs]
fig = Figure(size=(560, 360))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="baryon density Ω_b h²", ylabel="abundance", xticks=[0.005, 0.01, 0.02, 0.05])
for (name, f) in (("Y_p", b -> b.Y_p), ("D/H", b -> b.DH), ("³He/H", b -> b.He3H), ("⁷Li/H", b -> b.Li7H))
    lines!(ax, ωs, f.(bs); label=name)
end
vlines!(ax, 0.02242; color=:gray, linestyle=:dash)
Legend(fig[1, 2], ax)
fig
""",

"bbnrate" => raw"""
S(E) = 0.05067 + 0.2453E                          # MeV b, a made-up S-factor of d(d,n)³He
λ = rate_from_S_factor("d_d__He3_n", S)
bbn(ω_b = 0.02242, reactions = Dict("d_d__He3_n" => λ)).DH
""",

"xi" => raw"""
[(ξ = ξ, Y_p = bbn(ω_b = 0.02242, ξ_ν = ξ).Y_p) for ξ in (-0.05, 0.0, 0.05)]     # more neutrinos than antineutrinos for ξ > 0
""",

"neff" => raw"""
q_ν = standard_qke_history()                      # the stored solution with oscillations
(N_eff = qke_neff(q_ν), T_ν_over_T_γ = T_nu_over_T_gamma(1e-3))
""",

"nuspec" => raw"""
T = 1e-3                                          # MeV, long after the decoupling
T_ν = T_nu_over_T_gamma(T) * T
E_T = range(0.3, 12; length=60)
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="energy / neutrino temperature", ylabel="excess over a thermal spectrum")
for (flavor, name) in ((1, "electron neutrinos"), (2, "muon neutrinos"))
    lines!(ax, E_T, [qke_occupation(q_ν, flavor, e * T_ν, T) * (exp(e) + 1) - 1 for e in E_T]; label=name)
end
axislegend(ax; position=:lt)
fig
""",

"relic" => raw"""
h = neutrino_decoupling(relics = (ThermalRelic(8.0, 2),))     # a complex scalar of 8 MeV
(N_eff = qke_neff(h), Y_p = bbn(ω_b = 0.02242, qke_history = h).Y_p)
""",

# ---------------------------------------------------------------- recombination
"rec" => raw"""
println("last scattering  z* = ", round(z_star(r); digits=2))
println("sound horizon    r_s(z*) = ", round(r_star(r); digits=2), " Mpc")
println("drag epoch       z_d = ", round(z_drag(r); digits=2), ",  r_d = ", round(r_drag(r); digits=2), " Mpc")
println("optical depth    τ = ", round(τ_reio(r); digits=4))
""",

"visibility" => raw"""
zs = range(700, 1500; length=400)
fig = Figure(size=(620, 300))
left = Axis(fig[1, 1], xlabel="redshift", ylabel="chance of the last scattering, per unit z", title="last scattering")
lines!(left, zs, visibility.(Ref(r), zs))
right = Axis(fig[1, 2], xscale=log10, yscale=log10, xlabel="1 + z", ylabel="temperature  [K]", title="gas and light")
zt = exp.(range(0, log(3000); length=300)) .- 1
lines!(right, 1 .+ zt, 2.7255 .* (1 .+ zt); label="light")
lines!(right, 1 .+ zt, T_matter.(Ref(r), zt); label="gas")
axislegend(right; position=:lt)
fig
""",

"recfig" => raw"""
zs = exp.(range(log(1), log(4000); length=500))
dm = recombination(c; injection = Injection(p_ann = 1e-6))      # m³/s/kg, about 5 times what Planck allows
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xreversed=true, xlabel="redshift", ylabel="free electrons per hydrogen")
lines!(ax, zs, x_e.(Ref(r), zs); label="standard")
lines!(ax, zs, x_e.(Ref(dm), zs); label="annihilating dark matter")
axislegend(ax; position=:lb)
fig
""",

"reio" => raw"""
z = z_reio_from_τ(c, 0.06)                            # when must the first stars shine for an optical depth of 0.06?
early = recombination(c; reionization = Reionization(z_reio = z, heat = 5.0))     # 5 eV of heat with every ionized atom
(z_reio = z, τ = τ_reio(early), gas_at_z5 = T_matter(early, 5.0))
""",

# ---------------------------------------------------------------- CMB
"mode" => raw"""
bg = BackgroundCache(c, r)
as = exp.(range(log(1e-6), 0; length=600))
fig = Figure(size=(640, 320))
left = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="scale factor a", ylabel="|density contrast|", title="k = 0.1/Mpc")
p = solve_perturbations(c, bg, 0.1)
for (name, f) in (("cold dark matter", δ_cdm), ("baryons", δ_baryon), ("photons", δ_photon), ("neutrinos", δ_neutrino))
    lines!(left, as, abs.(f.(Ref(p), as)); label=name)
end
axislegend(left; position=:lt)
right = Axis(fig[1, 2], xscale=log10, xlabel="scale factor a", ylabel="potential Φ", title="three scales")
for k in (0.001, 0.01, 0.1)
    lines!(right, as, Φ.(Ref(solve_perturbations(c, bg, k)), as); label="k = $k")
end
axislegend(right; position=:lb)
fig
""",

"gauge" => raw"""
large = solve_perturbations(c, bg, 1e-4)
println("curvature ℛ outside the horizon: ", [round(curvature_ℛ(large, a); digits=5) for a in (1e-5, 1e-3, 0.1)])
for g in (Newtonian, Synchronous, Comoving)
    println(rpad(g, 12), " δ of cold dark matter at a = 0.01: ", round(δ_species(large, 0.01, :cdm, g); sigdigits=4))
end
""",

"cmbfig" => raw"""
t = tensor_cmb_spectra(c, r; r = 0.01)
ℓs = s.lensed.ℓ
fig = Figure(size=(620, 380))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="multipole ℓ", ylabel="ℓ(ℓ+1)C_ℓ/2π  [μK²]")
lines!(ax, ℓs, D_ℓ(s.lensed, :TT); label="TT")
lines!(ax, ℓs, D_ℓ(s.lensed, :EE); label="EE")
lines!(ax, ℓs, D_ℓ(s.lensed, :BB); label="BB from lensing")
lines!(ax, t.ℓ, t.ℓ .* (t.ℓ .+ 1) .* t.BB ./ 2π; label="BB, r = 0.01")
ylims!(ax, 1e-6, 1e4)
Legend(fig[1, 2], ax)
fig
""",

"lens" => raw"""
fig = Figure(size=(640, 300))
left = Axis(fig[1, 1], xlabel="multipole ℓ", ylabel="lensed / unlensed", title="temperature")
n = findall(ℓ -> 30 <= ℓ <= 2000, s.unlensed.ℓ)              # the unlensed spectrum has selected multipoles, the lensed one all from 2
L = s.unlensed.ℓ[n]
lines!(left, L, s.lensed.TT[L .- 1] ./ s.unlensed.TT[n])
right = Axis(fig[1, 2], xscale=log10, xlabel="multipole ℓ", ylabel="10⁷ [ℓ(ℓ+1)]² C_ℓ / 2π", title="lensing potential")
ℓφ = s.unlensed.ℓ
lines!(right, ℓφ, 1e7 .* (ℓφ .* (ℓφ .+ 1)) .^ 2 .* s.unlensed.φφ ./ 2π)
fig
""",

"doppler" => raw"""
full = cmb_spectra(c, r; lmax = 800)
without = cmb_spectra(c, r; lmax = 800, dop = 0.0)       # no Doppler term
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="multipole ℓ", ylabel="D_ℓ TT  [μK²]")
lines!(ax, full.ℓ, D_ℓ(full); label="all terms")
lines!(ax, without.ℓ, D_ℓ(without); label="without Doppler")
axislegend(ax; position=:lt)
fig
""",

"curved" => raw"""
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="multipole ℓ", ylabel="D_ℓ TT  [μK²]")
for Ω_k in (-0.05, 0.0, 0.05)
    u = cosmology(Ω_k = Ω_k)
    x = cmb_spectra(u, recombination(u); lmax = 800)
    lines!(ax, x.ℓ, D_ℓ(x); label="Ω_k = $Ω_k")
end
axislegend(ax; position=:rt)
fig
""",

"iso" => raw"""
c1 = cosmology(m_ν = Float64[]); r1 = recombination(c1)
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="multipole ℓ", ylabel="D_ℓ TT  [μK²]")
for (mode, name) in ((:adiabatic, "adiabatic"), (:cdi, "cold dark matter"), (:nid, "neutrinos"))
    x = cmb_spectra(c1, r1, PrimordialMatrix([mode]; amp = [c1.A_s;;], tilt = [1.0;;]); lmax = 800)
    lines!(ax, x.ℓ, D_ℓ(x); label=name)
end
axislegend(ax; position=:rt)
fig
""",

# ---------------------------------------------------------------- matter
"pk" => raw"""
P = matter_power_spectrum(c, r; kmax = 20.0)
nl = hmcode_power(P)                                  # non-linear, HMcode-2020
agn = hmcode_power(P; logT_AGN = 7.8)                 # with gas expelled by active galaxies
ks = exp.(range(log(1e-4), log(10); length=400))
fig = Figure(size=(560, 360))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k)  [Mpc³]")
lines!(ax, ks, power.(Ref(P), ks); label="linear")
lines!(ax, ks, power.(Ref(nl), ks); label="non-linear")
lines!(ax, ks, power.(Ref(agn), ks); label="with baryonic feedback")
axislegend(ax; position=:lb)
fig
""",

"halos" => raw"""
println("σ8 = ", round(σ8(P); digits=4), "   growth rate f(z = 0.5) = ", round(growth_rate(c, r, 0.5); digits=4))
for M in (1e12, 1e13, 1e14, 1e15)
    println("halos of ", M, " M⊙:  dn/dlnM = ", round(halo_mass_function(c, P, M; model = :tinker); sigdigits=3), " per Mpc³")
end
""",

"massfunction" => raw"""
Ms = exp.(range(log(1e11), log(3e15); length=60))
fig = Figure(size=(640, 300))
left = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="mass  [M⊙]", ylabel="halos per Mpc³ and ln M", title="how many halos")
for z in (0.0, 1.0, 3.0)
    Pz = matter_power_spectrum(c, r; z, kmax = 20.0)
    lines!(left, Ms, max.([halo_mass_function(c, Pz, M; model = :tinker) for M in Ms], 1e-20); label="z = $(Int(z))")
end
ylims!(left, 1e-9, 1)
axislegend(left; position=:lb)
right = Axis(fig[1, 2], xscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) with 0.06 eV", title="what neutrinos wash out")
kν = exp.(range(log(1e-3), log(5); length=100))
for Σ in (0.15, 0.3, 0.6)
    u = cosmology(m_ν = fill(Σ / 3, 3), Ω_c = Ω_c(c) - (Σ - 0.06) / 93.14 / c.h^2)        # the same total matter
    lines!(right, kν, power.(Ref(matter_power_spectrum(u, recombination(u); total = true)), kν) ./
                      power.(Ref(matter_power_spectrum(c, r; total = true)), kν); label="Σm = $Σ eV")
end
ylims!(right, 0.5, 1.02)
axislegend(right; position=:lb)
fig
""",

"eft" => raw"""
e = eft_power(P; cs2 = 1.5, rd = r_drag(r))           # one loop, with a counterterm of 1.5 Mpc²
[(k, power(e, k) / power(P, k)) for k in (0.05, 0.1, 0.2)]
""",

# ---------------------------------------------------------------- dark sector
"freeze" => raw"""
σv = thermal_cross_section(c; m = 1e5)                # a particle of 100 GeV, m in MeV
(σv = σv, Ωh² = relic_density(c; m = 1e5, σv), smallest_halo = minimal_halo_mass(c; m = 1e5, T_kd = 30.0).M_min)
""",

"wdm" => raw"""
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, xticks=[1, 3, 10, 30], xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) of cold dark matter")
ks = exp.(range(log(0.5), log(50); length=60))
cold = matter_power_spectrum(c, r; kmax = 60.0)
for m in (1.0, 3.0, 5.0)
    u = cosmology(m_wdm = m, Ω_wdm = Ω_c(c), Ω_c = 0.0)
    w = matter_power_spectrum(u, recombination(u); kmax = 60.0)
    lines!(ax, ks, power.(Ref(w), ks) ./ power.(Ref(cold), ks); label="$m keV")
end
axislegend(ax; position=:lb)
fig
""",

"axion" => raw"""
Ω = axion_density(c; m_a = 28e-6, θ = 2.155)          # the QCD axion, mass in eV
s = axion_isocurvature(c; m_a = 1e-6, θ = 0.3, H_inf = 1e8)
println("Ω_a h² of 28 μeV axions: ", round(Ω; digits=4))
s
""",

"lightaxion" => raw"""
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) of cold dark matter")
kl = exp.(range(log(1e-3), log(5); length=400))
cold = matter_power_spectrum(c, r; nk = 400)
for m in (1e-27, 1e-26, 1e-25, 1e-24)
    u = cosmology(m_axion = m, Ω_axion = 0.03, Ω_c = Ω_c(c) - 0.03)
    w = matter_power_spectrum(u, recombination(u); nk = 400)
    lines!(ax, kl, power.(Ref(w), kl) ./ power.(Ref(cold), kl); label="$m eV")
end
axislegend(ax; position=:lb)
fig
""",

"sterile" => raw"""
o = sterile_neutrinos(c; m = 7.1, sin2_2θ = 8e-12, flavor = :μ, asymmetry = 9e-5)
u_s = cosmology(; o.cosmology_args..., Ω_c = Ω_c(c) - o.cosmology_args.Ω_wdm)
P_s = matter_power_spectrum(u_s, recombination(u_s); kmax = 40.0)
P_40 = matter_power_spectrum(c, r; kmax = 40.0)
(Ωh2 = o.Ωh2, asymmetry_left = o.asymmetry, P_ratio_at_10 = power(P_s, 10.0) / power(P_40, 10.0))
""",

"scatter" => raw"""
χ = DarkMatterScattering(m = 1.0, σ0 = 1e-25)               # 1 GeV, 10⁻²⁵ cm² on protons
r_χ = recombination(c; scattering = χ)
P_χ = matter_power_spectrum(c, r_χ; kmax = 5.0)
[(k, power(P_χ, k) / power(P, k)) for k in (0.1, 1.0, 4.0)]
""",

"decay" => raw"""
# a tenth of the dark matter decays into invisible radiation, with a rate of 20 km/s/Mpc
d10 = cosmology(Ω_c = 0.9 * 0.2607, Ω_dcdm_ini = 0.1 * 0.2607, Γ_dcdm = 20.0)
P_d = matter_power_spectrum(d10, recombination(d10))
(age = age(d10), matter_today = Ω_m(d10), σ8 = σ8(P_d), σ8_without_decay = σ8(P))
""",

"mg" => raw"""
c0 = cosmology(m_ν = Float64[])
r0 = recombination(c0)
share(x) = Ω_de(c0) / Cosmic.E(c0, exp(x))^2           # dark energy share at x = ln a
spec = HorndeskiEFT(D_kin = x -> share(x), c_s2 = x -> 1.0, α_B0 = 0.3 * share(0.0))
mg = stable_basis_solve(c0, spec)
P_gr = matter_power_spectrum(c0, r0; kmin = 1e-3, kmax = 1.0, nk = 30)
P_mg = matter_power_spectrum(c0, r0; kmin = 1e-3, kmax = 1.0, nk = 30, mg)
[(k, power(P_mg, k) / power(P_gr, k)) for k in (0.01, 0.1, 0.5)]
""",

"speed" => raw"""
# gravitational waves that were slower than light in the past; each wave enters the horizon later
slower(x) = -0.3 / (1 + exp(4 * (x + 4)))                 # α_T: -0.3 before z ≈ 50, zero today
slow = stable_basis_solve(c0, HorndeskiEFT(D_kin = x -> 10.0, c_s2 = x -> 1e-3, α_T = slower, α_B0 = 0.4))
t0 = tensor_cmb_spectra(c0, r0; r = 0.01, lmax = 200)
t1 = tensor_cmb_spectra(c0, r0; r = 0.01, lmax = 200, mg = slow)
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xticks=[2, 10, 50, 200], xlabel="multipole ℓ", ylabel="ℓ(ℓ+1)C_ℓ^BB/2π  [μK²]")
lines!(ax, t0.ℓ, D_ℓ(t0, :BB); label="speed of light")
lines!(ax, t1.ℓ, D_ℓ(t1, :BB); label="84 % of it at early times")
axislegend(ax; position=:lt)
fig
""",

# ---------------------------------------------------------------- early universe
"inflation" => raw"""
V(φ) = 2e-11 * φ^2                          # a quadratic potential, in Planck units
dV(φ) = 4e-11 * φ
i = inflaton_spectrum(V, dV; φ0 = 17.0)
(n_s = i.n_s, r = i.r)
""",

"features" => raw"""
using ForwardDiff
# a smooth step in the potential leaves ripples in the spectrum
bump(φ) = 1 + 1e-3 * tanh((φ - 14.9) / 0.03)
W(φ) = V(φ) * bump(φ)
dW(φ) = ForwardDiff.derivative(W, φ)
ripple = inflaton_spectrum(W, dW; φ0 = 17.0, per_decade = 60)
kp = exp.(range(log(1e-5), log(1); length=500))
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xscale=log10, xlabel="k  [1/Mpc]", ylabel="10⁹ × curvature spectrum")
u_s, u_r = cosmology(primordial = i), cosmology(primordial = ripple)
lines!(ax, kp, 1e9 .* primordial_power.(Ref(u_s), kp); label="smooth")
lines!(ax, kp, 1e9 .* primordial_power.(Ref(u_r), kp); label="with a step")
axislegend(ax; position=:rt)
fig
""",

"gw" => raw"""
peak(k) = 0.01 / (sqrt(2π) * 0.5) * exp(-log(k / 1e12)^2 / (2 * 0.5^2))     # a bump in the curvature spectrum
g = sigw_spectrum(peak, c; kmin = 1e10, kmax = 1e14, nk = 40)
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="frequency  [Hz]", ylabel="Ω_GW h² today")
lines!(ax, g.f, max.(g.Ωh², 1e-20))
ylims!(ax, 1e-16, 1e-7)
fig
""",

"pbh" => raw"""
x = pbh_abundance(k -> 0.01 * peak(k) / peak(1e12), c; kmin = 1e10, kmax = 1e14)
(fraction_of_dark_matter = x.f_pbh, heaviest_at = x.M[argmax(x.f)])
""",

# ---------------------------------------------------------------- distortions, CIB
"mu" => raw"""
d = distortion_amplitudes(c, r)
y = late_y_distortion(c, r)
println("μ = ", round(d.μ; sigdigits=4), "    y from the early universe = ", round(d.y; sigdigits=4))
println("y from hot gas in halos = ", round(y.halos; sigdigits=3))
""",

"firas" => raw"""
νs = range(70, 630; length=200)
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="frequency  [GHz]", ylabel="change of the brightness  [Jy/sr]")
lines!(ax, νs, distortion_spectrum(c, r, νs); label="early universe")
lines!(ax, νs, distortion_spectrum(c, r, νs; y_late = y.halos) ./ 100; label="with hot gas, divided by 100")
axislegend(ax; position=:rb)
fig
""",

"inject" => raw"""
none = (silk = false, cooling = false, nuclear = false)      # only the photons that are put in
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="x = hν / kT", ylabel="change of the brightness  [10⁻⁸]")
for z in (3e4, 1e5, 3e5)
    t = thermalization_distortions(c, r; photons = PhotonLine(x = 6, z = z, ΔN = 1e-8), sources = none)
    lines!(ax, t.x, 1e8 .* t.x .^ 3 .* t.Δn; label="added at z = $(round(Int, z))")
end
xlims!(ax, 0, 16)
axislegend(ax; position=:rt)
fig
""",

"large" => raw"""
pulse(D, z0, w) = z -> D * exp(-log(z / z0)^2 / (2w^2)) / (z * sqrt(2π) * w)
d = large_distortion(c, r; heat = pulse(0.1, 1e6, 0.1))      # a tenth of the energy of the CMB
println("μ = ", round(d.μ; digits=4), "   temperature of the photons before = ", round(d.T_before; digits=4), " of the standard one   N_eff = ", round(d.N_eff; digits=3))
println("D/H = ", bbn_before_release(c, d.released).DH)
""",

"sky" => raw"""
s0 = distortion_spectra(c, r)
s1 = distortion_spectra(c, r; f_NL = 1)
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="multipole ℓ", ylabel="ℓ(ℓ+1)|C|/2π", xticks=[2, 10, 100])
w = s0.ℓ .* (s0.ℓ .+ 1) ./ 2π
lines!(ax, s0.ℓ, w .* abs.(s0.μT); label="μ and T")
lines!(ax, s0.ℓ, w .* abs.(s0.yT); label="y and T")
lines!(ax, s1.ℓ, w .* abs.(s1.μT); label="μ and T, f_NL = 1")
axislegend(ax; position=:lb)
fig
""",

"cib" => raw"""
halos = CIBHalos(c, r)
k = cib_spectra(halos, CIBModel(); ν = [353, 545, 857], ℓs = [100, 1000, 3000])
println("mean brightness at 353, 545, 857 GHz: ", round.(k.mean ./ 1e6; digits=3), " MJy/sr")
println("353 × 857 GHz at ℓ = 1000: ", round(sum(k)[2, 1, 3]; sigdigits=4), " Jy²/sr")
""",

"cibfig" => raw"""
ℓd = round.(Int, exp.(range(log(50), log(3000); length=25)))
k = cib_spectra(halos, CIBModel(); ν = [217, 353, 545, 857], ℓs = ℓd)
fig = Figure(size=(640, 300))
left = Axis(fig[1, 1], xscale=log10, yscale=log10, xticks=[100, 300, 1000, 3000], xlabel="multipole ℓ", ylabel="C_ℓ  [Jy²/sr]", title="galaxies")
right = Axis(fig[1, 2], xscale=log10, xticks=[100, 300, 1000, 3000], xlabel="multipole ℓ", ylabel="ℓ³ C_ℓ with the lensing potential  [Jy/sr]", title="galaxies and lenses")
for (j, ν) in enumerate((217, 353, 545, 857))
    lines!(left, ℓd, sum(k)[:, j, j]; label="$ν GHz")
    lines!(right, ℓd, ℓd .^ 3 .* k.φ[:, j]; label="$ν GHz")
end
ylims!(left, 1e-1, 1e6)
axislegend(left; position=:lb)
fig
""",

# ---------------------------------------------------------------- second order
"bispectrum" => raw"""
n = cosmology(m_ν = [0.0, 0.0, 0.0])
rn = recombination(n; reionization = no_reionization)
B = intrinsic_bispectrum(n, rn; ℓmax = 300)
f = fisher_fNL(B)
(bias_on_f_NL = f.f_NL, error_on_f_NL = f.σ)
""",

"table" => raw"""
t2 = standard_results().fNL_bias
fig = Figure(size=(560, 300))
ax = Axis(fig[1, 1], xlabel="largest multipole used", ylabel="bias on f_NL")
for (x, name) in ((t2.T, "temperature"), (t2.E, "polarization"), (t2.TE, "both"))
    lines!(ax, t2.ℓmax[100:end], x[100:end]; label=name)
end
axislegend(ax; position=:lt)
fig
""",

"kinds" => raw"""
q = cosmology(m_ν = [0.0, 0.0, 0.0], w0 = -0.8)
waves = [
    "both adiabatic" => second_order_evolution(n, rn, 0.05, 0.04, 0.03),
    "the same with w = -0.8" => second_order_evolution(q, recombination(q; reionization = no_reionization), 0.05, 0.04, 0.03),
    "one in the dark matter alone" => second_order_evolution(n, rn, 0.05, 0.04, 0.03; ic = (:adiabatic, :cdi))]
fig = Figure(size=(560, 320))
ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="a", ylabel="|Φ| at second order", limits=(1e-3, 1, 0.1, 1e3))
for (name, e) in waves
    lines!(ax, e.a, abs.(e.Φ) .+ 1e-9; label=name)
end
axislegend(ax; position=:rb)
fig
""",

# ---------------------------------------------------------------- derivatives and data
"ad" => raw"""
using ForwardDiff
function ruler_and_σ8(p)
    u = cosmology(h = p[1], Ω_b = p[2] / p[1]^2, Ω_c = p[3] / p[1]^2)
    v = recombination(u)
    [r_drag(v), σ8(matter_power_spectrum(u, v))]
end
ForwardDiff.jacobian(ruler_and_σ8, [0.6766, 0.0224, 0.119])     # exact derivatives, no step size
""",

"fisher" => raw"""
# how well could a perfect measurement of the temperature up to ℓ = 1000 fix four parameters?
ℓf = collect(30:10:1000)
function log_TT(p)
    u = cosmology(h = p[1], Ω_b = p[2] / p[1]^2, Ω_c = p[3] / p[1]^2, n_s = p[4], m_ν = Float64[], Yp = 0.2457)
    log.(cmb_spectra(u, recombination(u); ℓs = ℓf, lmax = 1000).TT)
end
J = ForwardDiff.jacobian(log_TT, [0.6766, 0.0224, 0.119, 0.9665])
F = sum((2ℓ + 1) / 2 * 10 * J[n, :] * J[n, :]' for (n, ℓ) in enumerate(ℓf))
errors = sqrt.([inv(F)[j, j] for j in 1:4])
(h = errors[1], ω_b = errors[2], ω_c = errors[3], n_s = errors[4])
""",

"fit" => raw"""
using AdvancedHMC, MCMCDiagnosticTools
bao = load_bao("desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt")     # DESI DR2
p = Posterior(Ω_m = FlatPrior(0.1, 0.5), h = FlatPrior(0.5, 0.9), ω_b = GaussianPrior(0.02218, 0.00055)) do θ
    Ω_b = θ.ω_b / θ.h^2
    u = cosmology(h = θ.h, Ω_b = Ω_b, Ω_c = θ.Ω_m - Ω_b - 0.06 / 93.14 / θ.h^2, Yp = 0.2457)
    -bao_χ²(bao, u, recombination(u)) / 2
end
z = sample_posterior(p; n = 300, warmup = 200, start = (Ω_m = 0.3, h = 0.68, ω_b = 0.0222))
for (i, name) in enumerate(z.names)
    println(rpad(name, 5), round(z.mean[i]; digits=4), " ± ", round(z.std[i]; digits=4), "    rhat ", round(z.rhat[i]; digits=3))
end
""",
]
