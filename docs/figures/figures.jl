# Draws the figures of the README and the manual from figures.jls (see compute.jl): julia --project=ENV figures.jl [OUTDIR]
using CairoMakie, DelimitedFiles, Serialization
d = deserialize("figures.jls"); dir = isempty(ARGS) ? "." : ARGS[1]
blue, orange, green, yellow, pink = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
ink, ink2 = "#1d2433", "#5b6475"
set_theme!(fontsize=14, textcolor=ink, figure_padding=16,
    Axis=(xgridcolor=(:black, 0.06), ygridcolor=(:black, 0.06), topspinevisible=false, rightspinevisible=false, titlealign=:left, titlefont=:bold,
        titlesize=15, xlabelcolor=ink2, ylabelcolor=ink2, xticklabelcolor=ink2, yticklabelcolor=ink2, leftspinecolor=ink2, bottomspinecolor=ink2, xtickcolor=ink2, ytickcolor=ink2),
    Lines=(linewidth=2.4,), Colorbar=(ticklabelcolor=ink2, labelcolor=ink2))
put(name, fig) = save(joinpath(dir, name), fig; px_per_unit=2)
label!(ax, x, y, s; color=ink, kw...) = text!(ax, x, y; text=s, color, fontsize=13, kw...)
powers(r) = ([10.0^i for i in r], [rich("10", superscript(string(i))) for i in r])

# ---- a simulated sky beside its spectrum
let m = d[:sky], (nθ, nφ) = size(m)
    W, H = 1500, 750; img = fill(NaN32, W, H)                            # Mollweide projection
    for i in 1:W, j in 1:H
        x, y = (2i - 1) / W - 1, (2j - 1) / H - 1
        x^2 + y^2 < 1 || continue
        t = asin(y); lat = asin((2t + sin(2t)) / π); lon = π * x / cos(t)
        img[i, j] = m[clamp(ceil(Int, (π / 2 - lat) / π * nθ), 1, nθ), mod(floor(Int, (lon / 2π + 0.5) * nφ), nφ)+1]
    end
    fig = Figure(size=(1180, 430))
    ax = Axis(fig[1, 1], aspect=DataAspect(), title="A simulated microwave sky"); hidedecorations!(ax); hidespines!(ax)
    hm = heatmap!(ax, range(-2, 2; length=W), range(-1, 1; length=H), img; colormap=Reverse(:RdYlBu), colorrange=(-300, 300), nan_color=:transparent)
    Colorbar(fig[2, 1], hm; vertical=false, flipaxis=false, width=Relative(0.45), height=10, label="temperature difference  [μK]")
    b = Axis(fig[1:2, 2], xscale=log10, yscale=log10, xlabel="multipole ℓ", ylabel="ℓ(ℓ+1)Cℓ/2π  [μK²]", title="and the spectra it is drawn from", yticks=powers(-5:2:3), xticks=[2, 10, 100, 1000])
    q = d[:cmb]
    lines!(b, q.ℓ, q.TT; color=blue); lines!(b, q.ℓ, q.EE; color=orange); lines!(b, q.ℓ, q.BB; color=green); lines!(b, q.ℓt, q.BBt; color=pink)
    label!(b, 12, 1900, "temperature"); label!(b, 55, 1.0, "E polarization"; align=(:right, :bottom))
    label!(b, 420, 0.13, "B from lensing"; align=(:center, :bottom)); label!(b, 130, 6e-5, "B from gravitational\nwaves, r = 0.01"; align=(:left, :top))
    ylims!(b, 1e-6, 2e4); xlims!(b, 2, 2500)
    colsize!(fig.layout, 1, Relative(0.62)); rowgap!(fig.layout, 6)
    put("sky.png", fig)
end

# ---- what the universe is made of, at every time
let q = d[:shares]
    fig = Figure(size=(1180, 430))
    Label(fig[0, 1], "What the universe is made of"; font=:bold, fontsize=15, halign=:left, tellwidth=false)
    ax = Axis(fig[1, 1], xscale=log10, xlabel="scale factor a  (today = 1)", ylabel="share of the energy density", xticks=powers(-8:2:0), yticks=(0:0.25:1, ["0", "25 %", "50 %", "75 %", "100 %"]))
    parts = ((q.photons, yellow, "photons", 1.5e-7), (q.neutrinos, orange, "neutrinos", 1.5e-7), (q.baryons, blue, "atoms", 0.02), (q.cdm, "#6b5bd2", "dark matter", 0.02), (q.Λ, "#33415c", "dark energy", 0.83))
    low = zero(q.a)
    for (f, color, name, at) in parts
        band!(ax, q.a, low, low .+ f; color=(color, 0.88)); lines!(ax, q.a, low .+ f; color=:white, linewidth=1.5)
        i = argmin(abs.(log.(q.a ./ at)))
        name == "dark energy" || text!(ax, at, low[i] + f[i] / 2; text=name, color=:white, align=(:center, :center), font=:bold, fontsize=16)
        low = low .+ f
    end
    text!(ax, 0.74, 0.8; text="dark energy", color=:white, align=(:center, :center), font=:bold, fontsize=14, rotation=π / 2)
    for (a, name) in ((4e-9, "light\nelements"), (1 / (1 + q.z_eq), "matter =\nradiation"), (1 / (1 + q.z_star), "first\natoms"), (1 / (1 + q.z_reio), "first stars ionize\nthe gas"))
        vlines!(ax, a; color=(:white, 0.9), linestyle=:dash, linewidth=1.5)
    end
    limits!(ax, q.a[1], 1, 0, 1)
    times = ((5 / 525960, "5 min"), (1.0, "1 yr"), (1e3, "1000 yr"), (1e6, "1 Myr"), (1e9, "1 Gyr"))
    atime(t) = q.a[argmin(abs.(log.(q.age .* 1e9 ./ t)))]
    top = Axis(fig[1, 1], xscale=log10, xaxisposition=:top, xticks=([atime(t) for (t, _) in times], [n for (_, n) in times]), xlabel="age of the universe", xlabelcolor=ink2, xgridvisible=false)
    hideydecorations!(top); hidespines!(top); limits!(top, q.a[1], 1, 0, 1)
    ev = Axis(fig[2, 1], xscale=log10, height=44); hidedecorations!(ev); hidespines!(ev); limits!(ev, q.a[1], 1, 0, 1)
    for (a, name, al) in ((4e-9, "light elements", :left), (1 / (1 + q.z_eq), "matter = radiation", :right), (1 / (1 + q.z_star), "first atoms, CMB", :left), (1 / (1 + q.z_reio), "stars ionize the gas", :center))
        scatter!(ev, a, 0.85; marker=:utriangle, color=ink2, markersize=11); label!(ev, a, 0.55, name; align=(al, :top), color=ink2)
    end
    rowgap!(fig.layout, 4); linkxaxes!(ax, top, ev)
    put("history.png", fig)
end

# ---- sound waves before the first atoms, and the spectrum in other universes
let q = d[:waves]
    fig = Figure(size=(1180, 720))
    g = fig[1, 1:3] = GridLayout()
    ax = Axis(g[1, 1], xlabel="wavenumber k  [1/Mpc]", ylabel="conformal time  [Mpc]", title="Sound waves in the early universe: temperature of the plasma")
    hm = heatmap!(ax, q.k, q.η, q.W; colormap=Reverse(:RdBu), colorrange=(-0.6, 0.6), interpolate=true)
    hlines!(ax, q.η_star; color=ink, linestyle=:dash, linewidth=1.5)
    label!(ax, 0.198, q.η_star + 6, "the first atoms form, the light goes free"; align=(:right, :bottom))
    Colorbar(g[1, 2], hm; label="Θ₀ + ψ", width=12)
    for (i, (key, name, title)) in enumerate(((:Ω_k, ("Ω", subscript("k")), "Curved space moves the peaks"), (:Ω_b, ("Ω", subscript("b")), "Atoms change their heights"), (:N_eff, ("N", subscript("eff")), "Neutrinos damp the tail")))
        cell = fig[2, i] = GridLayout(); s = d[:sweeps][key]; v = first.(s); cmap = key == :Ω_k ? :vik : :viridis
        b = Axis(cell[1, 1], xlabel="multipole ℓ", ylabel=i == 1 ? "ℓ(ℓ+1)Cℓ/2π  [μK²]" : "", title=title)
        for (x, ℓ, D) in s; lines!(b, ℓ, D; color=x, colormap=cmap, colorrange=extrema(v), linewidth=1.8); end
        xlims!(b, 2, 1600); ylims!(b, 0, 9500)
        Colorbar(cell[2, 1]; colormap=cmap, limits=extrema(v), vertical=false, flipaxis=false, height=9, label=rich(name...), width=Relative(0.8)); rowgap!(cell, 6)
    end
    put("waves.png", fig)
end

# ---- six results
let fig = Figure(size=(1180, 720))
    q = d[:pk]; ax = Axis(fig[1, 1], xscale=log10, yscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k)  [Mpc³]", title="Matter, linear and non-linear", xticks=powers(-4:1), yticks=powers(-2:2:4))
    shades = ("#124a8c", blue, "#8fc0f5")
    for (i, z) in enumerate(q.z); lines!(ax, q.k, q.lin[i]; color=shades[i], linestyle=:dash, linewidth=1.5); lines!(ax, q.k, q.nl[i]; color=shades[i]); label!(ax, 1.5e-4, 1.5 / 5.0^(i - 1), "z = $(Int(z))"; color=shades[i], align=(:left, :center)); end
    ylims!(ax, 1e-2, 1e5)
    q = d[:bbn]; ax = Axis(fig[1, 2], xscale=log10, yscale=log10, xlabel=rich("density of atoms  Ω", subscript("b"), "h²"), ylabel="abundance", title="Light elements", xticks=[0.01, 0.02, 0.05], yticks=powers(-10:2:0))
    for (y, color, name, off) in ((q.Y, blue, "helium-4", 0.4), (q.D, orange, "deuterium", 1.9), (q.He3, green, "helium-3", 0.25), (q.Li, pink, "lithium-7", 2.2)); lines!(ax, q.ω, y; color); label!(ax, 0.0083, y[2] * off, name; align=(:left, :center)); end
    vlines!(ax, 0.02242; color=ink2, linestyle=:dash, linewidth=1.5); label!(ax, 0.0232, 3e-3, "from the CMB"; color=ink2); ylims!(ax, 5e-11, 1.5)
    q = d[:xe]; ax = Axis(fig[1, 3], xscale=log10, yscale=log10, xreversed=true, xlabel="1 + z", ylabel="free electrons per hydrogen", title="First atoms, then first stars", xticks=powers(0:3), yticks=powers(-4:0))
    lines!(ax, 1 .+ q.z, q.dm; color=orange); lines!(ax, 1 .+ q.z, q.x; color=blue)
    label!(ax, 90, 1.5 * q.dm[argmin(abs.(q.z .- 90))], "with annihilating\ndark matter"; align=(:center, :bottom)); label!(ax, 90, 0.7 * q.x[argmin(abs.(q.z .- 90))], "standard"; align=(:center, :top)); ylims!(ax, 5e-5, 2)
    q = d[:gw]; ax = Axis(fig[2, 1], xscale=log10, yscale=log10, xlabel="frequency  [Hz]", ylabel=rich("Ω", subscript("GW"), "h²  today"), title="Gravitational waves from density waves", xticks=powers(-5:-1), yticks=powers(-16:2:-8))
    keep = q.Ω .> 1e-17; lines!(ax, q.f[keep], q.Ω[keep]; color=blue); ylims!(ax, 1e-16, 1e-8)
    q = d[:dist]; ax = Axis(fig[2, 2], xlabel="frequency  [GHz]", ylabel=rich("ΔI  [10", superscript("−26"), " W/(m² Hz sr)]"), title="Distortion of the CMB spectrum")
    hlines!(ax, 0; color=ink2, linewidth=1); lines!(ax, q.ν, q.all ./ 100; color=orange); lines!(ax, q.ν, q.early; color=blue)
    i = argmax(q.all); label!(ax, q.ν[i], q.all[i] / 100, "hot gas in halos, ÷ 100"; align=(:center, :bottom), offset=(20, 4)); j = argmin(abs.(q.ν .- 470)); label!(ax, 470, q.early[j], "early universe"; align=(:right, :top), offset=(-20, -6)); ylims!(ax, -20, 33)
    q = d[:axion]; ax = Axis(fig[2, 3], xscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) of cold dark matter", title="A light axion smooths small scales", xticks=powers(-3:0))
    for (y, color, m, at) in zip(q.curves, (pink, orange, green, blue), (-27, -26, -25, -24), 0.32:0.06:0.5); lines!(ax, q.k, y; color); label!(ax, 1.4e-3, at, rich("10", superscript("$m"), " eV"); color, align=(:left, :center)); end
    put("results.png", fig)
end

# ---- results beside data and beside other calculations
let fig = Figure(size=(1180, 1060)), big(x) = rich("10", superscript(string(x)))
    q = d[:planck]; ax = Axis(fig[1, 1], xlabel="multipole ℓ", ylabel="ℓ(ℓ+1)Cℓ/2π  [μK²]", title="Microwave background and Planck 2018")
    b = filter(x -> x.X == :TT, q.bins); D(x, v) = x.ℓ * (x.ℓ + 1) * v / 2π
    lines!(ax, q.ℓ, q.TT; color=blue)
    errorbars!(ax, [x.ℓ for x in b], [D(x, x.d) for x in b], [D(x, x.σ) for x in b]; color=(ink, 0.45), linewidth=1); scatter!(ax, [x.ℓ for x in b], [D(x, x.d) for x in b]; color=ink, markersize=4)
    label!(ax, 1150, 4700, "χ² = $(round(q.χ²; digits=1)) for the\n$(length(q.bins)) numbers in T and E"; align=(:left, :center)); xlims!(ax, 0, 2520)
    # the distances over z^(2/3), so that all of them fit in one panel; below, in per cent of the fitted curve
    q = d[:bao]; g = fig[1, 2] = GridLayout(); ax = Axis(g[1, 1], ylabel=rich("distance / (sound horizon · z", superscript("2/3"), ")"), ylabelsize=12, title="Distances to galaxies and DESI")
    low = Axis(g[2, 1], xlabel="redshift z", ylabel="data − line  [%]", ylabelsize=12, yticks=[-5, 0, 5]); rowsize!(g, 2, Relative(0.3)); rowgap!(g, 8); linkxaxes!(ax, low); hidexdecorations!(ax; grid=false)
    hlines!(low, 0; color=ink2, linewidth=1)
    for (key, color, name, x, y) in ((:DM_over_rs, blue, "across the sky", 2.45, 25.6), (:DH_over_rs, orange, "along the line of sight", 2.45, 13.2), (:DV_over_rs, green, "both together", 0.33, 14.0))
        i = findall(==(key), q.quantity); w = q.zs .^ (-2 / 3); v = q.z[i] .^ (-2 / 3)
        lines!(ax, q.zs, q.standard[key] .* w; color=(color, 0.55), linestyle=:dash, linewidth=1.4); lines!(ax, q.zs, q.fit[key] .* w; color, linewidth=1.8)
        errorbars!(ax, q.z[i], q.value[i] .* v, q.σ[i] .* v; color); scatter!(ax, q.z[i], q.value[i] .* v; color, markersize=8)
        errorbars!(low, q.z[i], 100 .* (q.value[i] ./ q.at_fit[i] .- 1), 100 .* q.σ[i] ./ q.at_fit[i]; color); scatter!(low, q.z[i], 100 .* (q.value[i] ./ q.at_fit[i] .- 1); color, markersize=7)
        label!(ax, x, y, name; color, align=(key === :DV_over_rs ? :left : :right, :center))
    end
    label!(ax, 2.45, 38, "13 numbers of DESI\nline: w₀wₐ fit, χ² = $(round(q.χ²[1]; digits=1))\ndashed: default, χ² = $(round(q.χ²[2]; digits=1))"; align=(:right, :top), color=ink2, justification=:right); ylims!(ax, 0, 40); ylims!(low, -7, 7)
    q = d[:bias]; ax = Axis(fig[1, 3], xlabel="largest multipole used", ylabel=rich("bias on f", subscript("NL")), title="Second order imitates a primordial signal")
    for (y, color, name) in ((q.T, blue, "temperature"), (q.E, orange, "polarization"), (q.TE, green, "both")); lines!(ax, q.ℓmax[49:end], y[49:end]; color, label=name); end; hlines!(ax, 0; color=ink2, linewidth=1); ylims!(ax, -2.3, 0.8); axislegend(ax; position=:rb, framevisible=false)
    # 5 % axions in Cosmic.jl, in axionCAMB, and with every swing of the field followed (NaN where that was not calculated)
    T = readdlm(joinpath(@__DIR__, "axion_check.dat"); comments=true); of(m) = (x = T[T[:, 1].==m, :]; e = .!isnan.(x[:, 5]); c = .!isnan.(x[:, 3]); (; k=x[c, 2], ours=x[c, 3], axioncamb=x[c, 4], kx=x[e, 2], every=x[e, 5]))
    q = (; m28=of(1e-28), m26=of(1e-26)); ax = Axis(fig[2, 1], xscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) of cold dark matter", title="5 % light axions, three calculations", xticks=powers(-3:0))
    for (m, color, name) in ((:m28, pink, -28), (:m26, orange, -26))
        x = q[m]; lines!(ax, x.k, x.ours; color); lines!(ax, x.k, x.axioncamb; color, linestyle=:dot); scatter!(ax, x.kx, x.every; color=ink, marker=:xcross, markersize=10)
        label!(ax, 1.3e-3, name == -28 ? 0.62 : 0.72, rich(big(name), " eV"); color, align=(:left, :center))
    end
    label!(ax, 1.3e-3, 0.17, "line: Cosmic.jl\ndots: axionCAMB\n×: every swing"; align=(:left, :bottom), color=ink2)
    q = d[:sterile]; ax = Axis(fig[2, 2], xlabel="momentum / temperature", ylabel="q² f(q), largest = 1", title="Sterile neutrinos of 7 keV")
    for (x, color, name, at) in ((q[1], blue, "without a lepton asymmetry", 0.62), (q[2], orange, "with a lepton asymmetry", 0.9)); y = x.q .^ 2 .* x.f; lines!(ax, x.q, y ./ maximum(y); color); label!(ax, 11.8, at, name; color, align=(:right, :center)); end; xlims!(ax, 0, 12)
    q = d[:pulses]; ax = Axis(fig[2, 3], xlabel="hν / kT", ylabel="x³ Δn  [10⁻⁵]", title="The same heat at different times"); hlines!(ax, 0; color=ink2, linewidth=1)
    for (x, color, (a, e)) in zip(q, (pink, orange, green, blue), ((1, 4), (5, 4), (1, 5), (1, 6))); lines!(ax, x.x, x.ΔI .* 1e5; color, label=a == 1 ? rich("z = ", big(e)) : rich("z = $a×", big(e))); end; xlims!(ax, 0, 15); axislegend(ax; position=:rb, framevisible=false)
    q = d[:asymmetry]; ax = Axis(fig[3, 1], xscale=log10, xreversed=true, xlabel="temperature 1/a  [MeV]", ylabel="asymmetry ξ  [%]", title="Neutrino flavours share an asymmetry", xticks=[20, 10, 5, 2, 1])
    for (y, color, name, at) in zip(q.N, (blue, green, orange), ("electron", "muon", "tau"), (8.6, 7.6, 6.6)); lines!(ax, q.T, y; color, linewidth=1.8); label!(ax, 1.05, at, name; color, align=(:right, :center)); end; xlims!(ax, 20, 1)
    q = d[:helium]; ax = Axis(fig[3, 2], xlabel="asymmetry of electron neutrinos  ξ", ylabel="helium, share of the mass", title="and change the helium"); lines!(ax, q.ξ, q.Y; color=blue); i = argmin(abs.(q.ξ)); scatter!(ax, 0, q.Y[i]; color=ink, markersize=9); label!(ax, 0.006, q.Y[i], "no asymmetry"; align=(:left, :bottom), color=ink2)
    q = d[:mixed]; ax = Axis(fig[3, 3], xscale=log10, xlabel="k  [1/Mpc]", ylabel="P(k) / P(k) of cold dark matter", title="Dark matter of several kinds", xticks=powers(-3:0))
    for ((name, y), color) in zip(q.curves, (orange, blue, green)); lines!(ax, q.k, y; color, label=name); end; axislegend(ax; position=:lb, framevisible=false)
    put("checks.png", fig)
end
