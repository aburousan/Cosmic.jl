# From a Planck map to its power spectrum, beside the prediction of Cosmic.jl. Healpix.jl does what healpy does in Python.
#
#     julia -t auto --project=Examples Examples/planck_map.jl HALF1 HALF2 FULL
#
# The files are the SMICA maps of the Planck Legacy Archive: the two half missions, and the full mission, which holds the mask:
#     COM_CMB_IQU-smica_2048_R3.00_hm1.fits, COM_CMB_IQU-smica_2048_R3.00_hm2.fits, COM_CMB_IQU-smica_2048_R3.00_full.fits
# The noise of the halves is independent, so the cross spectrum has none.
using Cosmic, Healpix, LinearAlgebra, Printf

const ℓmax = 1500
read_ring(file, column) = (m = readMapFromFITS(file, column, Float64); m isa HealpixMap{Float64,NestedOrder} ? nest2ring(m) : m)

maps = [read_ring(file, 1) for file in ARGS[1:2]]
mask = read_ring(ARGS[3], 4)                       # 1 where the temperature can be used
fsky = sum(mask) / length(mask)
for m in maps
    good = mask.pixels .> 0
    m.pixels .= ifelse.(good, 1e6 .* (m.pixels .- sum(m.pixels[good]) / count(good)), 0.0)        # μK, without the mean
end
alms = [map2alm(m; lmax=ℓmax, mmax=ℓmax, niter=3) for m in maps]
pseudo = alm2cl(alms...)[1:ℓmax+1]
W = alm2cl(map2alm(mask; lmax=2ℓmax, mmax=2ℓmax, niter=3))

# A cut sky mixes the multipoles: <pseudo C_ℓ> = Σ M_ℓℓ' C_ℓ'. Of (ℓ ℓ' L; 0 0 0)² only even ℓ+ℓ'+L are not zero.
logfact = cumsum([0.0; log.(1:4ℓmax+1)])
function w3j²(a, b, c)
    g = (a + b + c) ÷ 2
    exp(logfact[2g-2a+1] + logfact[2g-2b+1] + logfact[2g-2c+1] - logfact[2g+2] + 2 * (logfact[g+1] - logfact[g-a+1] - logfact[g-b+1] - logfact[g-c+1]))
end
M = zeros(ℓmax + 1, ℓmax + 1)
Threads.@threads :greedy for a in 0:ℓmax
    for b in 0:ℓmax
        M[a+1, b+1] = (2b + 1) / 4π * sum((2L + 1) * W[L+1] * w3j²(a, b, L) for L in abs(a - b):2:a+b)
    end
end

# the sky behind a beam of 5 arcminutes and the pixels of the map
beam = [exp(-ℓ * (ℓ + 1) * (deg2rad(5 / 60) / sqrt(8log(2)))^2 / 2) for ℓ in 0:ℓmax] .* pixwin(maps[1].resolution.nside)[1:ℓmax+1]
c = cosmology()
theory = lensed_cmb_spectra(c, recombination(c); lmax=2500).lensed.TT[1:ℓmax-1]
expected = M * ([0; 0; theory] .* beam .^ 2)

@printf("sky used: %.1f %%\n   ℓ        Planck map   Cosmic.jl   difference   expected scatter   [μK², ℓ(ℓ+1)C_ℓ/2π]\n", 100fsky)
for lo in [2; 30:60:ℓmax-60]
    bin = lo:(lo == 2 ? 29 : lo + 59)
    ℓ = sum(bin) / length(bin)
    D(x) = sum(l * (l + 1) / 2π * x[l+1] / (fsky * beam[l+1]^2) for l in bin) / length(bin)
    @printf("%4d-%4d  %10.1f  %10.1f  %9.1f %%  %9.1f %%\n", first(bin), last(bin), D(pseudo), D(expected), 100(D(pseudo) / D(expected) - 1),
        100 * sqrt(2 / ((2ℓ + 1) * length(bin) * fsky)))
end
