module CosmicGPUExt

# GPU line-of-sight projection and the matrix products of the induced-GW kernel. Written
# against KernelAbstractions, so one source serves every double-precision backend (CUDA,
# AMDGPU, oneAPI) and its own CPU backend, which the test suite runs on machines without a GPU.

using Cosmic
using KernelAbstractions
const KA = KernelAbstractions

@kernel function project!(ΘT, ΘE, ΘL, @Const(η), @Const(wη), @Const(ST), @Const(SE),
    @Const(SL), @Const(index), @Const(weight), @Const(tab), @Const(dtab), @Const(pE),
    @Const(ks), η0, dx, nx, nm, lens)

    l, j = @index(Global, NTuple)
    k = ks[j]
    tT = tE = tL = 0.0
    @inbounds for i in eachindex(η)
        x = k * (η0 - η[i])
        t = x / dx
        n = unsafe_trunc(Int32, t) + Int32(1)
        (x < 0 || n >= nx) && continue
        sT = sE = sL = 0.0
        for m in 1:nm
            q, w = index[m, j], weight[m, j]
            sT += w * ST[i, q]
            sE += w * SE[i, q]
            lens && (sL += w * SL[i, q])
        end
        w0, w1, d0, d1 = Cosmic._hermite(t - (n - 1))
        jl = wη[i] * (w0 * tab[l, n] + w1 * tab[l, n+1] + d0 * dtab[l, n] + d1 * dtab[l, n+1])
        tT += sT * jl
        x < 1e-6 || (tE += sE * jl / x^2)
        tL += sL * jl
    end
    @inbounds begin
        ΘT[l, j] = tT
        ΘE[l, j] = pE[l] * tE
        lens && (ΘL[l, j] = tL)
    end
end

function _to(backend)
    KA.supports_float64(backend) || throw(ArgumentError(
        "$(typeof(backend)) has no double precision; use the CPU instead"))
    x -> (y = KA.allocate(backend, eltype(x), size(x)...); copyto!(y, x); y)
end
host(x) = copyto!(Array{Float64}(undef, size(x)...), x)

function Cosmic._bilinear(backend::KA.Backend, Φ, w1, y, w2)
    dev = _to(backend)
    A, B = dev(Φ), dev(y)
    J = A' * (dev(w1) .* A)
    J .+= B' * (dev(w2) .* B)
    host(J)
end

function Cosmic._project_flat(backend::KA.Backend, src::Cosmic.ProjectionSources,
    B::Cosmic.BesselTable, ks, η0)

    dev = _to(backend)
    nℓ, nk = length(B.ℓs), length(ks)
    lens = size(src.L, 2) > 0
    ΘT = KA.zeros(backend, Float64, nℓ, nk)
    ΘE = KA.zeros(backend, Float64, nℓ, nk)
    ΘL = KA.zeros(backend, Float64, lens ? nℓ : 1, lens ? nk : 1)
    project!(backend)(ΘT, ΘE, ΘL, dev(src.η), dev(Cosmic._trapezoid_weights(src.η)),
        dev(src.T), dev(src.E), dev(lens ? src.L : zeros(1, 1)), dev(src.index), dev(src.weight),
        dev(B.tab), dev(B.dtab), dev(Cosmic._E_prefactor.(B.ℓs)), dev(collect(Float64, ks)),
        Float64(η0), B.dx, Int32(size(B.tab, 2)), size(src.index, 1), lens;
        ndrange=(nℓ, nk))
    KA.synchronize(backend)
    host(ΘT), host(ΘE), lens ? host(ΘL) : zeros(0, 0)
end

end
