module CosmicGPUExt

# GPU line-of-sight projection and the matrix products of the induced-GW kernel. Written
# against KernelAbstractions, so one source serves every double-precision backend (CUDA,
# AMDGPU, oneAPI) and its own CPU backend, which the test suite runs on machines without a GPU.

using Cosmic
using KernelAbstractions
const KA = KernelAbstractions

@kernel function project!(ΘT, ΘE, ΘL, @Const(η), @Const(wη), @Const(ST), @Const(SE),
    @Const(SL), @Const(index), @Const(weight), @Const(tab), @Const(dtab), @Const(pE),
    @Const(jE0), @Const(ℓs), @Const(ks), η0, dx, nx, nm, lens)

    l, j = @index(Global, NTuple)
    k = ks[j]
    tT = tE = tL = zero(eltype(ΘT))
    @inbounds for i in eachindex(η)
        x = k * (η0 - η[i])
        t = x / dx
        n = unsafe_trunc(Int32, Cosmic._value(t)) + Int32(1)
        (x < 0 || n >= nx || ℓs[l] > Cosmic._bessel_reach(Cosmic._value(x))) && continue
        sT = sE = sL = zero(eltype(ST))
        for m in 1:nm
            q, w = index[m, j], weight[m, j]
            sT += w * ST[i, q]
            sE += w * SE[i, q]
            lens && (sL += w * SL[i, q])
        end
        w0, w1, d0, d1 = Cosmic._hermite(t - (n - 1))
        jl = wη[i] * (w0 * tab[l, n] + w1 * tab[l, n+1] + d0 * dtab[l, n] + d1 * dtab[l, n+1])
        tT += sT * jl
        tE += x < 1e-6 ? sE * wη[i] * jE0[l] : sE * jl / x^2
        tL += sL * jl
    end
    @inbounds begin
        ΘT[l, j] = tT
        ΘE[l, j] = pE[l] * tE
        lens && (ΘL[l, j] = tL)
    end
end

@kernel function project_tensor!(ΔT, ΔE, ΔB, @Const(η), @Const(wη), @Const(ST), @Const(SP),
    @Const(tj), @Const(tjp), @Const(tjpp), @Const(ℓs), @Const(ks), η0, dx, nx)

    l, m = @index(Global, NTuple)
    k, ℓ = ks[m], ℓs[l]
    tT = tE = tB = zero(eltype(ΔT))
    @inbounds for i in eachindex(η)
        x = k * (η0 - η[i])
        t = x / dx
        n = unsafe_trunc(Int32, Cosmic._value(t)) + Int32(1)
        (x < 1 || n >= nx || ℓ > Cosmic._bessel_reach(Cosmic._value(x))) && continue
        w0, w1, d0, d1 = Cosmic._hermite(t - (n - 1))
        j = w0 * tj[l, n] + w1 * tj[l, n+1] + dx * (d0 * tjp[l, n] + d1 * tjp[l, n+1])
        jp = w0 * tjp[l, n] + w1 * tjp[l, n+1] + dx * (d0 * tjpp[l, n] + d1 * tjpp[l, n+1])
        sP = wη[i] * SP[i, m]
        tT += wη[i] * ST[i, m] * j / x^2
        tE += sP * (((2 + ℓ * (ℓ + 1)) / x^2 - 2) * j / 4 + jp / 2x)
        tB += sP * (j / x + jp / 2)
    end
    @inbounds begin
        ΔT[l, m] = tT
        ΔE[l, m] = tE
        ΔB[l, m] = tB
    end
end

function _to(backend)
    KA.supports_float64(backend) || throw(ArgumentError(
        "$(typeof(backend)) has no double precision; use the CPU instead"))
    x -> (y = KA.allocate(backend, eltype(x), size(x)...); copyto!(y, x); y)
end
host(x) = copyto!(Array{eltype(x)}(undef, size(x)...), x)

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
    R = promote_type(eltype(src.T), typeof(η0))
    ΘT = KA.zeros(backend, R, nℓ, nk)
    ΘE = KA.zeros(backend, R, nℓ, nk)
    ΘL = KA.zeros(backend, R, lens ? nℓ : 1, lens ? nk : 1)
    project!(backend)(ΘT, ΘE, ΘL, dev(src.η), dev(Cosmic._trapezoid_weights(src.η)),
        dev(src.T), dev(src.E), dev(lens ? src.L : zeros(R, 1, 1)), dev(src.index), dev(src.weight),
        dev(B.tab), dev(B.dtab), dev(Cosmic._E_prefactor.(B.ℓs)),
        dev(Cosmic._E_kernel_at_zero.(B.ℓs)), dev(collect(Float64, B.ℓs)), dev(collect(Float64, ks)),
        float(η0), B.dx, Int32(size(B.tab, 2)), size(src.index, 1), lens;
        ndrange=(nℓ, nk))
    KA.synchronize(backend)
    host(ΘT), host(ΘE), lens ? host(ΘL) : zeros(R, 0, 0)
end

function Cosmic._project_tensor_far(backend::KA.Backend, η, ST, SP, B::Cosmic.TensorBesselTable, ks, η0)
    dev = _to(backend)
    R = promote_type(eltype(ST), typeof(η0), eltype(ks))
    Δ = ntuple(_ -> KA.zeros(backend, R, length(B.ℓs), length(ks)), 3)
    project_tensor!(backend)(Δ..., dev(η), dev(Cosmic._trapezoid_weights(η)), dev(ST), dev(SP),
        dev(B.j), dev(B.jp), dev(B.jpp), dev(collect(Float64, B.ℓs)), dev(collect(promote_type(Float64, eltype(ks)), ks)),
        float(η0), B.dx, Int32(size(B.j, 2)); ndrange=(length(B.ℓs), length(ks)))
    KA.synchronize(backend)
    T, E, P = host.(Δ)
    Cosmic._tensor_T_prefactor.(B.ℓs) .* T, E, P
end

end
