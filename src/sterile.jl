const _sterile_leptons = (_ME_MEV, 105.6583755, 1776.86)
const _sterile_quarks = (2.2, 4.7, 93., 1270.)   # u, d, s, c in MeV
const _sterile_pion = 139.57039

# Project out baryon number first, then solve electric neutrality at fixed flavour charges.
function _sterile_bath(T, i, qcd)
    function chi(m, spin=2, sign=1)
        x = m / T
        quadgk(0., 1., 5., 20., 60.; rtol=1e-8) do p
            z = exp(-hypot(x, p))
            spin / π^2 * p^2 * z / (1 + sign*z)^2
        end[1]
    end
    gs(m, g, sign=1) = last(_free_gas_dof(T, m, g, sign))
    leptons = gs.(_sterile_leptons, 4)
    pions = gs(_sterile_pion, 2, -1) + gs(134.9768, 1, -1)
    partons = 16 + sum(gs.(_sterile_quarks, 12))
    residual = g_star_s(T) - 2 - 3*7/4 - sum(leptons)
    w = clamp((residual - pions) / (partons - pions), 0., 1.)
    nc = qcd == :free ? 3. : qcd == :none ? 0. : 3w
    pion = qcd == :entropy ? 1-w : 0.
    u, d, s, c = chi.(_sterile_quarks)
    strong = nc*(u+c)*(d+s)/(u+d+s+c) + pion*chi(_sterile_pion, 1, -1)
    r = map(x -> x/(x+1/6), chi.(_sterile_leptons))
    electric = r[i] / (strong + sum(r)/6)
    xi = 6*(1-r[i]) + r[i]*electric
    odd = 2 - strong*electric/2
    thermal = 2sqrt(2)*_GF * (2π^2/45 * leptons[i]/_MW^2 + 7π^2/90 / _MZ^2)
    (; nc, pion, xi, odd, thermal)
end

# Integrate ν + a → b + c in the rest frame of b + c. Crossing the heavy leg
# also gives ν + b + c → a, which matters for very soft incident neutrinos.
function _sterile_cut(y, a, b, c, channel, rule, L=0., R=0.; classical=false)
    z, w = rule
    total = 0.
    for fusion in (false, true)
        fusion && (channel != :S && channel != :U || a <= b+c) && continue
        for j in eachindex(z)
            x = 3*(1+z[j])
            E = a + x^2
            p = sqrt((E-a)*(E+a))
            h = fusion ? E-y : E+y
            h > b+c || continue
            center = a^2 + (fusion ? -2y : 2y)*E
            lo, hi = max((b+c)^2, center-2y*p), center+2y*p
            hi > lo || continue
            for k in eachindex(z)
                s = lo + (hi-lo)*(1+z[k])/2
                beta = sqrt((s-(b+c)^2)*(s-(b-c)^2))/s
                K = abs(s-a^2)/2
                P = sqrt(max(0., h^2-s))
                # The azimuthal average needs only the first two moments of k·C.
                mu = clamp((y*s/K-h)/P, -1., 1.)
                v = 0.
                for n in eachindex(z)
                    t = z[n]
                    B = (h*(1+(b^2-c^2)/s) + P*beta*t)/2
                    C = h-B
                    u = K*(1+(c^2-b^2)/s + beta*mu*t)/2
                    var = (K*beta)^2*(1-mu^2)*(1-t^2)/8
                    # S = (ν·a)(b·c) and U = (ν·c)(a·b)
                    S = K*(s-b^2-c^2)/2
                    U = fusion ? u*(K-u+(s+b^2-c^2)/2)-var :
                                 u*(u+(a^2+b^2-c^2)/2)+var
                    M = if channel == :self
                        S + 2U
                    elseif channel == :scatter
                        (L^2+R^2)*(S+U) - 2L*R*a^2*(K-u)
                    elseif channel == :pair
                        (L^2+R^2)*U + L*R*b^2*K
                    elseif channel == :pion
                        (8K*u - (4a^2-b^2)*(K-u))/32
                    elseif channel == :dipion
                        ((s-4b^2)*K - 2*((K-2u)^2+4var))/32
                    else
                        channel == :S ? S : U
                    end
                    # Detailed balance adds the inverse cut without subtracting close numbers.
                    loss = if classical
                        exp(-E)
                    elseif fusion
                        _fermi(B)*_fermi(C)*(1-_fermi(E))
                    elseif channel == :pion
                        (1-_fermi(B))/(expm1(E)*(-expm1(-C)))
                    elseif channel == :dipion
                        _fermi(E)/(expm1(-B)*expm1(-C))
                    else
                        _fermi(E)*(1-_fermi(B))*(1-_fermi(C))
                    end
                    v += w[n]*M*loss
                end
                total += 6x*w[j]*(hi-lo)/2*w[k]*beta*v/2
            end
        end
    end
    total * (classical ? 1. : 1+exp(-y)) / (2π^3*y^2)
end

# Each charged-current doublet gives three crossings. The matching charged
# lepton already interferes with the neutral current in the elastic amplitude.
function _sterile_width(T, y, i, bath, rule)
    leptons = _sterile_leptons ./ T
    l = leptons[i]
    cut(a,b,c,k) = _sterile_cut(y,a,b,c,k,rule)
    neutral(m,L,R) = _sterile_cut(y,m,0.,m,:scatter,rule,L,R) +
                     _sterile_cut(y,0.,m,m,:pair,rule,L,R)
    charged(u,d) = cut(d,l,u,:S) + cut(u,l,d,:U) + cut(l,u,d,:U)
    rate = cut(0.,0.,0.,:self)
    for j in 1:3
        rate += neutral(leptons[j], j == i ? 0.727 : -0.273, 0.233)
        j == i || (rate += charged(0.,leptons[j]))
    end
    sw, cab = 0.231, 0.225^2
    if bath.nc > 0
        u, d, s, c = _sterile_quarks ./ T
        up(m) = neutral(m, 0.5-2sw/3, -2sw/3)
        down(m) = neutral(m, -0.5+sw/3, sw/3)
        rate += bath.nc * (up(u)+up(c)+down(d)+down(s) +
            (1-cab)*(charged(u,d)+charged(c,s)) + cab*(charged(u,s)+charged(c,d)))
    end
    if bath.pion > 0
        p = _sterile_pion/T
        pair(m) = 2cut(p,m,p,:pion) + cut(m,p,p,:dipion)
        # For single pion absorption the remaining thermal integral is elementary.
        gap = abs(p^2-l^2)
        a = gap/(4y) + y*min(p,l)^2/gap
        el, ep = l < p ? (a,a+y) : (a+y,a)
        single = (130.2/T)^2*l^2*gap/(8π*y^2) * (log1p(exp(-el))-log1p(-exp(-ep)))
        rate += bath.pion * ((1-2sw)^2*pair(0.) + (1-cab)*(2pair(l)+single))
    end
    rate
end

# Average D/(D²+δ²) over a rectangle with affine detuning. Far from
# resonance the divided difference loses digits, so expand about the centre.
function _sterile_area(x, u, v, D)
    r = x^2 + D^2
    if u^2+v^2 < 0.001r
        return D/r * (1 + (u^2+v^2)*(3x^2-D^2)/(3r^2))
    end
    if min(abs(u),abs(v)) < 1e-6D
        h = max(abs(u),abs(v))
        return atan(2D*h, r-h^2)/(2h)
    end
    F(t) = t*atan(t/D) - D/2*log1p((t/D)^2)
    (F(x+u+v)-F(x+u-v)-F(x-u+v)+F(x-u-v))/(4u*v)
end

# The minimum of a/q + b*q can lie inside a bin. Split there so that
# two resonances in that bin each contribute their own positive area.
function _sterile_bin(a, b, L, drift, D, h)
    if abs(b-a) < tanh(h)*(b+a)
        edge = log(b/a)/2
        low = 2sqrt(a*b)-L
        left = a*exp(h)+b*exp(-h)-L
        right = a*exp(-h)+b*exp(h)-L
        part(x) = _sterile_area((x+low)/2,(x-low)/2,drift,D)
        return ((h-edge)*part(left)+(h+edge)*part(right))/(2h)
    end
    _sterile_area((a+b)*cosh(h)-L,(b-a)*sinh(h),drift,D)
end

# Expensive rates are independent of sterile parameters. Keep the table local
# so that solves with different plasmas can run concurrently.
function _sterile_rates(i, qcd, lnT, lnq, order)
    rule = _gauss_rule(order)
    bath = [_sterile_bath(exp(t),i,qcd) for t in lnT]
    rate = Matrix{Float64}(undef,length(lnq),length(lnT))
    Threads.@threads for j in eachindex(lnT)
        T = exp(lnT[j])
        ratio = Constants.T_ν_over_T_γ * cbrt(g_star_s(T)/_g_s_today)
        for k in eachindex(lnq)
            y = exp(lnq[k])*ratio
            rate[k,j] = log(_sterile_width(T,y,i,bath[j],rule))
        end
    end
    spline(key) = cubic_spline_interpolation(lnT,getproperty.(bath,key))
    (; width=cubic_spline_interpolation((lnq,lnT),rate),
       xi=spline(:xi), odd=spline(:odd), thermal=spline(:thermal))
end

"""
    sterile_neutrinos(c; m, sin2_2θ, flavor=:e, asymmetry=0., qcd=:entropy,
                      T_hi=1e4, T_lo=10., nq=512, nt=4000, ...)

Produce an initially empty sterile pair by weak mixing with :e, :μ or :τ.
Mass is in keV, temperatures in MeV. Input and remaining asymmetry count
net active flavour (including charged leptons) per entropy. The occupations
`f` and `fbar` are per helicity on `q = ap/Tν₀`. Use `Ωh2` for the physical
density and `cosmology(; result.cosmology_args...)` for a warm component.
Use :free or :none for the extreme strong-sector prescriptions. Assumes a
small charge and negligible sterile backreaction on the expansion.
"""
function sterile_neutrinos(c::Cosmology; m, sin2_2θ, flavor=:e, asymmetry=0., qcd=:entropy,
        T_hi=1e4, T_lo=10., nq=512, nt=4000, qmin=3e-4, qmax=30., nr=80, order=12)
    i = findfirst(==(flavor), (:e,:μ,:τ))
    isnothing(i) && throw(ArgumentError("flavor must be :e, :μ or :τ"))
    qcd in (:entropy,:free,:none) || throw(ArgumentError("qcd must be :entropy, :free or :none"))
    _check_range("m",m,0,1000; open=true,hint="mass in keV, far below the temperature at which they are made")
    _check_range("sin2_2θ",sin2_2θ,0,0.05; hint="the rates are those of weak mixing")
    _check_range("asymmetry",asymmetry,-Inf,Inf)
    _check_range("T_hi",T_hi,0,Inf; open=true)
    _check_range("T_lo",T_lo,3,T_hi; open=true,hint="in MeV; below it the ordinary neutrinos decouple")
    _check_range("qmax",qmax,0,Inf; open=true)
    _check_range("qmin",qmin,0,qmax; open=true)
    for (name,n) in (("nq",nq),("nt",nt),("nr",nr),("order",order))
        n isa Integer && n >= 4 || throw(ArgumentError("$name must be an integer ≥ 4"))
    end
    m, mix, Y0 = promote(float(m),float(sin2_2θ),float(asymmetry))
    h, Tcmb = c.h, c.Tcmb
    dl = log(qmax/qmin)/nq
    grid = range(log(qmin)+dl/2,step=dl,length=nq)
    q = exp.(grid)
    r = Constants.T_ν_over_T_γ
    weights = (45r^3*dl/(4π^4*_g_s_today)) .* q.^3
    F = zeros(typeof(Y0),nq,2)
    Y = Y0
    result(F,Y,args) = (; q, f=F[:,1], fbar=F[:,2], weights, Ωh2=args.Ω_wdm*h^2,
                      asymmetry=Y, cosmology_args=args)
    iszero(mix) && return result(F,Y,(; h,Tcmb,Ω_wdm=zero(mix)))
    temperatures = range(log(T_lo),log(T_hi),length=nr)
    momenta = range(first(grid),last(grid),length=nr)
    rates = _sterile_rates(i,qcd,temperatures,momenta,order)
    H0 = oftype(c.h,_H0_Mpc(c))*Constants.c_SI*_HBAR_MEV_S/Constants.Mpc_SI
    function point(t)
        T = exp(t)
        p = r*_T_γ0_MeV(c)/_a_of_T(c,T)
        density = 2π^2/45*g_star_s(T)
        A = (m*1e-3)^2/(2p)
        B = rates.thermal(t)*T^4*p
        L = sqrt(2)*_GF*T^3*rates.odd(t)*density
        (; T,p,A,B,L,xi=rates.xi(t)*density)
    end
    times = range(last(temperatures),first(temperatures),length=nt+1)
    prev = point(first(times))
    next = similar(F)
    D = similar(q)
    cosine = sqrt(1-mix)
    for n in 1:nt
        t = (times[n]+times[n+1])/2
        mid, lastpt = point(t), point(times[n+1])
        H = H0*sqrt(_Ω_radiation_at(c,mid.T))/_a_of_T(c,mid.T)^2
        dt = log(prev.p/lastpt.p)/H
        for j in eachindex(q)
            D[j] = _GF^2*mid.T^5/2 * exp(rates.width(grid[j],t))
        end
        # Both signs and all momenta see the same endpoint charge. This fills `next` and returns the charge left at the end.
        function left(trial)
            change = zero(Y)
            for k in 1:2
                amount = zero(Y)
                sign = 3-2k
                L = sign*(prev.L*Y+lastpt.L*trial)/2
                sweep = sign*(lastpt.L*trial-prev.L*Y)
                xi = sign*mid.xi*(trial+Y)/2
                @inbounds for j in eachindex(q)
                    p = q[j]
                    delta = mid.A/p
                    drift = ((lastpt.A-prev.A)*cosine/p+(lastpt.B-prev.B)*p-sweep)/2
                    a = (prev.A+lastpt.A)*cosine/(2p)
                    b = (prev.B+lastpt.B)*p/2
                    area = _sterile_bin(a,b,L,drift,D[j],dl/2)
                    tau = dt*delta^2*mix/2*area
                    df = (_fermi(p*mid.p/mid.T-xi)-F[j,k])*(-expm1(-tau))
                    next[j,k] = F[j,k]+df
                    amount += weights[j]*df
                end
                change += sign*amount
            end
            Y-change
        end
        tolerance = 1e-10*max(abs(Y0),1e-13)
        trial = Y
        rem = left(trial)
        for _ in 1:19
            abs(rem-trial) <= tolerance && break
            trial = rem
            rem = left(trial)
        end
        if abs(rem-trial) > tolerance
            # A resonance that answers strongly to the charge: bracket the solution instead. One step of Newton gives the derivatives.
            gap(t) = _value(left(t)-t)
            trial = oftype(Y,find_zero(gap,(-2abs(_value(Y)),2abs(_value(Y))),A42()))
            step = 1e-6*abs(_value(Y))
            slope = (gap(_value(trial)+step)-gap(_value(trial)-step))/2step
            trial -= (left(trial)-trial)/slope
            rem = left(trial)
        end
        Y = rem
        prev = lastpt
        F,next = next,F
    end

    # Continue the log spectrum with a falling exponential for the hierarchy.
    values = (F[:,1]+F[:,2])/2
    all(>(0),values) || throw(ArgumentError("decrease qmax: the spectrum has vanished before it"))
    spline = cubic_spline_interpolation(grid,log.(values))
    tail = Interpolations.gradient(spline,last(grid))[1]
    tail < 0 || throw(ArgumentError("increase qmax to reach the falling tail"))
    f0(p) = p <= q[1] ? values[1] : p >= q[end] ?
        values[end]*exp(tail*(p/q[end]-1)) : exp(spline(log(p)))
    slope(p) = p <= q[1] ? zero(tail) : p >= q[end] ?
        tail*p/q[end] : Interpolations.gradient(spline,log(p))[1]
    dist = TabulatedNu(f0,slope)
    ref = massive_neutrino(1000m,Tcmb,h;dist,N_eff_share=1.)
    result(F,Y,(; h,Tcmb,Ω_wdm=Ω0(ref),m_wdm=m,T_wdm=1.,wdm_dist=dist))
end
