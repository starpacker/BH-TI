# BH-TI Phase 2 wrapper around upstream BlackHoleNonlinearities.jl (MIT licence).
# Upstream commit: 5831ae7 (vendored, unmodified, under external/BlackHoleNonlinearities.jl).
# The upstream source, Wronskian, regularization and strain map are used unchanged.
# Local integration extension: upstream _wavelength_panels and the 1/R tail removal assume
# omega_out > 0. _qfactor_signed uses |omega_out| for panel spacing and tail windows so
# that negative output frequencies (needed for the reality cross-check) are integrated
# with the same quadrature. For omega_out > 0 it is line-by-line the upstream algorithm
# (verified against qfactor_full in tests/p2v3_upstream_identity.jl).
# Other local additions: source-domain guards, recorded integral diagnostics,
# arbitrary homogeneous scales for invariance tests, and independent W checks.
const BHN_ROOT = get(ENV, "BHN_ROOT", joinpath(@__DIR__, "..", "..", "external", "BlackHoleNonlinearities.jl"))
include(joinpath(BHN_ROOT, "jl", "QFactor.jl"))

function _qfactor_signed(sector::String, mode1, mode2, l::Int;
                         rmin=5.0, rmax=2000.0, atol=1e-10, rtol=1e-10,
                         solver_lin="default", solver_scd="verne",
                         quad_rmin=nothing, quad_rtol=1e-10, oo=8,
                         symmetry_factor=false, cfree::NamedTuple=(;), scales=(1+0im,1+0im,1+0im))
    sector in SECTORS || throw(ArgumentError("unsupported source sector $sector"))
    l1,m1,w1=mode1; l2,m2,w2=mode2
    iseven(l1+l2+l+count(==('o'),sector)) ||
        throw(ArgumentError("generated source assumes parity-allowed angular labels; forbidden channel is an analytic zero, not a numerical solve"))
    (l1>=2 && l2>=2 && l>=2 && abs(m1)<=l1 && abs(m2)<=l2 &&
     abs(m1+m2)<=l && abs(l1-l2)<=l<=l1+l2) ||
        throw(ArgumentError("angular labels outside generated radiative source domain"))
    (w1!=0 && w2!=0 && w1+w2!=0) || throw(ArgumentError("zero-frequency limit requires separate analysis"))
    quad_rmin = something(quad_rmin, QUAD_RMIN_DEFAULT[sector])
    l1, m1, ω1 = mode1; l2, m2, ω2 = mode2
    sol1 = linear_sol(l1, ω1, _parity(sector[1]), rmin, rmax, solver_lin, atol, rtol)
    ain1, aout1 = extract_amps(sol1, ω1, rmax, _parity(sector[1]))
    sol2 = linear_sol(l2, ω2, _parity(sector[2]), rmin, rmax, solver_scd, atol, rtol)
    ain2, aout2 = extract_amps(sol2, ω2, rmax, _parity(sector[2]))
    ω_out = ω1 + ω2
    sol_hom = linear_sol(l, ω_out, _parity(sector[3]), rmin, rmax, solver_scd, atol, rtol)
    ain_hom, aout_hom = extract_amps(sol_hom, ω_out, rmax, _parity(sector[3]))
    # Independently verify W[horizon,outgoing] from the numerical solution
    # and local asymptotic outgoing basis at three extraction radii.
    werrs=Float64[]
    aout_series, _ = asymptotic_coeffs(l, ω_out, _parity(sector[3]))
    for rx in (0.6rmax, 0.8rmax, rmax)
        N=best_n(aout_series,rx,30)
        u,up=eval_series(aout_series,rx,N)
        f=1-2/rx; rs=rx+2log(rx/2-1)
        e=exp(im*ω_out*rs)*u
        de=exp(im*ω_out*rs)*(im*ω_out/f*u-up)
        h,dh=sol_hom(rx)
        push!(werrs,abs(f*(h*de-e*dh)/(2im*ω_out*ain_hom)-1))
    end
    c1,c2,ch=scales
    s1=sol1; s2=sol2; sh=sol_hom
    sol1=x->c1 .* s1(x); sol2=x->c2 .* s2(x); sol_hom=x->ch .* sh(x)
    ain1*=c1; aout1*=c1; ain2*=c2; aout2*=c2
    ain_hom*=ch; aout_hom*=ch
    S_fn = make_source(sector, sol1, sol2, l1, l2, l, m1, m2, ω1, ω2; cfree...)
    integrand(x) = sol_hom(x)[1] * S_fn(x) / (1 - 2/x)
    r0 = 2 + 10.0^(-quad_rmin)
    aw = abs(ω_out)
    edges = _wavelength_panels(r0, Float64(rmax), aw)
    npanel = length(edges) - 1
    cum = Vector{ComplexF64}(undef, npanel + 1); cum[1] = 0
    for i in 1:npanel
        v, _ = QuadGK.quadgk(integrand, edges[i], edges[i+1]; rtol=quad_rtol, order=oo,
                             maxevals=QUAD_PANEL_MAXEVALS)
        cum[i+1] = cum[i] + v
    end
    total_raw = cum[end]; total = total_raw
    W = π / aw; k_hi = npanel + 1; k_lo = searchsortedlast(edges, rmax / 2)
    if k_lo >= 2 && edges[k_lo] > edges[1] + W && edges[k_hi] - edges[k_lo] > W
        Ihi, Rhi = _window_average(edges, cum, k_hi, W)
        Ilo, Rlo = _window_average(edges, cum, k_lo, W)
        Rhi > Rlo && (total = Ihi + (Ihi - Ilo) * Rlo / (Rhi - Rlo))
    end
    sym = symmetry_factor && (l1, m1, ω1) == (l2, m2, ω2) ? 0.5 : 1.0
    A2 = sym * atoh_factor(l1, l2, l) * strain_phase(sector[3], :out) * (-im) /
         (2 * ω_out * ain_hom) * total
    Qin = A2 / (strain_phase(sector[1], :in) * ain1 * strain_phase(sector[2], :in) * ain2)
    return (Qin=Qin, A2=A2, ain1=ain1, aout1=aout1, ain2=ain2, aout2=aout2,
            ain_hom=ain_hom, aout_hom=aout_hom, total_raw=total_raw, total=total, npanel=npanel, wronskian_error=maximum(werrs))
end
