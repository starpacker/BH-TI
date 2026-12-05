using Test
const ROOT=pwd()
function loadfunctions(path,names)
    for x in Meta.parseall(read(path,String)).args
        if x isa Expr && x.head==:function
            sig=x.args[1];sig isa Expr && sig.head==:where && (sig=sig.args[1]);name=sig.args[1]
            name in names && eval(x)
        elseif x isa Expr && x.head==:(=) && x.args[1] isa Expr && x.args[1].args[1] in names
            eval(x)
        end
    end
end
loadfunctions("src/jl/p4_packet_fd_run.jl",(:endpoint_options,:quad_order))
const SECTORS=("eee",)
const QUAD_RMIN_DEFAULT=Dict("eee"=>3)
const calls=[];const integrals=[]
_parity(x)="even"
function linear_sol(l,w,parity,rmin,rmax,solver,atol,rtol)
    start=2+10.0^(-rmin);push!(calls,(l=l,w=w,rmin=rmin,start=start,rmax=rmax,solver=solver,atol=atol,rtol=rtol))
    r->(r>=start || error("extrapolation");ComplexF64[1,0])
end
extract_amps(args...)=(1+0im,0.25+0.1im)
asymptotic_coeffs(args...)=(nothing,nothing)
best_n(args...)=1
eval_series(args...)=(1+0im,0+0im)
make_source(args...;kwargs...)=r->1+0.1im
_wavelength_panels(r0,rmax,w)=[r0,rmax]
atoh_factor(args...)=1.
strain_phase(args...)=1+0im
module QuadGK
function quadgk(f,a,b;rtol,order,maxevals)
    push!(Main.integrals,(a=a,b=b,order=order,rtol=rtol));(f(a)*(b-a),0.)
end
end
const QUAD_PANEL_MAXEVALS=100
loadfunctions("src/jl/bhti_qfactor.jl",(:_qfactor_signed,))
loadfunctions("src/jl/p4_production.jl",(:p4_scatter,:p4_cyclic))
@testset "real production dispatch with instrumented radial solver" begin
 for (name,h,s) in (("legacy",5,3),("source4",5,4),("source5",5,5),("linear6",6,3))
    p=Dict("horizon_exponent"=>string(h),"source_cutoff_exponent"=>string(s),"quad_order"=>"8")
    opts=endpoint_options(p,name!="legacy")
    empty!(calls);empty!(integrals)
    z=p4_cyclic([('E',2,2,.25),('E',2,2,.35),('E',4,-4,-.60)];rmax=10.,rtol=1e-10,atol=1e-10,quad_rtol=1e-10,oo=quad_order(p),opts...)
    @test length(calls)==9
    @test length(integrals)==3
    @test all(c->c.rmin==h && c.start==2+10.0^(-h),calls)
    @test all(c->c.rmax==10. && c.atol==1e-10 && c.rtol==1e-10,calls)
    @test all(q->q.a==2+10.0^(-s) && q.order==8 && q.rtol==1e-10,integrals)
    @test z.K==sum(z.C)
    @test all(c->c.R_at_negative_output==conj((.25+.1im)),z.channels)
    empty!(calls);empty!(integrals)
    child=p4_scatter(('E',2,2,.25),('E',2,2,.35),4,'E';rmax=10.,oo=8,opts...)
    @test length(calls)==3 && all(c->c.rmin==h,calls)
    @test only(integrals).a==2+10.0^(-s)
    @test child.B==im*.6*child.raw.Qin/(2sqrt(2)*.25*.35)
 end
end
