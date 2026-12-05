using Test
include("/liuyutian/BH_TI/repo/src/jl/p4_coupled_time_evolution.jl")
const C=P4CoupledTimeEvolution
@testset "parallel full-source operator matches serial, not a GR packet" begin
    @test Threads.nthreads()>=2
    inner=1.5;R=4.;dr=.125;Ne=64;dt=.025;r=collect(inner:dr:R);q=C.CE.ExteriorGrid(1/R,Ne,2).q
    rows=readlines("data/raw/p4/complete_time_source_index.csv")[2:end]
    function table(domain,angle)
        row=only(filter(a->a[1]==domain && Tuple(parse.(Int,a[2:4]))==angle,split.(rows,',')))
        C.CS.SourceTable(C.CS.load_inventory(row[5];expected_sha256=row[6]),domain=="KS" ? r : q;angular_factor=.3371677656723677)
    end
    tk=[table("KS",a) for a in ((2,4,2),(2,4,2),(2,2,4))];te=[table("EXTERIOR",a) for a in ((2,4,2),(2,4,2),(2,2,4))]
    # Nonzero operator data deliberately exercise all jets and causal histories.
    # They are not registered retarded incoming packet initial conditions.
    function initial(t,r,f)
        f>21 && return (0im,0im,0im)
        p=fld(f-1,7)+1;k=mod(f-1,7);w=.2+.07p
        if !(2.25<r<3.75);return (0im,0im,0im);end
        x=(r-3)/.75;F=exp(-1/(1-x*x));D=F*(-2x/.75)/(1-x*x)^2;amplitude=(-im*w)^k
        phi=amplitude*F;pi=-im*w*phi;c=(r-2)/(r+2)
        (phi,pi+c*amplitude*D,pi-amplitude*D)
    end
    function exterior_initial(u,q,f)
        f>21 && return 0im
        x=(q-.12)/.06;abs(x)>=1 && return 0im
        p=fld(f-1,7)+1;k=mod(f-1,7);w=.2+.07p
        .01*(-im*w)^k*exp(-1/(1-x*x))
    end
    outputs=[]
    for enabled in (false,true)
        push!(outputs,C.evolve(initial,exterior_initial,(u,r,f)->(0im,0im,0im),[2,2,4];inner,outer=R,dr,exterior_intervals=Ne,dt,tspan=(0.,.5),tables_K=tk,tables_E=te,parallel=enabled))
    end
    a,b=outputs
    @test maximum(abs,a.state.memory_K)>1e-8
    @test maximum(abs,@view a.state.wave[:,:,22:24])>1e-8
    @test maximum(abs,a.state.memory_E)>0
    @test any(any(!iszero,x) for x in a.child_news)
    for (x,y) in zip(C.arrays(a.state),C.arrays(b.state));@test x==y;end
    @test a.child_news==b.child_news
    @test a.parent_news==b.parent_news
    @test a.child_Phi==b.child_Phi
    @test a.parent_PiChi0==b.parent_PiChi0
    @test a.Phi==b.Phi
    @test a.diagnostics.source_join==b.diagnostics.source_join
    @test a.diagnostics.timejet_K==b.diagnostics.timejet_K
    @test a.diagnostics.timejet_E==b.diagnostics.timejet_E
    @test a.diagnostics.auxiliary==b.diagnostics.auxiliary
    # Review-only literal bit-pattern checks and remaining diagnostics.
    for (x,y) in zip(C.arrays(a.state),C.arrays(b.state))
        @test reinterpret(UInt64,vec(x))==reinterpret(UInt64,vec(y))
    end
    @test reinterpret(UInt64,vec(a.Phi))==reinterpret(UInt64,vec(b.Phi))
    @test a.times==b.times
    @test a.r==b.r && a.q==b.q
    for key in propertynames(a.diagnostics)
        left=getproperty(a.diagnostics,key);right=getproperty(b.diagnostics,key)
        @test left isa Ref ? isequal(left[],right[]) : isequal(left,right)
    end
    for key in (:child_news,:parent_news,:child_Phi,:parent_PiChi0)
        left=collect(Iterators.flatten(getproperty(a,key)));right=collect(Iterators.flatten(getproperty(b,key)))
        @test reinterpret(UInt64,left)==reinterpret(UInt64,right)
    end
    println("review_literal_bits_and_all_diagnostics_pass; threads=",Threads.nthreads())

end
