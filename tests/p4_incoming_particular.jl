using Test
include("../src/jl/p4_incoming_particular.jl")
const IP=P4IncomingParticular
@testset "causal incoming particular hierarchy with physical soft tail" begin
    # Independent polynomial source: P_1(t)=3t^2-2t^3 on[0,1], P_1=1 later.
    # This is manufacture only, not a GR packet or assumed physical corner.
    source(t)=begin c0=zeros(ComplexF64,4);c1=zeros(ComplexF64,4);c1[1]=0<t<1 ? 6t*(1-t) : 0;c0,c1 end
    tail=zeros(ComplexF64,4,1)
    data=IP.ParticularSeries(source,2,4;vmin=0.,vmax=1.,step=1/128,tail_c0=tail,tail_c1=tail)
    @test IP.sample(data,-1.)==zeros(ComplexF64,8)
    for v in (.25,.5,1.,2.,20.)
        y=IP.sample(data,v)
        q1=v<=1 ? -v^3/2+v^4/4 : -v/2+1/4
        q2=v<=1 ? v^4/8-v^5/20 : v^2/4-v/4+3/40
        @test abs(y[1]-q1)<2e-8*max(1,abs(q1))
        @test abs(y[2]-q2)<2e-8*max(1,abs(q2))
    end
    @test abs(data.memory-1)<1e-12
    @test abs(data.log_coefficient+2)<1e-12
    @test maximum(abs.(IP.sample(data,20.)[1:4]))>1
    u=-10.;qR=.005
    limit=IP.field(data,u,0.,qR)
    @test limit.phi==0
    @test limit.regular_W != 0
    @test limit.log_coefficient==data.log_coefficient
    for q in (1e-5,1e-8,1e-40,1e-200)
        z=IP.field(data,u,q,qR)
        @test isfinite(z.phi) && isfinite(z.regular_W)
        if q<=1e-8
            @test abs(z.regular_W-limit.regular_W)<.002
        end
    end
    # At a finite q, reconstruct the physical W independently by differentiating Phi.
    q=.001;h=1e-7
    dphi=(IP.field(data,u,q+h,qR).phi-IP.field(data,u,q-h,qR).phi)/(2h)
    value=IP.field(data,u,q,qR)
    @test abs(dphi-(value.regular_W+data.log_coefficient*log(q/qR)))<2e-5
    @test_throws ArgumentError IP.ParticularSeries(source,4,3;vmin=0.,vmax=1.,step=.01,tail_c0=tail,tail_c1=tail)
    @test_throws ArgumentError IP.field(data,u,-.001,qR)
    # Nonzero polynomial forcing tails MUST evolve after compact input ends.
    c0=copy(tail);c0[2,1]=.25
    forced(t)=begin a=zeros(ComplexF64,4);b=zeros(ComplexF64,4);a[2]=.25*t;a,b end
    bad=IP.ParticularSeries(forced,2,4;vmin=0.,vmax=1.,step=1/128,tail_c0=c0,tail_c1=tail)
    @test IP.field(bad,-1e6,.001,.005).regular_W==0
    @test IP.sample(bad,3.)[2] ≈ -.25/(4)*(.5+2) atol=1e-10
end
