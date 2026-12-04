using Test
include("../src/jl/p4_incoming_particular.jl")
const IP=P4IncomingParticular
@testset "source-derived leading primitive at every RK/sample stage" begin
    N=4;tail=zeros(ComplexF64,N,1)
    source(t)=begin a=zeros(ComplexF64,N);b=copy(a);b[1]=0<t<1 ? 20t^3*(1-t) : 0;a,b end
    primitive(t)=t<=0 ? 0im : t>=1 ? 1+0im : complex(5t^4-4t^5)
    coarse=IP.ParticularSeries(source,2,N;vmin=0.,vmax=1.,step=1/8,tail_c0=tail,tail_c1=tail,leading_primitive=primitive)
    fine=IP.ParticularSeries(source,2,N;vmin=0.,vmax=1.,step=1/16,tail_c0=tail,tail_c1=tail,leading_primitive=primitive)
    old=IP.ParticularSeries(source,2,N;vmin=0.,vmax=1.,step=1/8,tail_c0=tail,tail_c1=tail)
    @test abs(old.memory-1)>1e-6 # Separately integrated quartic source has measurable drift.
    @test coarse.memory==fine.memory==1
    for t in (-1.,0.,.13,.37,1.,2.,100.)
        @test IP.sample(coarse,t)[N+1]≈primitive(t) atol=1e-15
    end
    expected=-1/6
    @test abs(fine.values[end,1]-expected)<1e-5
    @test abs(coarse.values[end,1]-expected)/abs(fine.values[end,1]-expected)>12
    @test coarse.log_coefficient==-2
    @test_throws ArgumentError IP.ParticularSeries(source,2,N;vmin=0.,vmax=1.,step=1/8,tail_c0=tail,tail_c1=tail,leading_primitive=t->1)
    @test_throws ArgumentError IP.ParticularSeries(source,2,N;vmin=0.,vmax=1.,step=1/8,tail_c0=tail,tail_c1=tail,leading_primitive=t->t<=0 ? 0 : NaN)
end
