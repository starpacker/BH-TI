using Test,SHA,LinearAlgebra
include("../src/jl/p4_incoming_initial_source.jl")
const IS=P4IncomingInitialSource
@testset "actual complete-source incoming initializer" begin
    D=IS.D
    p=D.P4PacketProfile.InputPacket(2,0.,1.;width=2.)
    left=D.InitialData(p;order=3,primitive_step=.005)
    path=joinpath(@__DIR__,"../data/raw/p4/incoming_initial_source_terms_order4_224.csv")
    digest="64b550fc3ab97dbd8ad904ca8fbd22013a6b17950b9c6149fcc953838ca5744a"
    terms=IS.load_terms(path,4;expected_sha256=digest)
    @test length(terms)==548
    @test_throws ArgumentError IS.load_terms(path,4;expected_sha256="0"^64)
    model=IS.SourceModel(left,left,terms,4;angular_factor=.24179553580618127)
    J=IS.jets(left,.7)
    h=1e-5
    derivative=(D.coefficients(left,.7+h)[1]-D.coefficients(left,.7-h)[1])/(2h)
    @test norm(J[:,2]-derivative)<1e-7
    tail0,tail1=IS.tail_sources(model)
    @test norm(tail0)+norm(tail1)==0 # Exact derivative-degree audit; primitive memory is separate.
    for delta in (0.,1.,20.,100.)
        c0,c1=model(12+delta)
        powers=[delta^k for k in 0:size(tail0,2)-1]
        @test norm(c0-tail0*powers)<1e-9*max(norm(c0),1e-6)
        @test norm(c1-tail1*powers)<1e-9*max(norm(c1),1e-6)
    end
    data=IS.particular(model;step=.01)
    @test norm(IS.IP.sample(data,100.)[5:end])>0
    @test terms.angles==(2,2,4)
    @test_throws ArgumentError IS.load_terms(path,5;expected_sha256=digest)
    # Independent 70-digit compact INPUT flux identity, not the source ODE itself.
    reference=.0007440476190197634996191259115837211120307050851689264
    @test abs(data.memory-reference)<1e-9*reference
    @test abs(data.log_coefficient+2reference)<2e-9*reference
    @test data.leading_roundoff_defect<1e-10
    @test IS.IP.field(data,-80.,0.,.005).phi==0
    @test isfinite(IS.IP.field(data,-80.,1e-100,.005).regular_W)
    @test_throws ArgumentError IS.SourceModel(left,left,terms,2;angular_factor=1.)
end
