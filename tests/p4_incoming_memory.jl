using Test,LinearAlgebra
include("../src/jl/p4_incoming_memory.jl")
const IM=P4IncomingMemory
const IS=IM.IS
@testset "complete source flux/local causal primitive, actual tiny moment" begin
    lines=readlines(joinpath(@__DIR__,"../data/raw/p4/incoming_particular_probe_inputs.csv"));names=split(lines[1],',')
    p=only(filter(x->x["case"]=="packet_T2_generic" && x["reference_slot"]=="3",[Dict(zip(names,split(row,','))) for row in lines[2:end]]))
    packet(s)=IS.D.P4PacketProfile.InputPacket(parse(Int,p[s*"_ell"]),parse(Float64,p[s*"_omega"]),parse(Float64,p[s*"_A"]);width=64.)
    left=IS.D.InitialData(packet("left");order=3,primitive_step=.05);right=IS.D.InitialData(packet("right");order=3,primitive_step=.05)
    terms=IS.load_terms(joinpath(@__DIR__,"..",p["inventory"]),4;expected_sha256=p["inventory_sha256"])
    model=IS.SourceModel(left,right,terms,4;angular_factor=parse(Float64,p["angular_factor"]))
    path=joinpath(@__DIR__,"../data/raw/p4/incoming_primitive_terms_224.csv")
    inventory=IM.load_primitive(path;expected_sha256="c1364c4595a712f41523182e2ae9ec7bf983f836b345be7e38e7d7f6f580101c")
    @test length(inventory.terms)==10
    @test_throws ArgumentError IM.load_primitive(path;expected_sha256="0"^64)
    result=IM.initialize(model,inventory;step=.1,bits=192)
    data=result.data;primitive=result.primitive
    expected=parse(BigFloat,p["source_memory_reference"])
    @test abs(Complex{BigFloat}(data.memory)-expected)<big"1e-27"
    @test 1e-19<abs(data.memory)<1e-17
    @test data.memory==primitive(384.)
    @test data.log_coefficient==-2data.memory
    for v in (-350.,-100.,0.,100.,350.)
        direct=model(v)[2][1];derived=IM.derivative(primitive,v)
        @test abs(direct-derived)<2e-12*max(abs(direct),1e-18)
        @test IS.IP.sample(data,v)[5]==primitive(v)
    end
    t=13.12345;h=1e-5
    derivative=(primitive(t+h)-primitive(t-h))/(2h)
    @test abs(derivative-model(t)[2][1])<2e-6*max(abs(model(t)[2][1]),1e-15)
    @test primitive(-400.)==0
    @test primitive(500.)==primitive(384.)
    @test norm(data.values[:,6:end])>0 # Other complete-source output primitives retained.
    @test isfinite(IS.IP.field(data,-822.,0.,.005).regular_W)
    @test isfinite(IS.IP.field(data,-822.,1e-100,.005).regular_W)
    other=IM.load_primitive(joinpath(@__DIR__,"../data/raw/p4/incoming_primitive_terms_242.csv");expected_sha256="7dfa1454341d13d6af7cfb481a173d66321751a6d6bbeebf2180d750dda60289")
    @test_throws ArgumentError IM.LeadingPrimitive(model,other;flux_step=.05,bits=192)
end
