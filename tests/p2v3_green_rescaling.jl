using Test
include("../src/jl/bhti_qfactor.jl")
@testset "physical Green normalization invariance" begin
    q=_qfactor_signed("eee",(2,2,0.25),(2,2,0.35),4;rmax=500.0)
    z=_qfactor_signed("eee",(2,2,0.25),(2,2,0.35),4;rmax=500.0,scales=(1.3+0.7im,-0.4+0.9im,2.0-0.3im))
    @test z.Qin ≈ q.Qin rtol=1e-8
    @test q.wronskian_error < 1e-7
    println("rescale relative defect=",abs(z.Qin-q.Qin)/abs(q.Qin),"; Wronskian defect=",q.wronskian_error)
end
