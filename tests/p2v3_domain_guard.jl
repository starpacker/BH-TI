using Test
include("../src/jl/bhti_qfactor.jl")
@testset "generated source sector domain" begin
 @test_throws ArgumentError _qfactor_signed("ooo",(2,2,.25),(2,2,.35),4;rmax=100.0)
 @test_throws ArgumentError _qfactor_signed("eee",(2,2,.25),(2,-2,.35),3;rmax=100.0)
end
