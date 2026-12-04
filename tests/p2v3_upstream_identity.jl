using Test
include("../src/jl/bhti_qfactor.jl")
@testset "published complex benchmark and signed integration" begin
    modes=((2,2,0.25),(2,2,0.35))
    ref=qfactor_full("eee",modes...,4;rmax=1000.0,symmetry_factor=false)
    got=_qfactor_signed("eee",modes...,4;rmax=1000.0)
    @test got.Qin ≈ ref.Qin rtol=1e-11
    neg=_qfactor_signed("eee",(2,-2,-0.25),(2,-2,-0.35),4;rmax=1000.0)
    @test neg.Qin ≈ conj(got.Qin) rtol=1e-7
    println("Qin=",got.Qin,"; reality relative defect=",abs(neg.Qin-conj(got.Qin))/abs(got.Qin))
end
