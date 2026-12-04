using Test
const target=joinpath(@__DIR__,"../src/jl/p4_laurent.jl")
@test isfile(target)
include(target)
using .P4Laurent
setprecision(BigFloat,384);P4Laurent.CAP[]=40
w=P4Laurent.Jet(Dict(1=>Complex{BigFloat}(1)))
@testset "finite Laurent algebra and tracked precision" begin
  q=1/(1-2w)
  @test q.precision==40
  @test all(q.terms[k]==BigFloat(2)^k for k in 0:39)
  shifted=w^(-3)*q
  @test P4Laurent.valuation(shifted)==-3
  @test shifted.precision==37
  p=(1+3w+5w^2)*(1-w)/(1-2w)
  r=big"0.00001"
  @test abs(P4Laurent.evaluate(p,r)-(1+3r+5r^2)*(1-r)/(1-2r))<big"1e-110"
end
