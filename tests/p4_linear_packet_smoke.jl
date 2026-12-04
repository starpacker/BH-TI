using Test
const target=joinpath(@__DIR__,"../src/jl/p4_linear_packet.jl")
@testset "packet history interpolation/causal guards only" begin
 @test isfile(target)
 if isfile(target)
  include(target);L=P4LinearPacket
  history=L.BoundaryHistory(2)
  for t in 0.:.2:2.
   L.record!(history,t,ComplexF64[t^3,2t^2,3t],ComplexF64[3t^2,4t,3])
  end
  for t in (.1,.333,1.57,2.)
   y,d=L.history_sample(history,t)
   @test y≈ComplexF64[t^3,2t^2,3t] atol=3e-14
   @test d≈ComplexF64[3t^2,4t,3] atol=3e-13
  end
  @test L.history_sample(history,-.1)[1]==zeros(ComplexF64,3)
  @test_throws ArgumentError L.history_sample(history,2.1)
  @test_throws ArgumentError L.record!(history,1.,zeros(3),zeros(3))
 end
end
