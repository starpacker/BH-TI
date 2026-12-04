using Test
const target=joinpath(@__DIR__,"../src/jl/p4_causal_ring.jl")
@testset "accepted causal ghost history with explicit past support" begin
 @test isfile(target)
 if isfile(target)
  include(target);H=P4CausalRing
  h=H.History(3,12,0.;zero_past=true)
  for t in 0.:.1:4.;H.record!(h,t,ComplexF64[t^3,2t^2,3t]);end
  out=zeros(ComplexF64,3)
  for t in (3.11,3.333,3.91,4.)
   H.sample!(out,h,t)
   @test out≈ComplexF64[t^3,2t^2,3t] atol=3e-13
  end
  @test H.sample!(out,h,-.1)==zeros(ComplexF64,3)
  @test_throws ArgumentError H.sample!(out,h,1.)
  @test_throws ArgumentError H.sample!(out,h,4.1)
  @test_throws ArgumentError H.record!(h,3.,zeros(3))
  no_past=H.History(1,8,0.)
  H.record!(no_past,0.,[0im])
  @test_throws ArgumentError H.sample!(zeros(ComplexF64,1),no_past,-1.)
  @test h.count==12
 end
end
