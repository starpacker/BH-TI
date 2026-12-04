using Test
const target=joinpath(@__DIR__,"../src/jl/p4_complex_fields.jl")
@test isfile(target)
include(target)
using .P4ComplexFields
setprecision(BigFloat,384)
q=P4ComplexFields.frozen_center()
@testset "canonical complex Jost fields; numerical checks against certified pole" begin
  cache=Dict()
  h=P4ComplexFields.homogeneous(q,4;R=big(3),T=big(100),order=70,asymN=70,horN=260,cache=cache)
  @test abs(h.D)<big"1e-34"
  @test abs(h.basis_W-2im*q)<big"1e-34"
  delta=big"1e-7"
  hp=P4ComplexFields.homogeneous(q+delta,4;R=big(3),T=big(100),order=70,asymN=70,horN=260)
  hm=P4ComplexFields.homogeneous(q-delta,4;R=big(3),T=big(100),order=70,asymN=70,horN=260)
  dp=(hp.D-hm.D)/(2delta)
  @test abs(real(dp)+big"3.82391632")<big"2e-8"
  @test abs(imag(dp)-big"11.22431731")<big"2e-8"
  realmode=P4ComplexFields.homogeneous(Complex{BigFloat}(big".25"),2;R=big(3),T=big(160),order=70,asymN=70,horN=260)
  @test abs(abs2(realmode.Ain)-abs2(realmode.Aout)-1)<big"1e-20"
  println("q=",q," D=",h.D," basisWerror=",abs(h.basis_W-2im*q)," Dprime=",dp)
end
