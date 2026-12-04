using Test
const target=joinpath(@__DIR__,"../src/jl/p4_time_boundary.jl")
@testset "causal time-domain boundary series, not GR evolution" begin
 @test isfile(target)
 if isfile(target)
  include(target);B=P4TimeBoundary
  for ell in (2,4)
   @test B.potential_coefficients(ell,4)[1]≈ell*(ell+1)
   @test B.potential_coefficients(ell,4)[2]≈(ell==2 ? -12 : -22/3)
   incoming(v)=(max(v,0.)^4,4max(v,0.)^3)
   errors=[]
   L=ell*(ell+1);U3=ell==2 ? -12 : -22/3
   for h in (.04,.02,.01)
    table=B.InputSeries(incoming,ell,2;vmin=0.,vmax=3.,step=h)
    vals,dots=B.sample(table,2.333)
    v=2.333
    F1=-L*v^5/10
    F2=(.5-L/4)*(-L*v^6/60)-U3*v^5/20
    push!(errors,maximum(abs.(vals.-[v^4,F1,F2])))
    @test maximum(abs.(B.sample(table,-1.)[1]))==0
    @test_throws ArgumentError B.sample(table,3.1)
    @test dots[1]≈4v^3 atol=1e-9
    @test vals[2]≈F1 atol=1e-5
   end
   @test errors[end]<1e-6
   @test errors[1]/errors[2]>8
   @test errors[2]/errors[3]>8
  end
  # Characteristic maps checked against direct differentiation of a finite
  # incoming/outgoing series at an arbitrary physical exterior radius.
  r=20.;f=1-2/r;c=(r-2)/(r+2);F=ComplexF64[.2,.3im,-.1];Fp=ComplexF64[.4im,-.2,.1]
  G=ComplexF64[.7,-.1im,.2];Gp=ComplexF64[-.3im,.2,-.4]
  pi=sum((Fp+Gp)./r.^(0:2))
  D=sum((Fp-Gp/c)./r.^(0:2))-sum((0:2).*(F+G)./r.^(1:3))
  X,Y=B.characteristics(r,F,Fp,G,Gp)
  @test X≈pi+c*D atol=1e-15
  @test Y≈pi-D atol=1e-15
 end
end
