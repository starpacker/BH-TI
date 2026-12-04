using Test
include(joinpath(@__DIR__,"../src/jl/p4_ks_evolution.jl"))
const K=P4KSEvolution
@testset "shared KS grid operator vs independent second-order equation" begin
 @test isdefined(K,:grid_rhs!)
 if isdefined(K,:grid_rhs!)
  r=collect(1.5:.125:4.);dr=.125;N=length(r)
  y=zeros(ComplexF64,N,3);y[:,2].=r.^5;y[:,3].=r.^5
  px=ComplexF64.((r[1].+(-3:N+2).*dr).^5);py=copy(px);out=similar(y)
  K.grid_rhs!(out,y,r,dr,2,px,py)
  for j in 1:N
   beta=2/r[j];c=(r[j]-2)/(r[j]+2);pi=r[j]^5;pir=5r[j]^4
   tt=(2beta*pir-2pi/r[j]^2)/(1+beta)
   @test out[j,1]≈pi atol=1e-9
   @test out[j,2]≈tt+c*pir atol=1e-8
   @test out[j,3]≈tt-pir atol=1e-8
  end
 end
end
