using Test
include(joinpath(@__DIR__,"../src/jl/p4_characteristic_exterior.jl"))
const C=P4CharacteristicExterior
@testset "exact static memory logarithm, never reset to zero" begin
 @test isdefined(C,:counter_profile)
 if isdefined(C,:counter_profile)
  qR=.25;A=.3+.2im
  @test C.counter_profile(0.,qR,A)≈A*qR
  @test C.counter_profile(qR,qR,A)==0
  @test C.physical_q2W(0.,qR,2+im,A)==0
  ell=4;omega=.43
  function exact(u,q)
   regular=exp(-im*omega*u+2q)
   (regular+C.counter_profile(q,qR,A),2regular,4regular)
  end
  function source(u,q)
   phi,Z,Zq=exact(u,q)
   qlog=q==0 ? 0im : A*q*log(q/qR)
   -2im*omega*Z+(1-2q)*(q^2*Zq+A*q)+(2q-6q^2)*Z+(2-6q)*qlog-C.scaled_potential(q,ell)*phi
  end
  grid=C.ExteriorGrid(qR,160,ell)
  out=C.evolve_manufactured(grid,q->exact(0.,q)[2],u->exact(u,qR)[1],source;dt=.02,tspan=(0.,4.),log_coefficient=A)
  @test hasproperty(out,:regular_W)
  @test out.log_coefficient==A && out.worldtube_q==qR
  error=max(maximum(abs(out.Phi[j]-exact(out.time,q)[1]) for (j,q) in enumerate(grid.q)),maximum(abs(out.regular_W[j]-exact(out.time,q)[2]) for (j,q) in enumerate(grid.q)))
  println("nonzero_memory_counter_error=",error)
  @test error<1e-6
  @test C.physical_q2W(.1,qR,2+im,A)≈.1^2*(2+im+A*log(.1/qR))
 end
end
