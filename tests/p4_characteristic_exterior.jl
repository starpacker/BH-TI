using Test
const target=joinpath(@__DIR__,"../src/jl/p4_characteristic_exterior.jl")
@testset "characteristic exterior manufacture, not GR packet" begin
 @test isfile(target)
 if isfile(target)
  include(target);C=P4CharacteristicExterior
  for ell in (2,4)
   @test C.scaled_potential(0.,ell)≈ell*(ell+1)
   @test C.scaled_potential(.1,ell)≈begin
    r=10.;L=(ell-1)*(ell+2)/2
    (2L^2*(2L+3)/(3*(L*r+3)^2)+2L/(3r^2)+2/r^3)/.1^2
   end
   errors=[]
   # Independent second-order wave equation evaluated on a known Phi.
   omega=.43;P(q)=exp(2q);Pq(q)=2exp(2q);Pqq(q)=4exp(2q)
   phi(u,q)=exp(-im*omega*u)*P(q)
   W(u,q)=exp(-im*omega*u)*Pq(q)
   Shat(u,q)=exp(-im*omega*u)*(-2im*omega*Pq(q)+(1-2q)*q^2*Pqq(q)+(2q-6q^2)*Pq(q)-C.scaled_potential(q,ell)*P(q))
   for N in (40,80,160)
    grid=C.ExteriorGrid(.25,N,ell)
    out=C.evolve_manufactured(grid,q->W(0.,q),u->phi(u,.25),Shat;dt=3.2/N,tspan=(0.,4.))
    error=max(maximum(abs.(out.regular_W.-W.(out.time,grid.q))),maximum(abs.(out.Phi.-phi.(out.time,grid.q))))
    push!(errors,error);println("ell=",ell," N=",N," max_error=",error," steps=",out.steps)
    @test all(isfinite,out.regular_W)
    @test out.scope=="MANUFACTURED_CHARACTERISTIC_EXTERIOR_NOT_GR_PACKET"
   end
   @test errors[end]<1e-6
   @test errors[1]/errors[2]>8
   @test errors[2]/errors[3]>8
  end
  # Long forced evolution at the registered maximum CFL also tests outflow
  # closure modes; this is still manufactured, not a physical waveform.
  grid=C.ExteriorGrid(.25,80,4);omega=.43
  exact(u,q)=exp(-im*omega*u+2q)
  source(u,q)=exact(u,q)*(-4im*omega+4*(1-2q)*q^2+2*(2q-6q^2)-C.scaled_potential(q,4))
  long=C.evolve_manufactured(grid,q->2exact(0.,q),u->exact(u,.25),source;dt=.1,tspan=(0.,1200.))
  error=max(maximum(abs.(long.regular_W.-2 .*exact.(long.time,grid.q))),maximum(abs.(long.Phi.-exact.(long.time,grid.q))))
  println("maximum_CFL_long_error=",error," steps=",long.steps)
  @test error<1e-3
  # A degree-five W must integrate exactly to its independent polynomial Phi.
  grid=C.ExteriorGrid(.1,20,2);W=grid.q.^5 .+ 2 .* grid.q.^2
  actual=similar(W);C.recover!(actual,W,grid,.1^6/6+2*.1^3/3)
  @test actual≈(grid.q.^6 ./ 6 .+ 2 .* grid.q.^3 ./ 3) atol=2e-17
 end
end
