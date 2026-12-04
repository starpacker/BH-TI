using Test
include(joinpath(@__DIR__,"..","src","jl","p4_ks_evolution.jl"))
const K=P4KSEvolution
@testset "independent KS manufactured time evolution only" begin
 @test isdefined(K,:evolve_manufactured)
 if isdefined(K,:evolve_manufactured)
  omega=.43;F(r)=r^3+.2im*r^2;Fr(r)=3r^2+.4im*r;Frr(r)=6r+.4im
  phi(t,r)=exp(-im*omega*t)*F(r)
  pi(t,r)=-im*omega*phi(t,r)
  D(t,r)=exp(-im*omega*t)*Fr(r)
  X(t,r)=pi(t,r)+(r-2)/(r+2)*D(t,r)
  Y(t,r)=pi(t,r)-D(t,r)
  source(t,r)=begin
   beta=2/r;f=1-beta;fp=2/r^2
   (1+beta)*omega^2*phi(t,r)-2im*beta*omega*D(t,r)+f*exp(-im*omega*t)*Frr(r)+fp*D(t,r)-fp*pi(t,r)-K.potential_u(r,2)*phi(t,r)
  end
  errors=[]
  for dr in (.125,.0625,.03125)
   out=K.evolve_manufactured((t,r)->(phi(t,r),X(t,r),Y(t,r)),source,X,2;
       inner=1.5,outer=4.,dr=dr,dt=.1dr,tspan=(0.,1.))
   error=maximum(abs.(out.state[:,1].-phi.(out.time,out.r)));push!(errors,error)
   @test all(isfinite,out.state)
   @test out.scope=="MANUFACTURED_KS_NOT_PHYSICAL_PACKET"
   println("dr=",dr," max_phi_error=",error," steps=",out.steps)
  end
  @test errors[end]<1e-6
  @test errors[1]/errors[2]>8
  @test errors[2]/errors[3]>8
 end
end
