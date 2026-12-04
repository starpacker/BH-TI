using Test
const target=joinpath(@__DIR__,"../src/jl/p4_matched_evolution.jl")
@testset "matched KS/characteristic manufacture, not nonlinear GR" begin
 @test isfile(target)
 if isfile(target)
  include(target);M=P4MatchedEvolution
  ell=4;omega=.43;R=4.;qR=1/R
  A=0im
  counter(q)=A*(qR-q+q*log(q/qR))
  P(q)=1+.2q+.3q^2;Pq(q)=.2+.6q;Pqq(q)=.6
  h(r)=-r-4log(r/2);hp(r)=-1-4/r;hpp(r)=4/r^2
  function exact(T,r)
   q=1/r;e=exp(-im*omega*(T+h(r)));phi=e*P(q);pi=-im*omega*phi
   Ar=-q^2*Pq(q);D=e*(Ar-im*omega*hp(r)*P(q));c=(r-2)/(r+2)
   (phi+counter(q),pi+c*(D-q^2*A*log(q/qR)),pi-(D-q^2*A*log(q/qR)))
  end
  function sourceKS(T,r)
   q=1/r;e=exp(-im*omega*(T+h(r)));phi=e*P(q);pi=-im*omega*phi
   Ar=-q^2*Pq(q);Arr=2q^3*Pq(q)+q^4*Pqq(q)
   D=e*(Ar-im*omega*hp(r)*P(q));DD=e*(Arr-2im*omega*hp(r)*Ar-im*omega*hpp(r)*P(q)-omega^2*hp(r)^2*P(q))
   beta=2/r;f=1-beta
   (1+beta)*omega^2*phi-2im*beta*omega*D+f*DD+2D/r^2-2pi/r^2-M.KS.potential_u(r,ell)*phi+f*A*q^3*(2log(q/qR)+1)-2A*q^4*log(q/qR)-M.KS.potential_u(r,ell)*counter(q)
  end
  function exterior(u,q)
   f=1-2q;phase=f^(-4im*omega);a=8im*omega/f
   H=phase*P(q);Hq=phase*(Pq(q)+a*P(q));Hqq=phase*(Pqq(q)+2a*Pq(q)+(16im*omega/f^2+a^2)*P(q))
   e=exp(-im*omega*u)
   CP=M.CE.counter_profile(q,qR,A)
   extra=(q==0 ? 0im : A*(f*q+(2q-6q^2)*log(q/qR)))-M.CE.scaled_potential(q,ell)*CP
   (e*H+CP,e*Hq,e*(-2im*omega*Hq+f*q^2*Hqq+(2q-6q^2)*Hq-M.CE.scaled_potential(q,ell)*H)+extra)
  end
  offset(r)=r-2*(r+2log(r/2-1))
  history(u,r)=exact(u-offset(r),r)
  for memory in (0im,.03+.02im)
  A=memory;errors=[]
  for (dr,Ne) in ((.125,40),(.0625,80),(.03125,160))
   out=M.evolve(exact,(u,q)->exterior(u,q)[2],history,sourceKS,(u,q)->exterior(u,q)[3],ell;
    inner=1.5,outer=R,dr=dr,exterior_intervals=Ne,dt=.2dr,tspan=(0.,4.),log_coefficient=A)
   error=max(maximum(abs(out.interior[j,1]-exact(out.time,r)[1]) for (j,r) in enumerate(out.r)),maximum(abs(out.exterior_Phi[j]-exterior(out.time+offset(R),q)[1]) for (j,q) in enumerate(out.q)))
   push!(errors,error);println("A=",A," dr=",dr," Ne=",Ne," matched_phi_error=",error," steps=",out.steps)
   @test all(isfinite,out.interior) && all(isfinite,out.exterior_regular_W)
   @test out.scope=="MATCHED_MANUFACTURE_NOT_PHYSICAL_NONLINEAR_PACKET"
  end
  @test errors[end]<1e-6
  @test errors[1]/errors[2]>8
  @test errors[2]/errors[3]>8
  end
 end
end
