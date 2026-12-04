using Test
include("../src/jl/bhti_qfactor.jl")
@testset "independent infinity integration and matching" begin
 l=4;w=.6;R=4000.0
 h=linear_sol(l,w,"even",5.0,R,"verne",1e-11,1e-11)
 ain,aout=extract_amps(h,w,R,"even")
 for n in (10,20,30),x in (2000.0,3000.0,4000.0)
  ai,ao=extract_amps(h,w,x,"even";nmax=n)
  @test abs(ai/ain-1)<1e-8
  @test abs(ao/aout-1)<1e-8
 end
 ac,_=asymptotic_coeffs(l,w,"even")
 u,up=eval_series(ac,R,best_n(ac,R,30));f=1-2/R;rs=R+2log(R/2-1)
 y0=ComplexF64[exp(im*w*rs)*u,exp(im*w*rs)*(im*w/f*u-up)]
 p=DE.ODEProblem(zerilli,y0,(R,10.0),[w,l])
 out=DE.solve(p,DE.Vern9();abstol=1e-11,reltol=1e-11,maxiters=10^6)
 for x in (10.0,20.0,50.0)
  hv,hd=h(x);ov,od=out(x);f=1-2/x
  W=f*(hv*od-ov*hd)
  defect=abs(W/(2im*w*ain)-1)
  println("independent W radius=",x," relative defect=",defect)
  @test defect<1e-7
  ch=2.5-.4im;co=-.2+.7im
  Ws=f*((ch*hv)*(co*od)-(co*ov)*(ch*hd))
  # Arbitrary numerator represents the computed source integral; scaling h
  # rescales this integral while scaling out changes its basis coefficient.
  I=.7+.3im
  @test abs((ch*I/Ws)*(co*ov)-(I/W)*ov)<1e-12
  @test abs((W/ain)/(2im*w)-1)<1e-7
 end
end
