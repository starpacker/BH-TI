# Independent frequency quadrature refinement on the two actual packet supports.
include(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
for R in (4000.0,8000.0)
 open(joinpath(@__DIR__,"../../data/raw/p3/v8/linear_fine_R$(Int(R)).csv"),"w") do io
  println(io,"l,omega,R_re,R_im,ain_re,ain_im,aout_re,aout_im,flux_error")
  for (l,ks) in [(2,95:155),(4,200:300)],k in ks
   w=.002k;h=linear_sol(l,w,"even",5.0,R,"verne",1e-11,1e-11)
   ai,ao=extract_amps(h,w,R,"even");r=ao/ai
   println(io,join((l,w,real(r),imag(r),real(ai),imag(ai),real(ao),imag(ao),abs(abs2(r)+abs2(1/ai)-1)),','));flush(io)
  end
 end
 println("fine linear R=",R," complete");flush(stdout)
end
