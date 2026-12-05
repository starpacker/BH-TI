# Phase3 mathematical-theorem validation only; reuse pinned Phase2 linear solver.
include(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
root=joinpath(@__DIR__,"../../data/raw/p3/v8")
for R in (2000.0,4000.0,8000.0)
 open(joinpath(root,"linear_R$(Int(R)).csv"),"w") do io
  println(io,"l,omega,R_re,R_im,ain_re,ain_im,aout_re,aout_im,flux_error")
  for l in (2,4),k in 35:175
   w=.004k
   h=linear_sol(l,w,"even",5.0,R,"verne",1e-11,1e-11)
   ai,ao=extract_amps(h,w,R,"even");r=ao/ai
   println(io,join((l,w,real(r),imag(r),real(ai),imag(ai),real(ao),imag(ao),abs(abs2(r)+abs2(1/ai)-1)),','));flush(io)
  end
 end
 println("linear R=",R," complete");flush(stdout)
end
# Directly solve both signs instead of assuming reality as a validation.
for l in (2,4)
 r=ComplexF64[]
 for w in (.252,-.252)
  h=linear_sol(l,w,"even",5.0,4000.0,"verne",1e-11,1e-11)
  ai,ao=extract_amps(h,w,4000.0,"even");push!(r,ao/ai)
 end
 println("direct signed reality l=",l," defect=",abs(r[2]-conj(r[1])))
 @assert abs(r[2]-conj(r[1]))<1e-8
end
