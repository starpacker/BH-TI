using Test
include("bhti_qfactor.jl")
root=joinpath(@__DIR__,"../../data/raw/p2/v3")
@testset "EEE mixed-sign exchange and reality" begin
 for (a,b,l) in [((2,2,0.35),(4,-4,-0.6),2),((2,2,0.25),(4,-4,-0.6),2)]
  z=_qfactor_signed("eee",a,b,l;rmax=2000.0)
  swapped=_qfactor_signed("eee",b,a,l;rmax=2000.0)
  na=(a[1],-a[2],-a[3]);nb=(b[1],-b[2],-b[3])
  reflected=_qfactor_signed("eee",na,nb,l;rmax=2000.0)
  @test swapped.Qin ≈ z.Qin rtol=1e-5
  @test reflected.Qin ≈ conj(z.Qin) rtol=1e-8
  println("mixed exchange=",abs(swapped.Qin-z.Qin)/abs(z.Qin)," reality=",abs(reflected.Qin-conj(z.Qin))/abs(z.Qin))
 end
end
# Select a stored frequency exactly; no interpolation of the benchmark phase.
lines=filter(x->!startswith(x,"#")&&!isempty(strip(x)),readlines(joinpath(BHN_ROOT,"figures/data/selfcoup_time_domain/eee_22_22_4_TD.dat")))
rows=[parse.(Float64,split(x)) for x in lines]
r=rows[argmin([abs(x[1]-.3) for x in rows])];w=r[1];reference=complex(r[2],r[3])
z=qfactor_full("eee",(2,2,w),(2,2,w),4;rmax=8000.0)
err=abs(z.Qin-reference)/abs(reference)
println("Independent TD: w=",w," FD=",z.Qin," TD=",reference," complex error=",err)
@test err<0.01
open(joinpath(root,"td_benchmark_exact.csv"),"w") do io
 println(io,"omega,Q_re,Q_im,TD_re,TD_im,relative_error,phase_error,TD_relerr")
 println(io,join((w,real(z.Qin),imag(z.Qin),r[2],r[3],err,angle(z.Qin/reference),r[4]),','))
end
# Near-zero output, separately labeled exploratory; exact zero is excluded.
open(joinpath(root,"near_zero_exploratory.csv"),"w") do io
 println(io,"rmax,omegaout,Q_re,Q_im")
 for R in [4000.0,8000.0]
  z=_qfactor_signed("eee",(2,2,0.25),(4,-4,-0.24),2;rmax=R)
  println(io,join((R,.01,real(z.Qin),imag(z.Qin)),','));flush(io)
 end
end
