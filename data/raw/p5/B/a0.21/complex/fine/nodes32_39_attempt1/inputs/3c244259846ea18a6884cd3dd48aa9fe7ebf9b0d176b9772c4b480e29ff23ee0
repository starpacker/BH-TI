include("p2_triads.jl")
header=readline(joinpath(@__DIR__,"../../data/raw/p2/v3/triads_R2000.csv"))
for (label,opts) in [
    ("tol_tight_all",(rtol=1e-11,atol=1e-11,quad_rtol=1e-11,)),
    ("horizon_all",(rmin=6.0,quad_rmin=5.0,)),
    ("order_all",(oo=12,)),
    ("free_all",(cfree=(c1m2=1.0,),)),
    ("verne_all",(solver_lin="verne",))]
    open(joinpath(@__DIR__,"../../data/raw/p2/v3/triads_$label.csv"),"w") do io
        println(io,header)
        for (id,a,b) in triads
            runtriad(io,id,a,b;rmax=4000.0,opts...)
        end
    end
end
# Published independent time-domain complex benchmark, single-parent convention.
z=qfactor_full("eee",(2,2,0.3034425),(2,2,0.3034425),4;rmax=8000.0)
println("TD benchmark w=0.3034425: ",z.Qin)
open(joinpath(@__DIR__,"../../data/raw/p2/v3/td_benchmark.csv"),"w") do io
 println(io,"omega,Q_re,Q_im")
 println(io,join((0.3034425,real(z.Qin),imag(z.Qin)),','))
end
# The original out-of-domain BBB attempt is preserved in bbb_control.csv.
# Generated OOO formulas pre-impose odd angular sum, so the validated wrapper
# now rejects this use. Do not overwrite or relabel the historical failed run.
using Test
@test_throws ArgumentError _qfactor_signed("ooo",(2,2,.25),(2,2,.35),4;rmax=2000.0)
