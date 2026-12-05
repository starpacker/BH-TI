include("p2_triads.jl")
# One Julia process avoids repeating JIT compilation for every sensitivity run.
function variant(label,R,ids;kw...)
    println("START ",label);flush(stdout)
    path=joinpath(@__DIR__,"../../data/raw/p2/v3/triads_$(label).csv")
    header=readline(joinpath(@__DIR__,"../../data/raw/p2/v3/triads_R2000.csv"))
    open(path,"w") do io
        println(io,header)
        for (id,a,b) in triads
            id in ids || continue
            runtriad(io,id,a,b;rmax=R,kw...)
        end
    end
end
for R in [1000.0,4000.0,8000.0]
    variant("R$(Int(R))",R,[x[1] for x in triads])
end
for tol in [1e-9,1e-11]
    variant("tol$(tol)",4000.0,["T2"];atol=tol,rtol=tol,quad_rtol=tol)
end
for order in [6,12]
    variant("order$order",4000.0,["T2"];oo=order)
end
for h in [4.0,6.0]
    variant("horizon$(Int(h))",4000.0,["T2"];rmin=h)
end
for qh in [4,5]
    variant("source_horizon$qh",4000.0,["T2"];quad_rmin=qh)
end
variant("free1",4000.0,["T2"];cfree=(c1m2=1.0,))
variant("bothverne",4000.0,["T2"];solver_lin="verne")
