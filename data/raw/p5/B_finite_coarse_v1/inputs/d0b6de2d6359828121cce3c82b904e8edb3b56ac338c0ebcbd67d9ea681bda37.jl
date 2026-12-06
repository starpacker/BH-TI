# Complete published GR source on a compact-INPUT quadrature; not TD evolution.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_production.jl"))
function rows(path)
    lines=readlines(path);header=split(lines[1],',')
    [Dict(zip(header,split(line,','))) for line in lines[2:end]]
end
function compact_case(gridfile,prefix)
    isfile(prefix*"_nodes.csv") && error("preserve partial output")
    p=only(rows(joinpath(dirname(gridfile),"profile.csv")))
    cs=zeros(ComplexF64,3);start=time()
    open(prefix*"_nodes.csv","w") do io
        println(io,"index,omega1,omega2,omega3,weight_re,weight_im,parent_weight_re,parent_weight_im,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im,K_re,K_im,B1_re,B1_im,B2_re,B2_im,B3_re,B3_im,W1,W2,W3")
        for r in rows(gridfile)
            ws=parse.(Float64,[r["omega1"],r["omega2"],r["omega3"]]);weight=complex(parse(Float64,r["weight_re"]),parse(Float64,r["weight_im"]))
            z=p4_cyclic((('E',2,2,ws[1]),('E',2,2,ws[2]),('E',4,-4,ws[3]));rmax=parse(Float64,p["radius"]),rtol=parse(Float64,p["tolerance"]),atol=parse(Float64,p["tolerance"]),quad_rtol=parse(Float64,p["tolerance"]),oo=parse(Int,p["order"]),rmin=parse(Int,p["horizon_exponent"]),quad_rmin=parse(Int,p["source_horizon_exponent"]),symmetry_factor=false,cfree=(c1m2=parse(Float64,p["c1m2"]),))
            cs.+=weight.*z.C
            values=Any[r["index"],ws...,real(weight),imag(weight),r["parent_weight_re"],r["parent_weight_im"]]
            for value in (z.C...,z.K,(d.B for d in z.channels)...);push!(values,real(value),imag(value));end
            append!(values,[d.raw.wronskian_error for d in z.channels]);println(io,join(values,','));flush(io)
        end
    end
    open(prefix*"_complete.txt","w") do io
        println(io,"ACTUAL_COMPLETE_EEE_COMPACT_INPUT_FD_NOT_PDE_OR_ALL_FREQUENCY_CERTIFICATE")
        println(io,"weighted_C=",cs," Gamma3=",real(sum(cs))/(4pi)," seconds=",time()-start)
    end
    println("COMPLETE_COMPACT_CASE ",prefix," Gamma=",real(sum(cs))/(4pi));flush(stdout)
end
for line in readlines(ARGS[1])[2:end]
    grid,prefix=split(line,',');compact_case(grid,prefix);GC.gc()
end
