# Actual published source output operators; point samples are not packet waveforms.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_production.jl"))
function rows(path)
    lines=readlines(path);header=split(lines[1],',')
    [Dict(zip(header,split(line,','))) for line in lines[2:end]]
end
input,output=ARGS
ispath(output) && error("exclusive output required")
open(output,"w") do io
    println(io,"component,profile,omega_out,B_re,B_im,Qin_re,Qin_im,Wronskian_error,npanel,elapsed_seconds")
    for r in rows(input)
        start=time();i(n)=parse(Int,r[n]);f(n)=parse(Float64,r[n])
        z=p4_scatter(('E',i("ell1"),i("m1"),f("omega1")),('E',i("ell2"),i("m2"),f("omega2")),i("ellout"),'E';
            rmax=f("radius"),rtol=f("tolerance"),atol=f("tolerance"),quad_rtol=f("tolerance"),oo=i("order"),
            rmin=i("horizon_exponent"),quad_rmin=i("source_horizon_exponent"),symmetry_factor=false,cfree=(c1m2=f("c1m2"),))
        println(io,join((r["component"],r["name"],f("omega1")+f("omega2"),real(z.B),imag(z.B),real(z.raw.Qin),imag(z.raw.Qin),z.raw.wronskian_error,z.raw.npanel,time()-start),','));flush(io)
        println("ACTUAL_OUTPUT_OPERATOR ",r["component"]," ",r["name"]," B=",z.B);flush(stdout)
    end
end
