# Actual independent polar/axial homogeneous solves; no duality identity input.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
using SHA

function finite_A2(manifest)
    println("Julia=",VERSION," driver_sha256=",bytes2hex(sha256(read(@__FILE__))))
    for line in readlines(manifest)[2:end]
        gridfile,outfile,Rs,tols,hrs=split(line,',')
        isfile(outfile) && error("preserve previous or partial actual output")
        R=parse(Float64,Rs);tol=parse(Float64,tols);hr=parse(Float64,hrs)
        open(outfile,"w") do io
            println(io,"index,ell,omega,parity,spectral_weight,Ain_re,Ain_im,Aout_re,Aout_im,T,flux_residual,initial_current_residual,retcode,seconds")
            for row in readlines(gridfile)[2:end]
                ns,ls,ws,weights=split(row,',')
                n=parse(Int,ns);ell=parse(Int,ls);w=parse(Float64,ws);weight=parse(Float64,weights)
                w>0 && weight>=0 || error("invalid physical integration node")
                for parity in ("even","odd")
                    start=time();sol=linear_sol(ell,w,parity,hr,R,"verne",tol,tol)
                    ai,ao=extract_amps(sol,w,R,parity);T=1/abs2(ai)
                    r0=2+10.0^(-hr);h,dh=sol(r0)
                    current=-imag(conj(h)*(1-2/r0)*dh)/w
                    flux=abs(abs2(ao/ai)+T-1)
                    values=(n,ell,w,parity,weight,real(ai),imag(ai),real(ao),imag(ao),T,flux,abs(current-1),string(sol.retcode),time()-start)
                    println(io,join(values,','));flush(io)
                    string(sol.retcode)=="Success" || error("native ODE failure; output preserved")
                    all(isfinite,(real(ai),imag(ai),real(ao),imag(ao),T,flux,current)) || error("nonfinite linear result")
                end
            end
        end
        open(outfile*".complete","w") do io
            println(io,"status=ACTUAL_FINITE_INPUT_LINEAR_CORE_NOT_ALL_ERROR_CLOSED")
            println(io,"input_sha256=",bytes2hex(sha256(read(gridfile))))
            println(io,"output_sha256=",bytes2hex(sha256(read(outfile))))
        end
        println("END_ACTUAL_FINITE_A2 ",outfile);flush(stdout)
    end
end

finite_A2(ARGS[1])
