# Actual pinned Schwarzschild Zerilli scattering; no model reflection or fit.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
using SHA
function reflection_grid(gridfile,outfile,R,tol,hr)
    isfile(outfile) && error("preserve existing output")
    println("scope=RESPONSE_LEVEL_NOT_GR Julia=",VERSION," driver_sha256=",bytes2hex(sha256(read(@__FILE__))))
    open(outfile,"w") do io
        println(io,"ell,omega_decimal,omega_float64,R_re,R_im,ain_re,ain_im,aout_re,aout_im,transmission,flux_residual,initial_current_residual,retcode,seconds")
        for ws in readlines(gridfile)[2:end], l in (2,4)
            w=parse(Float64,ws);w>0 || error("no zero or negative grid frequencies")
            start=time();sol=linear_sol(l,w,"even",hr,R,"verne",tol,tol)
            ai,ao=extract_amps(sol,w,R,"even");r=ao/ai
            r0=2+10.0^(-hr);h,dh=sol(r0)
            current=-imag(conj(h)*(1-2/r0)*dh)/w
            row=(l,ws,w,real(r),imag(r),real(ai),imag(ai),real(ao),imag(ao),1/abs2(ai),abs(abs2(r)+1/abs2(ai)-1),abs(current-1),string(sol.retcode),time()-start)
            println(io,join(row,','));flush(io)
            string(sol.retcode)=="Success" || error("ODE failed; raw row preserved")
            all(isfinite,(real(r),imag(r),real(ai),imag(ai),current)) || error("nonfinite linear data")
        end
    end
end
reflection_grid(ARGS[1],ARGS[2],parse(Float64,ARGS[3]),parse(Float64,ARGS[4]),parse(Float64,ARGS[5]))
