# Exact published potentials; physical STF crosswalk independently derived in Phase4.
# No source modifications and no nonlinear/held-out calculation.
include(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
using Printf, SHA
function run_linear_validation(outdir)
    grid=readlines(joinpath(@__DIR__,"../../configs/p4_linear_grid.csv"))[2:end]
    variants=(("coarse",1e-9,2000.,5.),("medium",1e-11,2000.,5.),
              ("fine",1e-13,2000.,5.),("boundary",1e-13,4000.,5.),("horizon",1e-13,2000.,6.))
    mkpath(outdir)
    println("Julia=",VERSION," source_sha256=",bytes2hex(sha256(read(@__FILE__))))
    for (label,tol,R,hr) in variants
        open(joinpath(outdir,"linear_$(label).csv"),"w") do io
            println(io,"ell,omega,parity,ain_re,ain_im,aout_re,aout_im,R_re,R_im,transmission,flux_residual,initial_current_residual,retcode,seconds")
            for row in grid
                ls,ws=split(row,',');l=parse(Int,ls);wabs=parse(Float64,ws)
                for w in (wabs,-wabs), parity in ("even","odd")
                    t=time();sol=linear_sol(l,w,parity,hr,R,"verne",tol,tol)
                    ain,aout=extract_amps(sol,w,R,parity)
                    refl=(parity=="odd" ? -1 : 1)*aout/ain
                    trans=1/abs2(ain)
                    r0=2+10.0^(-hr); h,dh=sol(r0)
                    horizon_flux=-imag(conj(h)*(1-2/r0)*dh)/w
                    # Conserved current normalized to horizon unit incoming master.
                    residual=abs(abs2(refl)+trans-1)
                    values=(l,w,parity,real(ain),imag(ain),real(aout),imag(aout),
                            real(refl),imag(refl),trans,residual,abs(horizon_flux-1),string(sol.retcode),time()-t)
                    println(io,join(values,','));flush(io)
                end
            end
        end
        println("finished ",label);flush(stdout)
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && run_linear_validation(ARGS[1])
