include("p4_production.jl")
function run_benchmarks(outdir)
    mkpath(outdir)
    variants=(("coarse",1000.,1e-9,6,5.,3.,0.),("medium",2000.,1e-10,8,5.,3.,0.),
              ("fine",4000.,1e-11,12,5.,3.,0.),("boundary",8000.,1e-11,12,5.,3.,0.),
              ("horizon_regulator",4000.,1e-11,12,6.,4.,1.))
    w=.404589188766
    for (label,R,tol,order,hr,qhr,cf) in variants
        open(joinpath(outdir,"benchmarks_$(label).csv"),"w") do io
            println(io,"id,sector,omega,Q_kernel_re,Q_kernel_im,Q_comparison_re,Q_comparison_im,raw_integral_re,raw_integral_im,tail_integral_re,tail_integral_im,wronskian_error,seconds")
            for sector in ("eee","eoo","ooe")
                t=time()
                # Use kernel convention for all; published polarization coefficients
                # are half-kernels, including b for the mixed e/o parent pair.
                z=_qfactor_signed(sector,(2,2,w),(2,2,w),4;rmax=R,atol=tol,rtol=tol,
                    solver_lin="verne",solver_scd="verne",rmin=hr,quad_rmin=qhr,
                    oo=order,quad_rtol=tol,symmetry_factor=false,cfree=(c1m2=cf,))
                q=z.Qin/2
                println(io,join(("parity_"*sector,sector,w,real(z.Qin),imag(z.Qin),real(q),imag(q),
                    real(z.total_raw),imag(z.total_raw),real(z.total),imag(z.total),z.wronskian_error,time()-t),','));flush(io)
                println(label," ",sector," Qcomparison=",q);flush(stdout)
            end
        end
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && run_benchmarks(ARGS[1])
