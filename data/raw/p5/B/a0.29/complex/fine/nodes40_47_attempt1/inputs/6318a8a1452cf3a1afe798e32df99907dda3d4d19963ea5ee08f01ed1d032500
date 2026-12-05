# Compare independently published TD amplitudes; this is not a new TD evolution.
include("p4_production.jl")
function td_reference(out)
    open(out,"w") do io
        println(io,"omega,Q_re,Q_im,raw_re,raw_im,tail_re,tail_im,wronskian_error,seconds")
        for w in (.121377,.3195435306)
            t=time();z=_qfactor_signed("eee",(2,2,w),(2,2,w),4;rmax=4000.,rmin=5.,quad_rmin=3.,
                atol=1e-11,rtol=1e-11,quad_rtol=1e-11,oo=12,
                solver_lin="verne",solver_scd="verne",symmetry_factor=true)
            println(io,join((w,real(z.Qin),imag(z.Qin),real(z.total_raw),imag(z.total_raw),
                real(z.total),imag(z.total),z.wronskian_error,time()-t),','));flush(io)
            println("TD-reference ",w," Q=",z.Qin);flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && td_reference(ARGS[1])
