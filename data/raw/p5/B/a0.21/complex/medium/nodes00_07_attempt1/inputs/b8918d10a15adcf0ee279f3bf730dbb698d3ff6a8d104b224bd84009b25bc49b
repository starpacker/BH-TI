# Actual real-frequency complete cubic kernels, approved nonheldout a=.25 only.
include("p4_production.jl")
function real_kernel(outdir,label,R,tol,order;endpoints=false)
    a=.25;n=17;mkpath(outdir)
    endpoints && (label=label*"_endpoints")
    open(joinpath(outdir,"real_kernel_$(label).csv"),"w") do io
      open(joinpath(outdir,"real_kernel_channels_$(label).csv"),"w") do ch
        println(io,"node,s,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im,K_re,K_im,P,H_re,H_im,seconds")
        println(ch,"node,s,cyclic,w1,w2,Q_re,Q_im,B_re,B_im,R_re,R_im,ainh_re,ainh_im,aouth_re,aouth_im,raw_re,raw_im,tail_re,tail_im,wronskian_error")
        for j in 0:n-1
            endpoints && !(j in (0,n-1)) && continue
            s=j==0 ? .800 : j==n-1 ? .818 : .809-.009*cos(pi*j/(n-1));b=s-a;t=time()
            z=p4_cyclic((('E',2,2,a),('E',2,2,b),('E',4,-4,-s));
                rmax=R,atol=tol,rtol=tol,quad_rtol=tol,oo=order,rmin=5.,quad_rmin=3.,
                solver_lin="verne",solver_scd="verne")
            P=prod(abs2(c.raw.ain_hom) for c in z.channels);H=P*z.K
            println(io,join((j,s,real(z.C[1]),imag(z.C[1]),real(z.C[2]),imag(z.C[2]),real(z.C[3]),imag(z.C[3]),real(z.K),imag(z.K),P,real(H),imag(H),time()-t),','));flush(io)
            ws=(a,b,-s)
            for k in 1:3
                d=z.channels[k];r=d.raw;ij=filter(!=(k),1:3);i,jj=ij
                println(ch,join((j,s,k,ws[i],ws[jj],real(r.Qin),imag(r.Qin),real(d.B),imag(d.B),real(d.R_at_negative_output),imag(d.R_at_negative_output),
                    real(r.ain_hom),imag(r.ain_hom),real(r.aout_hom),imag(r.aout_hom),real(r.total_raw),imag(r.total_raw),real(r.total),imag(r.total),r.wronskian_error),','));flush(ch)
            end
            println(label," node=",j," s=",s," H=",H);flush(stdout)
        end
      end
    end
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    ARGS[2]=="R2000" ? real_kernel(ARGS[1],ARGS[2],2000.,1e-10,8;endpoints=length(ARGS)>2 && ARGS[3]=="endpoints") :
    ARGS[2]=="R4000" ? real_kernel(ARGS[1],ARGS[2],4000.,1e-11,12;endpoints=length(ARGS)>2 && ARGS[3]=="endpoints") : error("unregistered real-kernel variant")
end
