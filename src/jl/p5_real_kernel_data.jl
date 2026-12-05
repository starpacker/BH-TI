# Full real-frequency cyclic source, inherited from approved p4_real_kernel_data.
# Pointwise stationary data only; finite-packet measurements are separate.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_production.jl"))
function real_kernel5(a,R,tol,order,prefix)
    any(ispath(prefix*s) for s in ("_kernel.csv","_channels.csv","_complete.txt")) && error("preserve partial output")
    open(prefix*"_kernel.csv","w") do io
      open(prefix*"_channels.csv","w") do ch
        println(io,"node,s,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im,K_re,K_im,P,H_re,H_im,seconds")
        println(ch,"node,s,cyclic,w1,w2,Q_re,Q_im,B_re,B_im,R_re,R_im,ainh_re,ainh_im,aouth_re,aouth_im,raw_re,raw_im,tail_re,tail_im,wronskian_error")
        for node in 0:16
            s=node==0 ? .800 : node==16 ? .818 : .809-.009*cos(pi*node/16)
            b=s-a;start=time()
            z=p4_cyclic((('E',2,2,a),('E',2,2,b),('E',4,-4,-s));rmax=R,atol=tol,rtol=tol,quad_rtol=tol,oo=order,rmin=5.,quad_rmin=3.,solver_lin="verne",solver_scd="verne",symmetry_factor=false)
            P=prod(abs2(c.raw.ain_hom) for c in z.channels);H=P*z.K
            println(io,join((node,s,real(z.C[1]),imag(z.C[1]),real(z.C[2]),imag(z.C[2]),real(z.C[3]),imag(z.C[3]),real(z.K),imag(z.K),P,real(H),imag(H),time()-start),','));flush(io)
            ws=(a,b,-s)
            for k in 1:3
                d=z.channels[k];r=d.raw;i,j=filter(!=(k),1:3)
                println(ch,join((node,s,k,ws[i],ws[j],real(r.Qin),imag(r.Qin),real(d.B),imag(d.B),real(d.R_at_negative_output),imag(d.R_at_negative_output),real(r.ain_hom),imag(r.ain_hom),real(r.aout_hom),imag(r.aout_hom),real(r.total_raw),imag(r.total_raw),real(r.total),imag(r.total),r.wronskian_error),','));flush(ch)
            end
            println("ACTUAL_REAL_KERNEL a=",a," R=",R," node=",node," K=",z.K);flush(stdout)
        end
      end
    end
    write(prefix*"_complete.txt","ACTUAL_STATIONARY_REAL_CYCLIC_KERNEL_NOT_FINITE_PACKET_MEASUREMENT\n")
end
for row in readlines(ARGS[1])[2:end]
    a,R,tol,order,prefix=split(row,',')
    real_kernel5(parse(Float64,a),parse(Float64,R),parse(Float64,tol),parse(Int,order),prefix)
    GC.gc()
end
