# Raw coefficients only: analysis and physical-news conversion live in p2_analyze.py.
include("bhti_qfactor.jl")
using Printf
triads=[("T1",0.15,0.25),("T2",0.25,0.35),("T3",0.35,0.45),("T4",0.20,0.50)]
function runtriad(io,id,w1,w2; kw...)
    ws=(w1,w2,-(w1+w2)); ls=(2,2,4); ms=(2,2,-4)
    for k in 1:3
        ij=filter(!=(k),1:3); i,j=ij
        t=time()
        z=_qfactor_signed("eee",(ls[i],ms[i],ws[i]),(ls[j],ms[j],ws[j]),ls[k];kw...)
        # Third homogeneous solution supplies the reflection at output -w_k.
        Rk=conj(z.aout_hom/z.ain_hom)
        row=(id,k,ws[i],ws[j],ls[i],ms[i],ls[j],ms[j],ls[k],-ms[k],
             real(z.Qin),imag(z.Qin),real(Rk),imag(Rk),
             real(z.ain1),imag(z.ain1),real(z.aout1),imag(z.aout1),
             real(z.ain2),imag(z.ain2),real(z.aout2),imag(z.aout2),
             real(z.ain_hom),imag(z.ain_hom),real(z.aout_hom),imag(z.aout_hom),
             real(z.total_raw),imag(z.total_raw),real(z.total),imag(z.total),z.npanel,time()-t)
        println(io,join(row,','));flush(io)
        println(id," C",k," Qin=",z.Qin," R=",Rk," time=",time()-t);flush(stdout)
    end
end
function main()
    label=length(ARGS)>0 ? ARGS[1] : "R2000"
    R=length(ARGS)>1 ? parse(Float64,ARGS[2]) : 2000.0
    ids=length(ARGS)>2 ? split(ARGS[3],',') : [x[1] for x in triads]
    tol=parse(Float64,get(ENV,"P2_TOL","1e-10"))
    oo=parse(Int,get(ENV,"P2_ORDER","8"))
    hr=parse(Float64,get(ENV,"P2_HORIZON","5"))
    qr=parse(Float64,get(ENV,"P2_QHORIZON","3"))
    cf=parse(Float64,get(ENV,"P2_CFREE","0"))
    path=joinpath(@__DIR__,"../../data/raw/p2/v3/triads_$(label).csv")
    open(path,"w") do io
        println(io,"triad,cyclic,w1,w2,l1,m1,l2,m2,lout,mout,Q_re,Q_im,R_re,R_im,ain1_re,ain1_im,aout1_re,aout1_im,ain2_re,ain2_im,aout2_re,aout2_im,ainh_re,ainh_im,aouth_re,aouth_im,raw_re,raw_im,tail_re,tail_im,npanel,seconds")
        for (id,a,b) in triads
            id in ids || continue
            runtriad(io,id,a,b;rmax=R,rmin=hr,quad_rmin=qr,rtol=tol,atol=tol,quad_rtol=tol,oo=oo,cfree=(c1m2=cf,))
        end
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
