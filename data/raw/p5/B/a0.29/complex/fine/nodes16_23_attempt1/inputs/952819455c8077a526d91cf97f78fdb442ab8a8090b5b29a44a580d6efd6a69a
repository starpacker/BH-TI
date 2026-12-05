# Controlled compact-frequency packet contraction, not a delta-tone proxy.
include("bhti_qfactor.jl")
using LinearAlgebra
function gauss(n)
    off=[k/sqrt(4k*k-1) for k in 1:n-1]
    d=eigen(SymTridiagonal(zeros(n),off))
    return d.values,2 .* d.vectors[1,:].^2
end
bump(x)=abs(x)<1 ? exp(1-1/(1-x*x)) : 0.0
function packet(n;delta=0.003,R=4000.0,label="",kwargs...)
    nodes,weights=gauss(n)
    path=joinpath(@__DIR__,"../../data/raw/p2/v3/packet$(label)_n$n.csv")
    open(path,"w") do io
        println(io,"n,i,j,w1,w2,weight,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im,direct_re,direct_im,K_re,K_im")
        for i in 1:n,j in 1:n
            a=0.25+delta*nodes[i];b=0.35+delta*nodes[j]
            ws=(a,b,-(a+b));ls=(2,2,4);ms=(2,2,-4)
            cs=ComplexF64[];direct=0.0im
            for k in 1:3
                h=filter(!=(k),1:3);p,q=h
                z=_qfactor_signed("eee",(ls[p],ms[p],ws[p]),(ls[q],ms[q],ws[q]),ls[k];rmax=R,kwargs...)
                # Direct strain -> second-order news from two distinct physical
                # incoming-news tones. Divide by two for bilinear B(X,Y).
                strain_p=1/(-im*ws[p]*sqrt(2));strain_q=1/(-im*ws[q]*sqrt(2))
                n2=(-im*(-ws[k])*sqrt(2))*z.Qin*strain_p*strain_q/2
                reflected=conj(z.aout_hom/z.ain_hom)
                direct+=reflected*n2
                B=im*(ws[p]+ws[q])*z.Qin/(2sqrt(2)*ws[p]*ws[q])
                push!(cs,-reflected*B)
            end
            # dω1 dω2/(2π)^2 and three unit-peak C-infinity compact envelopes.
            wt=delta^2*weights[i]*weights[j]/(2π)^2*bump(nodes[i])*bump(nodes[j])*bump(-(nodes[i]+nodes[j])/2)
            # The real packet includes the conjugate triad. Γ3=(2/8π)Re∫K.
            row=(n,i,j,a,b,wt,real(cs[1]),imag(cs[1]),real(cs[2]),imag(cs[2]),real(cs[3]),imag(cs[3]),real(direct),imag(direct),real(sum(cs)),imag(sum(cs)))
            println(io,join(row,','));flush(io)
        end
    end
    println("packet n=",n," done");flush(stdout)
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
 for n in [5,9,13]
    packet(n)
 end
end
