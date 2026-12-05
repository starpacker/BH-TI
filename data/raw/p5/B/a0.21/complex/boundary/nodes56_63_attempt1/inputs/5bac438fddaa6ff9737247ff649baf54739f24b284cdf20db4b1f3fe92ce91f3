# Independent finite-packet mixed contraction: each reflected leg has its own
# output frequency grid and a separately evaluated parent convolution.
include("bhti_qfactor.jl")
using LinearAlgebra
function gauss_direct(n)
    off=[k/sqrt(4k*k-1) for k in 1:n-1]
    e=eigen(SymTridiagonal(zeros(n),off))
    e.values,2 .* e.vectors[1,:].^2
end
compact(x)=abs(x)<1 ? exp(1-1/(1-x*x)) : 0.0
function direct_packet(n)
    nodes,weights=gauss_direct(n)
    centers=(.25,.35,-.6); widths=(.003,.003,.006)
    ls=(2,2,4);ms=(2,2,-4)
    legs=length(ARGS)>1 ? [parse(Int,ARGS[2])] : collect(1:3)
    suffix=length(ARGS)>1 ? "_leg$(ARGS[2])" : ""
    path=joinpath(@__DIR__,"../../data/raw/p2/v3/packet_direct$(suffix)_n$n.csv")
    open(path,"w") do io
        println(io,"n,leg,output_node,parent_node,wk,wi,wj,weight,Q_re,Q_im,R_re,R_im,contraction_re,contraction_im")
        for k in legs
            i,j=filter(!=(k),1:3)
            for h in 1:n,p in 1:n
                # Integrate reflected input Jk(wk) against outgoing quadratic
                # field at -wk, constructed by its own parent convolution.
                wk=centers[k]+widths[k]*nodes[h]
                wi=centers[i]+widths[i]*nodes[p]
                wj=-wk-wi
                ampj=compact((wj-centers[j])/widths[j])
                weight=widths[k]*widths[i]*weights[h]*weights[p]/(2π)^2*compact(nodes[h])*compact(nodes[p])*ampj
                q=0.0im;r=0.0im;val=0.0im
                if weight>0
                    z=_qfactor_signed("eee",(ls[i],ms[i],wi),(ls[j],ms[j],wj),ls[k];rmax=4000.0)
                    q=z.Qin;r=conj(z.aout_hom/z.ain_hom)
                    # Incoming physical-news unit coefficients -> strain;
                    # exchange-summed second-order strain -> outgoing news.
                    ai=1/(-im*wi*sqrt(2));aj=1/(-im*wj*sqrt(2))
                    quadratic_news=(-im*(-wk)*sqrt(2))*q*ai*aj/2
                    val=r*quadratic_news
                end
                println(io,join((n,k,h,p,wk,wi,wj,weight,real(q),imag(q),real(r),imag(r),real(val),imag(val)),','));flush(io)
            end
        end
    end
    println("direct convolution n=",n," done");flush(stdout)
end
orders=isempty(ARGS) ? [5,9,13] : parse.(Int,split(ARGS[1],','))
for n in orders
    direct_packet(n)
end
