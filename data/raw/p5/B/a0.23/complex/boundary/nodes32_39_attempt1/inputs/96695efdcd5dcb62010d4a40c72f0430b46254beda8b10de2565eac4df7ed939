# Thin production-facing real-frequency interface; approved upstream and wrapper unchanged.
include("bhti_qfactor.jl")

function p4_news_factor(parity::Char,l::Int,w::Real,dir::Symbol)
    parity in ('E','B') || throw(ArgumentError("physical parity E/B required"))
    dir in (:in,:out) || throw(ArgumentError("direction in/out required"))
    l>=2 && w!=0 || throw(ArgumentError("radiative l>=2, nonsoft w required"))
    g=sqrt(l*(l+1)*(l+2)*(l-1)/2)
    sign=parity=='B' && dir==:out ? -1 : 1
    -im*w*g*sign
end

function p4_scatter(mode1,mode2,lout::Int,pout::Char;kwargs...)
    # Mode=(physical parity,ell,m,signed omega); inputs are Bondi-news normalized.
    p1,l1,m1,w1=mode1;p2,l2,m2,w2=mode2
    all(p->p in ('E','B'),(p1,p2,pout)) || throw(ArgumentError("physical E/B labels required"))
    all(w->w isa Real && isfinite(w),(w1,w2)) || throw(ArgumentError("real-frequency adapter; complex solver is separate"))
    sector=join(p=='E' ? 'e' : 'o' for p in (p1,p2,pout))
    if !(sector in SECTORS)
        # Published formulas use canonical even-first order for mixed input parity.
        sector=join(p=='E' ? 'e' : 'o' for p in (p2,p1,pout))
        z=_qfactor_signed(sector,(l2,m2,Float64(w2)),(l1,m1,Float64(w1)),lout;kwargs...)
    else
        z=_qfactor_signed(sector,(l1,m1,Float64(w1)),(l2,m2,Float64(w2)),lout;kwargs...)
    end
    zeta(p)=p=='E' ? 1 : im
    B=im*(w1+w2)*zeta(p1)*zeta(p2)*z.Qin/(2sqrt(2)*w1*w2*zeta(pout))
    Rnegative=(pout=='B' ? -1 : 1)*z.aout_hom/z.ain_hom
    return (B=B,R_at_negative_output=conj(Rnegative),raw=z)
end

function p4_cyclic(modes;kwargs...)
    length(modes)==3 || throw(ArgumentError("three physical signed modes required"))
    sum(x[3] for x in modes)==0 || throw(ArgumentError("signed angular labels must close"))
    abs(sum(x[4] for x in modes))<1e-14 || throw(ArgumentError("signed frequency triad must close"))
    all(x->x[4]!=0,modes) || throw(ArgumentError("soft modes outside adapter"))
    terms=ComplexF64[];details=[]
    for k in 1:3
        ij=filter(!=(k),1:3);i,j=ij
        p,l,m,w=modes[k]
        z=p4_scatter(modes[i],modes[j],l,p;kwargs...)
        push!(terms,-(-1)^m*z.R_at_negative_output*z.B);push!(details,z)
    end
    return (C=terms,K=sum(terms),channels=details)
end
