"""Finite Laurent jets for the complete published rational source.

A precision marks a formal O(w^precision), never convergence of an infinite
Jost expansion. Numeric coefficients are BigFloat estimates, not intervals.
"""
module P4Laurent
const CB=Complex{BigFloat}
const INF=10^6
const CAP=Ref(48)
struct Jet
    terms::Dict{Int,CB}
    precision::Int
    function Jet(terms::AbstractDict=Dict{Int,CB}(),precision::Int=INF)
        new(Dict{Int,CB}(Int(k)=>CB(v) for (k,v) in terms if k<precision && !iszero(v)),precision)
    end
end
cast(x::Jet)=x
cast(x)=Jet(Dict(0=>CB(x)))
valuation(x::Jet)=isempty(x.terms) ? x.precision : minimum(keys(x.terms))
Base.iszero(x::Jet)=isempty(x.terms) && x.precision==INF
Base.:-(a::Jet)=Jet(Dict(k=>-v for (k,v) in a.terms),a.precision)
function Base.:+(a::Jet,b::Jet)
    prec=min(a.precision,b.precision);out=Dict{Int,CB}(k=>v for (k,v) in a.terms if k<prec)
    for (k,v) in b.terms;k<prec && (out[k]=get(out,k,zero(CB))+v);end
    Jet(out,prec)
end
Base.:+(a::Jet,b::Number)=a+cast(b)
Base.:+(a::Number,b::Jet)=cast(a)+b
Base.:-(a::Jet,b::Jet)=a+(-b)
Base.:-(a::Jet,b::Number)=a+(-cast(b))
Base.:-(a::Number,b::Jet)=cast(a)+(-b)
function Base.:*(a::Jet,b::Jet)
    (iszero(a)||iszero(b)) && return Jet()
    prec=min(a.precision+valuation(b),b.precision+valuation(a),INF)
    out=Dict{Int,CB}()
    for (k,x) in a.terms,(j,y) in b.terms
        k+j<prec && (out[k+j]=get(out,k+j,zero(CB))+x*y)
    end
    Jet(out,prec)
end
Base.:*(a::Jet,b::Number)=a*cast(b)
Base.:*(a::Number,b::Jet)=cast(a)*b
function Base.:/(a::Jet,b::Jet)
    isempty(b.terms) && throw(DivideError())
    vb=valuation(b);lc=b.terms[vb]
    if length(b.terms)==1 && b.precision==INF
        return Jet(Dict(k-vb=>v/lc for (k,v) in a.terms),min(a.precision-vb,INF))
    end
    va=valuation(a);prec=min(a.precision-vb,b.precision+va-2vb,CAP[])
    isempty(a.terms) && return Jet(Dict{Int,CB}(),prec)
    shift=va-vb;out=Dict{Int,CB}()
    for n in 0:prec-shift-1
        value=get(a.terms,va+n,zero(CB))
        for (k,v) in b.terms
            vb<k<=vb+n && (value-=v*get(out,n-k+vb,zero(CB)))
        end
        out[n]=value/lc
    end
    Jet(Dict(k+shift=>v for (k,v) in out),prec)
end
Base.:/(a::Jet,b::Number)=a/cast(b)
Base.:/(a::Number,b::Jet)=cast(a)/b
Base.inv(a::Jet)=cast(1)/a
function Base.:^(a::Jet,power::Integer)
    power<0 && return cast(1)/(a^(-power))
    out=cast(1);base=a
    while power>0
        isodd(power) && (out=out*base);power=div(power,2)
        power>0 && (base=base*base)
    end
    out
end
function Base.:^(a::Jet,power::Real)
    isinteger(power) || throw(ArgumentError("only integer radial jet powers allowed"))
    a^Int(power)
end
function evaluate(a::Jet,w)
    sum(v*w^k for (k,v) in a.terms;init=zero(CB))
end
polynomial(c)=Jet(Dict(k-1=>v for (k,v) in enumerate(c)))
end
