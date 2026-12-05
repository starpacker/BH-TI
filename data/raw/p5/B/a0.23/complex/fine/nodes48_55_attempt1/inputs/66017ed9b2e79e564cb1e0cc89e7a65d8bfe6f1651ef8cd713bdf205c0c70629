"""Bounded accepted-history buffer for matched ghost fields.

Zero prehistory requires an explicit known-support declaration. Evicted data
are never replaced by zero; future/current unavailable data are rejected.
"""
module P4CausalRing
mutable struct History
    values::Matrix{ComplexF64}
    times::Vector{Float64}
    first::Int
    count::Int
    initial::Float64
    zero_past::Bool
end
function History(ndofs::Integer,capacity::Integer,initial::Real;zero_past=false)
    ndofs>=1 && capacity>=4 && isfinite(initial) || throw(ArgumentError("invalid causal buffer"))
    History(zeros(ComplexF64,ndofs,capacity),fill(NaN,capacity),1,0,Float64(initial),Bool(zero_past))
end
slot(h,j)=mod1(h.first+j-1,length(h.times))
function record!(h::History,t,values)
    isfinite(t) && length(values)==size(h.values,1) && all(isfinite,values) || throw(ArgumentError("invalid causal history record"))
    (h.count==0 ? t==h.initial : t>h.times[slot(h,h.count)]) || throw(ArgumentError("unordered accepted history"))
    if h.count<length(h.times)
        h.count+=1;k=slot(h,h.count)
    else
        k=h.first;h.first=mod1(h.first+1,length(h.times))
    end
    h.times[k]=t;h.values[:,k].=values;nothing
end
function sample!(out,h::History,t::Real)
    isfinite(t) && length(out)==size(h.values,1) || throw(ArgumentError("invalid causal query"))
    if t<h.initial
        h.zero_past || throw(ArgumentError("undeclared prehistory requested"))
        fill!(out,0);return out
    end
    h.count>0 || throw(ArgumentError("empty accepted history"))
    t>=h.times[slot(h,1)] || throw(ArgumentError("required history was evicted"))
    t<=h.times[slot(h,h.count)] || throw(ArgumentError("future history requested"))
    bracket=1
    for j in 1:h.count
        tj=h.times[slot(h,j)]
        if t==tj
            out.=view(h.values,:,slot(h,j));return out
        end
        tj<t && (bracket=j)
    end
    h.count>=4 || throw(ArgumentError("insufficient accepted interpolation history"))
    first=clamp(bracket-1,1,h.count-3);fill!(out,0)
    for j in first:first+3
        tj=h.times[slot(h,j)];weight=1.
        for k in first:first+3
            k==j && continue
            tk=h.times[slot(h,k)];weight*=(t-tk)/(tj-tk)
        end
        @views out .+=weight.*h.values[:,slot(h,j)]
    end
    out
end
end
