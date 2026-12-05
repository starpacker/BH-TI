"""Finite incoming asymptotic data on an outgoing initial null slice.

Causal primitive tails are retained, including their exact nilpotent future
continuation. Finite-order initial scattering/precursor errors still need
physical qualification; this is not exact GR initial data by declaration.
"""
module P4IncomingNullData
include("p4_packet_profile.jl")
include("p4_time_boundary.jl")
const PB=P4TimeBoundary
struct InitialData{P,T}
    packet::P
    table::T
    B::Matrix{Float64}
    order::Int
    scri_W::ComplexF64
end
function InitialData(packet::P4PacketProfile.InputPacket;order=3,primitive_step=.025)
    incoming(v)=begin x=P4PacketProfile.chi_derivatives(packet,v,1);(x[1],x[2]) end
    table=PB.InputSeries(incoming,packet.ell,order;vmin=-6packet.width,vmax=6packet.width,step=primitive_step)
    B=PB.recurrence(packet.ell,order);power=copy(table.values[end,:]);W0=0im
    for n in 1:order
        W0+=2.0^(n-1)*power[n+1]/factorial(n-1)
        power=B*power
    end
    InitialData(packet,table,B,order,ComplexF64(W0))
end
function coefficients(data::InitialData,v::Real)
    isfinite(v) || throw(ArgumentError("finite incoming clock required"))
    v<=data.table.vmax && return PB.sample(data.table,v)
    # The known physical packet is identically zero after v=6*width.
    # All higher F_n remain the retarded primitives; do not reset them.
    delta=v-data.table.vmax;term=copy(data.table.values[end,:]);y=copy(term)
    for k in 1:data.order
        term=(delta/k)*(data.B*term);y+=term
    end
    y,data.B*y
end
function field(data::InitialData,u::Real,q::Real)
    isfinite(u) && isfinite(q) && 0<=q<.5 || throw(ArgumentError("regular initial null coordinates required"))
    q==0 && return (0im,data.scri_W)
    r=1/q;v=u+2*(r+2log(r/2-1))
    isfinite(v) || throw(ArgumentError("incoming clock unresolved in chosen arithmetic"))
    F,Fp=coefficients(data,v);f=1-2q
    phi=sum(F[n+1]*q^n for n in 0:data.order)
    W=sum(n*F[n+1]*q^(n-1) for n in 1:data.order)-(2/(f*q*q))*sum(Fp[n+1]*q^n for n in 0:data.order)
    phi,W
end
end
