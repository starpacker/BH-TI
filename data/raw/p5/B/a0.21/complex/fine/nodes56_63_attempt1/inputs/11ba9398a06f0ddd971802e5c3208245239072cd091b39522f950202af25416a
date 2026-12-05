"""Compact outgoing-null exterior equations, including the scri endpoint.

Stored regular_W is Z when a known static log is present; physical W is
Z+A*log(q/qR), and physical_q2W supplies its finite scaled limit.

Manufactured-equation validation only so far. No physical initial-data,
matched-interior, nonlinear source or Phase4 packet gate is implied.
"""
module P4CharacteristicExterior
function scaled_potential(q::Real,ell::Integer)
    isfinite(q) && 0<=q<.5 && ell in (2,4) || throw(ArgumentError("regular exterior q and ell2/4 required"))
    L=(ell-1)*(ell+2)/2
    2L^2*(2L+3)/(3*(L+3q)^2)+2L/3+2q
end
"""Known static log contribution to Phi, zero on the matched worldtube."""
function counter_profile(q,qR,A)
    0<=q<=qR && 0<qR<.5 && isfinite(A) || throw(ArgumentError("invalid static log counter"))
    q==0 ? A*qR : A*(qR-q+q*log(q/qR))
end
function physical_q2W(q,qR,Z,A)
    0<=q<=qR && 0<qR<.5 || throw(ArgumentError("invalid physical radial derivative"))
    q==0 ? zero(Z) : q^2*(Z+A*log(q/qR))
end
function cardinal_polynomial(nodes,index)
    poly=Rational{Int}[1//1];den=1
    for (j,node) in enumerate(nodes)
        j==index && continue
        next=zeros(Rational{Int},length(poly)+1)
        for k in eachindex(poly);next[k]-=node*poly[k];next[k+1]+=poly[k];end
        poly=next;den*=nodes[index]-node
    end
    poly./den
end
struct ExteriorGrid
    q::Vector{Float64}
    dq::Float64
    ell::Int
    derivative_start::Vector{Int}
    derivative_weights::Matrix{Float64}
    integral_start::Vector{Int}
    integral_weights::Matrix{Float64}
    scaled_U::Vector{Float64}
    counter_Phi_unit::Vector{Float64}
    counter_rhs_unit::Vector{Float64}
end
function ExteriorGrid(qmax::Real,intervals::Integer,ell::Integer)
    0<qmax<.5 && intervals>=8 || throw(ArgumentError("invalid characteristic grid"))
    scaled_potential(qmax,ell)
    q=collect(range(0.,Float64(qmax);length=intervals+1));dq=Float64(qmax)/intervals
    D=zeros(Float64,intervals+1,6);I=zeros(Float64,intervals,6)
    ds=zeros(Int,intervals+1);is=zeros(Int,intervals)
    derivative_cache=Dict{NTuple{6,Int},Vector{Float64}}();integral_cache=Dict{NTuple{6,Int},Vector{Float64}}()
    for j in 1:intervals+1
        first=clamp(j-3,1,intervals-4);ds[j]=first;nodes=ntuple(k->first+k-1-j,6)
        weights=get!(derivative_cache,nodes) do
            [Float64(cardinal_polynomial(nodes,k)[2]) for k in 1:6]
        end
        D[j,:].=weights./dq
    end
    for j in 1:intervals
        first=clamp(j-2,1,intervals-4);is[j]=first;nodes=ntuple(k->first+k-1-j,6)
        weights=get!(integral_cache,nodes) do
            [Float64(sum(a/n for (n,a) in enumerate(cardinal_polynomial(nodes,k)))) for k in 1:6]
        end
        I[j,:].=dq.*weights
    end
    counterPhi=Float64[counter_profile(z,q[end],1.) for z in q]
    counterRHS=Float64[z==0 ? 0. : -(1-2z)*z/2-(z-3z^2)*log(z/q[end]) for z in q]
    ExteriorGrid(q,dq,Int(ell),ds,D,is,I,scaled_potential.(q,ell),counterPhi,counterRHS)
end
function recover!(Phi,W,g::ExteriorGrid,trace;log_coefficient=zero(trace))
    length(Phi)==length(W)==length(g.q) || throw(ArgumentError("exterior trace shape mismatch"))
    Phi[end]=trace
    @inbounds for j in length(W)-1:-1:1
        first=g.integral_start[j]
        Phi[j]=Phi[j+1]-sum(g.integral_weights[j,k]*W[first+k-1] for k in 1:6)
    end
    iszero(log_coefficient) || (@. Phi+=log_coefficient*g.counter_Phi_unit)
    Phi
end
function rhs!(out,W,Phi,g::ExteriorGrid,trace,scaled_source;log_coefficient=zero(trace))
    length(out)==length(W)==length(scaled_source)==length(g.q) || throw(ArgumentError("characteristic source shape mismatch"))
    recover!(Phi,W,g,trace;log_coefficient)
    @inbounds for j in eachindex(W)
        q=g.q[j];first=g.derivative_start[j]
        Wq=sum(g.derivative_weights[j,k]*W[first+k-1] for k in 1:6)
        out[j]=-(1-2q)*q^2*Wq/2-(q-3q^2)*W[j]+g.scaled_U[j]*Phi[j]/2+scaled_source[j]/2
    end
    iszero(log_coefficient) || (@. out+=log_coefficient*g.counter_rhs_unit)
    out
end
function evolve_manufactured(g::ExteriorGrid,initial_regular_W,trace,source;dt,tspan,log_coefficient=0im)
    t,stop=Float64.(tspan);dt>0 && stop>t || throw(ArgumentError("invalid characteristic time interval"))
    maxspeed=maximum((1 .-2g.q).*g.q.^2/2)
    dt*maxspeed/g.dq<=.5 || throw(ArgumentError("unvalidated characteristic CFL"))
    W=ComplexF64.(initial_regular_W.(g.q));Phi=similar(W);stage=similar(W)
    k1=similar(W);k2=similar(W);k3=similar(W);k4=similar(W);S=similar(W)
    function rhs(out,y,time)
        S.=source.(time,g.q);rhs!(out,y,Phi,g,trace(time),S;log_coefficient)
    end
    steps=0
    while t<stop
        h=min(Float64(dt),stop-t)
        rhs(k1,W,t);@. stage=W+(h/2)*k1
        rhs(k2,stage,t+h/2);@. stage=W+(h/2)*k2
        rhs(k3,stage,t+h/2);@. stage=W+h*k3
        rhs(k4,stage,t+h)
        @. W=W+(h/6)*(k1+2k2+2k3+k4)
        t+=h;steps+=1
        all(isfinite,W) || error("nonfinite characteristic manufacture")
    end
    recover!(Phi,W,g,trace(t);log_coefficient)
    (regular_W=W,Phi=Phi,time=t,steps=steps,log_coefficient=log_coefficient,worldtube_q=g.q[end],scope="MANUFACTURED_CHARACTERISTIC_EXTERIOR_NOT_GR_PACKET")
end
end
