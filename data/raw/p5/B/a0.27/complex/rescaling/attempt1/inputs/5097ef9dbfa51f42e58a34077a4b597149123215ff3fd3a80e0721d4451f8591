"""Matched KS interior and complete compact outgoing-null exterior operator.

Current physical initial/source qualification is incomplete. Manufactured
forcing and independently supplied physical data have explicit evidence scope.
No approximate exterior source or finite-radius zero-incoming prescription
is built into the differential equations.
"""
module P4MatchedEvolution
include("p4_ks_evolution.jl")
include("p4_characteristic_exterior.jl")
include("p4_causal_ring.jl")
const KS=P4KSEvolution
const CE=P4CharacteristicExterior
const CH=P4CausalRing
xcoord(r)=r+2log(r/2-1)
offset(r)=r-2xcoord(r)
function sampler(q,points)
    starts=Int[];weights=zeros(Float64,length(points),6)
    dq=q[2]-q[1]
    for (j,z) in enumerate(points)
        q[1]<=z<=q[end] || throw(ArgumentError("exterior interpolation outside domain"))
        first=clamp(floor(Int,(z-q[1])/dq)+1-2,1,length(q)-5);push!(starts,first)
        for k in 1:6
            weights[j,k]=prod((z-q[first+l-1])/(q[first+k-1]-q[first+l-1]) for l in 1:6 if l!=k)
        end
    end
    starts,weights
end
function evolve(initial_interior,initial_regular_W,history_value,source_KS,source_exterior,ell;
                inner,outer,dr,exterior_intervals,dt,tspan,log_coefficient=0im,
                evidence_scope="MATCHED_MANUFACTURE_NOT_PHYSICAL_NONLINEAR_PACKET")
    inner<2<outer && dr>0 && 0<dt<=.2dr || throw(ArgumentError("invalid matched interior grid"))
    evidence_scope in ("MATCHED_MANUFACTURE_NOT_PHYSICAL_NONLINEAR_PACKET","INDEPENDENT_MATCHED_LINEAR_NOT_QUADRATIC") || throw(ArgumentError("unregistered evidence scope"))
    evidence_scope=="INDEPENDENT_MATCHED_LINEAR_NOT_QUADRATIC" && !iszero(log_coefficient) && throw(ArgumentError("linear source-free qualification has no free static log input"))
    N=round(Int,(outer-inner)/dr)+1
    N>=8 && abs((N-1)*dr-(outer-inner))<1e-10 || throw(ArgumentError("inexact matched endpoints"))
    t,stop=Float64.(tspan);stop>t || throw(ArgumentError("invalid matched time interval"))
    r=collect(range(Float64(inner),Float64(outer);length=N))
    grid=CE.ExteriorGrid(1/outer,exterior_intervals,ell)
    dt*maximum((1 .-2grid.q).*grid.q.^2/2)/grid.dq<=.5 || throw(ArgumentError("matched exterior CFL exceeds tested domain"))
    off=offset(outer);u0=t+off;cR=(outer-2)/(outer+2)
    rg=outer.+dr.*(1:3);qg=1 ./rg;delays=off.-offset.(rg)
    minimum(delays)>3dt || throw(ArgumentError("accepted ghost history needs three-step causal margin"))
    starts,weights=sampler(grid.q,qg)
    capacity=ceil(Int,maximum(delays)/dt)+8
    history=CH.History(9,capacity,u0-(capacity-1)*dt)
    state=Matrix{ComplexF64}(undef,N,3)
    for j in 1:N;state[j,:].=initial_interior(t,r[j]);end
    W=ComplexF64[initial_regular_W(u0,q) for q in grid.q]
    Phi=similar(W);Pi=similar(W);Sext=similar(W);dWa=similar(W)
    Sks=zeros(ComplexF64,N);px=zeros(ComplexF64,N+6);py=similar(px)
    E=[prod((-a-j)/(k-j) for j in 0:5 if j!=k) for a in 1:3,k in 0:5]
    query=zeros(ComplexF64,9);record=zeros(ComplexF64,9)
    function project!(y,w)
        y[end,2]=-cR*w[end]/outer^2
    end
    function exterior_rhs!(dw,y,w,time)
        project!(y,w)
        if source_exterior===nothing;fill!(Sext,0)
        else;Sext.=source_exterior.(time+off,grid.q);end
        CE.rhs!(dw,w,Phi,grid,y[end,1],Sext;log_coefficient)
    end
    function accepted_fields!(y,w,time)
        exterior_rhs!(dWa,y,w,time)
        piR=(y[end,2]+cR*y[end,3])/(1+cR)
        CE.recover!(Pi,dWa,grid,piR)
        for a in 1:3
            first=starts[a]
            phi=sum(weights[a,k]*Phi[first+k-1] for k in 1:6)
            pi=sum(weights[a,k]*Pi[first+k-1] for k in 1:6)
            ww=sum(weights[a,k]*w[first+k-1] for k in 1:6)
            c=(rg[a]-2)/(rg[a]+2)
            q2w=CE.physical_q2W(qg[a],1/outer,ww,log_coefficient)
            record[3a-2]=phi;record[3a-1]=-c*q2w
            record[3a]=(1+1/c)*pi+q2w
        end
        Phi[1],Pi[1]
    end
    for k in capacity-1:-1:1
        u=u0-k*dt
        for a in 1:3;record[3a-2:3a].=history_value(u,rg[a]);end
        CH.record!(history,u,record)
    end
    G0,Gp0=accepted_fields!(state,W,t);CH.record!(history,u0,record)
    times=Float64[t];G=ComplexF64[G0];Gp=ComplexF64[Gp0]
    function rhs!(out,dw,y,w,time)
        exterior_rhs!(dw,y,w,time)
        @inbounds for j in 1:N;px[j+3]=y[j,2];py[j+3]=y[j,3];end
        @inbounds for a in 1:3
            px[4-a]=sum(E[a,k]*y[k,2] for k in 1:6)
            py[4-a]=sum(E[a,k]*y[k,3] for k in 1:6)
            CH.sample!(query,history,time+off-delays[a])
            px[N+3+a]=query[3a-1];py[N+3+a]=query[3a]
        end
        if source_KS===nothing;fill!(Sks,0)
        else;Sks.=source_KS.(time,r);end
        KS.grid_rhs!(out,y,r,dr,ell,px,py;source=Sks)
        out[end,2]=0;out
    end
    stage=similar(state);wstage=similar(W)
    k1=similar(state);k2=similar(state);k3=similar(state);k4=similar(state)
    z1=similar(W);z2=similar(W);z3=similar(W);z4=similar(W)
    steps=0;maxfield=maximum(abs,@view state[:,1])
    while t<stop
        h=min(Float64(dt),stop-t)
        rhs!(k1,z1,state,W,t);@. stage=state+(h/2)*k1;@. wstage=W+(h/2)*z1
        rhs!(k2,z2,stage,wstage,t+h/2);@. stage=state+(h/2)*k2;@. wstage=W+(h/2)*z2
        rhs!(k3,z3,stage,wstage,t+h/2);@. stage=state+h*k3;@. wstage=W+h*z3
        rhs!(k4,z4,stage,wstage,t+h)
        @. state=state+(h/6)*(k1+2k2+2k3+k4)
        @. W=W+(h/6)*(z1+2z2+2z3+z4)
        t+=h;G0,Gp0=accepted_fields!(state,W,t);CH.record!(history,t+off,record)
        push!(times,t);push!(G,G0);push!(Gp,Gp0);steps+=1
        maxfield=max(maxfield,maximum(abs,@view state[:,1]))
        all(isfinite,state) && all(isfinite,W) || error("nonfinite matched evolution")
    end
    (r=r,q=grid.q,interior=state,exterior_regular_W=W,exterior_Phi=copy(Phi),static_log_coefficient=log_coefficient,worldtube_q=grid.q[end],time=t,steps=steps,
     times=times,retarded_offset=off,G0=G,G0prime=Gp,maximum_field=maxfield,scope=evidence_scope)
end
end
