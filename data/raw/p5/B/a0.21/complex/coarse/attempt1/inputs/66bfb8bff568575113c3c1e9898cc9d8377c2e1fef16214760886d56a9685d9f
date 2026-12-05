"""Independent KS linear packet evolution; no quadratic GR/P4.5 claim.

Incoming data are physical compact chi primitives. A finite causal outgoing
asymptotic series supplies the boundary; its approximation must be varied.
No scattered frequency-domain solution is provided to this evolution.
"""
module P4LinearPacket
include("p4_packet_profile.jl")
include("p4_time_boundary.jl")
include("p4_ks_evolution.jl")
const PB=P4TimeBoundary
const KS=P4KSEvolution
mutable struct BoundaryHistory
    N::Int
    times::Vector{Float64}
    values::Vector{Vector{ComplexF64}}
    derivatives::Vector{Vector{ComplexF64}}
end
BoundaryHistory(N)=BoundaryHistory(N,Float64[],Vector{ComplexF64}[],Vector{ComplexF64}[])
function record!(h::BoundaryHistory,t,y,d)
    length(y)==length(d)==h.N+1 && (isempty(h.times) || t>h.times[end]) || throw(ArgumentError("invalid boundary history record"))
    push!(h.times,t);push!(h.values,ComplexF64.(y));push!(h.derivatives,ComplexF64.(d));nothing
end
function history_sample(h::BoundaryHistory,t)
    isfinite(t) && !isempty(h.times) || throw(ArgumentError("invalid history sample"))
    t<h.times[1] && return (zeros(ComplexF64,h.N+1),zeros(ComplexF64,h.N+1))
    t<=h.times[end]+1e-12 || throw(ArgumentError("future boundary history requested"))
    t>=h.times[end] && return (copy(h.values[end]),copy(h.derivatives[end]))
    j=searchsortedlast(h.times,t);dt=h.times[j+1]-h.times[j];z=(t-h.times[j])/dt
    y=zeros(ComplexF64,h.N+1);d=similar(y)
    for n in eachindex(y)
        y[n],d[n]=PB.hermite(h.values[j][n],h.values[j+1][n],h.derivatives[j][n],h.derivatives[j+1][n],dt,z)
    end
    y,d
end
xcoord(r)=r+2log(r/2-1)
function evolve(packet::P4PacketProfile.InputPacket;inner=1.5,outer=200.,dr=.5,dt=.1,
                order=3,input_step=.025,u_stop=400.)
    inner<2<outer && dr>0 && 0<dt<=.2dr || throw(ArgumentError("invalid registered KS grid"))
    N=round(Int,(outer-inner)/dr)+1
    N>=8 && abs((N-1)*dr-(outer-inner))<1e-10 || throw(ArgumentError("KS grid endpoints must match"))
    r=collect(range(Float64(inner),Float64(outer);length=N));c=(outer-2)/(outer+2)
    t=-outer-6packet.width-20;stop=u_stop-outer+2xcoord(outer)
    incoming(v)=begin z=P4PacketProfile.chi_derivatives(packet,v,1);(z[1],z[2]) end
    vmin=-6packet.width
    vmax=vmin+ceil((stop+outer+3dr-vmin)/input_step)*input_step
    input=PB.InputSeries(incoming,packet.ell,order;vmin,vmax,step=input_step)
    B=PB.recurrence(packet.ell,order);history=BoundaryHistory(order)
    state=zeros(ComplexF64,N,3);stage=similar(state);g=zeros(ComplexF64,order+1);stageg=similar(g)
    k1=similar(state);k2=similar(state);k3=similar(state);k4=similar(state)
    q1=similar(g);q2=similar(g);q3=similar(g);q4=similar(g)
    px=zeros(ComplexF64,N+6);py=similar(px)
    E=[prod((-a-j)/(k-j) for j in 0:5 if j!=k) for a in 1:3,k in 0:5]
    function boundary!(y,g,time)
        F,Fp=PB.sample(input,time+outer);G=copy(g)
        G[1]=y[end,1]-sum(F[n+1]/outer^n for n in 0:order)-sum(g[n+1]/outer^n for n in 1:order)
        y[end,2]=(1+c)*sum(Fp[n+1]/outer^n for n in 0:order)-c*sum(n*(F[n+1]+G[n+1])/outer^(n+1) for n in 1:order)
        Gp=-B*G
        pi=(y[end,2]+c*y[end,3])/(1+c)
        Gp[1]=pi-sum(Fp[n+1]/outer^n for n in 0:order)-sum(Gp[n+1]/outer^n for n in 1:order)
        G,Gp
    end
    G,Gp=boundary!(state,g,t);record!(history,t,G,Gp)
    function rhs!(out,q,y,g,time)
        G,Gp=boundary!(y,g,time);q.=Gp;q[1]=0
        @inbounds for j in 1:N;px[j+3]=y[j,2];py[j+3]=y[j,3];end
        @inbounds for a in 1:3
            px[4-a]=sum(E[a,k]*y[k,2] for k in 1:6)
            py[4-a]=sum(E[a,k]*y[k,3] for k in 1:6)
            rg=outer+a*dr;F,Fp=PB.sample(input,time+rg)
            past=time+rg-2xcoord(rg)-(outer-2xcoord(outer))
            Gh,Gph=history_sample(history,past)
            px[N+3+a],py[N+3+a]=PB.characteristics(rg,F,Fp,Gh,Gph)
        end
        @inbounds for j in 1:N
            a=j+3
            xp=(3px[a-2]-30px[a-1]-20px[a]+60px[a+1]-15px[a+2]+2px[a+3])/(60dr)
            ym=(-2py[a-3]+15py[a-2]-60py[a-1]+20py[a]+30py[a+1]-3py[a+2])/(60dr)
            yp=(3py[a-2]-30py[a-1]-20py[a]+60py[a+1]-15py[a+2]+2py[a+3])/(60dr)
            values=KS.local_rhs(y[j,1],y[j,2],y[j,3],xp,r[j]>=2 ? ym : yp,r[j],packet.ell)
            for n in 1:3;out[j,n]=values[n];end
        end
        out[end,2]=0;out
    end
    maxfield=0.;steps=0
    while t<stop
        h=min(dt,stop-t)
        rhs!(k1,q1,state,g,t);@. stage=state+(h/2)*k1;@. stageg=g+(h/2)*q1
        rhs!(k2,q2,stage,stageg,t+h/2);@. stage=state+(h/2)*k2;@. stageg=g+(h/2)*q2
        rhs!(k3,q3,stage,stageg,t+h/2);@. stage=state+h*k3;@. stageg=g+h*q3
        rhs!(k4,q4,stage,stageg,t+h)
        @. state=state+(h/6)*(k1+2k2+2k3+k4)
        @. g=g+(h/6)*(q1+2q2+2q3+q4)
        t+=h;G,Gp=boundary!(state,g,t);record!(history,t,G,Gp);steps+=1
        amplitude=maximum(abs,@view state[:,1]);maxfield=max(maxfield,amplitude)
        all(isfinite,state) && isfinite(maxfield) || error("nonfinite physical linear packet")
    end
    (r=r,state=state,time=t,history=history,steps=steps,maximum_field=maxfield,
     boundary_order=order,input_step=input_step,ell=packet.ell,
     retarded_offset=outer-2xcoord(outer),scope="INDEPENDENT_LINEAR_GR_PACKET_NOT_QUADRATIC_VALIDATION")
end
end
