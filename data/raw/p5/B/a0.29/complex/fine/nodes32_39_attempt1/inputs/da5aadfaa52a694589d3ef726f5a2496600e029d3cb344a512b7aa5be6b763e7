"""Horizon-regular KS characteristic equations for the independent PDE path.

Local equations and finite-grid manufactured evolution are validated. Physical
packet evolution, boundary treatment and P4.5 acceptance are not implied.
"""
module P4KSEvolution
function potential_u(r::Real,ell::Integer)
    isfinite(r) && r>0 || throw(ArgumentError("positive finite radius required"))
    ell in (2,4) || throw(ArgumentError("registered EEE parent/output ell2/4 required"))
    L=(ell-1)*(ell+2)/2
    2L^2*(2L+3)/(3*(L*r+3)^2)+2L/(3r^2)+2/r^3
end
function regular_c(r::Real,ell::Integer)
    potential_u(r,ell) # validates the domain, including the excision interior
    if ell==2
        -3*(36r^4+180r^3+217r^2+210r+84)/(28r^2*(2r+3)^2)
    else
        -(1089r^4+2904r^3+889r^2+266r+28)/(28r^2*(3r+1)^2)
    end
end
function local_rhs(phi,X,Y,Xr,Yr,r::Real,ell::Integer,source=zero(phi))
    U=potential_u(r,ell);beta=2/r;c=(r-2)/(r+2)
    D=(X-Y)/(1+c);pi=(X+c*Y)/(1+c)
    forcing=-(U*phi+source)/(1+beta)-2Y/(r*(r+2))
    (pi,Xr-4D/(r+2)^2+forcing,-c*Yr+forcing)
end
function parent_G(phi,Y,Yr,r::Real,ell::Integer)
    U=potential_u(r,ell);c=(r-2)/(r+2)
    (1+c)*Yr-(r+4)/(2*(r+2))*Y+(regular_c(r,ell)+U/(1+2/r))*phi
end

"""Shared interior differential operator; caller supplies all current ghosts.

The source argument is S_K=S_full/f. Boundary projection is the matching
caller's responsibility. Optional Yr returns the actual stencil derivative.
"""
function grid_rhs!(out,state,r,dr,ell,px,py;source=nothing,Yr=nothing)
    N=length(r)
    size(state)==size(out)==(N,3) && length(px)==length(py)==N+6 || throw(ArgumentError("KS differential shape mismatch"))
    source===nothing || length(source)==N || throw(ArgumentError("KS source shape mismatch"))
    Yr===nothing || length(Yr)==N || throw(ArgumentError("KS derivative shape mismatch"))
    @inbounds for j in 1:N
        a=j+3
        xp=(3px[a-2]-30px[a-1]-20px[a]+60px[a+1]-15px[a+2]+2px[a+3])/(60dr)
        ym=(-2py[a-3]+15py[a-2]-60py[a-1]+20py[a]+30py[a+1]-3py[a+2])/(60dr)
        yp=(3py[a-2]-30py[a-1]-20py[a]+60py[a+1]-15py[a+2]+2py[a+3])/(60dr)
        yr=r[j]>=2 ? ym : yp
        Yr===nothing || (Yr[j]=yr)
        values=local_rhs(state[j,1],state[j,2],state[j,3],xp,yr,r[j],ell,source===nothing ? zero(state[j,1]) : source[j])
        for n in 1:3;out[j,n]=values[n];end
    end
    out
end

function evolve_manufactured(exact,source,boundaryX,ell::Integer;
                            inner,outer,dr,dt,tspan)
    inner<2<outer && dr>0 && 0<dt<=.2dr || throw(ArgumentError("invalid KS manufactured grid"))
    N=round(Int,(outer-inner)/dr)+1
    N>=8 && abs((N-1)*dr-(outer-inner))<1e-10 || throw(ArgumentError("inexact grid endpoints"))
    t,stop=Float64.(tspan);stop>t || throw(ArgumentError("invalid time interval"))
    r=collect(range(Float64(inner),Float64(outer);length=N))
    state=Matrix{ComplexF64}(undef,N,3)
    for j in 1:N; state[j,:].=exact(t,r[j]); end
    stage=similar(state);k1=similar(state);k2=similar(state);k3=similar(state);k4=similar(state)
    px=zeros(ComplexF64,N+6);py=similar(px)
    E=[prod((-g-j)/(k-j) for j in 0:5 if j!=k) for g in 1:3,k in 0:5]
    function rhs!(out,y,time)
        y[end,2]=boundaryX(time,r[end])
        @inbounds for j in 1:N;px[j+3]=y[j,2];py[j+3]=y[j,3];end
        @inbounds for g in 1:3
            # Both characteristics leave the domain at the excision boundary.
            px[4-g]=sum(E[g,k]*y[k,2] for k in 1:6)
            py[4-g]=sum(E[g,k]*y[k,3] for k in 1:6)
            # The analytic manufactured incoming field supplies only outer X.
            px[N+3+g]=boundaryX(time,r[end]+g*dr)
            py[N+3+g]=sum(E[g,k]*y[N+1-k,3] for k in 1:6)
        end
        @inbounds for j in 1:N
            k=j+3
            xp=(3px[k-2]-30px[k-1]-20px[k]+60px[k+1]-15px[k+2]+2px[k+3])/(60dr)
            ym=(-2py[k-3]+15py[k-2]-60py[k-1]+20py[k]+30py[k+1]-3py[k+2])/(60dr)
            yp=(3py[k-2]-30py[k-1]-20py[k]+60py[k+1]-15py[k+2]+2py[k+3])/(60dr)
            yr=r[j]>=2 ? ym : yp
            values=local_rhs(y[j,1],y[j,2],y[j,3],xp,yr,r[j],ell,source(time,r[j]))
            for q in 1:3;out[j,q]=values[q];end
        end
        out[end,2]=0 # outer X is prescribed at each RK stage
        out
    end
    steps=0
    while t<stop
        h=min(Float64(dt),stop-t)
        rhs!(k1,state,t);@. stage=state+(h/2)*k1
        rhs!(k2,stage,t+h/2);@. stage=state+(h/2)*k2
        rhs!(k3,stage,t+h/2);@. stage=state+h*k3
        rhs!(k4,stage,t+h)
        @. state=state+(h/6)*(k1+2k2+2k3+k4)
        t+=h;state[end,2]=boundaryX(t,r[end]);steps+=1
        all(isfinite,state) || error("nonfinite manufactured KS evolution")
    end
    (r=r,state=state,time=t,steps=steps,scope="MANUFACTURED_KS_NOT_PHYSICAL_PACKET")
end
end
