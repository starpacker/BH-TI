"""Independent radial/time transport scaffold.

Current validation: manufactured flat-space compact pulses only. No nonlinear
Einstein evolution, horizon impedance, asymptotic extraction or P4.5 result
is claimed. Nonzero-potential use requires separate physical validation.
"""
module P4WaveEvolution

function tortoise_radius(x::Real)
    isfinite(x) || throw(ArgumentError("finite tortoise coordinate required"))
    z=Float64(x)/2-1
    # Solve w+log(w)=z, r=2(1+w), without exp(z) overflow at large radius.
    w=z>1 ? z-log(z) : exp(z)
    w>0 || throw(ArgumentError("inner radius is unresolved in binary64"))
    for iteration in 1:40
        delta=(w+log(w)-z)*w/(1+w);w-=delta
        abs(delta)<=8eps(w) && break
        iteration==40 && error("tortoise inversion did not converge")
    end
    r=2(1+w)
    r>2 || throw(ArgumentError("inner radius is unresolved in binary64"))
    r
end

function zerilli_potential(x::Real,ell::Integer)
    ell>=2 || throw(ArgumentError("radiative polar ell>=2 required"))
    r=tortoise_radius(x);L=(ell-1)*(ell+2)/2
    U=2L^2*(2L+3)/(3*(L*r+3)^2)+2L/(3r^2)+2/r^3
    (1-2/r)*U
end

function extrapolation_weights()
    [prod((-g-j)/(k-j) for j in 0:5 if j!=k) for g in 1:3,k in 0:5]
end

function project!(state,t,x,incoming)
    state[end,2]=2incoming(t+x[end])[2]
    state[1,3]=0
end

function rhs!(out,state,t,x,V,incoming,paddedX,paddedY,E,dx)
    project!(state,t,x,incoming);N=length(x)
    @inbounds for k in 1:N
        paddedX[k+3]=state[k,2];paddedY[k+3]=state[k,3]
    end
    @inbounds for g in 1:3
        paddedX[4-g]=sum(E[g,k]*state[k,2] for k in 1:6)
        paddedY[N+3+g]=sum(E[g,k]*state[N+1-k,3] for k in 1:6)
        paddedY[4-g]=0
        paddedX[N+3+g]=2incoming(t+x[end]+g*dx)[2]
    end
    @inbounds for k in 1:N
        j=k+3
        Dp=(3paddedX[j-2]-30paddedX[j-1]-20paddedX[j]+60paddedX[j+1]-15paddedX[j+2]+2paddedX[j+3])/(60dx)
        Dm=(-2paddedY[j-3]+15paddedY[j-2]-60paddedY[j-1]+20paddedY[j]+30paddedY[j+1]-3paddedY[j+2])/(60dx)
        out[k,1]=(state[k,2]+state[k,3])/2
        out[k,2]=Dp-V[k]*state[k,1]
        out[k,3]=-Dm-V[k]*state[k,1]
    end
    # Inflow variables are prescribed algebraically at every RK stage.
    out[end,2]=0;out[1,3]=0
    out
end

function evolve_linear(left,right,dx,incoming;potential,tspan,saveat,cfl=.2)
    right>left && dx>0 && 0<cfl<=.3 || error("invalid transport grid")
    N=round(Int,(right-left)/dx)+1;N>=8 || error("transport grid too short")
    abs((N-1)*dx-(right-left))<1e-10 || error("grid endpoints must match spacing")
    x=collect(range(Float64(left),Float64(right);length=N));V=potential.(x)
    all(isfinite,V) || error("nonfinite potential")
    state=zeros(ComplexF64,N,3);stage=similar(state)
    k1=similar(state);k2=similar(state);k3=similar(state);k4=similar(state)
    paddedX=zeros(ComplexF64,N+6);paddedY=similar(paddedX);E=extrapolation_weights()
    rhs(out,y,t)=rhs!(out,y,t,x,V,incoming,paddedX,paddedY,E,dx)
    t=Float64(tspan[1]);stop=Float64(tspan[2]);targets=Float64.(saveat)
    issorted(targets) && all(v->t<=v<=stop,targets) || error("invalid save times")
    snapshots=[];steps=0;maximum_amplitude=0.
    for target in targets
        while t<target
            h=min(cfl*dx,target-t)
            rhs(k1,state,t)
            @. stage=state+(h/2)*k1
            rhs(k2,stage,t+h/2)
            @. stage=state+(h/2)*k2
            rhs(k3,stage,t+h/2)
            @. stage=state+h*k3
            rhs(k4,stage,t+h)
            @. state=state+(h/6)*(k1+2k2+2k3+k4)
            t+=h;project!(state,t,x,incoming);steps+=1
            amplitude=maximum(abs,@view(state[:,1]));maximum_amplitude=max(maximum_amplitude,amplitude)
            isfinite(amplitude) && amplitude<1e6 || error("transport instability/nonfinite field")
        end
        push!(snapshots,(time=t,chi=copy(state[:,1]),X=copy(state[:,2]),Y=copy(state[:,3])))
    end
    (x=x,snapshots=snapshots,steps=steps,maximum_amplitude=maximum_amplitude,
     evidence_scope="MANUFACTURED_LINEAR_TRANSPORT_NOT_GR_VALIDATION")
end
end
